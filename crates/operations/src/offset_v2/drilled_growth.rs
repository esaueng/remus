//! Outward growth of an orthogonal block drilled through by circular holes.
//!
//! Tier: native (`grow_solid` only; no binding reaches it).
//!
//! The general arc-joint offset refuses any face with an inner wire. For a
//! block `B = [0, W] × [0, D] × [0, H]` (in its own orthonormal frame) less
//! disjoint circular holes running through it along one axis, the set of
//! points within `d` of the material is known in closed form. Off the hole
//! columns the nearest material point is the nearest point of the block; in
//! a column of radius `r` it lies on the hole's circle, at
//! `√((r − ρ)² + Δz²)`, `Δz` the distance past the block's slab. So the
//! grown solid is the rounded block less, per hole:
//!
//! - through the slab, the column `ρ < r − d` (the bore narrows), and
//! - past each cap, the part of the column farther than `d` from the rim
//!   circle: the rim is rounded by the torus about that circle of minor
//!   radius `d`, which meets the grown cap and the narrowed bore tangentially.
//!
//! This module recognizes that input geometrically (face carriers, one level
//! per cap direction, a hole on every reversed cylinder, the measured volume
//! of the block less its holes) and builds the result exactly: the rounded
//! block from the general engine on a plain block, then per hole a ring torus
//! at each rim and a cylinder of radius `r − d`, stitched into the grown caps
//! through shared circle edges. The result's measured volume is held to the
//! closed form before it is returned.
//!
//! Only `r > d` is built here. A hole the growth closes (`r < d`) leaves a
//! pit at each cap; [`super::prism_growth`] builds those, and blocks this
//! module does not recognize. A hole whose radius is within 1000 linear
//! tolerances of `d` is refused by both.
//! The same clearance margin applies to the block dimensions and to
//! separation of the original holes from each other and the sides.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_math::curves::Circle3D;
use remus_math::mat::Mat4;
use remus_math::surfaces::{CylindricalSurface, ToroidalSurface};
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_offset::{JointType, OffsetOptions};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire};

use super::reach::step;
use crate::OperationsError;

/// Directions closer than this (in `1 − cos`) are one direction.
const PARALLEL: f64 = 1e-10;
/// Relative volume agreement required of the source and of the result.
const VOLUME_REL: f64 = 1e-9;

/// One circular hole through the block, in block coordinates.
#[derive(Debug, Clone, Copy)]
pub(super) struct Hole {
    /// Axis position along the block's first axis.
    pub(super) x: f64,
    /// Axis position along the block's second axis.
    pub(super) y: f64,
    /// Hole radius.
    pub(super) radius: f64,
}

/// A recognized orthogonal block with through holes along its third axis.
#[derive(Debug, Clone)]
pub(super) struct DrilledBlock {
    /// World position of the block's `(0, 0, 0)` corner.
    origin: Point3,
    /// Right-handed orthonormal block axes; the holes run along `axes[2]`.
    axes: [Vec3; 3],
    /// Block extents `W, D, H` along the axes.
    size: [f64; 3],
    /// The holes, pairwise disjoint and strictly inside the block's section.
    holes: Vec<Hole>,
}

impl DrilledBlock {
    fn world(&self, x: f64, y: f64, z: f64) -> Point3 {
        let [e1, e2, e3] = self.axes;
        self.origin + e1 * x + e2 * y + e3 * z
    }

    /// Volume of the block less its holes.
    fn source_volume(&self) -> f64 {
        let [w, depth, h] = self.size;
        let holes: f64 = self.holes.iter().map(|h| h.radius * h.radius).sum();
        w * depth * h - PI * holes * h
    }

    /// Closed-form volume of the points within `d` of the block less its
    /// holes, for holes the growth only narrows (`r > d`).
    fn grown_volume(&self, d: f64) -> f64 {
        let [w, depth, h] = self.size;
        let rounded = w * depth * h
            + 2.0 * d * (w * depth + w * h + depth * h)
            + PI * d * d * (w + depth + h)
            + 4.0 / 3.0 * PI * d * d * d;
        let removed: f64 = self
            .holes
            .iter()
            .map(|hole| {
                let r = hole.radius;
                let bore = PI * (r - d) * (r - d) * h;
                // Each rim: the column `ρ < r` over the cap's height `d`
                // less the quarter tube about the rim circle (Pappus).
                let rim = PI * r * r * d - PI * PI * d * d * r / 2.0 + 2.0 / 3.0 * PI * d * d * d;
                bore + 2.0 * rim
            })
            .sum();
        rounded - removed
    }
}

/// Recognize `solid` as an orthogonal block with circular through holes
/// that a growth by `distance` narrows, or `None` when it is anything else.
///
/// Read-only. Every measurement it relies on is checked, so a `None` keeps
/// the caller's established behavior.
pub(super) fn recognize(topo: &Topology, solid: SolidId, distance: f64) -> Option<DrilledBlock> {
    let tol = Tolerance::new().linear;
    let data = topo.solid(solid).ok()?;
    if !data.inner_shells().is_empty() {
        return None;
    }
    let faces = solid_faces(topo, solid).ok()?;
    // (outward normal, level along it) per plane carrier.
    let mut planes: Vec<(Vec3, f64)> = Vec::new();
    let mut cylinders: Vec<(FaceId, CylindricalSurface)> = Vec::new();
    for &id in &faces {
        let face = topo.face(id).ok()?;
        match face.surface() {
            FaceSurface::Plane { normal, d } => {
                if (normal.length() - 1.0).abs() > 1e-12 {
                    return None;
                }
                let sign = if face.is_reversed() { -1.0 } else { 1.0 };
                let (n, level) = (*normal * sign, d * sign);
                match planes.iter().find(|(m, _)| m.dot(n) > 1.0 - PARALLEL) {
                    Some((_, other)) if (other - level).abs() > tol => return None,
                    Some(_) => {}
                    None => planes.push((n, level)),
                }
            }
            // A hole wall faces its axis.
            FaceSurface::Cylinder(c) if face.is_reversed() => cylinders.push((id, c.clone())),
            FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Nurbs(_) => return None,
        }
    }
    if planes.len() != 6 || cylinders.is_empty() {
        return None;
    }
    // Pair opposite planes: (direction, low level, high level).
    let mut pairs: Vec<(Vec3, f64, f64)> = Vec::new();
    for &(n, level) in &planes {
        let (_, back) = *planes.iter().find(|(m, _)| m.dot(n) < -1.0 + PARALLEL)?;
        // Keep the pair once, by its positive member's first appearance.
        if pairs
            .iter()
            .any(|(m, _, _)| m.dot(n).abs() > 1.0 - PARALLEL)
        {
            continue;
        }
        pairs.push((n, -back, level));
    }
    if pairs.len() != 3 {
        return None;
    }
    for i in 0..3 {
        for j in i + 1..3 {
            if pairs[i].0.dot(pairs[j].0).abs() > 1e-10 {
                return None;
            }
        }
    }
    // The holes' common axis names the block's third axis.
    let axis = cylinders[0].1.axis().normalize().ok()?;
    let third = pairs
        .iter()
        .position(|(n, _, _)| n.dot(axis).abs() > 1.0 - PARALLEL)?;
    let (e3, z_lo, z_hi) = pairs[third];
    let others: Vec<(Vec3, f64, f64)> = (0..3).filter(|&i| i != third).map(|i| pairs[i]).collect();
    let (mut first, mut second) = (others[0], others[1]);
    if first.0.cross(second.0).dot(e3) < 0.0 {
        std::mem::swap(&mut first, &mut second);
    }
    // Orthonormalize from the stored normals (already orthogonal to 1e-10).
    let e3 = e3.normalize().ok()?;
    let e1 = (first.0 - e3 * first.0.dot(e3)).normalize().ok()?;
    let e2 = e3.cross(e1);
    if e2.dot(second.0) < 1.0 - PARALLEL {
        return None;
    }
    let size = [first.2 - first.1, second.2 - second.1, z_hi - z_lo];
    if size.iter().any(|&s| !s.is_finite() || s <= 1e3 * tol) {
        return None;
    }
    let origin = Point3::new(0.0, 0.0, 0.0) + e1 * first.1 + e2 * second.1 + e3 * z_lo;
    let local = |p: Point3| {
        let q = p - origin;
        (q.dot(e1), q.dot(e2), q.dot(e3))
    };
    // Every corner of a side lies on the block's. A side that leans by 1e-5
    // about its middle keeps the volume, and its level where that middle is
    // at the origin.
    for &id in &faces {
        let Some(n) = topo.face(id).ok()?.effective_plane_normal() else {
            continue;
        };
        for vertex in face_vertices(topo, id)? {
            let (x, y, z) = local(topo.vertex(vertex).ok()?.point());
            for (at, along, length) in [(x, e1, size[0]), (y, e2, size[1]), (z, e3, size[2])] {
                let side = n.dot(along);
                let level = if side > 0.0 { length } else { 0.0 };
                if side.abs() > 0.5 && (at - level).abs() > tol {
                    return None;
                }
            }
        }
    }

    let mut holes: Vec<Hole> = Vec::new();
    for (id, cylinder) in &cylinders {
        let a = cylinder.axis().normalize().ok()?;
        if a.cross(e3).length() * size[2] > tol {
            return None;
        }
        // The axis at the middle of the block: its stored origin may lie so
        // far along it that a harmless lean moves it aside there.
        let (_, _, z) = local(cylinder.origin());
        let run = (0.5 * size[2] - z) / cylinder.axis().dot(e3);
        let (x, y, _) = local(step(cylinder.origin(), cylinder.axis(), run));
        let radius = cylinder.radius();
        // Every vertex of the wall lies on one of its two rims.
        for vertex in face_vertices(topo, *id)? {
            let (vx, vy, vz) = local(topo.vertex(vertex).ok()?.point());
            let rho = (vx - x).hypot(vy - y);
            if (rho - radius).abs() > tol || (vz.abs() > tol && (vz - size[2]).abs() > tol) {
                return None;
            }
        }
        let same = |h: &Hole| {
            (h.x - x).abs() <= tol && (h.y - y).abs() <= tol && (h.radius - radius).abs() <= tol
        };
        if !holes.iter().any(same) {
            holes.push(Hole { x, y, radius });
        }
    }
    // Each hole strictly inside the section, the holes pairwise apart, and
    // each one narrowed, not closed, by the growth.
    let margin = 1e3 * tol;
    for (i, hole) in holes.iter().enumerate() {
        let r = hole.radius;
        if hole.x - r <= margin
            || hole.x + r >= size[0] - margin
            || hole.y - r <= margin
            || hole.y + r >= size[1] - margin
            || r - distance <= margin
        {
            return None;
        }
        for other in &holes[i + 1..] {
            if (hole.x - other.x).hypot(hole.y - other.y) <= r + other.radius + margin {
                return None;
            }
        }
    }
    let block = DrilledBlock {
        origin,
        axes: [e1, e2, e3],
        size,
        holes,
    };
    // The faces lie on the block's planes and the holes' walls; the volume
    // says they bound exactly the block less its holes.
    let volume = crate::measure::mass_properties(topo, solid).ok()?.mass;
    let expected = block.source_volume();
    if expected <= 0.0 || (volume - expected).abs() > VOLUME_REL * expected {
        return None;
    }
    Some(block)
}

fn face_vertices(topo: &Topology, face: FaceId) -> Option<Vec<VertexId>> {
    let face = topo.face(face).ok()?;
    let mut out = Vec::new();
    for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        for oriented in topo.wire(wire).ok()?.edges() {
            let edge = topo.edge(oriented.edge()).ok()?;
            out.push(edge.start());
            out.push(edge.end());
        }
    }
    Some(out)
}

/// Build the grown solid of a recognized block. Use a private arena
/// because the finished solid takes over the intermediate block’s caps.
pub(super) fn build(
    topo: &mut Topology,
    block: &DrilledBlock,
    distance: f64,
) -> Result<SolidId, OperationsError> {
    let d = distance;
    let [e1, e2, e3] = block.axes;
    let [w, depth, h] = block.size;
    let tol = Tolerance::new().linear;

    // The rounded block, from the general engine on a plain block.
    let plain = crate::primitives::make_box(topo, w, depth, h)?;
    let o = block.origin;
    let placement = Mat4([
        [e1.x(), e2.x(), e3.x(), o.x()],
        [e1.y(), e2.y(), e3.y(), o.y()],
        [e1.z(), e2.z(), e3.z(), o.z()],
        [0.0, 0.0, 0.0, 1.0],
    ]);
    crate::transform::transform_solid(topo, plain, &placement)?;
    let options = OffsetOptions {
        joint: JointType::Arc,
        ..Default::default()
    };
    let rounded = remus_offset::offset_solid(topo, plain, d, options)
        .map_err(|error| super::map_offset_error(error, "arc offset", d))?;
    let shell = topo
        .shell(topo.solid(rounded)?.outer_shell())?
        .faces()
        .to_vec();
    let cap = |topo: &Topology, sign: f64| -> Result<FaceId, OperationsError> {
        let mut found = None;
        for &id in &shell {
            if let Some(n) = topo.face(id)?.effective_plane_normal()
                && n.dot(e3) * sign > 1.0 - PARALLEL
            {
                if found.is_some() {
                    return Err(unsupported("the rounded block has two caps on one side"));
                }
                found = Some(id);
            }
        }
        found.ok_or_else(|| unsupported("the rounded block has no cap"))
    };
    let (top, bottom) = (cap(topo, 1.0)?, cap(topo, -1.0)?);

    let top_forward = topo.face(top)?.is_reversed();
    let bottom_forward = !topo.face(bottom)?.is_reversed();
    let mut faces = shell.clone();
    let mut top_holes = Vec::new();
    let mut bottom_holes = Vec::new();
    for hole in &block.holes {
        let (x, y, r) = (hole.x, hole.y, hole.radius);
        let vertex = |topo: &mut Topology, p: Point3| topo.add_vertex(Vertex::new(p, tol));
        let v_top = vertex(topo, block.world(x + r, y, h + d));
        let v_top_bore = vertex(topo, block.world(x + r - d, y, h));
        let v_bottom_bore = vertex(topo, block.world(x + r - d, y, 0.0));
        let v_bottom = vertex(topo, block.world(x + r, y, -d));

        let rim_top = circle_edge(topo, block.world(x, y, h + d), e3, r, e1, v_top)?;
        let bore_top = circle_edge(topo, block.world(x, y, h), e3, r - d, e1, v_top_bore)?;
        let bore_bottom = circle_edge(topo, block.world(x, y, 0.0), e3, r - d, e1, v_bottom_bore)?;
        let rim_bottom = circle_edge(topo, block.world(x, y, -d), e3, r, e1, v_bottom)?;
        // Meridians of the two rounds on the seam half-plane `+e1`.
        let seam_top = quarter_arc(topo, block.world(x + r, y, h), d, e3, v_top, v_top_bore, e2)?;
        let seam_bottom = quarter_arc(
            topo,
            block.world(x + r, y, 0.0),
            d,
            -e1,
            v_bottom_bore,
            v_bottom,
            e2,
        )?;
        let seam_bore = topo.add_edge(Edge::new(v_bottom_bore, v_top_bore, EdgeCurve::Line));

        // Every wire runs anticlockwise in its carrier's (u, v) about the
        // natural normal; a reversed face's uses count the other way.
        // Material lies inside the rounds' tubes, so the tori keep their
        // natural normal; the bore faces its axis and is reversed.
        let round_top = ToroidalSurface::with_axis_and_ref_dir(block.world(x, y, h), r, d, e3, e1)?;
        let round_bottom =
            ToroidalSurface::with_axis_and_ref_dir(block.world(x, y, 0.0), r, d, e3, e1)?;
        let bore = CylindricalSurface::with_ref_dir(block.world(x, y, 0.0), e3, r - d, e1)?;
        let band = |topo: &mut Topology, low: EdgeId, seam: EdgeId, high: EdgeId| {
            Wire::new(
                vec![
                    OrientedEdge::new(low, true),
                    OrientedEdge::new(seam, true),
                    OrientedEdge::new(high, false),
                    OrientedEdge::new(seam, false),
                ],
                true,
            )
            .map(|wire| topo.add_wire(wire))
        };
        let wire = band(topo, rim_top, seam_top, bore_top)?;
        faces.push(topo.add_face(Face::new(wire, vec![], FaceSurface::Torus(round_top))));
        let wire = band(topo, bore_bottom, seam_bore, bore_top)?;
        faces.push(topo.add_face(Face::new_reversed(
            wire,
            vec![],
            FaceSurface::Cylinder(bore),
        )));
        let wire = band(topo, bore_bottom, seam_bottom, rim_bottom)?;
        faces.push(topo.add_face(Face::new(wire, vec![], FaceSurface::Torus(round_bottom))));

        top_holes.push(topo.add_wire(Wire::new(
            vec![OrientedEdge::new(rim_top, top_forward)],
            true,
        )?));
        bottom_holes.push(topo.add_wire(Wire::new(
            vec![OrientedEdge::new(rim_bottom, bottom_forward)],
            true,
        )?));
    }
    for (cap, holes) in [(top, top_holes), (bottom, bottom_holes)] {
        let data = topo.face(cap)?;
        let outer = data.outer_wire();
        let mut inner = data.inner_wires().to_vec();
        inner.extend(holes);
        topo.set_face_boundary_wires(cap, outer, inner)?;
    }
    let shell = topo.add_shell(Shell::new(faces)?);
    let result = topo.add_solid(Solid::new(shell, vec![]));

    let volume = crate::measure::mass_properties(topo, result)?.mass;
    let expected = block.grown_volume(d);
    if (volume - expected).abs() > VOLUME_REL * expected {
        return Err(unsupported(&format!(
            "drilled block growth measured {volume}, closed form {expected}"
        )));
    }
    Ok(result)
}

fn unsupported(reason: &str) -> OperationsError {
    OperationsError::Unsupported {
        operation: "arc offset",
        reason: reason.into(),
    }
}

/// A closed circle edge about `normal` starting and ending at `vertex`,
/// parameterized from `reference`.
fn circle_edge(
    topo: &mut Topology,
    center: Point3,
    normal: Vec3,
    radius: f64,
    reference: Vec3,
    vertex: VertexId,
) -> Result<EdgeId, OperationsError> {
    let circle = Circle3D::new_with_ref(center, normal, radius, reference)?;
    let start = circle.project(topo.vertex(vertex)?.point());
    let mut edge = Edge::new(vertex, vertex, EdgeCurve::Circle(circle));
    edge.set_trim(Some((start, start + TAU)));
    Ok(topo.add_edge(edge))
}

/// The quarter arc of radius `radius` about `center` from `start`, which
/// lies in direction `from` off the centre, to `end`, turning about
/// `-normal`.
fn quarter_arc(
    topo: &mut Topology,
    center: Point3,
    radius: f64,
    from: Vec3,
    start: VertexId,
    end: VertexId,
    normal: Vec3,
) -> Result<EdgeId, OperationsError> {
    // A quarter turn on lies along `(-normal) × from`: `-e1` from `+e3`
    // and `-e3` from `-e1` for `normal = e2`, as the rounds' `v` runs.
    let circle = Circle3D::new_with_ref(center, -normal, radius, from)?;
    let mut edge = Edge::new(start, end, EdgeCurve::Circle(circle));
    edge.set_trim(Some((0.0, FRAC_PI_2)));
    Ok(topo.add_edge(edge))
}
