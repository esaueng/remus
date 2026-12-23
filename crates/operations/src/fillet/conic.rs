//! Exact sections on full generators of a polygonal right prism.
//! See docs/design/fillet-conic.md for the section and clearance proofs.

use crate::{OperationsError, dot_normal_point, extrude::extrude_preserving_curves};
use remus_math::{
    det_hash::{DetHashMap, DetHashSet},
    nurbs::NurbsCurve,
    tolerance::Tolerance,
    vec::{Point3, Vec3},
};
use remus_topology::{
    Topology,
    edge::{Edge, EdgeCurve, EdgeId},
    explorer::{solid_edges, solid_faces},
    face::{Face, FaceId, FaceSurface},
    solid::SolidId,
    validation::{validate_shell_closed, validate_wire_closed},
    vertex::Vertex,
    wire::{OrientedEdge, Wire},
};

#[cfg(not(target_arch = "wasm32"))]
pub(super) mod equal_area;
#[cfg(test)]
mod tests;

#[derive(Clone, Copy)]
enum Blend {
    Conic {
        setback: f64,
        rho: f64,
    },
    G2 {
        offset: f64,
        center: f64,
    },
    #[cfg(not(target_arch = "wasm32"))]
    EqualArea {
        offset: f64,
    },
}

impl Blend {
    fn name(self) -> &'static str {
        match self {
            Self::Conic { .. } => "fillet_conic",
            Self::G2 { .. } => "fillet_g2",
            #[cfg(not(target_arch = "wasm32"))]
            Self::EqualArea { .. } => "fillet_setback_g2",
        }
    }
}

const TOL: Tolerance = Tolerance::new();

fn invalid(reason: &str) -> OperationsError {
    OperationsError::InvalidInput {
        reason: reason.into(),
    }
}

fn unsupported(operation: &'static str) -> OperationsError {
    OperationsError::Unsupported {
        operation,
        reason: "expected full parallel generators of a single polygonal right prism without holes"
            .into(),
    }
}

/// Round parallel edges of a polygonal right prism with rational quadratic
/// sections.
///
/// Each contact lies `setback` from its edge in the normal section.
/// The shoulder lies `rho` of the way from the chord midpoint to that edge.
///
/// # Errors
///
/// Refuses empty or foreign selections, nonpositive or unresolved setbacks,
/// shoulder fractions outside (0, 1), unsupported solids and interacting
/// trims. Any failure leaves the live topology unchanged.
pub fn fillet_conic(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    setback: f64,
    rho: f64,
) -> Result<SolidId, OperationsError> {
    if !setback.is_finite() || setback <= TOL.linear || !(0. < rho && rho < 1.) {
        return Err(invalid(
            "conic fillet requires a finite setback above linear tolerance and 0 < rho < 1",
        ));
    }
    build(topo, solid, edges, Blend::Conic { setback, rho })
}

/// Round parallel generators on a polygonal right prism with G² sections.
///
/// Contact lines coincide with those of a ball of radius `offset`. The
/// section has zero curvature at both supports and radius `center` at
/// its midpoint. The rational quintic permits the full regular family
/// of thumbweights below one, including negative equal-area weights.
///
/// # Errors
///
/// Refuses nonpositive or unresolved dimensions, unsuitable selections,
/// interacting fronts, unsupported solids and uncertified geometry.
/// Errors preserve all live topology.
pub fn fillet_g2(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    offset: f64,
    center: f64,
) -> Result<SolidId, OperationsError> {
    if !offset.is_finite() || !center.is_finite() || offset <= TOL.linear || center <= TOL.linear {
        return Err(invalid(
            "expected a finite G2 offset and center radius above linear tolerance",
        ));
    }
    build(topo, solid, edges, Blend::G2 { offset, center })
}

#[cfg(not(target_arch = "wasm32"))]
pub(super) fn equal_area_g2(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    offset: f64,
) -> Result<SolidId, OperationsError> {
    build(topo, solid, edges, Blend::EqualArea { offset })
}

fn build(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    blend: Blend,
) -> Result<SolidId, OperationsError> {
    let operation = blend.name();
    let &seed = edges
        .first()
        .ok_or_else(|| invalid("select at least one edge to round"))?;
    let edge = topo.edge(seed)?;
    let origin = topo.vertex(edge.start())?.point();
    let offset = topo.vertex(edge.end())?.point() - origin;
    let normal = offset.normalize()?;
    let mut corners = prism(topo, solid, origin, offset, normal, edges, operation)?;
    if crate::winding::is_cw_winding(
        &corners.iter().map(|c| c.point).collect::<Vec<_>>(),
        &normal,
    ) {
        corners.reverse();
    }
    let sections = trim(&corners, normal, blend)?;
    remus_topology::transaction::run_transacted(topo, |topo| {
        let profile = profile(topo, &sections, normal, blend)?;
        let result = extrude_preserving_curves(topo, profile, normal, offset.length())?;
        qualify_caps(topo, result, normal, operation)?;
        validate_shell_closed(topo.shell(topo.solid(result)?.outer_shell())?, topo)?;
        let report = remus_check::validate::validate_solid(
            topo,
            result,
            &remus_check::validate::ValidateOptions::default(),
        )?;
        if !report.is_valid() {
            return Err(OperationsError::PostconditionFailed {
                operation,
                error_count: report.error_count(),
                summary: report
                    .issues
                    .iter()
                    .map(|i| i.description.as_str())
                    .collect::<Vec<_>>()
                    .join("; "),
            });
        }
        Ok(result)
    })
}

// The Green integral anchors its local frame at the first edge. A small
// moment can fail its relative error bound at one origin and resolve at
// another. Cycle the start only, keeping every oriented trim unchanged.
// Require the curved boundary integral on both caps so mass measurement
// never needs the planar reader's chord polygon.
fn qualify_caps(
    topo: &mut Topology,
    result: SolidId,
    axis: Vec3,
    operation: &'static str,
) -> Result<(), OperationsError> {
    for id in solid_faces(topo, result)? {
        let face = topo.face(id)?;
        if !face
            .effective_plane_normal()
            .is_some_and(|n| n.cross(axis).length() <= TOL.angular)
        {
            continue;
        }
        let wire = face.outer_wire();
        let mut uses = topo.wire(wire)?.edges().to_vec();
        let mut attempts = uses.len();
        while remus_check::properties::face_integrator::planar_face_exact_area(topo, id)?.is_none()
        {
            attempts -= 1;
            if attempts == 0 {
                return Err(OperationsError::Unsupported {
                    operation,
                    reason: "could not qualify the rounded cap boundary integral".into(),
                });
            }
            uses.rotate_left(1);
            topo.replace_boundary_wire(wire, Wire::new(uses.clone(), true)?)?;
        }
    }
    Ok(())
}

struct Corner {
    point: Point3,
    selected: bool,
}

// Two caps and one quadrilateral per side, with an actual one-to-one
// translation between the cap vertices. This excludes a tangent continuation
// at either end of a generator, even when the next face is coplanar.
fn prism(
    topo: &Topology,
    solid: SolidId,
    origin: Point3,
    offset: Vec3,
    normal: Vec3,
    edges: &[EdgeId],
    operation: &'static str,
) -> Result<Vec<Corner>, OperationsError> {
    let unsupported = || unsupported(operation);
    crate::refuse_cavity_shells(topo, solid, operation)?;
    validate_shell_closed(topo.shell(topo.solid(solid)?.outer_shell())?, topo)?;
    let faces = solid_faces(topo, solid)?;
    crate::preflight_face_edge_domains(topo, &faces, operation)?;
    let mut base = Vec::new();
    let mut top = Vec::new();
    let mut rims = DetHashSet::default();
    for &id in &faces {
        let face = topo.face(id)?;
        let FaceSurface::Plane { normal: n, d } = *face.surface() else {
            return Err(unsupported());
        };
        if !face.inner_wires().is_empty()
            || !d.is_finite()
            || (n.normalize()? - n).length() > TOL.angular
        {
            return Err(unsupported());
        }
        let wire = topo.wire(face.outer_wire())?;
        validate_wire_closed(wire, topo)?;
        let mut vertices = Vec::new();
        for oe in wire.edges() {
            let edge = topo.edge(oe.edge())?;
            let vertex = oe.oriented_start(edge);
            let p = topo.vertex(vertex)?.point();
            let q = topo.vertex(oe.oriented_end(edge))?.point();
            if !matches!(edge.curve(), EdgeCurve::Line)
                || (q - p).length() <= TOL.linear
                || n.dot((q - p).normalize()?).abs() > TOL.angular
                || (dot_normal_point(n, p) - d).abs() > TOL.linear
            {
                return Err(unsupported());
            }
            vertices.push(vertex);
        }
        if n.cross(normal).length() <= TOL.angular {
            let cap = if (topo.vertex(vertices[0])?.point() - origin)
                .dot(normal)
                .abs()
                <= TOL.linear
            {
                &mut base
            } else {
                &mut top
            };
            if !cap.is_empty() {
                return Err(unsupported());
            }
            *cap = vertices;
            rims.extend(wire.edges().iter().map(OrientedEdge::edge));
        } else if n.dot(normal).abs() > TOL.angular || vertices.len() != 4 {
            return Err(unsupported());
        }
    }
    let count = base.len();
    if count < 3 || top.len() != count || faces.len() != count + 2 || rims.len() != 2 * count {
        return Err(unsupported());
    }
    let mut generators = DetHashMap::default();
    let mut remaining: DetHashSet<_> = edges.iter().copied().collect();
    let mut targets: DetHashSet<_> = top.into_iter().collect();
    for id in solid_edges(topo, solid)? {
        if rims.contains(&id) {
            continue;
        }
        let edge = topo.edge(id)?;
        let (mut a, mut b) = (edge.start(), edge.end());
        if targets.contains(&a) {
            std::mem::swap(&mut a, &mut b);
        }
        let delta = topo.vertex(b)?.point() - topo.vertex(a)?.point();
        if !targets.remove(&b)
            || (delta - offset).length() > TOL.linear
            || delta.normalize()?.cross(normal).length() > TOL.angular
            || generators.insert(a, remaining.remove(&id)).is_some()
        {
            return Err(unsupported());
        }
    }
    if generators.len() != count || !remaining.is_empty() || !targets.is_empty() {
        return Err(unsupported());
    }
    base.into_iter()
        .map(|v| {
            Ok(Corner {
                point: topo.vertex(v)?.point(),
                selected: generators.remove(&v).ok_or_else(unsupported)?,
            })
        })
        .collect()
}

// A separating axis of the planar convex hulls certifies clearance over
// the whole section, including the unsampled interior of each arc.
fn separate(a: &[Point3], b: &[Point3], normal: Vec3) -> bool {
    [a, b].into_iter().any(|hull| {
        (0..hull.len()).any(|i| {
            let side = hull[(i + 1) % hull.len()] - hull[i];
            let axis = normal.cross(side);
            let gap = TOL.linear * axis.length();
            [axis, -axis]
                .into_iter()
                .any(|dir| a.iter().all(|&p| b.iter().all(|&q| (q - p).dot(dir) > gap)))
        })
    })
}

struct Section {
    start: Point3,
    arc: Option<[Point3; 3]>,
}

fn trim(corners: &[Corner], normal: Vec3, blend: Blend) -> Result<Vec<Section>, OperationsError> {
    let n = corners.len();
    let side = |i: usize| [corners[i].point, corners[(i + 1) % n].point];
    // Adjacent selected corners can have different wedge angles. Check
    // both contact distances before trimming their common support.
    let mut reach = vec![0.; n];
    for (i, c) in corners.iter().enumerate().filter(|(_, c)| c.selected) {
        let offset = match blend {
            Blend::Conic { setback, .. } => {
                reach[i] = setback;
                continue;
            }
            Blend::G2 { offset, .. } => offset,
            #[cfg(not(target_arch = "wasm32"))]
            Blend::EqualArea { offset } => offset,
        };
        let l = (corners[(i + n - 1) % n].point - c.point).normalize()?;
        let r = (corners[(i + 1) % n].point - c.point).normalize()?;
        let d = offset * ((l + r).length() / (l - r).length());
        if !d.is_finite() || d <= TOL.linear {
            return Err(invalid("unresolved G2 setback"));
        }
        reach[i] = d;
    }
    let mut sections = Vec::with_capacity(n);
    let mut hulls = Vec::<[Point3; 3]>::new();
    for (i, c) in corners.iter().enumerate() {
        let prev = (i + n - 1) % n;
        let next = (i + 1) % n;
        let p = c.point;
        let outgoing = corners[next].point - p;
        let setback = reach[i];
        if outgoing.length() - setback - reach[next] <= TOL.linear {
            return Err(invalid("fillet setbacks exhaust a support face"));
        }
        if !c.selected {
            sections.push(Section {
                start: p,
                arc: None,
            });
            continue;
        }
        let left = (corners[prev].point - p).normalize()?;
        let right = outgoing.normalize()?;
        let arc = [p + left * setback, p, p + right * setback];
        // A rounded displacement can keep its length but turn away from
        // the support. Qualify the stored vector as well as its direction.
        let on_leg = |contact: Point3, direction: Vec3| {
            let leg = contact - p;
            (leg - direction * setback).length() <= TOL.linear
                && leg.cross(direction).length() <= TOL.angular * leg.length()
        };
        if left.cross(right).length() * setback <= TOL.linear
            || !on_leg(arc[0], left)
            || !on_leg(arc[2], right)
        {
            return Err(invalid("unresolved rounded corner"));
        }
        if (0..n).any(|j| j != prev && j != i && !separate(&arc, &side(j), normal))
            || hulls.iter().any(|other| !separate(&arc, other, normal))
        {
            return Err(invalid("rounded trim reaches another boundary or blend"));
        }
        hulls.push(arc);
        sections.push(Section {
            start: arc[0],
            arc: Some(arc),
        });
    }
    Ok(sections)
}

fn profile(
    topo: &mut Topology,
    sections: &[Section],
    normal: Vec3,
    blend: Blend,
) -> Result<FaceId, OperationsError> {
    let starts: Vec<_> = sections
        .iter()
        .map(|s| topo.add_vertex(Vertex::new(s.start, TOL.linear)))
        .collect();
    let mut edges = Vec::new();
    for (i, section) in sections.iter().enumerate() {
        let mut from = starts[i];
        if let Some(poles) = section.arc {
            let curve = match blend {
                Blend::Conic { rho, .. } => NurbsCurve::new(
                    2,
                    vec![0., 0., 0., 1., 1., 1.],
                    poles.to_vec(),
                    vec![1., rho / (1. - rho), 1.],
                )?,
                Blend::G2 { center, .. } => g2_section(poles, center)?,
                #[cfg(not(target_arch = "wasm32"))]
                Blend::EqualArea { offset } => {
                    g2_section(poles, equal_area::center(poles, offset)?)?
                }
            };
            let end = topo.add_vertex(Vertex::new(poles[2], TOL.linear));
            let mut arc = Edge::new(from, end, EdgeCurve::NurbsCurve(curve));
            arc.set_trim(Some((0., 1.)));
            edges.push(OrientedEdge::new(topo.add_edge(arc), true));
            from = end;
        }
        let line = Edge::new(from, starts[(i + 1) % starts.len()], EdgeCurve::Line);
        edges.push(OrientedEdge::new(topo.add_edge(line), true));
    }
    let wire = topo.add_wire(Wire::new(edges, true)?);
    let plane = FaceSurface::Plane {
        normal,
        d: dot_normal_point(normal, sections[0].start),
    };
    Ok(topo.add_face(Face::new(wire, vec![], plane)))
}

// In the notation of docs/design/fillet-g2.md let u = 1 - w. At the
// midpoint the velocity is along the chord and acceleration along the
// bisector. The radius is |b-a|² / |a+b-2p| times u (5+3u)² /
// (16 (1+u) (2+u)). The last factor grows strictly from zero to
// infinity and lies between 9u/16 and 25u/32.
pub(super) fn g2_section(
    [a, p, b]: [Point3; 3],
    center: f64,
) -> Result<NurbsCurve, OperationsError> {
    let unresolved = || OperationsError::Unsupported {
        operation: "fillet_g2",
        reason: "could not resolve section contacts and curvature".into(),
    };
    let chord = (b - a).length();
    let target = (center / chord) * (((a - p) + (b - p)).length() / chord);
    let (mut lo, mut hi) = (target, 2. * target);
    if lo <= 0. || !hi.is_finite() {
        return Err(unresolved());
    }
    for _ in 0..60 {
        let u = lo.midpoint(hi);
        if !(lo < u && u < hi) {
            break;
        }
        let q = 1. / (1. + u);
        let scale = (3. + 2. * q).powi(2) / (16. * (1. + q));
        if u * scale < target {
            lo = u;
        } else {
            hi = u;
        }
    }
    let u = lo.midpoint(hi);
    // Expand the homogeneous degree-five form. The inner two poles
    // coincide with the apex. All weights are positive.
    let weight = (u + u.recip()) / 5.;
    let mix = 1. / (1. + u.recip().powi(2));
    let arm = |end: Point3| p + (end - p) * mix;
    let curve = NurbsCurve::new(
        5,
        vec![0., 0., 0., 0., 0., 0., 1., 1., 1., 1., 1., 1.],
        vec![a, arm(a), p, p, arm(b), b],
        vec![1., weight, 0.1, 0.1, weight, 1.],
    )?;
    qualify_g2_section(&curve, [a, p, b], center)?;
    Ok(curve)
}

pub(super) fn qualify_g2_section(
    curve: &NurbsCurve,
    [a, p, b]: [Point3; 3],
    center: f64,
) -> Result<(), OperationsError> {
    let unresolved = || OperationsError::Unsupported {
        operation: "fillet_g2",
        reason: "could not resolve section contacts and curvature".into(),
    };
    for (t, axis) in [(0., p - a), (1., b - p)] {
        let curvature = curve.curvature(t)?;
        if !curvature.is_finite()
            || curvature * axis.length() > TOL.angular
            || (curve.tangent(t)? - axis.normalize()?).length() > TOL.angular
        {
            return Err(unresolved());
        }
    }
    let measured = curve.curvature(0.5)?.recip();
    if !measured.is_finite() || (measured - center).abs() > TOL.linear.min(center * TOL.relative) {
        return Err(unresolved());
    }
    Ok(())
}
