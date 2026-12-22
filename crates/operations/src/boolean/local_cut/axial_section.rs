//! A full cylinder against a pocket sharing its wall over any angular span.
//!
//! Work in the open cylinder. A wall ruled parallel to the axis cannot
//! enter it unless a boundary edge does: follow the ruling to its end.
//! Once all projected edges miss the open disc, every transverse face
//! covers either the whole disc or none of it. Its winding about the axis
//! distinguishes the two, alternating holes and islands at each depth.
//! Outside the bounded stock at minus infinity, sweep the axis through
//! these discs. Each entry and exit bounds an interval of common material.
//! No inference from a shared arc alone is safe.

use super::{
    PlaneFrame, ToolCylinder, axial_plane_position, edge_clearance, encloses_origin,
    point_segment_distance, recognize_tool, section_rim,
};
use crate::boolean::{
    BooleanOp, qualified_convex_container, validate_boolean_result_with_tolerance,
    validate_disjoint_lumps_result,
};
use crate::copy::{
    ShellSlot, Splice, SpliceEdge, SpliceEdgeRef, SpliceFace, SpliceVertex, SpliceWire,
    copy_solid_spliced,
};
use remus_algo::classifier::AnalyticClassifier;
use remus_math::compact_sort::CompactSort;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

#[derive(Default)]
struct Intervals {
    inside: Vec<(f64, f64)>,
    outside: Vec<(f64, f64)>,
}

const ANGLE: f64 = 64.0 * f64::EPSILON;
const ZERO: Point3 = Point3::new(0.0, 0.0, 0.0);

impl ToolCylinder {
    fn radial(&self, point: Point3) -> Vec3 {
        let offset = point - self.origin;
        offset - self.axis * offset.dot(self.axis)
    }

    fn clearance(&self, topo: &Topology, id: EdgeId, tol: Tolerance) -> Option<f64> {
        let edge = topo.edge(id).ok()?;
        let limit = tol.linear / (16.0 * ANGLE);
        if [edge.start(), edge.end()].into_iter().any(|v| {
            !topo
                .vertex(v)
                .is_ok_and(|v| (v.point() - ZERO).length() <= limit)
        }) {
            return None;
        }
        match edge.curve() {
            EdgeCurve::Line => {
                let project = |id| Some(ZERO + self.radial(topo.vertex(id).ok()?.point()));
                Some(point_segment_distance(
                    ZERO,
                    project(edge.start())?,
                    project(edge.end())?,
                ))
            }
            EdgeCurve::Circle(circle) if circle.normal().cross(self.axis).length() <= ANGLE => {
                let center = circle.center();
                if (center - ZERO).length() + circle.radius() > limit {
                    return None;
                }
                let foot = center - self.radial(center);
                let d = circle.normal().dot(center - ZERO);
                edge_clearance(topo, id, foot, circle.normal(), d, tol).ok()?
            }
            EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_)
            | EdgeCurve::NurbsCurve(_) => None,
        }
    }

    fn sections(&self, topo: &Topology, stock: SolidId, tol: Tolerance) -> Option<Intervals> {
        let (lo, hi) = self.span;
        let solid = topo.solid(stock).ok()?;
        if !solid.inner_shells().is_empty() {
            return None;
        }
        let shell = topo.shell(solid.outer_shell()).ok()?;
        // Admit arithmetic noise only, never a displacement on the scale
        // of the modelling tolerance.
        let round = (ANGLE * self.radius).min(tol.linear * 1e-4);
        let shares_wall = shell.faces().iter().any(|&fid| {
            topo.face(fid).is_ok_and(|f| {
                f.is_reversed()
                    && matches!(f.surface(), FaceSurface::Cylinder(c)
                    if (c.radius() - self.radius).abs() <= round
                        && self.radial(c.origin()).length() <= round)
            })
        });
        if !shares_wall {
            return None;
        }
        // Keep the effect of frame roundoff over the entire geometry
        // well below the modelling tolerance, including remote placements.
        let limit = tol.linear / (16.0 * ANGLE);
        if (self.origin - ZERO).length() + lo.abs().max(hi.abs()) + self.radius > limit {
            return None;
        }
        remus_topology::validation::validate_shell_closed(shell, topo).ok()?;
        let mut crossings = Vec::new();
        for &fid in shell.faces() {
            let face = topo.face(fid).ok()?;
            let plane = match *face.surface() {
                FaceSurface::Plane { normal, d } if self.axis.cross(normal).length() <= ANGLE => {
                    let s = axial_plane_position(self.origin, self.axis, normal, d)?;
                    Some((s, normal))
                }
                FaceSurface::Plane { normal, .. } if self.axis.dot(normal).abs() <= ANGLE => None,
                FaceSurface::Cylinder(ref c) if self.axis.cross(c.axis()).length() <= ANGLE => None,
                FaceSurface::Plane { .. }
                | FaceSurface::Cylinder(_)
                | FaceSurface::Cone(_)
                | FaceSurface::Torus(_)
                | FaceSurface::Sphere(_)
                | FaceSurface::Nurbs(_) => return None,
            };
            let mut covered = false;
            for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                let wire = topo.wire(wid).ok()?;
                for oe in wire.edges() {
                    let distance = self.clearance(topo, oe.edge(), tol)?;
                    if !distance.is_finite() || distance < self.radius - round {
                        return None;
                    }
                }
                if let Some((s, normal)) = plane {
                    let frame =
                        PlaneFrame::new(normal, self.reference, self.origin + self.axis * s);
                    covered ^= encloses_origin(topo, wire, &frame, self.radius * 0.5).ok()??;
                }
            }
            if let Some((s, normal)) = plane
                && covered
            {
                let exiting = (normal.dot(self.axis) > 0.) != face.is_reversed();
                let at = if (s - lo).abs() <= round {
                    lo
                } else if (s - hi).abs() <= round {
                    hi
                } else {
                    s.clamp(lo, hi)
                };
                crossings.push((s, at, exiting));
            }
        }

        // Order by the plane positions before clipping, so even crossings
        // outside the span must alternate, starting with an entry.
        crossings.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
        if crossings
            .windows(2)
            .any(|pair| pair[1].0 - pair[0].0 <= tol.linear)
        {
            return None;
        }
        let mut spans = Intervals::default();
        let mut inside = false;
        let mut start = lo;
        for (_, at, exiting) in crossings {
            if exiting != inside {
                return None;
            }
            if at > start {
                if at - start <= tol.linear {
                    return None;
                }
                if inside {
                    spans.inside.push((start, at));
                } else {
                    spans.outside.push((start, at));
                }
            }
            inside = !inside;
            start = at;
        }
        if inside {
            return None;
        }
        if hi > start {
            if hi - start <= tol.linear {
                return None;
            }
            spans.outside.push((start, hi));
        }
        Some(spans)
    }

    /// Copy untouched caps with their own rim, trim, seam vertex and
    /// tolerances. Only the shortened wall and cut caps need new uses.
    fn slice(
        &self,
        topo: &mut Topology,
        post: SolidId,
        (lo, hi): (f64, f64),
        tol: Tolerance,
    ) -> Result<SolidId, crate::OperationsError> {
        let mut splice = Splice::default();
        let mut ends = Vec::new();
        for (i, (s, retained)) in [(lo, lo <= self.span.0), (hi, hi >= self.span.1)]
            .into_iter()
            .enumerate()
        {
            let cap = self.caps[i];
            if retained {
                // The primitive proof guarantees one closed circle per cap.
                // Use its opposite sense on the wall, regardless of which
                // rim the source wall loop starts at.
                let rim = topo.wire(topo.face(cap)?.outer_wire())?.edges()[0];
                splice.outer_shell.push(ShellSlot::Source(cap));
                ends.push((
                    SpliceVertex::Source(topo.edge(rim.edge())?.start()),
                    (SpliceEdgeRef::Source(rim.edge()), !rim.is_forward()),
                ));
                continue;
            }
            let vertex = splice.vertices.len();
            let (point, edge) = section_rim(self, s, self.axis, vertex, tol)?;
            ends.push((
                SpliceVertex::New(vertex),
                (SpliceEdgeRef::New(splice.edges.len()), i == 0),
            ));
            splice.vertices.push(point);
            let normal = if i == 0 { -self.axis } else { self.axis };
            splice
                .outer_shell
                .push(ShellSlot::Spliced(splice.faces.len()));
            splice.faces.push(SpliceFace {
                outer: splice.wires.len(),
                inner: vec![],
                reversed: false,
                surface: FaceSurface::Plane {
                    normal,
                    d: normal.dot(self.origin - ZERO + self.axis * s),
                },
            });
            splice
                .wires
                .push(SpliceWire::of_new(&[(splice.edges.len(), i == 1)]));
            splice.edges.push(edge);
            splice.replaced.push(cap);
        }
        let seam = SpliceEdgeRef::New(splice.edges.len());
        splice.edges.push(SpliceEdge {
            start: ends[0].0,
            end: ends[1].0,
            curve: EdgeCurve::Line,
            trim: None,
            tolerance: Some(tol.linear),
        });
        splice.replaced.push(self.wall_id);
        splice
            .outer_shell
            .insert(0, ShellSlot::Spliced(splice.faces.len()));
        splice.faces.push(SpliceFace {
            outer: splice.wires.len(),
            inner: vec![],
            surface: self.wall.clone(),
            reversed: false,
        });
        splice.wires.push(SpliceWire {
            edges: vec![ends[0].1, (seam, true), ends[1].1, (seam, false)],
            closed: true,
        });
        let result = copy_solid_spliced(topo, post, &splice)?;
        validate_boolean_result_with_tolerance(topo, result, tol)?;
        Ok(result)
    }
}

pub(in crate::boolean) fn try_section(
    topo: &mut Topology,
    op: BooleanOp,
    [a, b]: [SolidId; 2],
    classifiers: [Option<&AnalyticClassifier>; 2],
    tol: Tolerance,
) -> Result<Option<SolidId>, crate::OperationsError> {
    let (post, stock, c) = match classifiers {
        [Some(c), None] => (a, b, c),
        [None, Some(c)] => (b, a, c),
        _ => return Ok(None),
    };
    if !matches!(c, AnalyticClassifier::Cylinder { .. }) {
        return Ok(None);
    }
    let Some(tool) = recognize_tool(topo, post, tol)? else {
        return Ok(None);
    };
    let Some(spans) = tool.sections(topo, stock, tol) else {
        return Ok(None);
    };
    if !qualified_convex_container(topo, post, c) {
        return Ok(None);
    }
    let keep = match op {
        BooleanOp::Intersect => spans.inside,
        BooleanOp::Cut if a == post => spans.outside,
        BooleanOp::Cut if spans.inside.is_empty() => {
            return Ok(Some(crate::copy::copy_solid(topo, stock)?));
        }
        BooleanOp::Fuse if spans.outside.is_empty() => {
            return Ok(Some(crate::copy::copy_solid(topo, stock)?));
        }
        BooleanOp::Fuse | BooleanOp::Cut => return Ok(None),
    };
    if keep.is_empty() {
        // Match the containment path: an empty Cut reports EmptyResult,
        // an empty Intersect returns the explicit empty solid.
        if op == BooleanOp::Cut {
            return Err(crate::OperationsError::EmptyResult {
                reason: "Cut with cylinder fully contained in tool".into(),
            });
        }
        return Ok(Some(topo.add_empty_solid()));
    }
    if matches!(keep.as_slice(), [(lo, hi)] if *lo <= tool.span.0 && *hi >= tool.span.1) {
        return Ok(Some(crate::copy::copy_solid(topo, post)?));
    }
    let minimum = tol.linear.max(Tolerance::new().linear);
    if tool.radius <= minimum || keep.iter().any(|(lo, hi)| hi - lo <= minimum) {
        return Ok(None);
    }
    let mut pieces = Vec::new();
    for span in keep {
        pieces.push(tool.slice(topo, post, span, tol)?);
    }
    if let [piece] = pieces.as_slice() {
        return Ok(Some(*piece));
    }
    let result = crate::compound_ops::merge_disjoint_solids(topo, &pieces)?;
    validate_disjoint_lumps_result(topo, result, tol)?;
    Ok(Some(result))
}
