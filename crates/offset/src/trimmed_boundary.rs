//! The source boundaries the intersection-joint builder can rebuild.
//!
//! Phase 3 intersects the two offset carriers of every source edge and keeps
//! the whole section: a line for two planes (or two parallel cylinders), a
//! closed circle for a plane across a cylinder, a sampled conic or quartic
//! for the rest. Nothing trims that section back to the edge's own span.
//! Phase 6 then rebuilds each face from those sections: a planar face by
//! intersecting straight lines with one another, a curved face by chaining
//! sections that already share vertices or by closing full rims with a seam.
//!
//! A straight edge survives that, and so does a closed rim. A trimmed curved
//! edge between two faces on one carrier (the equator arcs between a
//! sphere's hemispheres) survives too: phase 3 projects it onto the common
//! offset carrier and keeps its span. A curved edge that stops at two
//! distinct vertices between faces on two different carriers does not: its
//! offset section is the whole circle (or spiric, or ellipse) through the
//! two offset faces, which no loop strategy trims back to an arc. Every such
//! source used to fail somewhere in loop construction or assembly with an
//! untyped `AssemblyFailed` (a planar face with no loop, a wire walk that
//! dead-ends) after building the whole offset. This check names that class
//! before any topology is built, as the typed
//! [`OffsetError::UnsupportedTrimmedCurvedEdge`]. It reads phase 3's own
//! dispatch: the same edge-face map, the same seam and excluded-face skips,
//! the same same-domain test on the offset carriers. Pairs with a NURBS
//! carrier are left to phase 3, which has no section for them.

use remus_math::MathError;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::knot_ops::curve_split;
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::edge_to_face_map;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

use crate::data::OffsetData;
use crate::error::OffsetError;
use crate::inter3d::surfaces_same_domain;

/// Refuse a source whose phase-3 sections cannot be trimmed into loops (see
/// the module docs). Runs after phase 2, which builds the offset carriers
/// without touching topology.
///
/// Edges are visited in index order, so the edge the refusal names is
/// deterministic.
///
/// # Errors
///
/// [`OffsetError::UnsupportedTrimmedCurvedEdge`] for the first such edge, or
/// a topology error for a dangling handle.
pub fn refuse_trimmed_curved_edges(
    topo: &Topology,
    solid: SolidId,
    data: &OffsetData,
) -> Result<(), OffsetError> {
    let tolerance = data.options.tolerance;
    for (edge_index, faces) in edge_to_face_map(topo, solid)? {
        // Phase 3 sections only manifold edges between two distinct faces
        // that both offset; seams and excluded boundaries have their own
        // builders.
        let [face_a, face_b] = faces.as_slice() else {
            continue;
        };
        if face_a == face_b
            || data.excluded_faces.contains(face_a)
            || data.excluded_faces.contains(face_b)
        {
            continue;
        }
        let (Some(offset_a), Some(offset_b)) =
            (data.offset_faces.get(face_a), data.offset_faces.get(face_b))
        else {
            continue;
        };
        // A NURBS carrier has no phase-3 section at all; that pair keeps its
        // own `IntersectionFailed` refusal.
        if matches!(offset_a.surface, FaceSurface::Nurbs(_))
            || matches!(offset_b.surface, FaceSurface::Nurbs(_))
        {
            continue;
        }
        let Some(edge_id) = topo.edge_id_from_index(edge_index) else {
            continue;
        };
        let edge = topo.edge(edge_id)?;
        if edge.start() == edge.end() {
            // A whole closed rim: the cap and lateral rim strategies own it.
            continue;
        }
        let curve = edge.curve();
        let straight = match curve {
            EdgeCurve::Line => true,
            EdgeCurve::NurbsCurve(nurbs) => {
                let start = topo.vertex(edge.start())?.point();
                let end = topo.vertex(edge.end())?.point();
                // Only the span the edge uses counts: a carrier that bends
                // past its trim still bounds a straight edge.
                trimmed_net(nurbs, edge.domain_with_endpoints(start, end))
                    .is_none_or(|net| on_chord(&net, start, end, tolerance.linear))
            }
            EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => false,
        };
        if straight || surfaces_same_domain(&offset_a.surface, &offset_b.surface, tolerance) {
            continue;
        }
        return Err(unsupported(edge_id, curve));
    }
    Ok(())
}

fn unsupported(edge: EdgeId, curve: &EdgeCurve) -> OffsetError {
    OffsetError::UnsupportedTrimmedCurvedEdge {
        edge,
        curve: curve.type_tag(),
    }
}

/// The control net of `curve` restricted to the parameter interval `domain`
/// (either order), by splitting at its ends. `None` when the restriction
/// cannot be formed, which the caller reads as "not shown curved" so the
/// edge keeps the construction path it always had.
fn trimmed_net(curve: &NurbsCurve, domain: (f64, f64)) -> Option<Vec<Point3>> {
    let (lo, hi) = (domain.0.min(domain.1), domain.0.max(domain.1));
    if !(lo.is_finite() && hi.is_finite()) {
        return None;
    }
    let mut piece = curve.clone();
    // A split within the knot epsilon of an end is refused as out of range:
    // that end already bounds the span.
    match curve_split(&piece, lo) {
        Ok((_, right)) => piece = right,
        Err(MathError::ParameterOutOfRange { .. }) => {}
        Err(_) => return None,
    }
    match curve_split(&piece, hi) {
        Ok((left, _)) => piece = left,
        Err(MathError::ParameterOutOfRange { .. }) => {}
        Err(_) => return None,
    }
    Some(piece.control_points().to_vec())
}

/// Whether every control point lies within `tolerance` of the infinite line
/// through `start` and `end`. A curve lies in its control hull, so it is then
/// straight to within the tolerance; a spline whose net only nearly lines up
/// stays curved, which refuses rather than builds.
fn on_chord(points: &[Point3], start: Point3, end: Point3, tolerance: f64) -> bool {
    let chord = end - start;
    let length = chord.length();
    if !length.is_finite() || length <= tolerance {
        return false;
    }
    let direction = chord * (1.0 / length);
    points.iter().all(|&point| {
        let offset = point - start;
        let across = offset - direction * offset.dot(direction);
        across.length() <= tolerance
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use super::*;
    use remus_math::curves::Circle3D;
    use remus_math::vec::Vec3;
    use remus_topology::test_utils::make_unit_cube_manifold;

    const TOL: f64 = 1e-7;

    /// Phases 1 and 2, which the check reads.
    fn carriers(topo: &Topology, solid: SolidId) -> OffsetData {
        let mut data = OffsetData::new(0.25, crate::OffsetOptions::default(), Vec::new());
        crate::analyse::analyse_edges(topo, solid, &mut data).unwrap();
        crate::offset::build_offset_faces(topo, solid, &mut data).unwrap();
        data
    }

    #[test]
    fn a_straight_edged_solid_passes() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        let data = carriers(&topo, solid);
        refuse_trimmed_curved_edges(&topo, solid, &data).unwrap();
    }

    #[test]
    fn replacing_one_cube_edge_by_an_arc_names_that_edge() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        let edge_id = remus_topology::explorer::solid_edges(&topo, solid).unwrap()[3];
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
        topo.edge_mut(edge_id)
            .unwrap()
            .set_curve(EdgeCurve::Circle(circle));
        // Two distinct planes: phase 3 would section them as a whole line,
        // never this arc's span.
        let data = carriers(&topo, solid);
        match refuse_trimmed_curved_edges(&topo, solid, &data) {
            Err(OffsetError::UnsupportedTrimmedCurvedEdge { edge, curve }) => {
                assert_eq!(edge, edge_id);
                assert_eq!(curve, "circle");
            }
            other => panic!("expected the trimmed-arc refusal, got {other:?}"),
        }
    }

    #[test]
    fn a_spline_with_its_net_on_the_chord_is_straight_and_one_off_it_is_not() {
        let start = Point3::new(1.0, 2.0, 3.0);
        let end = Point3::new(4.0, 6.0, 3.0);
        let on = [start, Point3::new(2.5, 4.0, 3.0), end];
        assert!(on_chord(&on, start, end, TOL));
        // 1e-6 off the chord: ten tolerances, so curved.
        let off = [start, Point3::new(2.5, 4.0, 3.0 + 1e-6), end];
        assert!(!on_chord(&off, start, end, TOL));
        // A degenerate chord has no line to lie on.
        assert!(!on_chord(&[start, start], start, start, TOL));
        // A real spline built from the straight net is accepted end to end.
        let nurbs = NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            on.to_vec(),
            vec![1.0, 1.0, 1.0],
        )
        .unwrap();
        assert!(on_chord(nurbs.control_points(), start, end, TOL));
    }

    /// The cube edge from `(0,0,0)` to `(1,0,0)` written as the first span of
    /// a degree-one spline that turns towards `(1,1,1)` after it: the edge
    /// is the straight segment, so the planes' joint builds as before.
    /// Review finding on #2212.
    #[test]
    fn a_spline_that_bends_only_past_its_trim_is_straight() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        let edge_id = remus_topology::explorer::solid_edges(&topo, solid)
            .unwrap()
            .into_iter()
            .find(|&id| {
                let edge = topo.edge(id).unwrap();
                let a = topo.vertex(edge.start()).unwrap().point();
                let b = topo.vertex(edge.end()).unwrap().point();
                let o = Point3::new(0.0, 0.0, 0.0);
                let x = Point3::new(1.0, 0.0, 0.0);
                ((a - o).length() < TOL && (b - x).length() < TOL)
                    || ((a - x).length() < TOL && (b - o).length() < TOL)
            })
            .unwrap();
        let forward = {
            let edge = topo.edge(edge_id).unwrap();
            topo.vertex(edge.start()).unwrap().point().x() < 0.5
        };
        let net = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 1.0),
        ];
        let spline = NurbsCurve::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0], net, vec![1.0; 3]).unwrap();
        let edge = topo.edge_mut(edge_id).unwrap();
        edge.set_curve(EdgeCurve::NurbsCurve(spline));
        edge.set_trim(Some(if forward { (0.0, 1.0) } else { (1.0, 0.0) }));
        let data = carriers(&topo, solid);
        refuse_trimmed_curved_edges(&topo, solid, &data).unwrap();

        // The same carrier trimmed across its bend is curved and refused.
        topo.edge_mut(edge_id).unwrap().set_trim(Some(if forward {
            (0.0, 1.5)
        } else {
            (1.5, 0.0)
        }));
        assert!(matches!(
            refuse_trimmed_curved_edges(&topo, solid, &data),
            Err(OffsetError::UnsupportedTrimmedCurvedEdge {
                curve: "nurbs_curve",
                ..
            })
        ));
    }
}
