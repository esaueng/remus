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

use remus_math::nurbs::curve::NurbsCurve;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::edge_to_face_map;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

use crate::data::OffsetData;
use crate::error::OffsetError;
use crate::inter3d::surfaces_same_domain;

/// A plane cutting a closed conic has the same sign of normal projection
/// along every generator pointing away from the apex. Once the cap crosses
/// the offset apex the section exists only on the opposite nappe. The
/// general plane/cone sampler also samples negative parameters, so check
/// this before dispatch. The original solid may still have material while
/// its small cap disappears.
fn check_cone_rim(
    a: &crate::data::OffsetFace,
    b: &crate::data::OffsetFace,
    edge: EdgeId,
    linear: f64,
) -> Result<(), OffsetError> {
    let (cap, wall) = if matches!(a.surface, FaceSurface::Plane { .. }) {
        (a, b)
    } else {
        (b, a)
    };
    let (FaceSurface::Plane { normal, d }, FaceSurface::Cone(cone)) = (&cap.surface, &wall.surface)
    else {
        return Ok(());
    };
    let (sin, cos) = cone.half_angle().sin_cos();
    let axial = normal.dot(cone.axis());
    let least = axial.abs() * sin - normal.cross(cone.axis()).length() * cos;
    let apex = cone.apex() - remus_math::vec::Point3::new(0.0, 0.0, 0.0);
    // If even the longest forward generator reaches no farther than
    // linear from the axis, no resolvable rim survives.
    if least > 0.0 && (d - normal.dot(apex)) * axial.signum() * cos <= linear * least {
        return Err(OffsetError::TopologyChange {
            kind: crate::RefusalKind::Limit,
            face: Some(cap.original),
            edge: Some(edge),
            reason: "inward offset carries the cap to or past the cone apex".into(),
        });
    }
    Ok(())
}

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
            // A whole closed rim belongs to the cap and lateral builders,
            // but a cone section on the opposite nappe cannot replace it.
            if data.distance < 0.0 && data.excluded_faces.is_empty() {
                check_cone_rim(offset_a, offset_b, edge_id, tolerance.linear)?;
            }
            continue;
        }
        let curve = edge.curve();
        let straight = match curve {
            EdgeCurve::Line => true,
            EdgeCurve::NurbsCurve(nurbs) => {
                let (start_vertex, end_vertex) =
                    (topo.vertex(edge.start())?, topo.vertex(edge.end())?);
                // An edge is straight to the tolerance the B-rep holds it to:
                // its own, else its vertices', never tighter than the
                // operation's.
                let held_to = edge
                    .effective_tolerance(start_vertex.tolerance().max(end_vertex.tolerance()))
                    .max(tolerance.linear);
                // Only the span the edge uses counts, read on the curve
                // itself: a carrier that bends past its trim still bounds a
                // straight edge. An edge without a stored trim has no
                // authoritative span to read, so it shows no bend.
                edge.strict_domain()
                    .map_or(true, |domain| !shown_curved(nurbs, domain, held_to))
            }
            EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_)
            | EdgeCurve::PerpendicularCylinderSection(_) => false,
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

/// Whether `curve` is shown to bend inside `domain` (either order): some
/// point of it there lies farther than [`BEND_TOLERANCES`] tolerances, plus
/// the evaluator's rounding, from the line through its two ends there.
///
/// Read on evaluated points, never the control net, so neither control
/// points the trim leaves unused nor knot insertion's rounding can make a
/// straight edge look curved. Each knot span the trim crosses (or the trim
/// itself, inside one span) is read at seven interior points. A curve within
/// one tolerance of some line has its ends within it too, so it lies within
/// two tolerances of the line through its ends; four leave margin. The
/// rounding is bounded from what the evaluator sums, the control points
/// scaled by the spread of the weights, not from the (possibly cancelled)
/// points it returns. A bend between samples, or a curve or domain that
/// cannot be read in finite arithmetic, is not shown, and the edge keeps the
/// construction path it always had: the check only refuses what it can
/// witness.
fn shown_curved(curve: &NurbsCurve, domain: (f64, f64), tolerance: f64) -> bool {
    const SAMPLES: u32 = 8;
    let (lo, hi) = (domain.0.min(domain.1), domain.0.max(domain.1));
    if !(lo.is_finite() && hi.is_finite()) || hi <= lo {
        return false;
    }
    let knots = curve.knots();
    // The evaluator adds and divides by knot differences: knots so large that
    // those sums can overflow, or a nonzero span too narrow to divide by
    // (subnormal, or under the rounding of the knot values), are unreadable.
    if !knots.iter().all(|knot| knot.abs() <= f64::MAX / 8.0) {
        return false;
    }
    let Some(range) = knots
        .first()
        .zip(knots.last())
        .map(|(&first, &last)| last - first)
    else {
        return false;
    };
    let narrowest = range * f64::EPSILON;
    if knots.windows(2).any(|pair| {
        let width = pair[1] - pair[0];
        width != 0.0 && !(width.is_normal() && width >= narrowest)
    }) {
        return false;
    }
    let weights = curve.weights();
    let (low_weight, high_weight) = weights
        .iter()
        .fold((f64::INFINITY, 0.0_f64), |(low, high), &w| {
            (low.min(w), high.max(w))
        });
    let spread = high_weight / low_weight;
    let reach = curve
        .control_points()
        .iter()
        .flat_map(|p| [p.x().abs(), p.y().abs(), p.z().abs()])
        .fold(0.0_f64, f64::max);
    let threshold = BEND_TOLERANCES * tolerance + 64.0 * f64::EPSILON * reach * spread;
    if !(low_weight > 0.0 && threshold.is_finite()) {
        return false;
    }
    let (first, last) = (curve.evaluate(lo), curve.evaluate(hi));
    let chord = last - first;
    let length = chord.length();
    if !length.is_finite() || length <= threshold {
        return false;
    }
    let direction = chord * (1.0 / length);
    let mut breaks = vec![lo];
    for &knot in knots {
        if knot > lo && knot < hi && breaks.last().is_some_and(|&last| knot > last) {
            breaks.push(knot);
        }
    }
    breaks.push(hi);
    breaks.windows(2).any(|span| {
        (1..SAMPLES).any(|i| {
            let u = span[0] + (span[1] - span[0]) * f64::from(i) / f64::from(SAMPLES);
            let offset = curve.evaluate(u) - first;
            let across = (offset - direction * offset.dot(direction)).length();
            across.is_finite() && across > threshold
        })
    })
}

/// How many linear tolerances a sampled point must stand off the end-to-end
/// line before the edge counts as curved (see [`shown_curved`]).
const BEND_TOLERANCES: f64 = 4.0;

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use super::*;
    use remus_math::curves::Circle3D;
    use remus_math::vec::{Point3, Vec3};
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

    fn p(x: f64, y: f64, z: f64) -> Point3 {
        Point3::new(x, y, z)
    }

    fn spline(
        degree: usize,
        knots: Vec<f64>,
        points: Vec<Point3>,
        weights: Vec<f64>,
    ) -> NurbsCurve {
        NurbsCurve::new(degree, knots, points, weights).unwrap()
    }

    #[test]
    fn a_bend_is_shown_only_inside_the_trim() {
        let net = vec![p(1.0, 2.0, 3.0), p(2.5, 4.0, 3.0), p(4.0, 6.0, 3.0)];
        let straight = spline(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], net, vec![1.0; 3]);
        assert!(!shown_curved(&straight, (0.0, 1.0), TOL));
        assert!(!shown_curved(&straight, (1.0, 0.0), TOL));
        // 1e-6 off the chord at the middle: ten tolerances, so curved.
        let net = vec![p(1.0, 2.0, 3.0), p(2.5, 4.0, 3.0 + 2e-6), p(4.0, 6.0, 3.0)];
        let bowed = spline(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], net, vec![1.0; 3]);
        assert!(shown_curved(&bowed, (0.0, 1.0), TOL));
        // A domain that cannot be read shows nothing.
        assert!(!shown_curved(&bowed, (0.5, 0.5), TOL));
        assert!(!shown_curved(&bowed, (f64::NAN, 1.0), TOL));
    }

    /// Re-check findings on #2212, where the restricted control net misread
    /// the span: each is decided on the curve.
    #[test]
    fn the_span_is_read_on_the_curve_not_its_net() {
        let bend = vec![p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0), p(1.0, 1.0, 1.0)];
        // A trim ending within the knot epsilon of an interior knot.
        let tiny = f64::from_bits(0x3cc0_0000_0000_0000); // 2^-51
        let near = spline(1, vec![-1.0, -1.0, -tiny, 0.0, 0.0], bend, vec![1.0; 3]);
        assert!(!shown_curved(&near, (-1.0, -tiny), TOL));
        // The same carrier trimmed into the bend is curved.
        assert!(shown_curved(&near, (-1.0, -tiny * 0.5), TOL));
        // Subnormal weights that knot insertion would round away.
        let flat = spline(
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![p(0.0, 0.5, 0.0), p(4.0, 0.5, 0.0)],
            vec![f64::from_bits(1); 2],
        );
        assert!(!shown_curved(&flat, (0.0, 0.25), TOL));
        // A full-multiplicity interior knot with a right-angle bend in the
        // trim: shown curved.
        let kinked = spline(
            1,
            vec![0.0, 0.0, 1.0, 1.0, 2.0, 3.0, 3.0],
            vec![
                p(0.0, 0.0, 0.0),
                p(1.0, 0.0, 0.0),
                p(1.0, 0.0, 0.0),
                p(1.0, 1.0, 0.0),
                p(2.0, 1.0, 0.0),
            ],
            vec![1.0; 5],
        );
        assert!(shown_curved(&kinked, (1.0, 3.0), TOL));
        // An unclamped carrier whose first point no span of the trim uses.
        let unclamped = spline(
            1,
            vec![-1.0, 0.0, 0.0, 1.0, 2.0],
            vec![p(0.0, 1.0, 0.0), p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0)],
            vec![1.0; 3],
        );
        assert!(!shown_curved(&unclamped, (0.0, 1.0), TOL));
    }

    /// Second re-check findings on #2212.
    #[test]
    fn rounding_wobble_and_unreadable_carriers_show_no_bend() {
        // Exactly straight on `y = x + 1`, control points 2^36 out and
        // unequal weights: the evaluator cancels near the trim, leaving a
        // residual of a few 1e-6 that is rounding, not a bend.
        let far = 2.0_f64.powi(36);
        let cancelled = spline(
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![p(-far, 1.0 - far, 0.0), p(far, 1.0 + far, 0.0)],
            vec![1.0, 0.5],
        );
        let trim = (
            f64::from_bits(0x3fe5_5555_5555_5554),
            f64::from_bits(0x3fe5_5555_5555_5556),
        );
        assert!(!shown_curved(&cancelled, trim, TOL));
        // A wobble of 0.75 tolerance either side of the straight joint.
        let wobble = spline(
            1,
            vec![0.0, 0.0, 0.5, 1.0, 1.0],
            vec![
                p(0.0, 7.5e-8, 0.0),
                p(0.5, -7.5e-8, 0.0),
                p(1.0, 7.5e-8, 0.0),
            ],
            vec![1.0; 3],
        );
        assert!(!shown_curved(&wobble, (0.0, 1.0), TOL));
        // Knots whose spread overflows are never evaluated.
        let huge = spline(
            1,
            vec![-f64::MAX, -f64::MAX, f64::MAX, f64::MAX],
            vec![p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0)],
            vec![1.0; 2],
        );
        assert!(!shown_curved(&huge, (-f64::MAX, f64::MAX), TOL));
        // Nor are knots whose sums overflow inside the basis recurrence
        // (third re-check: `±MAX/2` evaluated at `1e300`).
        let half = spline(
            1,
            vec![
                -f64::MAX / 2.0,
                -f64::MAX / 2.0,
                f64::MAX / 2.0,
                f64::MAX / 2.0,
            ],
            vec![p(0.0, 0.0, 0.0), p(1.0, 1.0, 0.0)],
            vec![1.0; 2],
        );
        assert!(!shown_curved(&half, (0.0, 1e300), TOL));
        // Knot spans too narrow to divide by are never evaluated either.
        let bend = vec![
            p(0.0, 0.0, 0.0),
            p(1.0, 0.0, 0.0),
            p(1.0, 1.0, 0.0),
            p(2.0, 1.0, 0.0),
        ];
        for knots in [
            vec![0.0, 0.0, 0.0, 5e-324, 1.0, 1.0, 1.0],
            vec![0.0, 0.0, 0.0, 1e-310, 1.0, 1.0, 1.0],
        ] {
            let narrow = spline(2, knots, bend.clone(), vec![1.0; 4]);
            assert!(!shown_curved(&narrow, (0.0, 1.0), TOL));
            assert!(!shown_curved(&narrow, (0.0, 0.25), TOL));
        }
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

    /// Third re-check finding on #2212: a spline edge bowing 1e-6 between
    /// the planes `y = 0` and `z = 0` is straight to the 1e-5 its own
    /// tolerance states, which phase 3 never reads past (it intersects the
    /// planes). Held to the operation's 1e-7 alone, it is curved.
    #[test]
    fn a_spline_is_straight_to_its_own_tolerance() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        let o = Point3::new(0.0, 0.0, 0.0);
        let x = Point3::new(1.0, 0.0, 0.0);
        let (edge_id, forward) = remus_topology::explorer::solid_edges(&topo, solid)
            .unwrap()
            .into_iter()
            .find_map(|id| {
                let edge = topo.edge(id).unwrap();
                let a = topo.vertex(edge.start()).unwrap().point();
                let b = topo.vertex(edge.end()).unwrap().point();
                if (a - o).length() < TOL && (b - x).length() < TOL {
                    Some((id, true))
                } else if (a - x).length() < TOL && (b - o).length() < TOL {
                    Some((id, false))
                } else {
                    None
                }
            })
            .unwrap();
        // A quadratic Bezier whose middle point is 2e-6 off bows 1e-6.
        let (a, b) = if forward { (o, x) } else { (x, o) };
        let bowed = spline(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![a, p(0.5, 2e-6, 0.0), b],
            vec![1.0; 3],
        );
        let edge = topo.edge_mut(edge_id).unwrap();
        edge.set_curve(EdgeCurve::NurbsCurve(bowed));
        edge.set_trim(Some((0.0, 1.0)));
        let data = carriers(&topo, solid);
        assert!(matches!(
            refuse_trimmed_curved_edges(&topo, solid, &data),
            Err(OffsetError::UnsupportedTrimmedCurvedEdge {
                curve: "nurbs_curve",
                ..
            })
        ));
        topo.edge_mut(edge_id)
            .unwrap()
            .set_tolerance(Some(1e-5))
            .unwrap();
        refuse_trimmed_curved_edges(&topo, solid, &data).unwrap();
    }
}
