#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::float_cmp
)]

use std::cell::Cell;
use std::fmt::Write as _;

use remus_math::vec::Vec3;
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::validation::validate_same_parameter_strict;

use super::{DeviationBound, NormalizeOptions, normalization_tolerance, normalize_to_elementary};
use crate::HealError;
use crate::custom::convert_to_bspline::convert_solid_to_bspline;
use crate::fix::edge::exact_plane_pcurve;
use crate::test_fixtures::hollow_block;

thread_local! {
    /// Fails the normalization's transaction after every face, edge and
    /// pcurve has been written, to prove the rollback.
    pub(super) static FAIL_AFTER_APPLY: Cell<bool> = const { Cell::new(false) };
}

/// Every `(edge, face, forward)` use of the solid's faces.
fn uses(topo: &Topology, solid: SolidId) -> Vec<(EdgeId, FaceId, bool)> {
    let mut uses = Vec::new();
    for face in solid_faces(topo, solid).unwrap() {
        let data = topo.face(face).unwrap();
        for wire in std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied()) {
            for oriented in topo.wire(wire).unwrap().edges() {
                uses.push((oriented.edge(), face, oriented.is_forward()));
            }
        }
    }
    uses
}

/// The outward normal of every planar face, `(normal, d)` signed by the
/// face's orientation.
fn outward_planes(topo: &Topology, solid: SolidId) -> Vec<(FaceId, Vec3, f64)> {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .map(|face| {
            let data = topo.face(face).unwrap();
            let FaceSurface::Plane { normal, d } = data.surface() else {
                panic!("face {face:?} is not planar");
            };
            let sign = if data.is_reversed() { -1.0 } else { 1.0 };
            (face, *normal * sign, *d * sign)
        })
        .collect()
}

/// The hollow block with exact plane pcurves on every use, then converted
/// to B-splines with the plane pcurves put back: stale charts on NURBS faces,
/// the state an imported or converted body is in.
fn bspline_block_with_stale_pcurves(topo: &mut Topology) -> (SolidId, Vec<(FaceId, Vec3, f64)>) {
    bspline_block(topo, None)
}

/// [`bspline_block_with_stale_pcurves`], with the faces at `exchange` (in
/// solid order) carried by their B-spline with its parameters exchanged:
/// its natural normal turned inward, its flag and wires turned with it, as
/// a file whose surface runs the other way stores it.
fn bspline_block(
    topo: &mut Topology,
    exchange: Option<&[usize]>,
) -> (SolidId, Vec<(FaceId, Vec3, f64)>) {
    let solid = hollow_block(topo);
    let planes = outward_planes(topo, solid);
    let mut stale = Vec::new();
    for (edge, face, forward) in uses(topo, solid) {
        let FaceSurface::Plane { normal, d } = topo.face(face).unwrap().surface().clone() else {
            unreachable!()
        };
        // Both senses: an exchanged face uses its edges the other way.
        for sense in [forward, !forward] {
            let pcurve = exact_plane_pcurve(topo, edge, sense, normal, d, 1e-9)
                .unwrap()
                .expect("a line on its plane has an exact pcurve");
            stale.push((edge, face, sense, pcurve));
        }
    }
    assert!(convert_solid_to_bspline(topo, solid).unwrap() > 0);
    let faces = solid_faces(topo, solid).unwrap();
    let exchanged: Vec<FaceId> = exchange
        .unwrap_or_default()
        .iter()
        .map(|&index| faces[index])
        .collect();
    for &face in &exchanged {
        let FaceSurface::Nurbs(nurbs) = topo.face(face).unwrap().surface().clone() else {
            unreachable!()
        };
        let points = nurbs.control_points();
        let weights = nurbs.weights();
        let swapped = remus_math::nurbs::surface::NurbsSurface::new(
            nurbs.degree_v(),
            nurbs.degree_u(),
            nurbs.knots_v().to_vec(),
            nurbs.knots_u().to_vec(),
            (0..points[0].len())
                .map(|j| points.iter().map(|row| row[j]).collect())
                .collect(),
            (0..weights[0].len())
                .map(|j| weights.iter().map(|row| row[j]).collect())
                .collect(),
        )
        .unwrap();
        let data = topo.face_mut(face).unwrap();
        data.set_surface(FaceSurface::Nurbs(swapped));
        data.compose_orientation(true);
    }
    topo.reverse_face_boundaries(&exchanged).unwrap();
    let current = uses(topo, solid);
    for (edge, face, forward, pcurve) in stale {
        if current.contains(&(edge, face, forward)) {
            topo.set_pcurve_oriented(edge, face, forward, pcurve)
                .unwrap();
        }
    }
    for face in solid_faces(topo, solid).unwrap() {
        assert!(matches!(
            topo.face(face).unwrap().surface(),
            FaceSurface::Nurbs(_)
        ));
    }
    (solid, planes)
}

/// Whether every shared edge is used once each way once the faces'
/// `reversed` flags are composed with their wires (the validator's shell
/// orientation check).
fn consistently_oriented(topo: &Topology, solid: SolidId) -> bool {
    let mut uses: Vec<(usize, bool)> = Vec::new();
    for face in solid_faces(topo, solid).unwrap() {
        let reversed = topo.face(face).unwrap().is_reversed();
        for (edge, use_face, forward) in uses_of(topo, face) {
            debug_assert_eq!(use_face, face);
            uses.push((edge.index(), forward != reversed));
        }
    }
    uses.sort_unstable();
    uses.chunk_by(|a, b| a.0 == b.0)
        .all(|group| group.len() != 2 || group[0].1 != group[1].1)
}

fn uses_of(topo: &Topology, face: FaceId) -> Vec<(EdgeId, FaceId, bool)> {
    let data = topo.face(face).unwrap();
    std::iter::once(data.outer_wire())
        .chain(data.inner_wires().iter().copied())
        .flat_map(|wire| {
            topo.wire(wire)
                .unwrap()
                .edges()
                .iter()
                .map(|oriented| (oriented.edge(), face, oriented.is_forward()))
                .collect::<Vec<_>>()
        })
        .collect()
}

/// A snapshot of everything the normalization may write.
fn snapshot(topo: &Topology, solid: SolidId) -> String {
    let mut out = String::new();
    for face in solid_faces(topo, solid).unwrap() {
        let data = topo.face(face).unwrap();
        // A NURBS surface's lazy caches are not part of its state.
        let surface = match data.surface() {
            FaceSurface::Nurbs(nurbs) => format!(
                "nurbs {} {} {:?} {:?} {:?} {:?}",
                nurbs.degree_u(),
                nurbs.degree_v(),
                nurbs.knots_u(),
                nurbs.knots_v(),
                nurbs.control_points(),
                nurbs.weights()
            ),
            other => format!("{other:?}"),
        };
        writeln!(out, "{face:?} {surface} {}", data.is_reversed()).unwrap();
    }
    for (edge, face, forward) in uses(topo, solid) {
        let data = topo.edge(edge).unwrap();
        writeln!(
            out,
            "{edge:?} {:?} {:?} {:?}",
            data.curve(),
            data.trim(),
            topo.pcurve_oriented(edge, face, forward)
        )
        .unwrap();
    }
    out
}

#[test]
fn bspline_planes_come_back_with_exact_pcurves_and_their_orientation() {
    let mut topo = Topology::new();
    let (solid, planes) = bspline_block_with_stale_pcurves(&mut topo);
    let use_count = uses(&topo, solid).len();

    assert!(consistently_oriented(&topo, solid));
    let report = normalize_to_elementary(&mut topo, solid, NormalizeOptions::default()).unwrap();

    assert!(consistently_oriented(&topo, solid));
    assert_eq!(report.tolerances_raised, 0, "exact planes leave no gap");
    assert_eq!(report.faces.len(), 12, "every face is a plane again");

    assert!(report.declined_faces.is_empty());
    assert!(
        report
            .faces
            .iter()
            .all(|face| face.carrier == "plane" && face.bound == DeviationBound::ControlNet)
    );
    assert!(
        report.max_deviation() <= 1e-12,
        "{}",
        report.max_deviation()
    );
    assert_eq!(report.tolerance, normalization_tolerance(report.size));
    // The converted planes' control nets reach a little past their faces,
    // so the size is at least the block's diagonal.
    let diagonal = 27.0_f64.sqrt();
    assert!(
        report.size >= diagonal && report.size < 2.0 * diagonal,
        "{}",
        report.size
    );
    // Every stale chart is replaced by the exact one on the new plane.
    assert_eq!(report.pcurves_rebuilt, use_count);
    assert_eq!(report.pcurves_dropped, 0);
    for (edge, face, forward) in uses(&topo, solid) {
        assert!(topo.pcurve_oriented(edge, face, forward).is_some());
        validate_same_parameter_strict(&topo, edge, face, forward, 1e-9, 64).unwrap();
    }
    // Each face faces the way it did before the round trip, the cavity's
    // reversed faces included.
    for (face, normal, d) in planes {
        let (_, now, now_d) = outward_planes(&topo, solid)
            .into_iter()
            .find(|(f, _, _)| *f == face)
            .unwrap();
        assert!(
            (now - normal).length() < 1e-12,
            "{face:?}: {now:?} vs {normal:?}"
        );
        assert!((now_d - d).abs() < 1e-12, "{face:?}: {now_d} vs {d}");
    }
}

#[test]
fn a_plane_whose_surface_runs_the_other_way_keeps_its_wires_and_side() {
    let mut topo = Topology::new();
    let (solid, planes) = bspline_block(&mut topo, Some(&[0, 7]));
    let use_count = uses(&topo, solid).len();
    assert!(consistently_oriented(&topo, solid));

    let report = normalize_to_elementary(&mut topo, solid, NormalizeOptions::default()).unwrap();

    // A plane's normal is read from its own surface, so the exchanged
    // faces' new planes already face the way their turned wires run.
    assert_eq!(report.faces.len(), 12);
    assert!(report.faces.iter().all(|face| !face.flipped));
    assert!(consistently_oriented(&topo, solid));
    // The flipped faces' stale charts come back exact, keyed by the senses
    // their turned wires use.
    assert_eq!(report.pcurves_rebuilt, use_count);
    for (edge, face, forward) in uses(&topo, solid) {
        assert!(topo.pcurve_oriented(edge, face, forward).is_some());
        validate_same_parameter_strict(&topo, edge, face, forward, 1e-9, 64).unwrap();
    }
    for (face, normal, d) in planes {
        let (_, now, now_d) = outward_planes(&topo, solid)
            .into_iter()
            .find(|(f, _, _)| *f == face)
            .unwrap();
        assert!(
            (now - normal).length() < 1e-12,
            "{face:?}: {now:?} vs {normal:?}"
        );
        assert!((now_d - d).abs() < 1e-12, "{face:?}: {now_d} vs {d}");
    }
}

#[test]
fn a_normalized_solid_normalizes_to_nothing() {
    let mut topo = Topology::new();
    let (solid, _) = bspline_block_with_stale_pcurves(&mut topo);
    normalize_to_elementary(&mut topo, solid, NormalizeOptions::default()).unwrap();
    let before = snapshot(&topo, solid);
    let again = normalize_to_elementary(&mut topo, solid, NormalizeOptions::default()).unwrap();
    assert_eq!(again.converted(), 0);
    assert_eq!((again.pcurves_rebuilt, again.pcurves_dropped), (0, 0));
    assert_eq!(snapshot(&topo, solid), before);
}

#[test]
fn a_failure_after_writing_rolls_everything_back() {
    let mut topo = Topology::new();
    let (solid, _) = bspline_block_with_stale_pcurves(&mut topo);
    let before = snapshot(&topo, solid);
    let pcurves = topo.num_pcurves();

    FAIL_AFTER_APPLY.with(|fail| fail.set(true));
    let result = normalize_to_elementary(&mut topo, solid, NormalizeOptions::default());
    FAIL_AFTER_APPLY.with(|fail| fail.set(false));

    assert!(
        matches!(result, Err(HealError::UpgradeFailed(_))),
        "{result:?}"
    );
    assert_eq!(snapshot(&topo, solid), before);
    assert_eq!(topo.num_pcurves(), pcurves);
    // And the same body still normalizes afterwards.
    let report = normalize_to_elementary(&mut topo, solid, NormalizeOptions::default()).unwrap();
    assert_eq!(report.faces.len(), 12);
}

#[test]
fn a_tolerance_that_is_negative_or_not_finite_is_refused() {
    let mut topo = Topology::new();
    let (solid, _) = bspline_block_with_stale_pcurves(&mut topo);
    let before = snapshot(&topo, solid);
    for tolerance in [-1e-6, f64::NAN, f64::INFINITY] {
        let result = normalize_to_elementary(
            &mut topo,
            solid,
            NormalizeOptions {
                tolerance: Some(tolerance),
            },
        );
        assert!(
            matches!(result, Err(HealError::InvalidConfig(_))),
            "{tolerance}: {result:?}"
        );
    }
    assert_eq!(snapshot(&topo, solid), before);
}

#[test]
fn the_default_tolerance_follows_the_size() {
    assert_eq!(normalization_tolerance(0.0), 1e-6);
    assert_eq!(normalization_tolerance(0.05), 1e-6);
    assert!((normalization_tolerance(100.0) - 1e-3).abs() < 1e-18);
}

#[test]
fn an_edge_another_body_uses_is_left_as_it_is() {
    use remus_math::nurbs::curve::NurbsCurve;
    use remus_topology::edge::EdgeCurve;
    use remus_topology::face::Face;
    use remus_topology::wire::{OrientedEdge, Wire};

    let mut topo = Topology::new();
    let solid = hollow_block(&mut topo);
    // Two of the block's straight edges carried as degree-one B-splines.
    let mut straight = Vec::new();
    for (edge, _, _) in uses(&topo, solid) {
        if !straight.contains(&edge) {
            straight.push(edge);
        }
    }
    let (own, shared) = (straight[0], straight[1]);
    for edge in [own, shared] {
        let data = topo.edge(edge).unwrap();
        let start = topo.vertex(data.start()).unwrap().point();
        let end = topo.vertex(data.end()).unwrap().point();
        let line =
            NurbsCurve::new(1, vec![0.0, 0.0, 1.0, 1.0], vec![start, end], vec![1.0; 2]).unwrap();
        let data = topo.edge_mut(edge).unwrap();
        data.set_curve(EdgeCurve::NurbsCurve(line));
        data.set_trim(Some((0.0, 1.0)));
    }
    // A face outside the solid uses the second one.
    let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(shared, true)], false).unwrap());
    topo.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        },
    ));

    let report = normalize_to_elementary(&mut topo, solid, NormalizeOptions::default()).unwrap();
    assert_eq!(report.edges, vec![own]);
    assert!(matches!(topo.edge(own).unwrap().curve(), EdgeCurve::Line));
    assert!(matches!(
        topo.edge(shared).unwrap().curve(),
        EdgeCurve::NurbsCurve(_)
    ));
}

#[test]
fn a_zero_tolerance_reads_only_exact_carriers() {
    let mut topo = Topology::new();
    let solid = hollow_block(&mut topo);
    let report = normalize_to_elementary(
        &mut topo,
        solid,
        NormalizeOptions {
            tolerance: Some(0.0),
        },
    )
    .unwrap();
    assert_eq!(report.converted(), 0);
}

#[test]
fn a_gap_is_recorded_unless_the_source_already_had_it() {
    use super::widened;
    // Met its tolerance before, past it after: recorded.
    assert!(widened(1.5e-6, 0.8e-6, 1e-6));
    assert!(widened(1.5e-6, 0.0, 1e-6));
    // Within its tolerance after: nothing to record.
    assert!(!widened(0.9e-6, 0.0, 1e-6));
    // A gap the source already had (an exact rim on a faceted wall), read
    // again within the edge's own movement: left for validation to report.
    assert!(!widened(9.11e-3 + 1e-9, 9.11e-3, 1e-7));
    // Widened past that movement: recorded.
    assert!(widened(9.11e-3 + 1e-6, 9.11e-3, 1e-7));
}
