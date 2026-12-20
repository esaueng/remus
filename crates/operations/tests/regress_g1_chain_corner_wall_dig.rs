//! A convex fillet chained around vertical corner fillets stays in its band
//! (B267).
//!
//! A 74x60x4 plate gets r = 6 fillets on its two back vertical corners, then
//! an r = 1 fillet on its back top edge. The selection expands along the G1
//! chain: back edge, the two quarter arcs on top of the r = 6 corners, and the
//! two side edges down to the front. The rolling ball used to build the arc
//! stretches as lofted NURBS walls against the corner cylinders, and those
//! walls dipped through material: points inside the plate, well below the
//! fillet band (z < 3, under the cylinder's contact circle at z = 3), came
//! out outside while the result stayed valid and watertight.
//!
//! The arc stretches are now exact tori. The band only removes points within
//! one radius of the filleted top edges, so no point below z = 3, and no
//! point at z = 3.5 more than one radius in from the rounded outline, may
//! change sides; the removed volume is the spandrel swept along the chain
//! (Pappus over the two arcs).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use remus_math::vec::Point3;
use remus_operations::blend_ops::fillet_cascade;
use remus_operations::classify::classify_points;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::make_box;
use remus_operations::tessellate::{tessellate_solid, welded_mesh_quality};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

const CORNER_R: f64 = 6.0;
const BAND_R: f64 = 1.0;

fn edge_where(topo: &Topology, solid: SolidId, test: impl Fn(Point3, Point3) -> bool) -> EdgeId {
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&edge_id| {
            let edge = topo.edge(edge_id).unwrap();
            let a = topo.vertex(edge.start()).unwrap().point();
            let b = topo.vertex(edge.end()).unwrap().point();
            test(a, b)
        })
        .expect("edge")
}

fn count_faces(topo: &Topology, solid: SolidId, pick: impl Fn(&FaceSurface) -> bool) -> usize {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&f| pick(topo.face(f).unwrap().surface()))
        .count()
}

/// Horizontal distance in from the filleted part of the rounded outline:
/// the back edge, the two side edges and the two r = 6 corner arcs.
fn depth_in_from_filleted_outline(x: f64, y: f64) -> f64 {
    let back = 60.0 - CORNER_R;
    if y > back && x < CORNER_R {
        CORNER_R - (x - CORNER_R).hypot(y - back)
    } else if y > back && x > 74.0 - CORNER_R {
        CORNER_R - (x - (74.0 - CORNER_R)).hypot(y - back)
    } else {
        x.min(74.0 - x).min(60.0 - y)
    }
}

#[test]
fn g1_chain_around_corner_fillets_stays_in_its_band() {
    let near = |a: f64, b: f64| (a - b).abs() < 1e-6;
    let mut topo = Topology::new();
    let plate = make_box(&mut topo, 74.0, 60.0, 4.0).unwrap();
    let corners: Vec<EdgeId> = [0.0, 74.0]
        .into_iter()
        .map(|x| {
            edge_where(&topo, plate, |a, b| {
                near(a.x(), x) && near(b.x(), x) && near(a.y(), 60.0) && near(b.y(), 60.0)
            })
        })
        .collect();
    let rounded = fillet_cascade(&mut topo, plate, &corners, CORNER_R)
        .unwrap()
        .solid;
    let back = edge_where(&topo, rounded, |a, b| {
        near(a.y(), 60.0) && near(b.y(), 60.0) && near(a.z(), 4.0) && near(b.z(), 4.0)
    });
    let banded = fillet_cascade(&mut topo, rounded, &[back], BAND_R)
        .unwrap()
        .solid;

    // Exact: the arc stretches are tori, and nothing is lofted.
    let nurbs = count_faces(&topo, banded, |s| matches!(s, FaceSurface::Nurbs(_)));
    assert_eq!(nurbs, 0, "{nurbs} NURBS faces, expected exact analytic");
    let tori_before = count_faces(&topo, rounded, |s| matches!(s, FaceSurface::Torus(_)));
    let tori_after = count_faces(&topo, banded, |s| matches!(s, FaceSurface::Torus(_)));
    assert_eq!(
        tori_after - tori_before,
        2,
        "one exact torus band per corner arc"
    );
    // Each torus rolls the r = 1 ball round its corner: centred on the
    // corner cylinder's axis one radius below the top, major radius R − r.
    let mut centres = Vec::new();
    for face in solid_faces(&topo, banded).unwrap() {
        if let FaceSurface::Torus(t) = topo.face(face).unwrap().surface() {
            assert!((t.major_radius() - (CORNER_R - BAND_R)).abs() < 1e-9);
            assert!((t.minor_radius() - BAND_R).abs() < 1e-9);
            assert!(t.z_axis().z().abs() > 1.0 - 1e-12, "axis {:?}", t.z_axis());
            centres.push(t.center());
        }
    }
    for x in [CORNER_R, 74.0 - CORNER_R] {
        let expected = Point3::new(x, 60.0 - CORNER_R, 4.0 - BAND_R);
        assert!(
            centres.iter().any(|c| (*c - expected).length() < 1e-9),
            "no torus centred at {expected:?}: {centres:?}"
        );
    }

    let report = validate_solid(&topo, banded).unwrap();
    assert!(report.is_valid(), "invalid: {:?}", report.issues);
    let quality = welded_mesh_quality(&tessellate_solid(&topo, banded, 0.1).unwrap());
    assert!(quality.is_watertight(), "mesh {quality:?}");

    // Closed form: the spandrel r²(1 − π/4) along 62 mm of back edge, two
    // 54 mm side edges, and (Pappus) two quarter turns about the corner axes
    // at the spandrel centroid's radius, (10 − 3π)/(3(4 − π))·r in from the
    // outline.
    let spandrel = BAND_R * BAND_R * (1.0 - FRAC_PI_4);
    let centroid = (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI)) * BAND_R;
    let straight = (74.0 - 2.0 * CORNER_R) + 2.0 * (60.0 - CORNER_R);
    let removed = spandrel * (straight + 2.0 * FRAC_PI_2 * (CORNER_R - centroid));
    let before = solid_volume(&topo, rounded, 0.01).unwrap();
    let after = solid_volume(&topo, banded, 0.01).unwrap();
    assert!(
        ((before - after) - removed).abs() < 1e-6,
        "volume change {} mm³, closed form {removed} mm³",
        before - after
    );

    // Material side: every point below the band, and every point in the band's
    // layer more than one radius (plus a margin) in from the filleted outline,
    // keeps its side.
    let mut points = Vec::new();
    for i in 0..=296 {
        for j in 0..=240 {
            let (x, y) = (f64::from(i) * 0.25 + 0.01, f64::from(j) * 0.25 + 0.013);
            // Up to z = 2.86, then two layers just under the band's lower
            // contact circle at z = 3, where a shallow gouge would hide.
            for k in 0..12 {
                points.push(Point3::new(x, y, f64::from(k) * 0.25 + 0.11));
            }
            for z in [2.95, 2.995] {
                points.push(Point3::new(x, y, z));
            }
            if depth_in_from_filleted_outline(x, y) > BAND_R + 0.05 {
                points.push(Point3::new(x, y, 3.5));
            }
        }
    }
    let before = classify_points(&topo, rounded, &points, 0.01, 1e-7).unwrap();
    let after = classify_points(&topo, banded, &points, 0.01, 1e-7).unwrap();
    let changed: Vec<Point3> = points
        .iter()
        .zip(before.iter().zip(&after))
        .filter(|(_, (b, a))| b != a)
        .map(|(p, _)| *p)
        .collect();
    assert!(
        changed.is_empty(),
        "{} points outside the band changed side, e.g. {:?}",
        changed.len(),
        changed.first()
    );
}

/// At a closed rim, removing the two tight corner bands to make the
/// larger fillet splits off the opposite run. A single pick must still
/// roll the whole rim, including that run, for either material side.
#[test]
fn reordered_round_reaches_every_run_of_a_tangent_rim() {
    use remus_math::mat::Mat4;
    use remus_operations::boolean::{BooleanOp, boolean};
    use remus_operations::classify::PointClassification::{Inside, Outside};
    use remus_operations::transform::transform_solid;

    let (w, d, h) = (24.0, 18.0, 9.0);
    let (tight, r) = (0.75, 2.0);
    for (pocket, left) in [(true, 5.0), (false, 5.0), (false, tight)] {
        let mut t = Topology::new();
        let mut body = make_box(&mut t, w, d, if pocket { h + 1.0 } else { h }).unwrap();
        for (x, radius) in [(0.0, left), (w, tight)] {
            let verticals = [0.0, d].map(|y| {
                edge_where(&t, body, |a, b| {
                    [a, b].iter().all(|p| (p.x() - x).hypot(p.y() - y) < 1e-7)
                })
            });
            body = fillet_cascade(&mut t, body, &verticals, radius)
                .unwrap()
                .solid;
        }
        let stock = (w + 8.0) * (d + 8.0) * (h + 4.0);
        if pocket {
            let block = make_box(&mut t, w + 8.0, d + 8.0, h + 4.0).unwrap();
            transform_solid(&mut t, block, &Mat4::translation(-4.0, -4.0, -4.0)).unwrap();
            body = boolean(&mut t, BooleanOp::Cut, block, body).unwrap();
        }
        let z = |inset: f64| if pocket { inset } else { h - inset };
        let seed = edge_where(&t, body, |a, b| {
            [a, b].iter().all(|p| p.y().hypot(p.z() - z(0.0)) < 1e-7)
        });
        let result = fillet_cascade(&mut t, body, &[seed], r).unwrap();
        assert_eq!(result.succeeded, [seed]);
        let rounded = result.solid;
        assert!(validate_solid(&t, rounded).unwrap().is_valid());

        // Below the band the section is the original rounded rectangle.
        // In the band it is the r-inset dilated by a disc whose radius
        // follows a quarter circle. Integrate A + P*s + pi*s² in height.
        let k = 1.0 - FRAC_PI_4;
        let base = w * d - 2.0 * k * (left * left + tight * tight);
        let (u, v) = (w - 2.0 * r, d - 2.0 * r);
        let wide = (left - r).max(0.0);
        let area = u * v - 2.0 * k * wide * wide;
        let perimeter = 2.0 * (u + v) - 2.0 * (2.0 - FRAC_PI_2) * wide;
        let prism =
            base * (h - r) + area * r + perimeter * FRAC_PI_4 * r * r + 2.0 * PI * r.powi(3) / 3.0;
        let expected = if pocket { stock - prism } else { prism };
        let volume = solid_volume(&t, rounded, 0.001).unwrap();
        assert!(
            (volume - expected).abs() < 1e-6,
            "{pocket} {left}: {volume} vs {expected}"
        );

        // Across each straight run, sample both sides of the analytic
        // quarter circle and verify the unmodified wall beyond the band.
        let mut points = Vec::new();
        let mut sides = Vec::new();
        for (depth, inset) in [
            (0.1 * r, 0.3 * r),
            (0.5 * r, 0.3 * r),
            (0.1 * r, 1.2 * r),
            (-0.1 * r, 1.2 * r),
        ] {
            let in_prism = if inset < r {
                (r - depth).hypot(r - inset) < r
            } else {
                depth > 0.0
            };
            for (x, y) in [
                (w / 2.0, depth),
                (w - depth, d / 2.0),
                (w / 2.0, d - depth),
                (depth, d / 2.0),
            ] {
                points.push(Point3::new(x, y, z(inset)));
                sides.push(if in_prism == pocket { Outside } else { Inside });
            }
        }
        assert_eq!(
            classify_points(&t, rounded, &points, 0.01, 1e-7).unwrap(),
            sides
        );
    }
}

/// The wall at y = 12 runs under an overhang. It meets the top cap along
/// the outside rim and again along a hole in the overhang. Restoring the
/// tight corners lengthens the first segment but must never pick the second.
#[test]
fn reordered_round_keeps_the_other_wire_on_a_shared_wall_sharp() {
    shared_wall_case(false);
}

#[test]
fn reordered_round_leaves_unselected_spline_on_other_wire_sharp() {
    shared_wall_case(true);
}

fn shared_wall_case(spline_hole: bool) {
    use remus_math::mat::Mat4;
    use remus_math::tolerance::Tolerance;
    use remus_operations::boolean::{BooleanOp, boolean};
    use remus_operations::classify::PointClassification::{Inside, Outside};
    use remus_operations::heal::unify_faces;
    use remus_operations::transform::transform_solid;

    let mut t = Topology::new();
    let mut body = make_box(&mut t, 60.0, 32.0, 14.0).unwrap();
    // Undercut the front, notch the left end, pierce the remaining ledge.
    for (x, y, z, w, d, h) in [
        (-1.0, -1.0, -1.0, 62.0, 13.0, 7.0),
        (-1.0, -1.0, 4.0, 31.0, 13.0, 12.0),
        (40.0, 4.0, 4.0, 12.0, 8.0, 12.0),
    ] {
        let tool = make_box(&mut t, w, d, h).unwrap();
        transform_solid(&mut t, tool, &Mat4::translation(x, y, z)).unwrap();
        body = boolean(&mut t, BooleanOp::Cut, body, tool).unwrap();
    }
    unify_faces(&mut t, body).unwrap();
    let tight = [(0.0, 12.0), (0.0, 32.0), (60.0, 0.0), (60.0, 32.0)];
    let wide = [(30.0, 12.0), (30.0, 0.0)];
    for (corners, radius) in [(&tight[..], 0.75), (&wide[..], 4.0)] {
        let verticals: Vec<_> = corners
            .iter()
            .map(|&(x, y)| {
                edge_where(&t, body, |a, b| {
                    [a, b].iter().all(|p| (p.x() - x).hypot(p.y() - y) < 1e-7)
                })
            })
            .collect();
        body = fillet_cascade(&mut t, body, &verticals, radius)
            .unwrap()
            .solid;
    }
    assert!(validate_solid(&t, body).unwrap().is_valid());
    let top = |x: f64, y: f64| {
        edge_where(&t, body, |a, b| {
            [a, b]
                .iter()
                .all(|p| (p.y() - y).hypot(p.z() - 14.0) < 1e-7)
                && a.x().min(b.x()) < x
                && a.x().max(b.x()) > x
        })
    };
    let seed = top(30.0, 32.0);
    let rim = top(14.0, 12.0);
    let hole = top(46.0, 12.0);
    if spline_hole {
        use remus_math::nurbs::curve::NurbsCurve;
        use remus_topology::edge::EdgeCurve;

        let edge = t.edge(hole).unwrap();
        let a = t.vertex(edge.start()).unwrap().point();
        let b = t.vertex(edge.end()).unwrap().point();
        let curve = NurbsCurve::new(1, vec![0., 0., 1., 1.], vec![a, b], vec![1., 1.]).unwrap();
        let edge = t.edge_mut(hole).unwrap();
        edge.set_curve(EdgeCurve::NurbsCurve(curve));
        edge.set_trim(Some((0., 1.)));
        assert!(validate_solid(&t, body).unwrap().is_valid());
    }
    let adj = t.build_adjacency(body).unwrap();
    let pair = adj.faces_for_edge(rim);
    assert_eq!(pair.len(), 2);
    assert!(
        pair.iter()
            .all(|face| adj.faces_for_edge(hole).contains(face))
    );
    let chain =
        remus_blend::g1_chain::expand_g1_chain(&t, body, &[seed], Tolerance::new()).unwrap();
    assert!(chain.contains(&rim) && !chain.contains(&hole));

    let result = fillet_cascade(&mut t, body, &[seed], 2.0).unwrap();
    assert_eq!(result.succeeded, [seed]);
    assert!(validate_solid(&t, result.solid).unwrap().is_valid());
    let points = [14.0, 46.0].map(|x| Point3::new(x, 12.2, 13.8));
    assert_eq!(
        classify_points(&t, body, &points, 0.01, 1e-7).unwrap(),
        [Inside, Inside]
    );
    assert_eq!(
        classify_points(&t, result.solid, &points, 0.01, 1e-7).unwrap(),
        [Outside, Inside]
    );
}
