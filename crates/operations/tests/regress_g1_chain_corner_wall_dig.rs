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
        let turns = if wide > 0. { 2. } else { 4. };
        let extra = turns * turn_extra_volume(r, tight);
        let prism = prism + extra;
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

/// The profile turns through a quarter circle between two straight runs.
/// Removing its tight arc must not disconnect the run beyond the turn from
/// the picked one, or that run gets the profile radius instead of the pick's.
#[test]
fn reordered_round_preserves_both_runs_of_an_open_extruded_profile() {
    open_profile(false, false);
}

#[test]
fn reordered_round_preserves_runs_across_split_arc() {
    open_profile(true, false);
}

#[test]
fn reordered_round_preserves_runs_on_a_reflected_extrusion() {
    open_profile(false, true);
    open_profile(true, true);
}

fn open_profile(split: bool, reflected: bool) {
    use remus_math::curves::Circle3D;
    use remus_math::vec::Vec3;
    use remus_operations::classify::PointClassification::{Inside, Outside};
    use remus_operations::extrude::extrude_preserving_curves;
    use remus_topology::builder::{make_planar_face_from_wire, make_polygon_wire};
    use remus_topology::edge::EdgeCurve;

    let (w, d, h, rho, r) = (18., 16., 9., 0.75, 2.);
    let mut t = Topology::new();
    let mut points = [(0., 0.), (w - rho, 0.), (w, rho), (w, d), (0., d)]
        .map(|(x, y)| Point3::new(x, y, 0.))
        .to_vec();
    if split {
        let delta = rho * FRAC_PI_4.cos();
        points.insert(2, Point3::new(w - rho + delta, rho - delta, 0.));
    }
    let wire = make_polygon_wire(&mut t, &points, 1e-7).unwrap();
    let up = Vec3::new(0., 0., 1.);
    let circle = Circle3D::with_axes(
        Point3::new(w - rho, rho, 0.),
        up,
        rho,
        Vec3::new(1., 0., 0.),
        Vec3::new(0., 1., 0.),
    )
    .unwrap();
    let cuts: &[f64] = if split {
        &[-FRAC_PI_2, -FRAC_PI_4, 0.]
    } else {
        &[-FRAC_PI_2, 0.]
    };
    for (i, pair) in cuts.windows(2).enumerate() {
        let arc = t.wire(wire).unwrap().edges()[i + 1].edge();
        let edge = t.edge_mut(arc).unwrap();
        edge.set_curve(EdgeCurve::Circle(circle.clone()));
        edge.set_trim(Some((pair[0], pair[1])));
    }
    if split {
        // Put the seam of the cap wire between the two arcs.
        let mut rim = t.wire(wire).unwrap().clone();
        rim.edges_mut().rotate_left(2);
        t.replace_boundary_wire(wire, rim).unwrap();
    }
    let face = make_planar_face_from_wire(&mut t, wire).unwrap();
    let mut body = extrude_preserving_curves(&mut t, face, up, h).unwrap();
    if split {
        // A split between distinct faces on the same cylinder stops G1
        // expansion. Merge the walls while retaining both cap arcs.
        assert_eq!(
            remus_operations::heal::unify_faces(&mut t, body).unwrap(),
            1
        );
        // The sweep must stand on its own, without shared sketch edges.
        body = remus_operations::copy::copy_solid(&mut t, body).unwrap();
    }
    if reflected {
        // Reflect across the midplane. The profile and all probes stay
        // fixed in space while the traversal of every wire reverses.
        body = remus_operations::mirror::mirror(&mut t, body, Point3::new(0., 0., h / 2.), up)
            .unwrap();
    }
    for (front, top) in [(true, true), (false, true), (true, false), (false, false)] {
        let depth = |inset: f64| if top { h - inset } else { inset };
        let seed = edge_where(&t, body, |a, b| {
            [a, b].iter().all(|p| {
                let distance = if front { p.y() } else { p.x() - w };
                distance.hypot(p.z() - depth(0.)) < 1e-7
            })
        });
        let chain = remus_blend::g1_chain::expand_g1_chain(
            &t,
            body,
            &[seed],
            remus_math::tolerance::Tolerance::new(),
        )
        .unwrap();
        assert_eq!(chain.len(), if split { 4 } else { 3 });
        let result = fillet_cascade(&mut t, body, &[seed], r).unwrap();
        assert_eq!(result.succeeded, [seed]);
        assert!(validate_solid(&t, result.solid).unwrap().is_valid());

        // Below the band the original profile survives. The band adds
        // the inset rectangle, two quarter cylinders and the smooth turn.
        let base = (w * d - rho * rho * (1. - FRAC_PI_4)) * (h - r);
        let band = (w - r) * (d - r) * r
            + (w + d - 2. * r) * FRAC_PI_4 * r * r
            + PI * r.powi(3) / 6.
            + turn_extra_volume(r, rho);
        let volume = solid_volume(&t, result.solid, 0.001).unwrap();
        assert!(
            (volume - base - band).abs() < 1e-6,
            "got {volume}, expected {} diff {}",
            base + band,
            volume - base - band
        );

        // Both straight sections are quarter circles about the inset
        // lines. Bracket them radially, well clear of the corner patch.
        let mut probes = Vec::new();
        let mut expected = Vec::new();
        for i in 1..8 {
            let (sin, cos) = (f64::from(i) * FRAC_PI_2 / 8.).sin_cos();
            for (radius, side) in [(r - 1e-5, Inside), (r + 1e-5, Outside)] {
                let inset = r - radius * cos;
                let z = depth(r - radius * sin);
                probes.extend([
                    Point3::new(w / 2., inset, z),
                    Point3::new(w - inset, d / 2., z),
                ]);
                expected.extend([side, side]);
            }
        }
        // The other two cap edges do not belong to the chain.
        probes.extend([
            Point3::new(0.1, d / 2., depth(0.1)),
            Point3::new(w / 2., d - 0.1, depth(0.1)),
        ]);
        expected.extend([Inside, Inside]);
        assert_eq!(
            classify_points(&t, result.solid, &probes, 0.01, 1e-7).unwrap(),
            expected
        );
    }
}

/// A box's upright corner rounded `rho`, then its front top edge rounded
/// `r > rho`, with and without a loose copy of the top face in the arena:
/// the copy changes nothing, and the front edge's chain, run on over the
/// corner round's end onto the right top edge, takes `r` throughout.
#[test]
fn loose_cap_does_not_change_reordered_picked_edge() {
    picked_edge_with_loose_cap(false);
    picked_edge_with_loose_cap(true);
}

fn picked_edge_with_loose_cap(reflected: bool) {
    use remus_operations::classify::PointClassification::{Inside, Outside};
    let (w, d, h, rho, r) = (18., 16., 9., 0.75, 2.);
    let mut t = Topology::new();
    let block = make_box(&mut t, w, d, h).unwrap();
    let corner = edge_where(&t, block, |a, b| {
        [a, b].iter().all(|p| (p.x() - w).hypot(p.y()) < 1e-7)
    });
    let body = fillet_cascade(&mut t, block, &[corner], rho).unwrap().solid;
    let body = if reflected {
        remus_operations::mirror::mirror(
            &mut t,
            body,
            Point3::new(0., 0., h / 2.),
            remus_math::vec::Vec3::new(0., 0., 1.),
        )
        .unwrap()
    } else {
        body
    };
    let seed = edge_where(&t, body, |a, b| {
        [a, b].iter().all(|p| p.y().hypot(p.z() - h) < 1e-7)
    });
    let first = fillet_cascade(&mut t, body, &[seed], r).unwrap().solid;
    let cap = solid_faces(&t, body)
        .unwrap()
        .into_iter()
        .find(|&f| {
            t.face(f)
                .unwrap()
                .effective_plane_normal()
                .is_some_and(|n| n.z() > 0.99)
        })
        .unwrap();
    t.add_face(t.face(cap).unwrap().clone());
    let second = fillet_cascade(&mut t, body, &[seed], r).unwrap().solid;
    // The picked front edge's chain runs on over the corner round's end
    // onto the right top edge, so both take the larger radius, as on a body
    // whose corner round has no fillet history. The corner keeps its own.
    // On each run's diagonal the arc of radius `r` lies `(1 − 1/√2) r` in
    // along both faces: a tenth less is air, a tenth more material.
    let depth = |radius: f64| radius * (1. - std::f64::consts::FRAC_1_SQRT_2);
    let (outer, inner) = (0.9 * depth(r), 1.1 * depth(r));
    let (corner_outer, corner_inner) = (0.9 * depth(rho), 1.1 * depth(rho));
    let probes = [
        Point3::new(w / 2., outer, h - outer),
        Point3::new(w / 2., inner, h - inner),
        Point3::new(w - outer, d / 2., h - outer),
        Point3::new(w - inner, d / 2., h - inner),
        Point3::new(w - corner_outer, corner_outer, h / 4.),
        Point3::new(w - corner_inner, corner_inner, h / 4.),
    ];
    for rounded in [first, second] {
        assert!(validate_solid(&t, rounded).unwrap().is_valid());
        assert_eq!(
            classify_points(&t, rounded, &probes, 0.01, 1e-7).unwrap(),
            [Outside, Inside, Outside, Inside, Outside, Inside]
        );
    }
    assert!(
        (solid_volume(&t, first, 0.001).unwrap() - solid_volume(&t, second, 0.001).unwrap()).abs()
            < 1e-6
    );
}

/// The extra area over the ball at height z is the difference
/// between the two spandrels times 1 - (z/r)², integrated to r.
fn turn_extra_volume(r: f64, rho: f64) -> f64 {
    (1. - FRAC_PI_4) * (r * r - rho * rho) * (2. * r / 3.)
}

/// Along the bisector of a rounded wedge the corner section is an
/// ellipse. Its horizontal semiaxis reaches the old outline, farther
/// than the pivoting ball; its vertical semiaxis is the new radius.
/// At the foot the old ball and ledge instead turned through 90°.
#[test]
fn tight_turn_sections_have_their_ellipse_normals() {
    use remus_check::classify::solid_ray_distances;
    use remus_math::{curves::Circle3D, vec::Vec3};
    use remus_operations::classify::PointClassification::{Inside, Outside};
    use remus_operations::distance::solid_boundary_normals;
    use remus_operations::extrude::extrude_preserving_curves;
    use remus_topology::builder::{make_planar_face_from_wire, make_polygon_wire};
    use remus_topology::edge::EdgeCurve;

    for (angle, rho) in [(FRAC_PI_2, 0.3), (PI / 3., 0.89)] {
        let (w, h, r) = (10., 6., 1.);
        let mut t = Topology::new();
        let up = Vec3::new(0., 0., 1.);
        let side = Vec3::new(angle.cos(), angle.sin(), 0.);
        let inset = (angle / 2.).tan();
        let corner = Point3::new(w, 0., 0.);
        let points = [
            Point3::new(0., 0., 0.),
            Point3::new(w - rho * inset, 0., 0.),
            corner + side * (rho * inset),
            corner + side * 6.,
            Point3::new(0., (6. + w * angle.cos()) / angle.sin(), 0.),
        ];
        let wire = make_polygon_wire(&mut t, &points, 1e-7).unwrap();
        let arc = t.wire(wire).unwrap().edges()[1].edge();
        let circle = Circle3D::with_axes(
            Point3::new(w - rho * inset, rho, 0.),
            up,
            rho,
            Vec3::new(1., 0., 0.),
            Vec3::new(0., 1., 0.),
        )
        .unwrap();
        let edge = t.edge_mut(arc).unwrap();
        edge.set_curve(EdgeCurve::Circle(circle));
        edge.set_trim(Some((-FRAC_PI_2, angle - FRAC_PI_2)));
        let face = make_planar_face_from_wire(&mut t, wire).unwrap();
        let body = extrude_preserving_curves(&mut t, face, up, h).unwrap();
        let pick = edge_where(&t, body, |a, b| {
            [a, b].iter().all(|p| p.y().hypot(p.z() - h) < 1e-7)
        });
        let rounded = fillet_cascade(&mut t, body, &[pick], r).unwrap().solid;
        assert!(validate_solid(&t, rounded).unwrap().is_valid());
        assert!(welded_mesh_quality(&tessellate_solid(&t, rounded, 0.01).unwrap()).is_watertight());

        let center = Point3::new(w - r * inset, r, h - r);
        let radial = Vec3::new((angle / 2.).sin(), -(angle / 2.).cos(), 0.);
        let major = rho + (r - rho) / (angle / 2.).cos();
        let mut samples = vec![(center + radial * major - up * 1e-5, radial)];
        for theta in [1e-5_f64, 0.1, 0.5, 1.0, 1.5] {
            let (sin, cos) = theta.sin_cos();
            let p = center + radial * (major * cos) + up * (r * sin);
            let n = (radial * (r * cos) + up * (major * sin))
                .normalize()
                .unwrap();
            samples.push((p, n));
        }
        // Beside the arc the narrow flanks continue the cylinders.
        for along in [Vec3::new(1., 0., 0.), -side] {
            let out = if along.x() > 0. {
                Vec3::new(0., -1., 0.)
            } else {
                side.cross(up)
            };
            for theta in [0.1_f64, 1.52] {
                let (sin, cos) = theta.sin_cos();
                let n = out * cos + up * sin;
                samples.push((center + n * r + along * (0.4 * (r - rho) * inset * cos), n));
            }
        }
        // Bracket the analytic surface from both material sides,
        // including the sliver between the turn and the old ball.
        let probes = samples
            .iter()
            .flat_map(|&(p, n)| [p - n * 1e-4, p + n * 1e-4])
            .collect::<Vec<_>>();
        let sides = classify_points(&t, rounded, &probes, 0.01, 1e-7).unwrap();
        for (i, pair) in sides.chunks_exact(2).enumerate() {
            assert_eq!(
                pair,
                [Inside, Outside],
                "sample {:?} at turn {angle}",
                samples[i]
            );
        }
        let rays = samples
            .iter()
            .map(|&(p, n)| (p + n * r, -n))
            .collect::<Vec<_>>();
        let hits = solid_ray_distances(&t, rounded, &rays).unwrap();
        let mut feet = vec![];
        for (&(p, n), hits) in samples.iter().zip(hits) {
            assert!((hits[0] - r).abs() < 1e-9, "{hits:?} at {p:?}");
            feet.push(p + n * (r - hits[0]));
        }
        let normals = solid_boundary_normals(&t, &feet, rounded).unwrap();
        for ((p, n), got) in samples.into_iter().zip(normals) {
            assert!(
                (got.unwrap() - n).length() < 1e-9,
                "{got:?} vs {n:?} at {p:?}"
            );
        }

        // The collapsed side is a geometric claim about every pole.
        // Moving just its middle control must invalidate both trim proofs.
        let id = solid_faces(&t, rounded)
            .unwrap()
            .into_iter()
            .find(|&f| matches!(t.face(f).unwrap().surface(), FaceSurface::Nurbs(_)))
            .unwrap();
        let FaceSurface::Nurbs(s) = t.face(id).unwrap().surface() else {
            unreachable!()
        };
        let mut net = s.control_points().to_vec();
        net[1][2] = net[1][2] + up * 0.01;
        let changed = s.with_control_points(net).unwrap();
        t.face_mut(id)
            .unwrap()
            .set_surface(FaceSurface::Nurbs(changed));
        assert!(solid_boundary_normals(&t, &feet, rounded).is_err());
        assert!(solid_ray_distances(&t, rounded, &rays).is_err());
    }
}
