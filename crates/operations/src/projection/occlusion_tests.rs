#![allow(clippy::unwrap_used)]

use remus_math::compact_sort::CompactSort;
use remus_math::mat::Mat4;

use super::*;
use crate::boolean::{BooleanOp, boolean};
use crate::primitives::{make_box, make_cylinder};
use crate::tessellate::edge_sampling::sample_edge;
use crate::transform::transform_solid;

const DEFL: f64 = 0.02;
const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);
const X_AXIS: Vec3 = Vec3::new(1.0, 0.0, 0.0);

fn cylinder(topo: &mut Topology, radius: f64, height: f64, x: f64, y: f64, z: f64) -> SolidId {
    let solid = make_cylinder(topo, radius, height).unwrap();
    transform_solid(topo, solid, &Mat4::translation(x, y, z)).unwrap();
    solid
}

fn bore() -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let plate = make_box(&mut topo, 40.0, 40.0, 10.0).unwrap();
    let tool = cylinder(&mut topo, 2.0, 30.0, 20.0, 20.0, -10.0);
    let solid = boolean(&mut topo, BooleanOp::Cut, plate, tool).unwrap();
    (topo, solid)
}

#[test]
fn oblique_bore_hides_the_far_rim_and_both_rulings() {
    let (topo, solid) = bore();
    for direction in [Vec3::new(0.0, 1.0, -1.0), Vec3::new(-1.0, 1.0, -0.82)] {
        for direction in [direction, -direction] {
            let view = View::new(ORIGIN, direction, X_AXIS).unwrap();
            let top = if direction.z() < 0.0 { 10.0 } else { 0.0 };
            let out = project_edges(&topo, solid, ORIGIN, direction, X_AXIS, true, DEFL).unwrap();
            for (polylines, z) in [(&out.visible, top), (&out.hidden, 10.0 - top)] {
                let rims: Vec<_> = polylines
                    .iter()
                    .filter(|line| line.len() > 2 && line[0] == line[line.len() - 1])
                    .collect();
                assert_eq!(rims.len(), 1, "{direction:?}, expected rim at z={z}");
                let center = view.project(Point3::new(20.0, 20.0, z));
                assert!(rims[0].iter().all(|&p| (p - center).length() <= 2.0 + 1e-9));
            }
            let visible_only =
                project_edges(&topo, solid, ORIGIN, direction, X_AXIS, false, DEFL).unwrap();
            assert_eq!(out.visible, visible_only.visible);
            assert!(visible_only.hidden.is_empty());

            let out =
                project_silhouettes(&topo, solid, ORIGIN, direction, X_AXIS, true, DEFL).unwrap();
            assert!(out.visible.is_empty(), "{direction:?}");
            assert_eq!(out.hidden.len(), 2, "{direction:?}");
            let projected_height =
                (view.project(Point3::new(0.0, 0.0, 10.0)) - view.project(ORIGIN)).length();
            for line in out.hidden {
                assert!(
                    ((line[0] - line[line.len() - 1]).length() - projected_height).abs() < 1e-6
                );
            }
        }
    }
}

#[test]
fn shallower_view_splits_the_far_rim_at_the_opening() {
    let (topo, solid) = bore();
    let direction = Vec3::new(0.0, 0.2, -1.0);
    for direction in [direction, -direction] {
        let view = View::new(ORIGIN, direction, X_AXIS).unwrap();
        let near_z = if direction.z() < 0.0 { 10.0 } else { 0.0 };
        let far_z = 10.0 - near_z;
        let out = project_edges(&topo, solid, ORIGIN, direction, X_AXIS, true, DEFL).unwrap();
        let far_center = view.project(Point3::new(20.0, 20.0, far_z));
        let y_scale = view.y.y();
        let on_far_rim = |p: Point2| {
            let v = p - far_center;
            (v.x().hypot(v.y() / y_scale) - 2.0).abs() < 1e-8
        };
        let mut counts = [0; 2];
        for (hidden, polylines) in [(false, &out.visible), (true, &out.hidden)] {
            for line in polylines.iter().filter(|line| line.len() > 2) {
                for pair in line
                    .windows(2)
                    .filter(|p| on_far_rim(p[0]) && on_far_rim(p[1]))
                {
                    // Reconstruct the actual arc midpoint. The camera ray
                    // shifts two mm in y by the time it reaches the near cap.
                    let offset = (pair[0] - far_center) + (pair[1] - far_center);
                    let q = Vec3::new(offset.x(), offset.y() / y_scale, 0.0);
                    let q = q.normalize().unwrap() * 2.0;
                    let at_opening = q.x().hypot(q.y() - direction.y() * 10.0);
                    assert_eq!(hidden, at_opening > 2.0, "{direction:?}, {q:?}");
                    counts[usize::from(hidden)] += 1;
                }
            }
        }
        assert!(
            counts.iter().all(|&count| count > 0),
            "{direction:?}: {counts:?}"
        );
    }
}

#[test]
fn nearer_boss_occludes_the_far_boss_rulings() {
    let mut topo = Topology::new();
    let plate = make_box(&mut topo, 40.0, 40.0, 2.0).unwrap();
    let front = cylinder(&mut topo, 3.0, 9.0, 20.0, 10.0, 1.0);
    let back = cylinder(&mut topo, 3.0, 9.0, 21.0, 30.0, 1.0);
    let fused = boolean(&mut topo, BooleanOp::Fuse, plate, front).unwrap();
    let solid = boolean(&mut topo, BooleanOp::Fuse, fused, back).unwrap();
    let direction = Vec3::new(0.0, 1.0, 0.0);
    for (direction, hidden_x) in [(direction, 18.0), (-direction, 23.0)] {
        let out = project_silhouettes(&topo, solid, ORIGIN, direction, X_AXIS, true, DEFL).unwrap();
        assert_eq!(out.visible.len(), 3, "{direction:?}");
        assert_eq!(out.hidden.len(), 1, "{direction:?}");
        let line = &out.hidden[0];
        assert!(line.iter().all(|p| (p.x() - hidden_x).abs() < 1e-8));
        assert!(((line[0] - line[line.len() - 1]).length() - 8.0).abs() < 1e-6);
    }
}

#[test]
fn off_center_boss_hides_only_its_span_of_the_rear_plate_edge() {
    let mut topo = Topology::new();
    let plate = make_box(&mut topo, 40.0, 40.0, 2.0).unwrap();
    let boss = cylinder(&mut topo, 3.0, 29.0, 10.0, 20.0, 1.0);
    let solid = boolean(&mut topo, BooleanOp::Fuse, plate, boss).unwrap();

    for (direction, rear_y) in [
        (Vec3::new(0.0, 1.0, -1.0), 40.0),
        (Vec3::new(0.0, -1.0, -1.0), 0.0),
    ] {
        let view = View::new(ORIGIN, direction, X_AXIS).unwrap();
        let y = view.project(Point3::new(0.0, rear_y, 2.0)).y();
        for (body, expected_visible, expected_hidden) in [
            (plate, vec![(0.0, 40.0)], vec![]),
            (solid, vec![(0.0, 7.0), (13.0, 40.0)], vec![(7.0, 13.0)]),
        ] {
            let out = project_edges(&topo, body, ORIGIN, direction, X_AXIS, true, DEFL).unwrap();
            for (lines, expected) in [
                (&out.visible, expected_visible),
                (&out.hidden, expected_hidden),
            ] {
                let mut spans: Vec<_> = lines
                    .iter()
                    .filter(|line| line.iter().all(|p| (p.y() - y).abs() < 1e-8))
                    .map(|line| {
                        let (a, b) = (line[0].x(), line[line.len() - 1].x());
                        (a.min(b), a.max(b))
                    })
                    .collect();
                spans.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
                assert_eq!(spans.len(), expected.len(), "{direction:?}: {spans:?}");
                for ((a, b), (c, d)) in spans.into_iter().zip(expected) {
                    assert!((a - c).abs() < DEFL && (b - d).abs() < DEFL);
                }
            }
        }
    }
}

#[test]
fn visible_pipe_intersections_stay_visible() {
    use std::f64::consts::FRAC_PI_2;

    for op in [BooleanOp::Fuse, BooleanOp::Cut] {
        let mut topo = Topology::new();
        let pipe = make_cylinder(&mut topo, 10.0, 40.0).unwrap();
        transform_solid(
            &mut topo,
            pipe,
            &(Mat4::translation(-20.0, 0.0, 0.0) * Mat4::rotation_y(FRAC_PI_2)),
        )
        .unwrap();
        let start = if matches!(op, BooleanOp::Fuse) {
            8.0
        } else {
            -15.0
        };
        let tool = cylinder(&mut topo, 3.0, 30.0, 0.0, 0.0, start);
        let solid = boolean(&mut topo, op, pipe, tool).unwrap();

        for direction in [
            Vec3::new(0.0, 1.0, -1.0),
            Vec3::new(1.0, 1.0, -1.0),
            Vec3::new(0.3, 1.0, -0.2),
        ] {
            let view = View::new(ORIGIN, direction, X_AXIS).unwrap();
            let out = project_edges(&topo, solid, ORIGIN, direction, X_AXIS, true, DEFL).unwrap();
            let mut visible_count = 0;
            let mut missing = 0;
            for edge_id in remus_topology::explorer::solid_edges(&topo, solid).unwrap() {
                let edge = topo.edge(edge_id).unwrap();
                if !matches!(
                    edge.curve(),
                    EdgeCurve::NurbsCurve(_) | EdgeCurve::Ellipse(_)
                ) {
                    continue;
                }
                let samples = sample_edge(
                    &topo,
                    edge,
                    DEFL,
                    remus_math::chord::DEFAULT_ANGULAR_TOL,
                    false,
                )
                .unwrap();
                for pair in samples.windows(2) {
                    // At the upper intersection, a ray pointing radially
                    // outward from the shaft (and, for the fuse, from the
                    // vertical boss) stays outside those finite cylinders.
                    // Use margins to keep the oracle away from tangencies.
                    if !pair.iter().all(|p| {
                        p.z() > 9.0
                            && (p.y().hypot(p.z()) - 10.0).abs() < 1e-4
                            && (p.x().hypot(p.y()) - 3.0).abs() < 1e-4
                            && p.y() * direction.y() + p.z() * direction.z() < -0.1
                            && (!matches!(op, BooleanOp::Fuse)
                                || p.x() * direction.x() + p.y() * direction.y() < -0.1)
                    }) {
                        continue;
                    }
                    visible_count += 1;
                    let projected = [view.project(pair[0]), view.project(pair[1])];
                    if !out
                        .visible
                        .iter()
                        .any(|line| line.windows(2).any(|p| p == projected))
                    {
                        missing += 1;
                    }
                }
            }
            assert!(
                visible_count > 20,
                "{op:?}, {direction:?}: {visible_count} witnesses"
            );
            assert_eq!(
                missing, 0,
                "{op:?}, {direction:?}: {missing} / {visible_count} hidden"
            );
        }
    }
}

#[test]
fn straight_edge_transition_resolves_the_boss_cap_to_deflection() {
    let mut topo = Topology::new();
    let plate = make_box(&mut topo, 200.0, 200.0, 2.0).unwrap();
    let boss = cylinder(&mut topo, 40.0, 25.0, 100.0, 100.0, 1.0);
    let solid = boolean(&mut topo, BooleanOp::Fuse, plate, boss).unwrap();
    for (dy, rear_y) in [(1.0, 200.0), (-1.0, 0.0)] {
        let direction = Vec3::new(0.0, dy, -0.3);
        let view = View::new(ORIGIN, direction, X_AXIS).unwrap();
        let y = view.project(Point3::new(0.0, rear_y, 2.0)).y();
        let out = project_edges(&topo, solid, ORIGIN, direction, X_AXIS, true, DEFL).unwrap();
        let runs: Vec<_> = out
            .hidden
            .iter()
            .filter(|line| line.iter().all(|p| (p.y() - y).abs() < 1e-8))
            .collect();
        assert_eq!(runs.len(), 1);
        let (a, b) = (runs[0][0].x(), runs[0][1].x());
        // At z = 26 the ray has moved (26 - 2) / 0.3 = 80 in y.
        // At that cap the shadow ends at sqrt(40² - 20²) from the x centre.
        let half = 1_200.0_f64.sqrt();
        assert!(
            (a.min(b) - (100.0 - half)).abs() <= DEFL,
            "{direction:?}: {a}, {b}"
        );
        assert!(
            (a.max(b) - (100.0 + half)).abs() <= DEFL,
            "{direction:?}: {a}, {b}"
        );
    }
}

#[test]
fn curved_probe_points_follow_decreasing_ellipse_trim() {
    use remus_math::curves::Ellipse3D;
    use remus_topology::{edge::Edge, vertex::Vertex};

    let mut topo = Topology::new();
    let ellipse = Ellipse3D::new(ORIGIN, Vec3::new(0.0, 0.0, 1.0), 5.0, 2.0).unwrap();
    let (start, end) = (4.0, 1.0);
    let head = topo.add_vertex(Vertex::new(ellipse.evaluate(start), 1e-7));
    let tail = topo.add_vertex(Vertex::new(ellipse.evaluate(end), 1e-7));
    let mut edge = Edge::new(head, tail, EdgeCurve::Ellipse(ellipse.clone()));
    edge.set_trim(Some((start, end)));
    let (points, probes) = sample_curved_edge_with_midpoints(&topo, &edge, DEFL, 0.1).unwrap();
    assert_eq!(points, sample_edge(&topo, &edge, DEFL, 0.1, false).unwrap());
    let step = (end - start) / probes.len() as f64;
    for (i, point) in probes.into_iter().enumerate() {
        let expected = ellipse.evaluate(start + (i as f64 + 0.5) * step);
        assert!((point - expected).length() < 1e-10);
    }
}

#[test]
fn curved_probe_points_follow_reversed_and_seam_shifted_nurbs() {
    use remus_geometry::convert::curve_to_nurbs::circle_to_nurbs;
    use remus_math::curves::Circle3D;
    use remus_math::nurbs::curve::NurbsCurve;
    use remus_topology::{edge::Edge, vertex::Vertex};

    let mut topo = Topology::new();
    let open = NurbsCurve::new(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![
            ORIGIN,
            Point3::new(1.0, 2.0, 0.0),
            Point3::new(4.0, 0.0, 0.0),
        ],
        vec![1.0; 3],
    )
    .unwrap();
    let circle = Circle3D::new(ORIGIN, Vec3::new(0.0, 0.0, 1.0), 5.0).unwrap();
    let ring = circle_to_nurbs(&circle, 0.0, std::f64::consts::TAU).unwrap();
    let ring_domain = ring.domain();
    let seam = ring_domain.0 + 0.875 * (ring_domain.1 - ring_domain.0);
    let reversed = topo.add_vertex(Vertex::new(open.evaluate(1.0), 1e-7));
    let end = topo.add_vertex(Vertex::new(open.evaluate(0.0), 1e-7));
    let closed = topo.add_vertex(Vertex::new(ring.evaluate(seam), 1e-7));
    let rings = [
        (open, reversed, end, 1.0, -1.0),
        (ring, closed, closed, seam, ring_domain.1 - ring_domain.0),
    ];
    for (curve, start, finish, initial, span) in rings {
        let (lo, hi) = curve.domain();
        let mut edge = Edge::new(start, finish, EdgeCurve::NurbsCurve(curve.clone()));
        edge.set_trim(Some((lo, hi)));
        let (points, probes) = sample_curved_edge_with_midpoints(&topo, &edge, DEFL, 0.1).unwrap();
        assert_eq!(points, sample_edge(&topo, &edge, DEFL, 0.1, false).unwrap());
        let step = span / probes.len() as f64;
        for (i, point) in probes.into_iter().enumerate() {
            let t = initial + (i as f64 + 0.5) * step;
            let t = if start == finish {
                lo + (t - lo).rem_euclid(hi - lo)
            } else {
                t
            };
            assert!(
                (point - curve.evaluate(t)).length() < 1e-8,
                "midpoint {i}, t={t}"
            );
        }
    }
}

#[test]
fn near_axial_views_keep_the_tilted_cylinder_rim_visible() {
    let mut hidden_counts = Vec::new();
    for slope in [0.5, 0.2] {
        let mut topo = Topology::new();
        let cylinder = make_cylinder(&mut topo, 10.0, 40.0).unwrap();
        let solid = crate::split::split(
            &mut topo,
            cylinder,
            Point3::new(0.0, 0.0, 20.0),
            Vec3::new(0.0, -slope, 1.0),
        )
        .unwrap()
        .negative;
        let volume = crate::measure::solid_volume(&topo, solid, DEFL).unwrap();
        assert!(
            (volume - 2000.0 * std::f64::consts::PI).abs() < 1e-5,
            "{volume}"
        );
        if slope > 0.3 {
            use remus_check::classify::{ClassifyOptions, PointClassification, PreparedSolid};

            let y: f64 = -3.357_05;
            let x = (100.0 - y * y).sqrt();
            let rim = Point3::new(x, y, 20.0 + slope * y);
            let camera = -Vec3::new(0.05, 0.02, -1.0).normalize().unwrap();
            let above = rim + camera * 0.003_77;
            let cap_z = 20.0 + slope * above.y();
            let below = Point3::new(above.x(), above.y(), 2.0 * cap_z - above.z());
            assert!(above.x().hypot(above.y()) < 10.0 && above.z() - cap_z > 0.0037);
            let classifier = PreparedSolid::prepare(&topo, solid).unwrap();
            let options = ClassifyOptions {
                tolerance: 1e-7,
                ..ClassifyOptions::default()
            };
            assert_eq!(
                classifier.classify_point(above, &options).unwrap(),
                PointClassification::Outside
            );
            assert_eq!(
                classifier.classify_point(below, &options).unwrap(),
                PointClassification::Inside
            );
        }
        let edges: Vec<_> = remus_topology::explorer::solid_edges(&topo, solid)
            .unwrap()
            .into_iter()
            .map(|id| topo.edge(id).unwrap())
            .collect();
        let rims: Vec<_> = edges
            .iter()
            .copied()
            .filter(|edge| matches!(edge.curve(), EdgeCurve::Ellipse(_)))
            .collect();
        assert_eq!(rims.len(), 2);
        let bottom = edges
            .into_iter()
            .find(|edge| matches!(edge.curve(), EdgeCurve::Circle(_)))
            .unwrap();
        let bottom = sample_edge(
            &topo,
            bottom,
            DEFL,
            remus_math::chord::DEFAULT_ANGULAR_TOL,
            false,
        )
        .unwrap();
        for direction in [
            Vec3::new(0.01, 0.0, -1.0),
            Vec3::new(0.02, 0.01, -1.0),
            Vec3::new(0.05, 0.02, -1.0),
            Vec3::new(0.0, 0.1, -1.0),
        ] {
            // The camera ray leaves the cap half-space immediately, so
            // the entire analytic ellipse is visible.
            assert!(direction.z() - slope * direction.y() < 0.0);
            let view = View::new(ORIGIN, direction, X_AXIS).unwrap();
            let drawing =
                project_edges(&topo, solid, ORIGIN, direction, X_AXIS, true, DEFL).unwrap();
            let mut hidden = 0;
            let mut segments = 0;
            for rim in &rims {
                let points = sample_edge(
                    &topo,
                    rim,
                    DEFL,
                    remus_math::chord::DEFAULT_ANGULAR_TOL,
                    false,
                )
                .unwrap();
                for pair in points.windows(2) {
                    assert!(pair.iter().all(|p| {
                        (p.x().hypot(p.y()) - 10.0).abs() < 1e-7
                            && (p.z() - 20.0 - slope * p.y()).abs() < 1e-7
                    }));
                    let expected = [view.project(pair[0]), view.project(pair[1])];
                    assert!(
                        drawing
                            .visible
                            .iter()
                            .chain(&drawing.hidden)
                            .any(|line| line.windows(2).any(|p| p == expected))
                    );
                    hidden += usize::from(
                        drawing
                            .hidden
                            .iter()
                            .any(|line| line.windows(2).any(|p| p == expected)),
                    );
                    segments += 1;
                }
            }
            let radial_reach = direction.x().hypot(direction.y()) * 3.5;
            let mut blocked_bottom = 0;
            for pair in bottom.windows(2).filter(|pair| {
                pair.iter()
                    .all(|p| p.x() * direction.x() + p.y() * direction.y() > radial_reach)
            }) {
                // These camera rays enter the cylinder above its bottom cap
                // and strictly inside the radius.
                let expected = [view.project(pair[0]), view.project(pair[1])];
                assert!(
                    drawing
                        .hidden
                        .iter()
                        .any(|line| line.windows(2).any(|p| p == expected))
                );
                blocked_bottom += 1;
            }
            assert!(blocked_bottom > 0);
            hidden_counts.push((slope, direction, hidden, segments));
        }
    }
    assert!(
        hidden_counts.iter().all(|record| record.2 == 0),
        "{hidden_counts:?}"
    );
}

fn tilted_cylinder(topo: &mut Topology, slope: f64, pose: Mat4) -> SolidId {
    let cylinder = make_cylinder(topo, 10.0, 40.0).unwrap();
    let solid = crate::split::split(
        topo,
        cylinder,
        Point3::new(0.0, 0.0, 20.0),
        Vec3::new(0.0, -slope, 1.0),
    )
    .unwrap()
    .negative;
    transform_solid(topo, solid, &pose).unwrap();
    solid
}

#[test]
fn moved_tilted_cylinder_rims_and_near_rim_points_follow_the_analytic_solid() {
    use remus_check::classify::{ClassifyOptions, PointClassification, PreparedSolid};

    let mut failures = Vec::new();
    let mut bad_points = 0;
    for (offset, rotation) in [
        (
            Mat4::translation(3000.0, -1000.0, 700.0),
            Mat4::rotation_z(0.7) * Mat4::rotation_x(0.4),
        ),
        (Mat4::translation(-2e5, 1e5, 3e4), Mat4::rotation_y(1.1)),
    ] {
        let pose = offset * rotation;
        let origin = pose.mul_point(ORIGIN);
        let inverse = pose.inverse().unwrap();
        let rotate = |d: Vec3| rotation.mul_point(Point3::new(d.x(), d.y(), d.z())) - ORIGIN;
        for slope in [0.5, 0.2] {
            let mut topo = Topology::new();
            let solid = tilted_cylinder(&mut topo, slope, pose);
            let classifier = PreparedSolid::prepare(&topo, solid).unwrap();
            let options = ClassifyOptions {
                tolerance: 1e-7,
                ..ClassifyOptions::default()
            };
            for i in 0..128 {
                let (s, c) = (f64::from(i) * std::f64::consts::TAU / 128.0).sin_cos();
                for radius in [9.999, 9.9995, 10.0005] {
                    let (x, y) = (radius * c, radius * s);
                    for dz in [-0.004, 0.004] {
                        let point = pose.mul_point(Point3::new(x, y, 20.0 + slope * y + dz));
                        let expected = if radius < 10.0 && dz < 0.0 {
                            PointClassification::Inside
                        } else {
                            PointClassification::Outside
                        };
                        bad_points += usize::from(
                            classifier.classify_point(point, &options).unwrap() != expected,
                        );
                    }
                }
            }

            let rims: Vec<_> = remus_topology::explorer::solid_edges(&topo, solid)
                .unwrap()
                .into_iter()
                .filter_map(|id| {
                    let edge = topo.edge(id).unwrap();
                    match edge.curve() {
                        EdgeCurve::Ellipse(_) => Some((true, edge)),
                        EdgeCurve::Circle(_) => Some((false, edge)),
                        EdgeCurve::Line
                        | EdgeCurve::NurbsCurve(_)
                        | EdgeCurve::Hyperbola(_)
                        | EdgeCurve::Parabola(_)
                        | EdgeCurve::PerpendicularCylinderSection(_) => None,
                    }
                })
                .collect();
            assert_eq!(rims.len(), 3);
            for d in [
                Vec3::new(0.01, 0.0, -1.0),
                Vec3::new(0.02, 0.01, -1.0),
                Vec3::new(0.05, 0.02, -1.0),
                Vec3::new(0.0, 0.1, -1.0),
                Vec3::new(0.02, -0.01, 1.0),
            ] {
                let x = rotate(X_AXIS);
                let dir = rotate(d);
                let view = View::new(origin, dir, x).unwrap();
                let drawing = project_edges(&topo, solid, origin, dir, x, true, DEFL).unwrap();
                let mut wrong = [0; 2];
                let mut checked = [0; 2];
                for &(upper, edge) in &rims {
                    let (samples, probes) = sample_curved_edge_with_midpoints(
                        &topo,
                        edge,
                        DEFL,
                        remus_math::chord::DEFAULT_ANGULAR_TOL,
                    )
                    .unwrap();
                    let into_cap = if upper { d.z() - slope * d.y() } else { -d.z() };
                    for (pair, probe) in samples.windows(2).zip(probes) {
                        let p = inverse.mul_point(probe);
                        assert!((p.x().hypot(p.y()) - 10.0).abs() < 1e-7);
                        assert!(
                            (p.z() - if upper { 20.0 + slope * p.y() } else { 0.0 }).abs() < 1e-7
                        );
                        // In the convex solid the viewing ray enters material
                        // iff it enters both support half-spaces at the rim.
                        let into_wall = p.x() * d.x() + p.y() * d.y();
                        if into_cap > 0.0 && into_wall.abs() < 1e-5 {
                            continue;
                        }
                        let expected_hidden = into_cap > 0.0 && into_wall > 0.0;
                        let target = [view.project(pair[0]), view.project(pair[1])];
                        let contains = |lines: &[Vec<Point2>]| {
                            lines
                                .iter()
                                .any(|line| line.windows(2).any(|p| p == target))
                        };
                        let hidden = contains(&drawing.hidden);
                        assert!(
                            hidden ^ contains(&drawing.visible),
                            "{origin:?}, {d:?}, {p:?}"
                        );
                        let index = usize::from(upper);
                        checked[index] += 1;
                        wrong[index] += usize::from(hidden != expected_hidden);
                    }
                }
                assert!(checked[0] >= 40 && checked[1] >= 120, "{checked:?}");
                if wrong != [0; 2] {
                    failures.push((origin, slope, d, wrong, checked));
                }
            }
        }
    }
    assert!(
        failures.is_empty() && bad_points == 0,
        "{failures:?}, misclassified points: {bad_points}"
    );
}

#[test]
fn tilted_cap_and_wall_share_the_fallback_when_band_qualification_declines() {
    use remus_check::classify::PreparedSolid;

    let slope = 0.5;
    let (sin, cos) = 0.123_f64.sin_cos();
    let x = 9.99999 * cos;
    let y = 9.99999 * sin;
    let crossing = Point3::new(x, y, 20.0 + slope * y);
    let direction = Vec3::new(cos, sin, -1.0).normalize().unwrap();
    for (translation, seam_error, expected) in [(3000.0, 0.0, 2), (1e8, 0.0, 2), (1e8, 1e-6, 0)] {
        let pose = Mat4::translation(translation, 0.0, 0.0);
        let mut topo = Topology::new();
        let solid = tilted_cylinder(&mut topo, slope, pose);
        if seam_error > 0.0 {
            let seam = remus_topology::explorer::solid_edges(&topo, solid)
                .unwrap()
                .into_iter()
                .find(|&id| matches!(topo.edge(id).unwrap().curve(), EdgeCurve::Line))
                .unwrap();
            let start = topo.edge(seam).unwrap().start();
            let point = topo.vertex(start).unwrap().point();
            let radial = point - Point3::new(translation, 0.0, point.z());
            topo.vertex_mut(start)
                .unwrap()
                .set_point(point + radial.normalize().unwrap() * seam_error);
        }
        let classifier = PreparedSolid::prepare(&topo, solid).unwrap();
        // The ray cuts the cap just inside the ellipse and then the wall
        // just below the cap. Both hits lie in the sagitta of the sampled rim.
        let origin = pose.mul_point(crossing - direction * 0.01);
        assert_eq!(
            classifier.count_ray_crossings(origin, direction).unwrap(),
            expected
        );
        assert_eq!(
            classifier
                .count_ray_crossings_unfiltered(origin, direction)
                .unwrap(),
            expected
        );
        let center = pose.mul_point(Point3::new(0.0, 0.0, 10.0));
        assert_eq!(
            classifier
                .count_ray_crossings(center, Vec3::new(0.0, 0.0, 1.0))
                .unwrap(),
            1
        );
    }
}

#[test]
fn rounded_plate_with_tilted_bores_classifies_both_sides_of_the_rims() {
    use remus_check::classify::{
        ClassificationCache, ClassifyOptions, PointClassification, PreparedSolid, classify_point,
    };
    use remus_topology::face::FaceSurface;

    let (sin, cos) = 0.4_f64.sin_cos();
    let options = ClassifyOptions {
        tolerance: 1e-7,
        ..ClassifyOptions::default()
    };
    let mut counts = Vec::new();
    for (pose, holes) in [
        (Mat4::translation(0.0, 0.0, 0.0), &[(20.0, 20.0)][..]),
        (
            Mat4::translation(3000.0, -1000.0, 700.0)
                * Mat4::rotation_z(0.7)
                * Mat4::rotation_x(0.4),
            &[(20.0, 20.0), (8.0, 26.0)],
        ),
    ] {
        let mut topo = Topology::new();
        let block = make_box(&mut topo, 40.0, 40.0, 10.0).unwrap();
        let end = cylinder(&mut topo, 20.0, 10.0, 40.0, 20.0, 0.0);
        let mut plate = boolean(&mut topo, BooleanOp::Fuse, block, end).unwrap();
        for &(cx, cy) in holes {
            let bore = make_cylinder(&mut topo, 3.0, 40.0).unwrap();
            let drill = Mat4::translation(cx, cy, -10.0) * Mat4::rotation_x(0.4);
            transform_solid(&mut topo, bore, &drill).unwrap();
            plate = boolean(&mut topo, BooleanOp::Cut, plate, bore).unwrap();
        }
        crate::heal::unify_faces(&mut topo, plate).unwrap();
        let faces = remus_topology::explorer::solid_faces(&topo, plate).unwrap();
        let mut caps = 0;
        for face in faces {
            let face = topo.face(face).unwrap();
            if !matches!(face.surface(), FaceSurface::Plane { .. })
                || face.inner_wires().len() != holes.len()
            {
                continue;
            }
            let outline = topo.wire(face.outer_wire()).unwrap();
            assert!(
                outline
                    .edges()
                    .iter()
                    .any(|e| matches!(topo.edge(e.edge()).unwrap().curve(), EdgeCurve::Circle(_)))
            );
            assert!(
                outline
                    .edges()
                    .iter()
                    .any(|e| matches!(topo.edge(e.edge()).unwrap().curve(), EdgeCurve::Line))
            );
            for &hole in face.inner_wires() {
                assert!(topo.wire(hole).unwrap().edges().iter().all(|e| matches!(
                    topo.edge(e.edge()).unwrap().curve(),
                    EdgeCurve::Ellipse(_)
                )));
            }
            caps += 1;
        }
        assert_eq!(
            caps, 2,
            "expected two planar annuli with elliptical holes, pose {pose:?}"
        );
        transform_solid(&mut topo, plate, &pose).unwrap();
        let prepared = PreparedSolid::prepare(&topo, plate).unwrap();
        let mut cache = ClassificationCache::new();
        if holes.len() == 1 {
            // This cap's in-plane ray meets a circular arc endpoint.
            // The raw crossing must abstain as a whole.
            let origin = Point3::new(40.0, 20.0, 11.0);
            let direction = Vec3::new(0.0, 0.0, -1.0);
            for result in [
                prepared.count_ray_crossings(origin, direction),
                prepared.count_ray_crossings_unfiltered(origin, direction),
            ] {
                assert!(
                    matches!(
                        result,
                        Err(remus_check::CheckError::ClassificationFailed(_))
                    ),
                    "{result:?}"
                );
            }
        }
        let mut wrong = 0;
        for &(cx, cy) in holes {
            for azimuth in 0..256 {
                let (s, c) = (f64::from(azimuth) * std::f64::consts::TAU / 256.0).sin_cos();
                for radius in [2.999, 2.9995, 3.0005, 3.001] {
                    for z in [-0.004, 0.004, 9.996, 10.004] {
                        let x = cx + radius * c;
                        let y = cy + (radius * s - (z + 10.0) * sin) / cos;
                        let point = pose.mul_point(Point3::new(x, y, z));
                        let expected = if radius > 3.0 && (0.0..10.0).contains(&z) {
                            PointClassification::Inside
                        } else {
                            PointClassification::Outside
                        };
                        let actual = prepared.classify_point(point, &options).unwrap();
                        wrong += usize::from(actual != expected);
                        if azimuth % 32 == 0 {
                            assert_eq!(
                                classify_point(&topo, plate, point, &options).unwrap(),
                                actual
                            );
                            assert_eq!(
                                cache.classify_point(&topo, plate, point, &options).unwrap(),
                                actual
                            );
                        }
                    }
                }
            }
        }
        // The rounded end contributes material past the box. Its tangent
        // line extends outside the plate beyond the circular outline.
        for (x, y, expected) in [
            (59.0, 20.0, PointClassification::Inside),
            (59.0, 29.0, PointClassification::Outside),
            (60.01, 20.0, PointClassification::Outside),
        ] {
            let point = pose.mul_point(Point3::new(x, y, 5.0));
            assert_eq!(prepared.classify_point(point, &options).unwrap(), expected);
            assert_eq!(
                classify_point(&topo, plate, point, &options).unwrap(),
                expected
            );
            assert_eq!(
                cache.classify_point(&topo, plate, point, &options).unwrap(),
                expected
            );
        }
        counts.push(wrong);
    }
    assert_eq!(counts, [0, 0]);
}

#[test]
fn far_translated_tilted_cylinder_preserves_rim_classification_and_real_crossings() {
    use remus_check::classify::{
        ClassificationCache, ClassifyOptions, PointClassification, PreparedSolid, classify_point,
    };

    let pose = Mat4::translation(1e8, 0.0, 0.0);
    let options = ClassifyOptions {
        tolerance: 1e-7,
        ..ClassifyOptions::default()
    };
    let mut counts = Vec::new();
    for slope in [0.5, 0.2] {
        let mut topo = Topology::new();
        let solid = tilted_cylinder(&mut topo, slope, pose);
        let prepared = PreparedSolid::prepare(&topo, solid).unwrap();
        let mut cache = ClassificationCache::new();
        let mut wrong = 0;
        for azimuth in 0..256 {
            let (s, c) = (f64::from(azimuth) * std::f64::consts::TAU / 256.0).sin_cos();
            for radius in [9.999, 9.9995, 10.0005] {
                let (x, y) = (radius * c, radius * s);
                for dz in [-0.004, 0.004] {
                    let point = pose.mul_point(Point3::new(x, y, 20.0 + slope * y + dz));
                    let expected = if radius < 10.0 && dz < 0.0 {
                        PointClassification::Inside
                    } else {
                        PointClassification::Outside
                    };
                    let actual = prepared.classify_point(point, &options).unwrap();
                    wrong += usize::from(actual != expected);
                    if azimuth % 32 == 0 {
                        assert_eq!(
                            classify_point(&topo, solid, point, &options).unwrap(),
                            actual
                        );
                        assert_eq!(
                            cache.classify_point(&topo, solid, point, &options).unwrap(),
                            actual
                        );
                    }
                }
            }
        }
        let mut crossings = Vec::new();
        // The ray enters the cap and leaves through the cylindrical wall
        // just inside the sagitta of the sampled rim.
        for (s, c) in [0.123_f64.sin_cos(), 1.437_f64.sin_cos()] {
            let (x, y) = (9.99999 * c, 9.99999 * s);
            let hit = Point3::new(x, y, 20.0 + slope * y);
            let direction = Vec3::new(c, s, -1.0).normalize().unwrap();
            for direction in [direction, -direction] {
                let origin = pose.mul_point(hit - direction * 0.01);
                let count = prepared.count_ray_crossings(origin, direction).unwrap();
                assert_eq!(
                    prepared
                        .count_ray_crossings_unfiltered(origin, direction)
                        .unwrap(),
                    count
                );
                crossings.push(count);
            }
        }
        counts.push((wrong, crossings));
    }
    assert_eq!(counts, [(0, vec![2; 4]), (0, vec![2; 4])]);
}
