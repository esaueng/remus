#![allow(clippy::unwrap_used)]

use remus_math::compact_sort::CompactSort;
use remus_math::mat::Mat4;

use super::*;
use crate::boolean::{BooleanOp, boolean};
use crate::primitives::{make_box, make_cylinder};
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
