//! Closed-form oracles for [`split_cone_by_rulings`]: the sectors of plain
//! cone walls between rulings placed by hand.
//!
//! Every sector must be one closed chain of edges, its rim arcs sweep the
//! angle between its two rulings, its interior point lie on the cone in the
//! middle of that angle, and the sectors together sweep the whole face.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use super::*;
use remus_math::curves::Circle3D;
use remus_math::vec::Vec3;
use remus_topology::Topology;
use std::f64::consts::TAU;

const TOL: f64 = 1e-7;
const ABOVE: [(f64, f64); 2] = [(0.0, 10.0), (4.0, 10.0)];
const BELOW: [(f64, f64); 2] = [(0.0, -10.0), (-4.0, -10.0)];

/// A wall of `cone` over `span` of its angle, between the generator lengths
/// `near` (0 for a pointed wall) and `far`, its rims cut at the angles
/// `joints`. Below the apex the lengths are negative.
struct Wall {
    cone: ConicalSurface,
    span: (f64, f64),
    near: f64,
    far: f64,
    joints: Vec<f64>,
}

fn edge(curve_3d: EdgeCurve, trim: Option<(f64, f64)>, a: Point3, b: Point3) -> OrientedPCurveEdge {
    OrientedPCurveEdge {
        curve_3d,
        trim,
        pcurve: Curve2D::Line(Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap()),
        start_uv: Point2::new(0.0, 0.0),
        end_uv: Point2::new(0.0, 0.0),
        start_3d: a,
        end_3d: b,
        forward: true,
        source_edge_idx: None,
        pave_block_id: None,
        source_topo_edge: None,
    }
}

impl Wall {
    fn at(&self, u: f64, v: f64) -> Point3 {
        self.cone.evaluate(u, v)
    }

    /// The rim at `v` as arcs from joint to joint, against the cone's angle
    /// when `back`.
    fn rim(&self, v: f64, back: bool) -> Vec<OrientedPCurveEdge> {
        let mut stops = vec![self.span.0];
        stops.extend(&self.joints);
        stops.push(self.span.1);
        let (axis, turn) = if back {
            stops.reverse();
            (self.cone.axis() * -1.0, -1.0)
        } else {
            (self.cone.axis(), 1.0)
        };
        let centre = self.cone.apex() + self.cone.axis() * (v * self.cone.half_angle().sin());
        stops
            .windows(2)
            .map(|pair| {
                let (a, b) = (self.at(pair[0], v), self.at(pair[1], v));
                let radius = (a - centre).length();
                let circle = Circle3D::new_with_ref(centre, axis, radius, a - centre).unwrap();
                let trim = Some((0.0, turn * (pair[1] - pair[0])));
                edge(EdgeCurve::Circle(circle), trim, a, b)
            })
            .collect()
    }

    /// The outer wire, starting `skip` edges past the far rim's start.
    fn wire(&self, skip: usize) -> Vec<OrientedPCurveEdge> {
        let line = |a, b| edge(EdgeCurve::Line, None, a, b);
        let mut wire = self.rim(self.far, false);
        let (from, to) = self.span;
        wire.push(line(self.at(to, self.far), self.at(to, self.near)));
        if self.near != 0.0 {
            wire.extend(self.rim(self.near, true));
        }
        wire.push(line(self.at(from, self.near), self.at(from, self.far)));
        let count = wire.len();
        wire.rotate_left(skip % count);
        wire
    }

    /// The ruling at `u`, run inward when `inward`.
    fn section(&self, u: f64, inward: bool) -> SectionEdge {
        let (outer, inner) = (self.at(u, self.far), self.at(u, self.near));
        let (start, end) = if inward {
            (outer, inner)
        } else {
            (inner, outer)
        };
        let zero = Point2::new(0.0, 0.0);
        let pcurve = Curve2D::Line(Line2D::new(zero, Vec2::new(1.0, 0.0)).unwrap());
        SectionEdge {
            curve_3d: EdgeCurve::Line,
            trim: None,
            pcurve_a: pcurve.clone(),
            pcurve_b: pcurve,
            start,
            end,
            start_uv_a: None,
            end_uv_a: None,
            start_uv_b: None,
            end_uv_b: None,
            target_face: None,
            pave_block_id: None,
        }
    }

    fn split(&self, skip: usize, sections: &[SectionEdge]) -> Option<Vec<SplitSubFace>> {
        let face = remus_topology::test_utils::make_unit_square_face(&mut Topology::new());
        let surface = FaceSurface::Cone(self.cone.clone());
        split_cone_by_rulings(
            &surface,
            &self.wire(skip),
            sections,
            Rank::A,
            false,
            face,
            TOL,
        )
        .unwrap()
    }

    /// Split at the rulings `at` and hold every sector to its closed form.
    fn check(&self, label: &str, skip: usize, at: &[f64]) {
        let sections: Vec<_> = at
            .iter()
            .enumerate()
            .map(|(i, &u)| self.section(u, i % 2 == 0))
            .collect();
        let sectors = self
            .split(skip, &sections)
            .unwrap_or_else(|| panic!("{label}: declined"));
        // A full turn's seam bounds nothing between two rulings clear of it.
        let mut stops = at.to_vec();
        if at.len() > 1 && (self.span.1 - self.span.0 - TAU).abs() < 1e-9 {
            stops.push(TAU + at.iter().copied().fold(f64::INFINITY, f64::min));
        } else {
            stops.extend([self.span.0, self.span.1]);
        }
        stops.sort_by(f64::total_cmp);
        stops.dedup();
        assert_eq!(sectors.len() + 1, stops.len(), "{label}: sectors");
        let size = self.far;
        for (sector, pair) in sectors.iter().zip(stops.windows(2)) {
            let label = format!("{label}, sector {pair:?}");
            let wire = &sector.outer_wire;
            for (i, edge) in wire.iter().enumerate() {
                let next = &wire[(i + 1) % wire.len()];
                let gap = (edge.end_3d - next.start_3d).length();
                assert!(gap < 1e-9 * size, "{label}: gap {gap} after edge {i}");
                // Each edge's chart ends are where its ends lie on the cone.
                for (uv, p) in [(edge.start_uv, edge.start_3d), (edge.end_uv, edge.end_3d)] {
                    let off = (self.at(uv.x(), uv.y()) - p).length();
                    assert!(
                        off < 1e-9 * size,
                        "{label}: edge {i} is {off} off its chart"
                    );
                }
            }
            let swept: f64 = wire
                .iter()
                .filter(|e| (e.start_3d - self.cone.apex()).length() > 0.99 * size)
                .filter(|e| matches!(e.curve_3d, EdgeCurve::Circle(_)))
                .map(|e| e.end_uv.x() - e.start_uv.x())
                .sum();
            assert!(
                (swept - (pair[1] - pair[0])).abs() < 1e-9,
                "{label}: sweeps {swept}"
            );
            let inside = sector.precomputed_interior.unwrap();
            let (_, v) = self.cone.project_point(inside);
            let middle = self.at(f64::midpoint(pair[0], pair[1]), v);
            let off = (inside - middle).length();
            assert!(off < 1e-9 * size, "{label}: interior {off} off");
            let (low, high) = (self.near.min(self.far), self.near.max(self.far));
            assert!(low < v && v < high, "{label}: interior at {v}");
        }
    }
}

/// Whole and partial walls, pointed and cut off, between these generator
/// lengths, near the origin and away from it.
fn walls(bands: [(f64, f64); 2]) -> Vec<(String, Wall)> {
    let mut walls = Vec::new();
    let tilted = Vec3::new(0.6, 0.0, 0.8);
    for (apex, axis) in [
        (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)),
        (Point3::new(130.0, -70.0, 90.0), tilted),
    ] {
        for half_angle in [0.3, 1.2] {
            let cone = ConicalSurface::new(apex, axis, half_angle).unwrap();
            for (near, far) in bands {
                for span in [(0.0, TAU), (0.5, 0.5 + TAU), (1.0, 3.5), (5.0, 7.0)] {
                    let joints = vec![(span.1 - span.0).mul_add(0.55, span.0)];
                    let label = format!("{apex:?}, {half_angle}, {near} to {far}, {span:?}");
                    let cone = cone.clone();
                    let wall = Wall {
                        cone,
                        span,
                        near,
                        far,
                        joints,
                    };
                    walls.push((label, wall));
                }
            }
        }
    }
    walls
}

#[test]
fn a_wall_falls_into_the_sectors_between_its_rulings() {
    for (label, wall) in walls(ABOVE) {
        let (from, to) = wall.span;
        let at = |share: f64| (to - from).mul_add(share, from);
        for skip in [0, 1, 2, 3] {
            wall.check(&label, skip, &[at(0.3)]);
            // Out of order, one of them at the rim's own joint.
            wall.check(&label, skip, &[at(0.8), at(0.2), at(0.55)]);
        }
        // A ruling a hair beside the face's own.
        wall.check(&label, 0, &[1e-4_f64.mul_add(1.0, from)]);
    }
}

#[test]
fn a_ruling_on_the_faces_own_divides_nothing() {
    for (label, wall) in walls(ABOVE) {
        let (from, to) = wall.span;
        let middle = f64::midpoint(from, to);
        let sides = [wall.section(from, true), wall.section(to, false)];
        assert!(wall.split(0, &sides).is_none(), "{label}: the sides alone");
        let with = [
            wall.section(from, true),
            wall.section(middle, true),
            wall.section(middle, false),
        ];
        assert_eq!(wall.split(0, &with).unwrap().len(), 2, "{label}");
        // On a full turn's seam it bounds the sectors either side of it.
        let span = to - from;
        let three = [0.0, 0.3, 0.7].map(|share| wall.section(span.mul_add(share, from), true));
        assert_eq!(wall.split(0, &three).unwrap().len(), 3, "{label}");
    }
}

/// Anything but whole rulings of a plain wall is left to the other splitters.
#[test]
fn other_layouts_are_declined() {
    for (label, wall) in walls(ABOVE) {
        let middle = f64::midpoint(wall.span.0, wall.span.1);
        let whole = wall.section(middle, true);
        // Short of the far rim, short of the near end, off the cone, and a
        // chord between two points of the far rim.
        let short = wall.at(middle, 0.9 * wall.far);
        let mut outer = whole.clone();
        outer.start = short;
        let mut inner = whole.clone();
        inner.end = wall.at(middle, 0.3f64.mul_add(wall.far - wall.near, wall.near));
        let mut off = whole.clone();
        off.end = off.end + wall.cone.axis() * 1e-3;
        let mut chord = whole.clone();
        chord.end = wall.at(middle + 0.2, wall.far);
        for section in [outer, inner, off, chord] {
            let sections = [whole.clone(), section];
            assert!(wall.split(0, &sections).is_none(), "{label}");
        }
        assert!(wall.split(0, &[]).is_none(), "{label}: no section");

        // A rim that is no parallel of the cone.
        let mut wire = wall.wire(0);
        wire[0].curve_3d = EdgeCurve::Line;
        let face = remus_topology::test_utils::make_unit_square_face(&mut Topology::new());
        let surface = FaceSurface::Cone(wall.cone.clone());
        let split =
            split_cone_by_rulings(&surface, &wire, &[whole], Rank::A, false, face, TOL).unwrap();
        assert!(split.is_none(), "{label}: a chord for a rim");
    }
    for (label, wall) in walls(BELOW) {
        let whole = wall.section(f64::midpoint(wall.span.0, wall.span.1), true);
        assert!(wall.split(0, &[whole]).is_none(), "{label}");
    }
}
