//! `grow_solid` on right prisms: outlines of lines and arcs, with creases,
//! rounds and holes, the holes narrowing or closing.
//!
//! Volumes are held to a closed form written from the outline's own numbers.
//! A slice of the growth, `s` past a cap, is the outline grown by
//! `r = √(d² − s²)` in its plane, whose area is `A + L r + K r²`.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

mod grow_support;

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use grow_support::{
    Oracle, Side, assert_close, assert_refused, check_growth, region_distance, volume, wire,
};
use remus_math::mat::Mat4;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::surfaces::CylindricalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_operations::{extrude, offset_v2, transform};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::{solid_edges, solid_faces, solid_vertices};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;

/// A prism and the numbers its growth's volume is made of.
#[derive(Clone, Debug)]
struct Prism {
    loops: Vec<Vec<Side>>,
    height: f64,
    /// Area and perimeter of the outline without the holes that close.
    area: f64,
    length: f64,
    /// Half the outline's turn: `t / 2` for an arc or convex corner of turn
    /// `t` (negative for a concave arc), `−tan(t / 2)` for a crease.
    turning: f64,
    /// Radii of the holes that close.
    closed: Vec<f64>,
}

impl Prism {
    fn scaled(&self, k: f64) -> Self {
        Self {
            loops: self
                .loops
                .iter()
                .map(|l| l.iter().map(|s| s.scaled(k)).collect())
                .collect(),
            height: self.height * k,
            area: self.area * k * k,
            length: self.length * k,
            turning: self.turning,
            closed: self.closed.iter().map(|r| r * k).collect(),
        }
    }

    fn solid(&self, topo: &mut Topology, placement: &Mat4) -> SolidId {
        let lift = |p: [f64; 2]| Point3::new(p[0], p[1], 0.0);
        let up = Vec3::new(0.0, 0.0, 1.0);
        let wires: Vec<_> = self
            .loops
            .iter()
            .map(|sides| wire(topo, sides, &lift, up))
            .collect();
        let surface = FaceSurface::Plane { normal: up, d: 0.0 };
        let face = topo.add_face(Face::new(wires[0], wires[1..].to_vec(), surface));
        let solid = extrude::extrude(topo, face, up, self.height).unwrap();
        transform::transform_solid(topo, solid, placement).unwrap();
        solid
    }

    fn grown_volume(&self, d: f64) -> f64 {
        let (a, l, k) = (self.area, self.length, self.turning);
        let mut v = (a + l * d + k * d * d) * self.height
            + 2.0 * d * (a + l * PI * d / 4.0 + k * 2.0 / 3.0 * d * d);
        for &r in &self.closed {
            // Over each cap a closed hole leaves the points of its disc more
            // than d from the rim: ∫ 2πx (d − √(d² − (r − x)²)) dx.
            let c = (d * d - r * r).sqrt();
            let over = r / 2.0 * (r * c + d * d * (r / d).asin()) - (d.powi(3) - c.powi(3)) / 3.0;
            v -= 2.0 * (PI * r * r * d - TAU * over);
        }
        v
    }

    fn distance(&self, p: Point3) -> f64 {
        let sides: Vec<Side> = self.loops.iter().flatten().copied().collect();
        let past = (-p.z()).max(p.z() - self.height).max(0.0);
        region_distance(&sides, [p.x(), p.y()]).hypot(past)
    }

    fn check_at(&self, d: f64, placement: &Mat4) -> (Topology, SolidId) {
        let mut topo = Topology::new();
        let source = self.solid(&mut topo, placement);
        let mut low = Point3::new(f64::INFINITY, f64::INFINITY, 0.0);
        let mut high = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, self.height);
        for side in self.loops.iter().flatten() {
            for i in 0..=16 {
                let [x, y] = side.at(f64::from(i) / 16.0);
                low = Point3::new(low.x().min(x), low.y().min(y), 0.0);
                high = Point3::new(high.x().max(x), high.y().max(y), self.height);
            }
        }
        let distance = |p: Point3| self.distance(p);
        let oracle = Oracle {
            distance: &distance,
            low,
            high,
            placement: *placement,
        };
        let expected = (self.grown_volume(d), 1e-9);
        let grown = check_growth(&mut topo, source, d, &oracle, expected);
        (topo, grown)
    }

    fn check(&self, d: f64) -> (Topology, SolidId) {
        self.check_at(d, &Mat4::identity())
    }

    fn refuses(&self, d: f64) -> String {
        let mut topo = Topology::new();
        let source = self.solid(&mut topo, &Mat4::identity());
        assert_refused(&mut topo, source, d)
    }
}

fn polygon(points: &[[f64; 2]]) -> Vec<Side> {
    (0..points.len())
        .map(|i| Side::Line(points[i], points[(i + 1) % points.len()]))
        .collect()
}

fn circle_hole(c: [f64; 2], r: f64) -> Vec<Side> {
    vec![Side::Arc(c, r, 0.0, -TAU)]
}

/// An `a × b` L with arms `p` and `q` wide.
fn ell(a: f64, b: f64, p: f64, q: f64, height: f64) -> Prism {
    Prism {
        loops: vec![polygon(&[
            [0.0, 0.0],
            [a, 0.0],
            [a, q],
            [p, q],
            [p, b],
            [0.0, b],
        ])],
        height,
        area: a * q + p * (b - q),
        length: 2.0 * (a + b),
        turning: 5.0 * PI / 4.0 - 1.0,
        closed: vec![],
    }
}

/// An `a × b` rectangle with corners rounded by `q` and round holes.
fn plate(a: f64, b: f64, q: f64, holes: &[([f64; 2], f64)], height: f64, d: f64) -> Prism {
    let outer = if q > 0.0 {
        vec![
            Side::Line([q, 0.0], [a - q, 0.0]),
            Side::Arc([a - q, q], q, -FRAC_PI_2, FRAC_PI_2),
            Side::Line([a, q], [a, b - q]),
            Side::Arc([a - q, b - q], q, 0.0, FRAC_PI_2),
            Side::Line([a - q, b], [q, b]),
            Side::Arc([q, b - q], q, FRAC_PI_2, FRAC_PI_2),
            Side::Line([0.0, b - q], [0.0, q]),
            Side::Arc([q, q], q, PI, FRAC_PI_2),
        ]
    } else {
        polygon(&[[0.0, 0.0], [a, 0.0], [a, b], [0.0, b]])
    };
    let mut out = Prism {
        loops: vec![outer],
        height,
        area: a * b - (4.0 - PI) * q * q,
        length: 2.0 * (a + b) - (8.0 - TAU) * q,
        turning: PI,
        closed: vec![],
    };
    for &(c, r) in holes {
        out.loops.push(circle_hole(c, r));
        if r < d {
            out.closed.push(r);
        } else {
            out.area -= PI * r * r;
            out.length += TAU * r;
            out.turning -= PI;
        }
    }
    out
}

/// Turned about a skew axis, then moved.
fn placed(offset: f64) -> Mat4 {
    Mat4::translation(offset, -0.7 * offset, 0.3 * offset)
        * Mat4::rotation_x(0.7)
        * Mat4::rotation_z(1.9)
}

#[test]
fn an_l_keeps_its_crease_and_rounds_the_rest() {
    let l = ell(6.0, 5.0, 2.0, 1.5, 3.0);
    for d in [0.05, 0.6, 2.4] {
        let (topo, grown) = l.check(d);
        // Six walls, twelve rim rounds, two caps; each of the five convex
        // corners a cylinder and two ball patches.
        let faces = remus_topology::explorer::solid_faces(&topo, grown).unwrap();
        assert_eq!(faces.len(), 6 + 12 + 2 + 15);
        for face in faces {
            assert!(!matches!(
                topo.face(face).unwrap().surface(),
                FaceSurface::Nurbs(_)
            ));
        }
    }
}

#[test]
fn growth_follows_scale_and_placement() {
    for k in [1e-2, 1e2] {
        ell(6.0, 5.0, 2.0, 1.5, 3.0).scaled(k).check(0.6 * k);
    }
    ell(6.0, 5.0, 2.0, 1.5, 3.0).check_at(0.6, &placed(1e4));
    let holes = [([2.0, 2.0], 0.5), ([6.0, 3.0], 1.4)];
    let p = plate(9.0, 6.0, 0.0, &holes, 2.0, 0.8);
    for k in [1e-2, 1e2] {
        p.scaled(k).check(0.8 * k);
    }
    p.check_at(0.8, &placed(1e4));
}

#[test]
fn round_holes_narrow_or_close() {
    let holes = [([2.0, 2.0], 0.6), ([5.0, 3.5], 1.5), ([8.0, 2.2], 0.9)];
    for (q, height, distances) in [
        (0.0, 2.0, [0.75, 1.6]),
        (1.2, 2.0, [0.4, 1.2]),
        (1.2, 0.3, [1.6, 4.0]),
    ] {
        for d in distances {
            plate(10.0, 6.0, q, &holes, height, d).check(d);
        }
    }
}

#[test]
fn a_hole_just_wider_or_narrower_than_the_growth() {
    for gap in [1e-2, 1e-3] {
        for d in [1.0 - gap, 1.0 + gap] {
            plate(8.0, 6.0, 0.0, &[([3.0, 3.0], 1.0)], 1.5, d).check(d);
        }
    }
    // Too near to tell the sliver of a bore, or of a pit's floor, from none.
    for d in [1.0 - 1e-6, 1.0, 1.0 + 1e-6] {
        plate(8.0, 6.0, 0.0, &[([3.0, 3.0], 1.0)], 1.5, d).refuses(d);
    }
}

#[test]
fn arcs_meeting_lines_at_corners() {
    // Half a disc: two corners between its flat and its round.
    for (r, d) in [(2.0, 0.5), (2.0, 3.0)] {
        let half = Prism {
            loops: vec![vec![
                Side::Line([-r, 0.0], [r, 0.0]),
                Side::Arc([0.0, 0.0], r, 0.0, PI),
            ]],
            height: 1.0,
            area: 0.5 * PI * r * r,
            length: (PI + 2.0) * r,
            turning: PI,
            closed: vec![],
        };
        half.check(d);
    }
    // A slotted plate: the slot's ends are concave and tangent to its sides.
    let (w, r) = (2.0, 1.0);
    let mut slotted = plate(9.0, 6.0, 0.0, &[], 2.0, 0.6);
    slotted.loops.push(vec![
        Side::Line([3.0 + w, 3.0 - r], [3.0, 3.0 - r]),
        Side::Arc([3.0, 3.0], r, -FRAC_PI_2, -PI),
        Side::Line([3.0, 3.0 + r], [3.0 + w, 3.0 + r]),
        Side::Arc([3.0 + w, 3.0], r, FRAC_PI_2, -PI),
    ]);
    slotted.area -= 2.0 * r * w + PI * r * r;
    slotted.length += 2.0 * w + TAU * r;
    slotted.turning -= PI;
    slotted.check(0.6);
}

#[test]
fn split_edges_and_seams_change_nothing() {
    let mut p = plate(8.0, 6.0, 0.0, &[([3.0, 3.0], 1.0)], 1.5, 0.7);
    p.loops[0] = polygon(&[
        [0.0, 0.0],
        [3.1, 0.0],
        [8.0, 0.0],
        [8.0, 6.0],
        [0.0, 6.0],
        [0.0, 2.0],
    ]);
    p.loops[1] = vec![
        Side::Arc([3.0, 3.0], 1.0, 0.4, -2.0),
        Side::Arc([3.0, 3.0], 1.0, -1.6, 2.0 - TAU),
    ];
    p.check(0.7);
    p.area += PI;
    p.length -= TAU;
    p.turning += PI;
    p.closed = vec![1.0];
    p.check(1.3);
}

#[test]
fn growths_that_use_up_an_edge_or_meet_themselves_refuse() {
    // The channel's walls meet over its floor.
    let channel = |gap: f64| Prism {
        loops: vec![polygon(&[
            [0.0, 0.0],
            [4.0 + gap, 0.0],
            [4.0 + gap, 4.0],
            [2.0 + gap, 4.0],
            [2.0 + gap, 1.0],
            [2.0, 1.0],
            [2.0, 4.0],
            [0.0, 4.0],
        ])],
        height: 2.0,
        area: (4.0 + gap) + 12.0,
        length: 2.0 * (8.0 + gap) + 6.0,
        turning: 6.0 * PI / 4.0 - 2.0,
        closed: vec![],
    };
    channel(1.0).check(0.49);
    for d in [0.5 - 1e-7, 0.5, 0.5 + 1e-7, 0.9] {
        channel(1.0).refuses(d);
    }
    // An arm shorter than the growth is swallowed at the crease.
    ell(2.5, 5.0, 2.0, 1.5, 3.0).refuses(0.6);
    // A step beside a round wall.
    let q = 1.0;
    let keyed = Prism {
        loops: vec![vec![
            Side::Line([-3.0, -2.0], [3.0, -2.0]),
            Side::Line([3.0, -2.0], [3.0, 0.0]),
            Side::Line([3.0, 0.0], [q, 0.0]),
            Side::Arc([0.0, 0.0], q, 0.0, PI),
            Side::Line([-q, 0.0], [-3.0, 0.0]),
            Side::Line([-3.0, 0.0], [-3.0, -2.0]),
        ]],
        height: 1.0,
        area: 12.0 + FRAC_PI_2,
        length: 14.0 + PI,
        turning: 0.0,
        closed: vec![],
    };
    keyed.refuses(0.3);
}

/// An outline drawn along a direction that leans 5e-11 is a right prism about
/// that direction as long as its caps, narrow, are level across it to
/// rounding. It grows about it: read upright, its far end was 5e-6 aside.
/// Where the caps are as wide as the prism is tall, it is no right prism.
#[test]
fn walls_that_lean_together_grow_along_their_lean() {
    let leaning = |topo: &mut Topology, p: &Prism| {
        let up = Vec3::new(0.0, 0.0, 1.0);
        let lift = |p: [f64; 2]| Point3::new(p[0], p[1], 0.0);
        let wire = wire(topo, &p.loops[0], &lift, up);
        let surface = FaceSurface::Plane { normal: up, d: 0.0 };
        let face = topo.add_face(Face::new(wire, vec![], surface));
        let along = Vec3::new(5e-11, 0.0, 1.0);
        extrude::extrude(topo, face, along, p.height).unwrap()
    };
    for height in [10.0, 1e3, 1e5] {
        let p = ell(6.0, 5.0, 2.0, 1.5, height);
        let mut topo = Topology::new();
        let source = leaning(&mut topo, &p);
        let grown = offset_v2::grow_solid(&mut topo, source, 0.6).unwrap();
        assert_close(volume(&topo, grown), p.grown_volume(0.6), 1e-9);
        // Each cap moved out by itself: its corners stand over the source's.
        for (z, aside) in [(-0.6, 0.0), (height + 0.6, 5e-11 * height)] {
            let corners: Vec<Point3> = solid_vertices(&topo, grown)
                .unwrap()
                .into_iter()
                .map(|v| topo.vertex(v).unwrap().point())
                .filter(|p| (p.z() - z).abs() < 1e-6)
                .collect();
            assert!(corners.len() >= 6, "{} corners at {z}", corners.len());
            for side in &p.loops[0] {
                let [x, y] = side.at(0.0);
                let off = corners
                    .iter()
                    .map(|c| (c.x() - x - aside).hypot(c.y() - y))
                    .fold(f64::INFINITY, f64::min);
                assert!(off < 1e-9, "({x}, {y}) at {z}: {off:e} aside");
            }
        }
    }
    let mut topo = Topology::new();
    let source = leaning(&mut topo, &ell(1e3, 1e3, 300.0, 200.0, 1e3));
    assert_refused(&mut topo, source, 0.6);
}

/// A cap that leans 5e-11 is level where it is narrow that way, however long
/// it is the other way or tall the prism, and is not over a length of 1e3.
#[test]
fn a_cap_is_level_or_not_over_its_own_extent() {
    for (p, grows) in [
        (ell(6.0, 1e3, 2.0, 1.5, 10.0), true),
        (ell(6.0, 5.0, 2.0, 1.5, 1e3), true),
        (ell(1e3, 6.0, 2.0, 1.5, 10.0), false),
    ] {
        for level in [0.0, p.height] {
            let mut topo = Topology::new();
            let source = p.solid(&mut topo, &Mat4::identity());
            let mut leaned = 0;
            for face in solid_faces(&topo, source).unwrap() {
                let FaceSurface::Plane { normal, d } = *topo.face(face).unwrap().surface() else {
                    continue;
                };
                if normal.z().abs() < 0.5 || (d * normal.z() - level).abs() > 1e-6 {
                    continue;
                }
                let normal = (normal + Vec3::new(5e-11, 0.0, 0.0)).normalize().unwrap();
                let surface = FaceSurface::Plane { normal, d };
                topo.face_mut(face).unwrap().set_surface(surface);
                leaned += 1;
            }
            assert_eq!(leaned, 1);
            if grows {
                let grown = offset_v2::grow_solid(&mut topo, source, 0.6).unwrap();
                assert_close(volume(&topo, grown), p.grown_volume(0.6), 1e-9);
            } else {
                assert_refused(&mut topo, source, 0.6);
            }
        }
    }
}

/// A stored carrier stands where its numbers put it, not where the edges on it
/// do: a cap that leans 5e-11 about the world's origin is 5e-8 off a rim 1000
/// along, however narrow the rim is there, and a wall or a round moved 2e-8
/// aside is off the outline. Each grows once it is back on its edges.
#[test]
fn a_carrier_off_its_edges_refuses() {
    let away = Mat4::translation(1e3, 0.0, 0.0);
    let p = plate(8.0, 6.0, 1.0, &[([3.0, 3.0], 1.0)], 1.5, 0.6);
    let expected = p.grown_volume(0.6);
    let grown = |change: &dyn Fn(&FaceSurface) -> Option<FaceSurface>| {
        let mut topo = Topology::new();
        let source = p.solid(&mut topo, &away);
        let mut changed = 0;
        for face in solid_faces(&topo, source).unwrap() {
            if let Some(surface) = change(topo.face(face).unwrap().surface()) {
                topo.face_mut(face).unwrap().set_surface(surface);
                changed += 1;
            }
        }
        assert_eq!(changed, 1);
        (topo, source)
    };
    let grows = |(mut topo, source): (Topology, SolidId)| {
        let grown = offset_v2::grow_solid(&mut topo, source, 0.6).unwrap();
        assert_close(volume(&topo, grown), expected, 1e-9);
    };
    let refuses = |(mut topo, source): (Topology, SolidId)| {
        assert_refused(&mut topo, source, 0.6);
    };
    let leaning = |level: f64, over: f64| {
        move |surface: &FaceSurface| {
            let FaceSurface::Plane { normal, d } = *surface else {
                return None;
            };
            if normal.z().abs() < 0.5 || (d * normal.z() - level).abs() > 1e-6 {
                return None;
            }
            let normal = (normal + Vec3::new(5e-11, 0.0, 0.0)).normalize().unwrap();
            let d = normal.x().mul_add(over, d);
            Some(FaceSurface::Plane { normal, d })
        }
    };
    for level in [0.0, 1.5] {
        refuses(grown(&leaning(level, 0.0)));
        grows(grown(&leaning(level, 1e3)));
    }
    let wall = |aside: f64| {
        move |surface: &FaceSurface| match *surface {
            FaceSurface::Plane { normal, d } if normal.y() < -0.5 => Some(FaceSurface::Plane {
                normal,
                d: d + aside,
            }),
            _ => None,
        }
    };
    refuses(grown(&wall(2e-8)));
    grows(grown(&wall(1e-9)));
    let hole = |aside: f64, wider: f64| {
        move |surface: &FaceSurface| match surface {
            FaceSurface::Cylinder(c) if (c.origin().x() - 1003.0).abs() < 1e-6 => {
                let at = c.origin() + Vec3::new(0.0, aside, 0.0);
                let c =
                    CylindricalSurface::with_ref_dir(at, c.axis(), c.radius() + wider, c.x_axis());
                Some(FaceSurface::Cylinder(c.unwrap()))
            }
            _ => None,
        }
    };
    // Square to the seam, where the rim's one vertex does not show it.
    refuses(grown(&hole(2e-8, 0.0)));
    refuses(grown(&hole(0.0, 2e-8)));
    grows(grown(&hole(1e-9, 1e-9)));
}

/// An L-shaped prism 3 high whose upper edge along `y = 0` is the spline
/// `curve` draws between the edge's own ends.
fn ell_with_upper_spline(
    topo: &mut Topology,
    placement: &Mat4,
    curve: &dyn Fn(Point3, Point3) -> NurbsCurve,
) -> SolidId {
    let source = ell(6.0, 5.0, 2.0, 1.5, 3.0).solid(topo, placement);
    let [near, far] = [0.0, 6.0].map(|x| placement.mul_point(Point3::new(x, 0.0, 3.0)));
    let id = solid_edges(topo, source)
        .unwrap()
        .into_iter()
        .find(|&id| {
            let edge = topo.edge(id).unwrap();
            let ends = [edge.start(), edge.end()].map(|v| topo.vertex(v).unwrap().point());
            let has = |p: Point3| ends.iter().any(|&q| (q - p).length() < 1e-6);
            has(near) && has(far)
        })
        .unwrap();
    let edge = topo.edge(id).unwrap();
    let [a, b] = [edge.start(), edge.end()].map(|v| topo.vertex(v).unwrap().point());
    let edge = topo.edge_mut(id).unwrap();
    edge.set_curve(EdgeCurve::NurbsCurve(curve(a, b)));
    edge.set_trim(Some((0.0, 1.0)));
    source
}

/// A cap's straight edge stored as a spline (a STEP file writes them so) is
/// the straight edge, whether its carrier ends there or runs on: here 1000 to
/// the side, over a cap that leans 5e-11, which is nothing over the prism.
#[test]
fn a_straight_spline_on_a_cap_changes_nothing() {
    let expected = ell(6.0, 5.0, 2.0, 1.5, 3.0).grown_volume(0.6);
    let up = Vec3::new(0.0, 0.0, 1.0);
    let turned = transform::rotation_degrees(up, 30.0, Point3::new(0.0, 0.0, 0.0)).unwrap()
        * Mat4::translation(20.0, -7.0, 3.0);
    let side = Vec3::new(600.0, 800.0, 0.0);
    let short = |a: Point3, b: Point3| {
        NurbsCurve::new(1, vec![0.0, 0.0, 1.0, 1.0], vec![a, b], vec![1.0; 2]).unwrap()
    };
    let long = |a: Point3, b: Point3| {
        let knots = vec![0.0, 0.0, 1.0, 2.0, 2.0];
        NurbsCurve::new(1, knots, vec![a, b, b + side], vec![1.0; 3]).unwrap()
    };
    let curves: [&dyn Fn(Point3, Point3) -> NurbsCurve; 2] = [&short, &long];
    for placement in [Mat4::identity(), turned] {
        for curve in curves {
            let mut topo = Topology::new();
            let source = ell_with_upper_spline(&mut topo, &placement, curve);
            let on = placement.mul_point(Point3::new(0.0, 0.0, 3.0));
            let mut leaned = 0;
            for face in solid_faces(&topo, source).unwrap() {
                let FaceSurface::Plane { normal, d } = *topo.face(face).unwrap().surface() else {
                    continue;
                };
                if normal.z().abs() < 0.5 || (d * normal.z() - on.z()).abs() > 1e-6 {
                    continue;
                }
                let normal = (normal + side * 5e-14).normalize().unwrap();
                let d = normal.dot(on - Point3::new(0.0, 0.0, 0.0));
                let surface = FaceSurface::Plane { normal, d };
                topo.face_mut(face).unwrap().set_surface(surface);
                leaned += 1;
            }
            assert_eq!(leaned, 1);
            let grown =
                offset_v2::grow_solid(&mut topo, source, 0.6).unwrap_or_else(|e| panic!("{e}"));
            assert_close(volume(&topo, grown), expected, 1e-9);
        }
    }
}

/// A spline that swings 0.29 to either side of its wall lies on the cap but
/// not on the wall, though its ends and its middle do.
#[test]
fn a_spline_that_leaves_its_wall_refuses() {
    for swing in [1.0, 1e-3, 1e-7] {
        let mut topo = Topology::new();
        let curve = |a: Point3, b: Point3| {
            let along = b - a;
            let across = Vec3::new(0.0, swing, 0.0);
            let points = vec![
                a,
                a + along * (1.0 / 3.0) - across,
                a + along * (2.0 / 3.0) + across,
                b,
            ];
            let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
            NurbsCurve::new(3, knots, points, vec![1.0; 4]).unwrap()
        };
        let source = ell_with_upper_spline(&mut topo, &Mat4::identity(), &curve);
        assert_refused(&mut topo, source, 0.6);
    }
}

/// The upper edge drawn the other way round, as a STEP file may store it.
fn turn_splines_round(topo: &mut Topology, solid: SolidId) {
    for id in solid_edges(topo, solid).unwrap() {
        let edge = topo.edge(id).unwrap();
        let EdgeCurve::NurbsCurve(curve) = edge.curve() else {
            continue;
        };
        let (low, high) = edge.trim().unwrap();
        let (degree, sum) = (curve.degree(), curve.domain().0 + curve.domain().1);
        let knots = curve.knots().iter().rev().map(|k| sum - k).collect();
        let points = curve.control_points().iter().rev().copied().collect();
        let weights = curve.weights().iter().rev().copied().collect();
        let turned = NurbsCurve::new(degree, knots, points, weights).unwrap();
        let edge = topo.edge_mut(id).unwrap();
        edge.set_curve(EdgeCurve::NurbsCurve(turned));
        edge.set_trim(Some((sum - low, sum - high)));
    }
}

/// A straight spline whose control points run past the edge's end, though the
/// curve runs from end to end without turning back, is the straight edge.
#[test]
fn a_straight_spline_with_poles_past_its_end_changes_nothing() {
    let expected = ell(6.0, 5.0, 2.0, 1.5, 3.0).grown_volume(0.6);
    let curve = |a: Point3, b: Point3| {
        let points = [0.0, 0.4, 1.1, 0.8, 1.0].map(|t| a + (b - a) * t).to_vec();
        let knots = [vec![0.0; 5], vec![1.0; 5]].concat();
        NurbsCurve::new(4, knots, points, vec![1.0; 5]).unwrap()
    };
    for turned in [false, true] {
        let mut topo = Topology::new();
        let source = ell_with_upper_spline(&mut topo, &Mat4::identity(), &curve);
        if turned {
            turn_splines_round(&mut topo, source);
        }
        let grown = offset_v2::grow_solid(&mut topo, source, 0.6).unwrap_or_else(|e| panic!("{e}"));
        assert_close(volume(&topo, grown), expected, 1e-9);
    }
}

/// A trim that starts a few roundings before a knot keeps what the spline
/// draws there: poles 1e27 out bend it 7e-5 off the wall.
#[test]
fn a_spline_that_leaves_its_wall_beside_a_knot_refuses() {
    let low = 1.0 - 5e-16;
    let curve = |a: Point3, b: Point3| {
        let high = 1e27;
        let back = -high * (1.0 - low) / (2.0 * low);
        let across = |by: f64| a + Vec3::new(0.0, by, 0.0);
        let points = vec![across(high), across(back), a, a + (b - a) * 0.5, b];
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0];
        NurbsCurve::new(2, knots, points, vec![1.0; 5]).unwrap()
    };
    for turned in [false, true] {
        let mut topo = Topology::new();
        let source = ell_with_upper_spline(&mut topo, &Mat4::identity(), &curve);
        for id in solid_edges(&topo, source).unwrap() {
            if matches!(topo.edge(id).unwrap().curve(), EdgeCurve::NurbsCurve(_)) {
                topo.edge_mut(id).unwrap().set_trim(Some((low, 2.0)));
            }
        }
        // The cap leans too little to matter over the prism, and enough over
        // 1e27 to need the edge read.
        for face in solid_faces(&topo, source).unwrap() {
            let FaceSurface::Plane { normal, d } = *topo.face(face).unwrap().surface() else {
                continue;
            };
            if normal.z() > 0.5 && (d - 3.0).abs() < 1e-6 {
                let normal = Vec3::new(0.0, 5e-11, 1.0);
                let surface = FaceSurface::Plane { normal, d };
                topo.face_mut(face).unwrap().set_surface(surface);
            }
        }
        if turned {
            turn_splines_round(&mut topo, source);
        }
        assert_refused(&mut topo, source, 0.6);
    }
}
