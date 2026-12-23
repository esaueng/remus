//! `grow_solid` on solids of revolution.
//!
//! The grown solid is the set of points within `d` of the body. Every check
//! is independent of the construction: membership and volume come from the
//! distance to the meridian section, computed point by point here, and the
//! volumes that have one are held to their closed form.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

mod grow_support;

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use grow_support::{Oracle, Side, assert_refused, check_growth, region_distance, volume, wire};
use remus_math::compact_sort::CompactSort;
use remus_math::curves::Circle3D;
use remus_math::mat::Mat4;
use remus_math::surfaces::{ConicalSurface, CylindricalSurface, ToroidalSurface};
use remus_math::vec::{Point3, Vec3};
use remus_operations::{offset_v2, primitives, revolve, transform};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::{face_edges, solid_faces};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;

/// A body of revolution about `z`. The section's sides run from the axis
/// back to it, or close.
#[derive(Clone, Debug)]
struct Body(Vec<Side>);

impl Body {
    /// Straight sides through these `(x, z)` points; a section that starts
    /// off the axis closes.
    fn polygon(points: &[[f64; 2]]) -> Self {
        let mut sides: Vec<_> = points.windows(2).map(|w| Side::Line(w[0], w[1])).collect();
        if points[0][0] > 0.0 {
            sides.push(Side::Line(points[points.len() - 1], points[0]));
        }
        Self(sides)
    }

    fn scaled(&self, k: f64) -> Self {
        Self(self.0.iter().map(|side| side.scaled(k)).collect())
    }

    /// The axis bounds nothing: a ray outward crosses only real sides.
    fn distance(&self, p: [f64; 2]) -> f64 {
        region_distance(&self.0, p)
    }

    /// `(largest x, lowest z, highest z)`.
    fn extent(&self) -> (f64, f64, f64) {
        let mut out = (0.0_f64, f64::INFINITY, f64::NEG_INFINITY);
        for side in &self.0 {
            for i in 0..=64 {
                let [x, z] = side.at(f64::from(i) / 64.0);
                out = (out.0.max(x), out.1.min(z), out.2.max(z));
            }
        }
        out
    }

    /// Volume within `d`, slice by slice across the axis, the slices split
    /// at every height where a side ends or a grown one can.
    fn grown_volume(&self, d: f64) -> f64 {
        let (x_max, lo, hi) = self.extent();
        let (lo, hi, x_max) = (lo - d, hi + d, x_max + 1.01 * d);
        let mut levels = vec![lo, hi];
        for side in &self.0 {
            let mut at = vec![side.at(0.0)[1], side.at(1.0)[1]];
            if let Side::Arc(c, r, ..) = *side {
                at.extend([c[1] - r, c[1] + r]);
            }
            levels.extend(at.iter().flat_map(|z| [z - d, *z, z + d]));
        }
        levels.retain(|z| (lo..=hi).contains(z));
        levels.compact_sort_by(f64::total_cmp);
        let steps = 60;
        let mut sum = 0.0;
        for pair in levels.windows(2) {
            let slices = (150.0 * (pair[1] - pair[0]) / (hi - lo)).ceil() as i32 + 24;
            for i in 0..slices {
                // Closer slices at both ends, where a round starts level.
                let t = PI * (f64::from(i) + 0.5) / f64::from(slices);
                let half = 0.5 * (pair[1] - pair[0]);
                let z = pair[0] + half * (1.0 - t.cos());
                // Weights that sum to the slab's height exactly.
                let dz = 2.0 * half * t.sin() * (0.5 * PI / f64::from(slices)).sin();
                let inside = |x: f64| self.distance([x, z]) < d;
                let mut before = inside(0.0);
                for j in 0..steps {
                    let (mut a, mut b) = (
                        x_max * f64::from(j) / f64::from(steps),
                        x_max * f64::from(j + 1) / f64::from(steps),
                    );
                    let after = inside(b);
                    if before != after {
                        for _ in 0..30 {
                            let m = 0.5 * (a + b);
                            if inside(m) == before {
                                a = m;
                            } else {
                                b = m;
                            }
                        }
                        sum += dz * if before { a * a } else { -a * a };
                    }
                    before = after;
                }
            }
        }
        PI * sum
    }

    /// The body as one full revolution of its section.
    fn solid(&self, topo: &mut Topology) -> SolidId {
        let mut sides = self.0.clone();
        let (first, last) = (sides[0].at(0.0), sides[sides.len() - 1].at(1.0));
        if (first[0] - last[0]).hypot(first[1] - last[1]) > 1e-12 {
            sides.push(Side::Line(last, first));
        }
        if let [Side::Arc(c, r, ..)] = sides[..] {
            // A ring is a primitive.
            let ring = primitives::make_torus(topo, c[0], r, 32).unwrap();
            transform::transform_solid(topo, ring, &Mat4::translation(0.0, 0.0, c[1])).unwrap();
            return ring;
        }
        let lift = |p: [f64; 2]| {
            let x = if p[0].abs() < 1e-12 { 0.0 } else { p[0] };
            Point3::new(x, 0.0, p[1])
        };
        let normal = Vec3::new(0.0, -1.0, 0.0);
        let wire = wire(topo, &sides, &lift, normal);
        let surface = FaceSurface::Plane { normal, d: 0.0 };
        let face = topo.add_face(Face::new(wire, vec![], surface));
        let (origin, z) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        revolve::revolve(topo, face, origin, z, TAU).unwrap()
    }
}

/// Grow the body, placed, and hold it to the oracle; its volume.
fn check_at(body: &Body, d: f64, placement: &Mat4) -> f64 {
    let mut topo = Topology::new();
    let source = body.solid(&mut topo);
    transform::transform_solid(&mut topo, source, placement).unwrap();
    let (x, lo, hi) = body.extent();
    let distance = |p: Point3| body.distance([p.x().hypot(p.y()), p.z()]);
    let oracle = Oracle {
        distance: &distance,
        low: Point3::new(-x, -x, lo),
        high: Point3::new(x, x, hi),
        placement: *placement,
    };
    let expected = (body.grown_volume(d), 2e-4);
    let grown = check_growth(&mut topo, source, d, &oracle, expected);
    volume(&topo, grown)
}

fn check(body: &Body, d: f64) -> f64 {
    check_at(body, d, &Mat4::identity())
}

fn refuses(body: &Body, d: f64) -> String {
    let mut topo = Topology::new();
    let source = body.solid(&mut topo);
    assert_refused(&mut topo, source, d)
}

fn assert_close(measured: f64, expected: f64) {
    assert!(
        (measured - expected).abs() < 1e-9 * expected,
        "{measured} vs {expected}"
    );
}

/// Volume within `d` of a cylinder: its Steiner polynomial.
fn grown_cylinder(r: f64, h: f64, d: f64) -> f64 {
    PI * r * r * h + TAU * r * (r + h) * d + PI * (h + PI * r) * d * d + 4.0 / 3.0 * PI * d.powi(3)
}

fn cylinder(r: f64, h: f64) -> Body {
    Body::polygon(&[[0.0, 0.0], [r, 0.0], [r, h], [0.0, h]])
}

#[test]
fn cylinders_grow_to_their_steiner_volume() {
    // The rim's round is a ring torus or, past the radius, a spindle.
    for (r, h, d) in [
        (2.6, 3.0, 1.8),
        (0.6, 3.0, 1.8),
        (2.0, 0.3, 2.0),
        (3.0, 1.0, 0.03),
    ] {
        assert_close(check(&cylinder(r, h), d), grown_cylinder(r, h, d));
    }
}

#[test]
fn cones_grow_to_their_steiner_volume() {
    // Integral of mean curvature: half the edge length times its turn, and
    // π (axial rise) over the lateral face.
    for (r0, r1, h, d) in [
        (2.0_f64, 0.0, 3.0_f64, 0.7),
        (1.0, 0.0, 4.0, 1.9),
        (2.0, 0.8, 1.5, 0.5),
        (0.5, 2.5, 1.5, 1.1),
    ] {
        let mut points = vec![[0.0, 0.0], [r0, 0.0], [r1, h]];
        if r1 > 0.0 {
            points.push([0.0, h]);
        }
        let slant = h.hypot(r0 - r1);
        let lean = (r0 - r1).atan2(h);
        let v = PI * h / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1);
        let area = PI * (r0 + r1) * slant + PI * (r0 * r0 + r1 * r1);
        let turns = r0 * (FRAC_PI_2 + lean) + r1 * (FRAC_PI_2 - lean);
        let mean = PI * h + PI * turns;
        assert_close(
            check(&Body::polygon(&points), d),
            v + area * d + mean * d * d + 4.0 / 3.0 * PI * d.powi(3),
        );
    }
}

#[test]
fn a_ring_grown_past_its_hole_closes_on_the_axis() {
    let ring = |major: f64, minor: f64| Body(vec![Side::Arc([major, 0.0], minor, 0.0, TAU)]);
    // Pappus while the hole is open.
    assert_close(check(&ring(5.0, 1.0), 1.5), 2.0 * PI * PI * 5.0 * 6.25);
    // Closed: the lens-shaped overlap of the tube with its mirror image is
    // not swept twice.
    for (major, minor, d) in [(4.0, 1.0, 5.0), (3.0, 2.0, 1.01), (2.0, 1.5, 9.0)] {
        let t: f64 = minor + d;
        let z = (t * t - major * major).sqrt();
        let half = z.atan2(-major);
        // π ∮ x² dz over the arc in x ≥ 0.
        let f = |a: f64| {
            let (s, c) = a.sin_cos();
            major * major * s + major * t * (a + s * c) + t * t * (s - s.powi(3) / 3.0)
        };
        assert_close(check(&ring(major, minor), d), PI * t * (f(half) - f(-half)));
    }
}

/// A plate with a boss on it, the root rounded by `q` (zero: sharp).
fn boss(plate: f64, thick: f64, r: f64, h: f64, q: f64) -> Body {
    let mut sides = vec![
        Side::Line([0.0, 0.0], [plate, 0.0]),
        Side::Line([plate, 0.0], [plate, thick]),
        Side::Line([plate, thick], [r + q, thick]),
    ];
    if q > 0.0 {
        sides.push(Side::Arc([r + q, thick + q], q, -FRAC_PI_2, -FRAC_PI_2));
    }
    sides.push(Side::Line([r, thick + q], [r, thick + h]));
    sides.push(Side::Line([r, thick + h], [0.0, thick + h]));
    Body(sides)
}

#[test]
fn bosses_with_sharp_and_rounded_roots() {
    // The growth narrows a root round, or uses it up and leaves a crease.
    for (q, d) in [(0.0, 0.5), (0.8, 0.5), (0.8, 1.1), (0.3, 1.0), (0.3, 0.2)] {
        check(&boss(6.0, 1.0, 2.0, 3.0, q), d);
    }
    // The growth swallows the plate's step entirely.
    check(&boss(2.3, 1.0, 2.0, 1.0, 0.0), 1.5);
    // A cone on a plate.
    for d in [0.4, 1.4] {
        check(
            &Body::polygon(&[
                [0.0, 0.0],
                [4.0, 0.0],
                [4.0, 1.0],
                [2.5, 1.0],
                [1.0, 3.0],
                [0.0, 3.0],
            ]),
            d,
        );
    }
}

#[test]
fn bores_blind_holes_and_counterbores_narrow_or_close() {
    let tube =
        |r: f64, outer: f64, h: f64| Body::polygon(&[[r, 0.0], [outer, 0.0], [outer, h], [r, h]]);
    for (r, h, d) in [
        (1.5, 3.0, 0.6),
        // Closed into two pits, their floors on the axis.
        (0.6, 3.0, 1.1),
        (1.0, 0.4, 1.01),
        (1.0, 1.0, 4.0),
    ] {
        check(&tube(r, 3.0, h), d);
    }
    let blind = Body::polygon(&[
        [0.0, 0.0],
        [4.0, 0.0],
        [4.0, 4.0],
        [1.5, 4.0],
        [1.5, 1.0],
        [0.0, 1.0],
    ]);
    for d in [0.5, 1.45, 2.0] {
        check(&blind, d);
    }
    let counterbore = Body::polygon(&[
        [0.8, 0.0],
        [4.0, 0.0],
        [4.0, 4.0],
        [1.8, 4.0],
        [1.8, 2.5],
        [0.8, 2.5],
    ]);
    for d in [0.5, 1.05, 2.2] {
        check(&counterbore, d);
    }
}

#[test]
fn a_groove_closes_from_both_sides() {
    let spool = Body::polygon(&[
        [0.0, 0.0],
        [3.0, 0.0],
        [3.0, 1.0],
        [2.0, 1.0],
        [2.0, 2.0],
        [3.0, 2.0],
        [3.0, 3.0],
        [0.0, 3.0],
    ]);
    // Open, then bridged: the flanges' rounds meet over the groove.
    check(&spool, 0.3);
    check(&spool, 0.8);
}

#[test]
fn growth_follows_scale_and_placement() {
    let placed = Mat4::translation(1e4, -7e3, 3e3) * Mat4::rotation_x(0.7) * Mat4::rotation_z(1.9);
    let boss = boss(6.0, 1.0, 2.0, 3.0, 0.8);
    let tube = Body::polygon(&[[0.6, 0.0], [3.0, 0.0], [3.0, 3.0], [0.6, 3.0]]);
    for (body, d) in [(&boss, 0.5), (&tube, 1.1)] {
        for k in [1e-2, 1e2] {
            check(&body.scaled(k), d * k);
        }
        check_at(body, d, &placed);
    }
}

#[test]
fn a_bore_too_near_the_growth_refuses() {
    let tube = Body::polygon(&[[1.0, 0.0], [3.0, 0.0], [3.0, 3.0], [1.0, 3.0]]);
    for d in [1.0 - 1e-6, 1.0, 1.0 + 1e-6] {
        refuses(&tube, d);
    }
    check(&tube, 1.0 - 1e-3);
    check(&tube, 1.0 + 1e-3);
}

/// A rim and its cap that lean 9e-11 stand up to 9e-7 off their level at a
/// radius of 1e4: not a solid of revolution.
#[test]
fn a_rim_that_leans_off_its_level_refuses() {
    let (radius, lean) = (1e4, 9e-11);
    let mut topo = Topology::new();
    let source = boss(radius, 20.0, 50.0, 30.0, 0.0).solid(&mut topo);
    let leaning = |n: Vec3| Vec3::new(0.0, lean * n.z(), n.z()).normalize().unwrap();
    let mut leaned = 0;
    for face in solid_faces(&topo, source).unwrap() {
        let FaceSurface::Plane { normal, d } = *topo.face(face).unwrap().surface() else {
            continue;
        };
        if d.abs() > 1e-9 {
            continue;
        }
        let normal = leaning(normal);
        let surface = FaceSurface::Plane { normal, d: 0.0 };
        topo.face_mut(face).unwrap().set_surface(surface);
        for id in face_edges(&topo, face).unwrap() {
            let edge = topo.edge(id).unwrap();
            let EdgeCurve::Circle(flat) = edge.curve().clone() else {
                continue;
            };
            let (ends, trim) = ([edge.start(), edge.end()], edge.strict_domain().unwrap());
            let normal = leaning(flat.normal());
            let along = flat.u_axis() - normal * flat.u_axis().dot(normal);
            let circle =
                Circle3D::new_with_ref(flat.center(), normal, flat.radius(), along).unwrap();
            for (vertex, t) in ends.into_iter().zip([trim.0, trim.1]) {
                topo.vertex_mut(vertex)
                    .unwrap()
                    .set_point(circle.evaluate(t));
            }
            let curve = EdgeCurve::Circle(circle);
            topo.edge_mut(id).unwrap().set_curve(curve);
            topo.edge_mut(id).unwrap().set_trim(Some(trim));
            leaned += 1;
        }
    }
    assert!(leaned > 0);
    assert_refused(&mut topo, source, 0.5);
}

/// The round over an annular wall leans 9e-11 on its level rims: over a ring of
/// radius 1e4 its crown is 9e-7 off the upright one. Upright, it grows.
#[test]
fn a_ring_round_that_leans_refuses() {
    let ring = Body(vec![
        Side::Line([9990.0, 0.0], [10010.0, 0.0]),
        Side::Line([10010.0, 0.0], [10010.0, 5.0]),
        Side::Arc([1e4, 5.0], 10.0, 0.0, PI),
        Side::Line([9990.0, 5.0], [9990.0, 0.0]),
    ]);
    for lean in [0.0, 9e-11] {
        let mut topo = Topology::new();
        let source = ring.solid(&mut topo);
        let mut leaned = 0;
        for face in solid_faces(&topo, source).unwrap() {
            let FaceSurface::Torus(t) = topo.face(face).unwrap().surface().clone() else {
                continue;
            };
            let up = t.z_axis();
            let axis = (up + up.cross(t.x_axis()) * lean).normalize().unwrap();
            let leaning = ToroidalSurface::with_axis_and_ref_dir(
                t.center(),
                t.major_radius(),
                t.minor_radius(),
                axis,
                t.x_axis(),
            )
            .unwrap();
            topo.face_mut(face)
                .unwrap()
                .set_surface(FaceSurface::Torus(leaning));
            leaned += 1;
        }
        assert!(leaned > 0);
        if lean > 0.0 {
            assert_refused(&mut topo, source, 0.5);
        } else {
            let grown = offset_v2::grow_solid(&mut topo, source, 0.5).unwrap();
            // Pappus: the grown section's area, centred on the ring.
            let own = 20.0 * 5.0 + PI * 10.0 * 10.0 / 2.0;
            let area = own + (30.0 + PI * 10.0) * 0.5 + PI * 0.25;
            assert_close(volume(&topo, grown), TAU * 1e4 * area);
        }
    }
}

/// A short boss whose axis leans 9e-11 stands 4e-10 off over its height, and
/// its stored point 2e4 along that axis 1.8e-6. Neither tilts the wide plate
/// under it.
#[test]
fn a_lean_too_small_for_its_own_face_does_not_matter() {
    let body = boss(1e3, 20.0, 5.0, 8.0, 0.0);
    let grown = |lean: f64, along: f64| {
        let mut topo = Topology::new();
        let source = body.solid(&mut topo);
        let mut leaned = 0;
        for face in solid_faces(&topo, source).unwrap() {
            let FaceSurface::Cylinder(c) = topo.face(face).unwrap().surface().clone() else {
                continue;
            };
            if c.radius() > 10.0 {
                continue;
            }
            let axis = (c.axis() + c.x_axis() * lean).normalize().unwrap();
            let middle = Point3::new(0.0, 0.0, 24.0);
            let leaning = CylindricalSurface::new(middle + axis * along, axis, c.radius()).unwrap();
            topo.face_mut(face)
                .unwrap()
                .set_surface(FaceSurface::Cylinder(leaning));
            leaned += 1;
        }
        assert!(leaned > 0);
        let grown = offset_v2::grow_solid(&mut topo, source, 0.5).unwrap();
        volume(&topo, grown)
    };
    let upright = grown(0.0, 0.0);
    for along in [0.0, 2e4, -2e4] {
        let leaning = grown(9e-11, along);
        assert!((leaning - upright).abs() < 1e-11 * upright);
    }
}

/// A cone 1000 wide that rises 0.1 and leans 9e-11 about its tip drifts 1e-11
/// over its height and climbs 9e-8 at its rim: not a solid of revolution. The
/// same lean on a steep cone as tall as it is wide moves its wall 2e-10. The
/// cone tops a post on a wide plate, so the volume alone does not show it.
#[test]
fn a_shallow_cone_that_leans_refuses() {
    let hat = |plate: f64, r: f64, rise: f64| {
        Body(vec![
            Side::Line([0.0, 0.0], [plate, 0.0]),
            Side::Line([plate, 0.0], [plate, 5.0]),
            Side::Line([plate, 5.0], [r, 5.0]),
            Side::Line([r, 5.0], [r, 15.0]),
            Side::Line([r, 15.0], [0.0, 15.0 + rise]),
        ])
    };
    for (plate, r, rise, lean, grows) in [
        (1e5, 1e3, 0.1, 0.0, true),
        (1e5, 1e3, 0.1, 5e-12, true),
        (1e5, 1e3, 0.1, 9e-11, false),
        (1e3, 2.0, 2.0, 9e-11, true),
    ] {
        let mut topo = Topology::new();
        let source = hat(plate, r, rise).solid(&mut topo);
        let mut leaned = 0;
        for face in solid_faces(&topo, source).unwrap() {
            let FaceSurface::Cone(c) = topo.face(face).unwrap().surface().clone() else {
                continue;
            };
            let axis = (c.axis() + c.axis().cross(c.x_axis()) * lean)
                .normalize()
                .unwrap();
            let leaning =
                ConicalSurface::with_ref_dir(c.apex(), axis, c.half_angle(), c.x_axis()).unwrap();
            topo.face_mut(face)
                .unwrap()
                .set_surface(FaceSurface::Cone(leaning));
            leaned += 1;
        }
        assert!(leaned > 0);
        if grows {
            let grown = offset_v2::grow_solid(&mut topo, source, 0.5)
                .unwrap_or_else(|e| panic!("{r} wide, leaning {lean}: {e}"));
            assert!(volume(&topo, grown) > PI * plate * plate * 6.0);
        } else {
            assert_refused(&mut topo, source, 0.5);
        }
    }
}
