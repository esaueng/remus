//! Balls and rods against closed forms and an independent chord integral.
#![allow(clippy::unwrap_used)]

use std::f64::consts::PI;

use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use crate::boolean::{BooleanOp, boolean_with_context};
use crate::primitives::{make_box, make_cylinder, make_sphere};
use crate::section::{solid_section_area, solid_section_curves};
use crate::transform::transform_solid;

const X: Vec3 = Vec3::new(1., 0., 0.);
const Y: Vec3 = Vec3::new(0., 1., 0.);
const Z: Vec3 = Vec3::new(0., 0., 1.);
const O: Point3 = Point3::new(0., 0., 0.);

// A rod of radius `a` and length `l` from `base` along `axis`.
struct Rod {
    base: Point3,
    axis: Vec3,
    a: f64,
    l: f64,
}

fn explorer_faces(topo: &Topology, body: SolidId) -> Vec<FaceId> {
    solid_faces(topo, body).unwrap()
}

fn exact(topo: &mut Topology, op: BooleanOp, a: SolidId, b: SolidId) -> SolidId {
    let mut context = OperationContext::new();
    context.fallback = FallbackPolicy::ExactOnly;
    boolean_with_context(topo, op, a, b, &context)
        .unwrap()
        .solid
}

// A frame taking z to `axis` and the origin to `base`.
fn placed(base: Point3, axis: Vec3) -> Mat4 {
    let z = axis.normalize().unwrap();
    let t = if z.x().abs() < 0.6 { X } else { Y };
    let x = t.cross(z).normalize().unwrap();
    let y = z.cross(x);
    Mat4([
        [x.x(), y.x(), z.x(), base.x()],
        [x.y(), y.y(), z.y(), base.y()],
        [x.z(), y.z(), z.z(), base.z()],
        [0., 0., 0., 1.],
    ])
}

fn ball_and_rod(topo: &mut Topology, radius: f64, rod: &Rod, op: BooleanOp) -> SolidId {
    let ball = make_sphere(topo, radius, 16).unwrap();
    let tool = make_cylinder(topo, rod.a, rod.l).unwrap();
    transform_solid(topo, tool, &placed(rod.base, rod.axis)).unwrap();
    exact(topo, op, ball, tool)
}

// The new path reads shells of sphere patches and cylinder walls only.
fn sphere_and_cylinder_only(topo: &Topology, body: SolidId) {
    let faces = explorer_faces(topo, body);
    assert!(
        faces
            .iter()
            .any(|&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Sphere(_)))
    );
    assert!(faces.iter().all(|&f| matches!(
        topo.face(f).unwrap().surface(),
        FaceSurface::Sphere(_) | FaceSurface::Cylinder(_)
    )));
}

// The area through `p` across `n` and `-7 n`, its pieces on the plane and
// joined end to end.
fn assert_section(topo: &Topology, body: SolidId, p: Point3, n: Vec3, expected: f64, rel: f64) {
    let unit = n.normalize().unwrap();
    for direction in [n, -n * 7.] {
        let area = solid_section_area(topo, body, p, direction)
            .map_err(|e| format!("{e} at {p:?} {direction:?}"))
            .unwrap();
        assert!(
            (area - expected).abs() <= rel * expected.max(1.),
            "{area} against {expected}, {p:?} {direction:?}"
        );
        let pieces = solid_section_curves(topo, body, p, direction, 1e-3).unwrap();
        assert_eq!(pieces.is_empty(), expected == 0.);
        let mut ends = Vec::new();
        for piece in &pieces {
            assert!(piece.len() >= 2);
            for &q in piece {
                assert!((q - p).dot(unit).abs() < 1e-9, "{q:?} off the plane");
            }
            ends.extend([piece[0], *piece.last().unwrap()]);
        }
        for &end in &ends {
            let joined = ends
                .iter()
                .filter(|&&other| (end - other).length() < 1e-9)
                .count();
            assert_eq!(joined, 2, "{end:?} joins {joined} ends");
        }
    }
}

#[derive(Clone, Copy)]
enum Material {
    Both,
    BallLessRod,
}

// The material area of a ball (centre `c`, radius `r`) and a rod across a
// plane, integrated from its chord lengths along lines in the plane.
// Breakpoints are found where the order of the chord ends changes; each
// window is integrated by Simpson's rule in `s = m - h cos t`, which
// absorbs the square-root ends.
fn chord_integral(c: Point3, r: f64, rod: &Rod, p0: Point3, n: Vec3, material: Material) -> f64 {
    let n = n.normalize().unwrap();
    let e1 = n
        .cross(if n.x().abs() < 0.6 { X } else { Y })
        .normalize()
        .unwrap();
    let e2 = n.cross(e1);
    let k = rod.axis.normalize().unwrap();
    let ends = |s: f64| -> [Option<(f64, f64)>; 3] {
        let p = p0 + e1 * s;
        let w = p - c;
        let b = w.dot(e2);
        let disc = b * b - (w.dot(w) - r * r);
        let ball = (disc >= 0.).then(|| (-b - disc.sqrt(), -b + disc.sqrt()));
        let w = p - rod.base;
        let wp = w - k * w.dot(k);
        let dp = e2 - k * e2.dot(k);
        let (qa, qb, qc) = (dp.dot(dp), wp.dot(dp), wp.dot(wp) - rod.a * rod.a);
        let disc = qb * qb - qa * qc;
        let wall = (disc >= 0.).then(|| ((-qb - disc.sqrt()) / qa, (-qb + disc.sqrt()) / qa));
        let (wk, dk) = (w.dot(k), e2.dot(k));
        let (lo, hi) = (-wk / dk, (rod.l - wk) / dk);
        [ball, wall, Some((lo.min(hi), lo.max(hi)))]
    };
    let length = |iv: Option<(f64, f64)>| iv.map_or(0., |(a, b)| (b - a).max(0.));
    let meet =
        |a: Option<(f64, f64)>, b: Option<(f64, f64)>| Some((a?.0.max(b?.0), a?.1.min(b?.1)));
    let chord = |s: f64| {
        let [ball, wall, slab] = ends(s);
        let both = length(meet(ball, meet(wall, slab)));
        match material {
            Material::Both => both,
            Material::BallLessRod => length(ball) - both,
        }
    };
    let order = |s: f64| {
        let mut values = Vec::new();
        let mut bits = 0_u64;
        for (i, iv) in ends(s).iter().enumerate() {
            bits |= u64::from(iv.is_some()) << i;
            let (a, b) = iv.unwrap_or((f64::NAN, f64::NAN));
            values.extend([a, b]);
        }
        let mut bit = 3;
        for i in 0..6 {
            for j in i + 1..6 {
                bits |= u64::from(values[i] < values[j]) << bit;
                bit += 1;
            }
        }
        bits
    };
    let along = |q: Point3| (q - p0).dot(e1);
    let rod_ends = [along(rod.base), along(rod.base + k * rod.l)];
    let lo = (along(c) - r).min(rod_ends[0].min(rod_ends[1]) - rod.a) - 1e-9;
    let hi = (along(c) + r).max(rod_ends[0].max(rod_ends[1]) + rod.a) + 1e-9;
    let grid = 20_000;
    let at = |i: u32| lo + (hi - lo) * f64::from(i) / f64::from(grid);
    let mut cuts = vec![lo];
    let mut previous = order(lo);
    for i in 1..=grid {
        let here = order(at(i));
        if here != previous {
            let (mut a, mut b) = (at(i - 1), at(i));
            while (a + b) * 0.5 > a && (a + b) * 0.5 < b {
                let m = (a + b) * 0.5;
                if order(m) == previous { a = m } else { b = m }
            }
            cuts.push((a + b) * 0.5);
            previous = here;
        }
    }
    cuts.push(hi);
    let mut area = 0.;
    for window in cuts.windows(2) {
        let (a, b) = (window[0], window[1]);
        let f = |t: f64| chord((a + b) * 0.5 - (b - a) * 0.5 * t.cos()) * (b - a) * 0.5 * t.sin();
        let steps = 1600;
        let h = PI / f64::from(steps);
        let mut sum = f(0.) + f(PI);
        for i in 1..steps {
            sum += f(h * f64::from(i)) * if i % 2 == 1 { 4. } else { 2. };
        }
        area += sum * h / 3.;
    }
    area
}

// Deterministic planes through points near `middle`.
fn planes(middle: Point3, reach: f64, count: usize) -> Vec<(Point3, Vec3)> {
    let mut seed = 0x9e37_79b9_7f4a_7c15_u64;
    let mut next = move || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed >> 11) as f64 / (1_u64 << 53) as f64 * 2. - 1.
    };
    (0..count)
        .map(|_| {
            let n = Vec3::new(next(), next(), next());
            let p = middle + Vec3::new(next(), next(), next()) * reach;
            (p, n)
        })
        .collect()
}

// Disc of radius `rho` within the strip `|y| <= w`.
fn disc_strip(rho: f64, w: f64) -> f64 {
    if w >= rho {
        return PI * rho * rho;
    }
    2. * (w * (rho * rho - w * w).sqrt() + rho * rho * (w / rho).asin())
}

#[test]
fn centred_rod_through_a_ball_against_closed_forms() {
    let (r, a): (f64, f64) = (5., 2.);
    let h = (r * r - a * a).sqrt();
    let rod = Rod {
        base: O - Z * 7.,
        axis: Z,
        a,
        l: 14.,
    };
    let mut topo = Topology::new();
    let body = ball_and_rod(&mut topo, r, &rod, BooleanOp::Intersect);
    sphere_and_cylinder_only(&topo, body);
    for z in [0.3, -1.7, 4.2, -4.5] {
        assert_section(&topo, body, O + Z * z, Z, PI * a * a, 1e-12);
    }
    // Caps beyond the rims, near the pole and past it.
    for z in [h + 1e-3, 4.8, -4.9, r - 1e-6] {
        assert_section(&topo, body, O + Z * z, Z, PI * (r * r - z * z), 1e-9);
    }
    assert_section(&topo, body, O + Z * (r + 1e-6), Z, 0., 0.);
    // Planes along the axis: a disc of the ball within the rod's strip.
    for x in [0.25, 0.5, -1.5, 1.99] {
        let rho = (r * r - x * x).sqrt();
        let w = (a * a - x * x).sqrt();
        assert_section(&topo, body, O + X * x, X, disc_strip(rho, w), 1e-12);
    }
}

#[test]
fn centred_rod_bored_through_a_ball_leaves_a_hole() {
    let (r, a): (f64, f64) = (5., 2.);
    let h = (r * r - a * a).sqrt();
    let rod = Rod {
        base: O - Z * 7.,
        axis: Z,
        a,
        l: 14.,
    };
    let mut topo = Topology::new();
    let body = ball_and_rod(&mut topo, r, &rod, BooleanOp::Cut);
    sphere_and_cylinder_only(&topo, body);
    for z in [0.3, -1.7, 4.2] {
        assert_section(
            &topo,
            body,
            O + Z * z,
            Z,
            PI * (r * r - z * z - a * a),
            1e-12,
        );
    }
    // The pole caps are bored away entirely.
    assert_section(&topo, body, O + Z * (h + 1e-3), Z, 0., 0.);
    for x in [0.5, -1.5] {
        let rho = (r * r - x * x).sqrt();
        let w = (a * a - x * x).sqrt();
        assert_section(
            &topo,
            body,
            O + X * x,
            X,
            PI * rho * rho - disc_strip(rho, w),
            1e-12,
        );
    }
}

#[test]
fn sealed_ball_and_rod_cavity_reads_its_reversed_faces() {
    let (r, a): (f64, f64) = (5., 2.);
    let rod = Rod {
        base: O - Z * 7.,
        axis: Z,
        a,
        l: 14.,
    };
    let mut topo = Topology::new();
    let lens = ball_and_rod(&mut topo, r, &rod, BooleanOp::Intersect);
    let block = make_box(&mut topo, 16., 16., 16.).unwrap();
    transform_solid(&mut topo, block, &Mat4::translation(-8., -8., -8.)).unwrap();
    let body = exact(&mut topo, BooleanOp::Cut, block, lens);
    let solid = topo.solid(body).unwrap();
    assert_eq!(solid.inner_shells().len(), 1);
    let cavity = topo.shell(solid.inner_shells()[0]).unwrap();
    assert!(
        cavity
            .faces()
            .iter()
            .any(|&f| topo.face(f).unwrap().is_reversed())
    );
    for z in [0.3, -4.2] {
        assert_section(&topo, body, O + Z * z, Z, 256. - PI * a * a, 1e-12);
    }
    assert_section(
        &topo,
        body,
        O + Z * 4.8,
        Z,
        256. - PI * (r * r - 4.8 * 4.8),
        1e-9,
    );
    for x in [0.5, -1.5] {
        let rho = (r * r - x * x).sqrt();
        let w = (a * a - x * x).sqrt();
        assert_section(&topo, body, O + X * x, X, 256. - disc_strip(rho, w), 1e-12);
    }
}

#[test]
fn fitted_rims_of_offset_and_tilted_rods_against_the_chord_integral() {
    let r = 5.;
    let rods = [
        (
            Rod {
                base: Point3::new(1.5, 0.5, -7.),
                axis: Z,
                a: 2.,
                l: 14.,
            },
            BooleanOp::Intersect,
        ),
        (
            Rod {
                base: Point3::new(1.5, 0.5, -7.),
                axis: Z,
                a: 2.,
                l: 14.,
            },
            BooleanOp::Cut,
        ),
        (
            Rod {
                base: Point3::new(-4., 1., -6.),
                axis: Vec3::new(0.6, -0.2, 1.),
                a: 1.25,
                l: 14.,
            },
            BooleanOp::Intersect,
        ),
        // A lens: the rod runs beside the ball and overlaps one side.
        (
            Rod {
                base: Point3::new(5.5, 0., -8.),
                axis: Z,
                a: 2.,
                l: 16.,
            },
            BooleanOp::Intersect,
        ),
    ];
    for (rod, op) in rods {
        let mut topo = Topology::new();
        let body = ball_and_rod(&mut topo, r, &rod, op);
        sphere_and_cylinder_only(&topo, body);
        let fitted = explorer_faces(&topo, body).iter().any(|&f| {
            let face = topo.face(f).unwrap();
            topo.wire(face.outer_wire())
                .unwrap()
                .edges()
                .iter()
                .any(|e| {
                    matches!(
                        topo.edge(e.edge()).unwrap().curve(),
                        EdgeCurve::NurbsCurve(_)
                    )
                })
        });
        assert!(fitted);
        let material = match op {
            BooleanOp::Cut => Material::BallLessRod,
            BooleanOp::Intersect | BooleanOp::Fuse => Material::Both,
        };
        let middle = if rod.base.x() > 5. {
            Point3::new(4., 0., 0.)
        } else {
            O
        };
        for (p, n) in planes(middle, 0.8, 6) {
            let expected = chord_integral(O, r, &rod, p, n, material);
            assert_section(&topo, body, p, n, expected, 2e-8);
        }
    }
}

#[test]
fn moved_and_turned_body_reads_the_same_section() {
    let (r, a): (f64, f64) = (5., 2.);
    let rod = Rod {
        base: Point3::new(1.5, 0.5, -7.),
        axis: Z,
        a,
        l: 14.,
    };
    let mut topo = Topology::new();
    let body = ball_and_rod(&mut topo, r, &rod, BooleanOp::Intersect);
    let motion = Mat4::translation(1e3, -2e3, 5e2) * Mat4::rotation_x(0.7) * Mat4::rotation_z(-0.3);
    transform_solid(&mut topo, body, &motion).unwrap();
    for (p, n) in planes(O, 0.8, 4) {
        let expected = chord_integral(O, r, &rod, p, n, Material::Both);
        let moved = motion.mul_point(p);
        let turned = motion.mul_point(O + n) - motion.mul_point(O);
        assert_section(&topo, body, moved, turned, expected, 2e-8);
    }
}

#[test]
fn shells_whose_faces_disagree_about_a_rim_are_refused() {
    let rod = Rod {
        base: Point3::new(1.5, 0.5, -7.),
        axis: Z,
        a: 2.,
        l: 14.,
    };
    let mut topo = Topology::new();
    let body = ball_and_rod(&mut topo, 5., &rod, BooleanOp::Intersect);
    let p = O + Z * 4.6;
    assert!(solid_section_area(&topo, body, p, Z).unwrap() > 0.);
    for &face in &explorer_faces(&topo, body) {
        let mut broken = topo.clone();
        let flipped = !broken.face(face).unwrap().is_reversed();
        broken.face_mut(face).unwrap().set_reversed(flipped);
        assert!(solid_section_area(&broken, body, p, Z).is_err());
        assert!(solid_section_curves(&broken, body, p, Z, 1e-3).is_err());
    }
}

#[test]
fn broken_trims_and_carriers_are_refused() {
    let rod = Rod {
        base: Point3::new(1.5, 0.5, -7.),
        axis: Z,
        a: 2.,
        l: 14.,
    };
    let mut topo = Topology::new();
    let body = ball_and_rod(&mut topo, 5., &rod, BooleanOp::Intersect);
    let p = O + Z * 4.6;
    let faces = explorer_faces(&topo, body);
    let sphere = faces
        .iter()
        .copied()
        .find(|&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Sphere(_)))
        .unwrap();
    // A patch on a slightly larger sphere about the same centre.
    let mut broken = topo.clone();
    let FaceSurface::Sphere(s) = broken.face(sphere).unwrap().surface().clone() else {
        unreachable!()
    };
    let larger =
        remus_math::surfaces::SphericalSurface::new(s.center(), s.radius() + 1e-4).unwrap();
    broken
        .face_mut(sphere)
        .unwrap()
        .set_surface(FaceSurface::Sphere(larger));
    assert!(solid_section_area(&broken, body, p, Z).is_err());
    // A fitted rim pushed off its carriers.
    let wire = topo.wire(topo.face(sphere).unwrap().outer_wire()).unwrap();
    let fitted = wire
        .edges()
        .iter()
        .map(remus_topology::wire::OrientedEdge::edge)
        .find(|&e| matches!(topo.edge(e).unwrap().curve(), EdgeCurve::NurbsCurve(_)))
        .unwrap();
    let EdgeCurve::NurbsCurve(curve) = topo.edge(fitted).unwrap().curve().clone() else {
        unreachable!()
    };
    let mut net = curve.control_points().to_vec();
    let middle = net.len() / 2;
    net[middle] = net[middle] + X * 1e-4;
    let bent = remus_math::nurbs::curve::NurbsCurve::new(
        curve.degree(),
        curve.knots().to_vec(),
        net,
        curve.weights().to_vec(),
    )
    .unwrap();
    let mut broken = topo.clone();
    broken
        .edge_mut(fitted)
        .unwrap()
        .set_curve(EdgeCurve::NurbsCurve(bent));
    let refused = (0..40).any(|i| {
        let z = -4.9 + 9.8 * f64::from(i) / 39.;
        solid_section_area(&broken, body, O + Z * z, Z).is_err()
    });
    assert!(refused);
}
