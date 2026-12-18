//! Regression: a torus handle whose tube dips through a flat face (the AI CAD
//! demo's loop handle on a lid, and a ring handle on a box top).
//!
//! A plane parallel to the torus axis and closer to it than the outer
//! equator cuts the tube in one closed loop that winds round neither period:
//! the loop bounds a disc of the torus face, the sunken piece of the tube.
//! The face splitter classified that disc by the loop's 3D centroid, which
//! lies on the cutting plane, on the other operand's boundary and off the
//! torus, so the sunken piece was read as outside the lid and kept by a
//! fuse: a one-face sliver with inconsistent orientation, and an exact-only
//! refusal. The disc is now probed at a point of the torus inside the loop,
//! farthest in space from it.
//!
//! Every result is held to an independent closed form: the volume of the
//! tube beyond a plane at distance `d` from the torus centre, parallel to
//! its axis, is a one-dimensional integral over the distance `ρ` from the
//! axis, `∫ 2 acos(d / ρ) · 2 sqrt(r² − (ρ − R)²) · ρ dρ` over `ρ > d`,
//! evaluated here by Simpson's rule on a smooth substitution. Validation, a
//! closed manifold mesh, the face census and ray-cast probes complete the
//! check.
//!
//! Two nested loops on one torus face (a slab whose planes both cut the tube)
//! bound an annulus, which the splitter does not build on a curved face: that
//! case stays a typed refusal.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::mass_properties;
use remus_operations::primitives::{make_box, make_cylinder, make_torus};
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::{rotation_degrees, transform_solid};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::solid::SolidId;

/// Volume of the part of a solid torus (major `big`, minor `small`) lying
/// beyond a plane parallel to its axis at distance `d` from its centre, for
/// `big - small <= d < big + small`.
fn tube_beyond_plane(big: f64, small: f64, d: f64) -> f64 {
    // ρ = big + small·sin t, so the chord and the Jacobian are both
    // small·cos t. Near the plane, acos(d / ρ) grows as √(t − t₀); the
    // substitution t = t₀ + (π/2 − t₀)·w² makes the integrand smooth in w.
    let lo = ((d - big) / small).clamp(-1.0, 1.0).asin();
    let span = PI / 2.0 - lo;
    let n = 2000;
    let h = 1.0 / f64::from(n);
    let f = |w: f64| {
        let t = (span * w).mul_add(w, lo);
        let rho = small.mul_add(t.sin(), big);
        let c = t.cos();
        4.0 * rho * small * small * c * c * (d / rho).min(1.0).acos() * 2.0 * span * w
    };
    let mut sum = f(0.0) + f(1.0);
    for i in 1..n {
        let w = if i % 2 == 1 { 4.0 } else { 2.0 };
        sum += w * f(h * f64::from(i));
    }
    sum * h / 3.0
}

fn torus_volume(big: f64, small: f64) -> f64 {
    2.0 * PI * PI * big * small * small
}

/// A torus of the given radii standing on its edge: axis along `y`, centre
/// at `(0, 0, z)`, as the demo builds it (`rotate x 90°`, then translate).
fn standing_torus(topo: &mut Topology, big: f64, small: f64, z: f64) -> SolidId {
    let torus = make_torus(topo, big, small, 16).unwrap();
    let turn =
        rotation_degrees(Vec3::new(1.0, 0.0, 0.0), 90.0, Point3::new(0.0, 0.0, 0.0)).unwrap();
    transform_solid(topo, torus, &turn).unwrap();
    transform_solid(topo, torus, &Mat4::translation(0.0, 0.0, z)).unwrap();
    torus
}

fn place(topo: &mut Topology, solid: SolidId, scale: f64, offset: Vec3) {
    transform_solid(topo, solid, &Mat4::scale(scale, scale, scale)).unwrap();
    transform_solid(
        topo,
        solid,
        &Mat4::translation(offset.x(), offset.y(), offset.z()),
    )
    .unwrap();
}

/// The checks every exact result must pass: census, validation, a closed
/// manifold mesh, the closed-form volume and ray-cast probes.
fn check(
    what: &str,
    topo: &Topology,
    body: SolidId,
    census: (usize, usize, usize),
    volume: f64,
    probes: &[(Point3, bool)],
) {
    let (mut planes, mut cylinders, mut tori) = (0, 0, 0);
    for f in solid_faces(topo, body).unwrap() {
        match topo.face(f).unwrap().surface().type_tag() {
            "plane" => planes += 1,
            "cylinder" => cylinders += 1,
            "torus" => tori += 1,
            other => panic!("{what}: unexpected {other} face"),
        }
    }
    assert_eq!((planes, cylinders, tori), census, "{what}: face census");

    let report = validate_solid(topo, body).unwrap();
    assert!(report.is_valid(), "{what}: {:#?}", report.issues);
    let scale = volume.cbrt();
    let mesh = tessellate_solid(topo, body, 0.002 * scale).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0, "{what}: open mesh");
    assert_eq!(non_manifold_edge_count(&mesh), 0, "{what}: non-manifold");

    // The sections of a torus by a plane parallel to its axis are quartic
    // curves the kernel fits (within about 1e-5 of the tube here), and the
    // trimmed torus face is integrated over its fitted trim: on the fused
    // lid the whole torus less the sunken disc reads 1.1e-5 of the volume
    // high, while its display mesh converges on the closed form (34681.4
    // at a 5e-4 deflection, against 34682.0). Agreement to 5e-5, not to
    // rounding.
    let mass = mass_properties(topo, body).unwrap().mass;
    assert!(
        (mass - volume).abs() <= 5e-5 * volume,
        "{what}: volume {mass} vs closed form {volume}"
    );

    for &(p, want_inside) in probes {
        let got = classify_point(topo, body, p, &ClassifyOptions::default()).unwrap();
        let want = if want_inside {
            PointClassification::Inside
        } else {
            PointClassification::Outside
        };
        assert_eq!(got, want, "{what}: probe {p:?}");
    }
}

/// A lid (radius 40, height 6) and a standing ring handle (15, 4) centred
/// 22 above its floor: the tube dips 3 into the lid top (join-handle-loop-2).
#[test]
fn ring_handle_dipping_into_a_lid() {
    let (big, small, centre) = (15.0, 4.0, 22.0);
    let lid_volume = PI * 40.0 * 40.0 * 6.0;
    let dip = tube_beyond_plane(big, small, centre - 6.0);
    // Points of the tube where it crosses the lid top, of the tube's top,
    // of the lid away from the handle, the ring's hole, and beside the tube.
    let probe_points = [
        (Point3::new(0.0, 0.0, 5.0), true, false, true),
        (Point3::new(0.0, 0.0, 8.0), true, false, false),
        (Point3::new(0.0, 0.0, centre + big), true, false, false),
        (Point3::new(20.0, 10.0, 3.0), true, true, false),
        (Point3::new(0.0, 0.0, centre), false, false, false),
        (Point3::new(0.0, 6.0, 8.0), false, false, false),
    ];
    for scale in [0.1, 1.0, 10.0] {
        for offset in [Vec3::new(0.0, 0.0, 0.0), Vec3::new(300.0, -200.0, 150.0)] {
            for swap in [false, true] {
                for (op, volume, census, pick) in [
                    (
                        BooleanOp::Fuse,
                        lid_volume + torus_volume(big, small) - dip,
                        (2, 1, 1),
                        0,
                    ),
                    (BooleanOp::Cut, lid_volume - dip, (2, 1, 1), 1),
                    (BooleanOp::Intersect, dip, (1, 0, 1), 2),
                ] {
                    // A cut is not symmetric: keep the lid as the blank.
                    if swap && op == BooleanOp::Cut {
                        continue;
                    }
                    let what = format!("{op:?} scale {scale} at {offset:?} swapped {swap}");
                    let mut topo = Topology::new();
                    let lid = make_cylinder(&mut topo, 40.0, 6.0).unwrap();
                    let handle = standing_torus(&mut topo, big, small, centre);
                    place(&mut topo, lid, scale, offset * scale);
                    place(&mut topo, handle, scale, offset * scale);
                    let (a, b) = if swap { (handle, lid) } else { (lid, handle) };
                    let body =
                        boolean(&mut topo, op, a, b).unwrap_or_else(|e| panic!("{what}: {e}"));
                    let probes: Vec<_> = probe_points
                        .iter()
                        .map(|&(p, fused, cut, both)| {
                            let at = Point3::new(
                                (p.x() + offset.x()) * scale,
                                (p.y() + offset.y()) * scale,
                                (p.z() + offset.z()) * scale,
                            );
                            (at, [fused, cut, both][pick])
                        })
                        .collect();
                    check(&what, &topo, body, census, volume * scale.powi(3), &probes);
                }
            }
        }
    }
}

/// A box (80 × 50 × 40) and a standing ring handle (14, 4) centred 52 above
/// its floor: the tube dips 6 into the box top (join-box-handle-1, sharp).
#[test]
fn ring_handle_dipping_into_a_box_top() {
    let (big, small, centre, top) = (14.0, 4.0, 52.0, 40.0);
    let box_volume = 80.0 * 50.0 * top;
    let dip = tube_beyond_plane(big, small, centre - top);
    for swap in [false, true] {
        let what = format!("box fuse swapped {swap}");
        let mut topo = Topology::new();
        let block = make_box(&mut topo, 80.0, 50.0, top).unwrap();
        transform_solid(&mut topo, block, &Mat4::translation(-40.0, -25.0, 0.0)).unwrap();
        let handle = standing_torus(&mut topo, big, small, centre);
        let (a, b) = if swap {
            (handle, block)
        } else {
            (block, handle)
        };
        let body =
            boolean(&mut topo, BooleanOp::Fuse, a, b).unwrap_or_else(|e| panic!("{what}: {e}"));
        check(
            &what,
            &topo,
            body,
            (6, 0, 1),
            box_volume + torus_volume(big, small) - dip,
            &[
                (Point3::new(0.0, 0.0, top - 1.0), true),
                (Point3::new(0.0, 0.0, top + 1.0), true),
                (Point3::new(0.0, 0.0, centre + big), true),
                (Point3::new(0.0, 0.0, centre), false),
                (Point3::new(0.0, 6.0, top + 1.0), false),
            ],
        );
    }
}

/// A slab between two planes that both cut the tube near its outer equator
/// leaves two nested loops on the torus face: the piece inside the slab is
/// an annulus between them. The splitter builds one disc per loop, never an
/// annulus, on any curved face, so this case is refused (on `main` too).
/// Held here so it stays a typed refusal with both operands unchanged,
/// never a wrong solid.
#[test]
fn nested_section_loops_are_refused() {
    for (lo, hi) in [(5.3, 5.7), (5.99, 5.995)] {
        for op in [BooleanOp::Fuse, BooleanOp::Cut, BooleanOp::Intersect] {
            for swap in [false, true] {
                let what = format!("slab {lo}..{hi} {op:?} swapped {swap}");
                let mut topo = Topology::new();
                let torus = make_torus(&mut topo, 5.0, 1.0, 16).unwrap();
                let slab = make_box(&mut topo, hi - lo, 8.0, 4.0).unwrap();
                transform_solid(&mut topo, slab, &Mat4::translation(lo, -4.0, -2.0)).unwrap();
                let (a, b) = if swap { (slab, torus) } else { (torus, slab) };
                let faces = (
                    solid_faces(&topo, a).unwrap(),
                    solid_faces(&topo, b).unwrap(),
                );
                let result = boolean(&mut topo, op, a, b);
                assert!(result.is_err(), "{what}: built {result:?}");
                assert_eq!(
                    (
                        solid_faces(&topo, a).unwrap(),
                        solid_faces(&topo, b).unwrap()
                    ),
                    faces,
                    "{what}: operands changed"
                );
                let torus_mass = mass_properties(&topo, torus).unwrap().mass;
                let slab_mass = mass_properties(&topo, slab).unwrap().mass;
                assert!(
                    (torus_mass - torus_volume(5.0, 1.0)).abs() <= 1e-9 * torus_mass,
                    "{what}: torus {torus_mass}"
                );
                assert!(
                    (slab_mass - (hi - lo) * 32.0).abs() <= 1e-9 * slab_mass,
                    "{what}: slab {slab_mass}"
                );
            }
        }
    }
}

/// The independent integral against two exact limits: a plane through the
/// axis takes half the tube, and one at the outer equator takes none.
#[test]
fn tube_integral_matches_its_limits() {
    let whole = torus_volume(15.0, 4.0);
    assert!((tube_beyond_plane(15.0, 4.0, 0.0) * 2.0 - whole).abs() < 1e-9 * whole);
    assert!(tube_beyond_plane(15.0, 4.0, 19.0).abs() < 1e-12);
    // Against a second integral in tube coordinates (radius r' about the
    // core circle, angle β round it, α about the axis): a midpoint sum,
    // which the kink of acos(d / ρ) at the plane holds to about 1e-6.
    let (big, small, d) = (15.0, 4.0, 16.0);
    let (n, m) = (600, 1200);
    let mut grid = 0.0;
    for i in 0..n {
        let rp = (f64::from(i) + 0.5) * small / f64::from(n);
        for j in 0..m {
            let beta = (f64::from(j) + 0.5) * 2.0 * PI / f64::from(m);
            let rho = rp.mul_add(beta.cos(), big);
            if rho > d {
                grid += 2.0 * (d / rho).acos() * rp * rho;
            }
        }
    }
    grid *= small / f64::from(n) * 2.0 * PI / f64::from(m);
    let simpson = tube_beyond_plane(big, small, d);
    assert!(
        (simpson - grid).abs() < 5e-6 * simpson,
        "{simpson} vs {grid}"
    );
}
