//! Regression: a half-ring arch handle on a lid (the AI CAD demo's
//! `join-handle-loop-0` and `join-handle-loop-1`), and a whole ring passing
//! through the lid.
//!
//! The arch is a torus standing on its edge (axis along `y`) with the half
//! below its axis cut away: a torus *meridian band*, bounded by two circles
//! that each wind round the tube once. Fused to a lid:
//!
//! * **Feet on the lid top** (`loop-1`): the lid's top face is cut by the
//!   arch's foot circles. The plane's section with the torus face was fed
//!   back to the torus as a spline retracing its own boundary circle, and
//!   the lid top with two spline loops was declined by the planar
//!   arrangement's separation gate, which only read lines and circles.
//! * **Feet sunk into the lid** (`loop-0`): the lid top cuts the band in two
//!   loops that each wind round the tube. The splitter read every closed
//!   loop on a torus as a disc, so the band never split; the band's own
//!   extent was unknown to phase FF and the ray classifier, so sections and
//!   points beyond its foot circles were read as on it.
//! * **A whole ring through the lid**: the lid's top and bottom each cut the
//!   ring in two tube-winding loops, splitting it into four bands.
//!
//! A torus band between tube-winding loops is now split into its bands,
//! read by its window about the axis in phase FF and in the classifier, a
//! spline section that retraces a face's own boundary is not fed back to
//! it, and the planar separation gate bounds positive-weight spline loops
//! by their control hulls.
//!
//! Each result is held to a closed form or an independent integral, strict
//! validation, a closed manifold mesh, its face census and ray-cast probes,
//! at three scales, two placements and both operand orders.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::blend_ops::fillet_cascade;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::mass_properties;
use remus_operations::primitives::{make_box, make_cylinder, make_torus};
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::{rotation_degrees, transform_solid};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::solid::SolidId;

const BIG: f64 = 15.0;
const SMALL: f64 = 4.0;

/// Volume of the part of a solid torus (major `big`, minor `small`) lying
/// beyond a plane parallel to its axis at signed distance `d` from its
/// centre.
fn tube_beyond_plane(big: f64, small: f64, d: f64) -> f64 {
    if d < 0.0 {
        return 2.0 * PI * PI * big * small * small - tube_beyond_plane(big, small, -d);
    }
    // ρ = big + small·sin t; t = t₀ + (π/2 − t₀)·w² smooths the √ growth
    // of acos(d / ρ) at the plane.
    let lo = ((d - big) / small).clamp(-1.0, 1.0).asin();
    let span = PI / 2.0 - lo;
    let n = 2000;
    let h = 1.0 / f64::from(n);
    let f = |w: f64| {
        let t = (span * w).mul_add(w, lo);
        let rho = small.mul_add(t.sin(), big);
        let c = t.cos();
        8.0 * rho * small * small * c * c * (d / rho).min(1.0).acos() * span * w
    };
    let mut sum = f(0.0) + f(1.0);
    for i in 1..n {
        sum += f64::from(if i % 2 == 1 { 4 } else { 2 }) * f(h * f64::from(i));
    }
    sum * h / 3.0
}

/// The part of the torus between the planes at signed distances `a < b`.
fn tube_slab(a: f64, b: f64) -> f64 {
    tube_beyond_plane(BIG, SMALL, a) - tube_beyond_plane(BIG, SMALL, b)
}

fn torus_volume() -> f64 {
    2.0 * PI * PI * BIG * SMALL * SMALL
}

fn lid_volume() -> f64 {
    PI * 40.0 * 40.0 * 6.0
}

/// A torus standing on its edge, axis along `y`, centre `(0, 0, z)`.
fn ring(topo: &mut Topology, z: f64) -> SolidId {
    let torus = make_torus(topo, BIG, SMALL, 16).unwrap();
    let turn =
        rotation_degrees(Vec3::new(1.0, 0.0, 0.0), 90.0, Point3::new(0.0, 0.0, 0.0)).unwrap();
    transform_solid(topo, torus, &turn).unwrap();
    transform_solid(topo, torus, &Mat4::translation(0.0, 0.0, z)).unwrap();
    torus
}

/// The ring at `z` less its half below `z`, as the demo cuts it.
fn arch(topo: &mut Topology, z: f64) -> SolidId {
    let torus = ring(topo, z);
    let below = make_box(topo, 60.0, 20.0, 25.0).unwrap();
    transform_solid(topo, below, &Mat4::translation(-30.0, -10.0, z - 25.0)).unwrap();
    boolean(topo, BooleanOp::Cut, torus, below).unwrap()
}

fn place(topo: &mut Topology, solid: SolidId, scale: f64, at: Vec3) {
    transform_solid(topo, solid, &Mat4::scale(scale, scale, scale)).unwrap();
    transform_solid(topo, solid, &Mat4::translation(at.x(), at.y(), at.z())).unwrap();
}

/// Census (planes, cylinders, tori, other), validation, a closed manifold
/// mesh, the volume and the probes.
fn check(
    what: &str,
    topo: &Topology,
    body: SolidId,
    census: [usize; 4],
    volume: f64,
    probes: &[(Point3, bool)],
) {
    let mut seen = [0; 4];
    for f in solid_faces(topo, body).unwrap() {
        match topo.face(f).unwrap().surface().type_tag() {
            "plane" => seen[0] += 1,
            "cylinder" => seen[1] += 1,
            "torus" => seen[2] += 1,
            _ => seen[3] += 1,
        }
    }
    assert_eq!(seen, census, "{what}: face census");
    let report = validate_solid(topo, body).unwrap();
    assert!(report.is_valid(), "{what}: {:#?}", report.issues);
    let mesh = tessellate_solid(topo, body, 0.002 * volume.cbrt()).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0, "{what}: open mesh");
    assert_eq!(
        non_manifold_edge_count(&mesh),
        0,
        "{what}: non-manifold mesh"
    );
    // A plane parallel to the torus axis cuts the tube in quartic curves the
    // kernel fits, and the trimmed torus face is integrated over its fitted
    // trim: agreement to 5e-5, not to rounding.
    let mass = mass_properties(topo, body).unwrap().mass;
    assert!(
        (mass - volume).abs() <= 5e-5 * volume,
        "{what}: volume {mass} vs {volume}"
    );
    for &(p, inside) in probes {
        let got = classify_point(topo, body, p, &ClassifyOptions::default()).unwrap();
        let want = if inside {
            PointClassification::Inside
        } else {
            PointClassification::Outside
        };
        assert_eq!(got, want, "{what}: probe {p:?}");
    }
}

/// Fuse a plain lid (radius 40, height 6) with a handle built by `handle`
/// at every scale, placement and operand order.
fn lid_and_handle(
    name: &str,
    handle: impl Fn(&mut Topology) -> SolidId,
    census: [usize; 4],
    volume: f64,
    probes: &[(Point3, bool)],
) {
    for scale in [0.1, 1.0, 10.0] {
        for at in [Vec3::new(0.0, 0.0, 0.0), Vec3::new(-250.0, 400.0, 75.0)] {
            for swap in [false, true] {
                let at = at * scale;
                let what = format!("{name} scale {scale} at {at:?} swapped {swap}");
                let mut topo = Topology::new();
                let lid = make_cylinder(&mut topo, 40.0, 6.0).unwrap();
                let handle = handle(&mut topo);
                place(&mut topo, lid, scale, at);
                place(&mut topo, handle, scale, at);
                let (a, b) = if swap { (handle, lid) } else { (lid, handle) };
                let body = boolean(&mut topo, BooleanOp::Fuse, a, b)
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                let probes: Vec<_> = probes
                    .iter()
                    .map(|&(p, inside)| {
                        (
                            Point3::new(
                                p.x().mul_add(scale, at.x()),
                                p.y().mul_add(scale, at.y()),
                                p.z().mul_add(scale, at.z()),
                            ),
                            inside,
                        )
                    })
                    .collect();
                check(&what, &topo, body, census, volume * scale.powi(3), &probes);
            }
        }
    }
}

/// `join-handle-loop-1`: the arch's feet stand on the lid top.
#[test]
fn arch_standing_on_a_lid() {
    let z = 6.0;
    lid_and_handle(
        "arch on lid",
        |topo| arch(topo, z),
        [2, 1, 1, 0],
        lid_volume() + torus_volume() / 2.0,
        &[
            (Point3::new(0.0, 0.0, z + BIG), true),
            (Point3::new(BIG, 0.0, z + 1.0), true),
            (Point3::new(-BIG, 0.0, z + 1.0), true),
            (Point3::new(BIG, 0.0, z - 1.0), true),
            (Point3::new(0.0, 0.0, z + 1.0), false),
            (Point3::new(0.0, 6.0, z + BIG), false),
            (Point3::new(30.0, 0.0, 3.0), true),
        ],
    );
}

/// `join-handle-loop-0`, on a plain lid: the arch's feet sink 1 into it.
#[test]
fn arch_sunk_into_a_lid() {
    let z = 5.0;
    lid_and_handle(
        "arch into lid",
        |topo| arch(topo, z),
        [2, 1, 1, 0],
        lid_volume() + torus_volume() / 2.0 - tube_slab(0.0, 1.0),
        &[
            (Point3::new(0.0, 0.0, z + BIG), true),
            (Point3::new(BIG, 0.0, 6.5), true),
            (Point3::new(BIG, 0.0, 5.5), true),
            (Point3::new(BIG, 0.0, 4.0), true),
            (Point3::new(0.0, 0.0, 7.0), false),
            (Point3::new(0.0, 6.0, z + BIG), false),
            (Point3::new(30.0, 0.0, 3.0), true),
        ],
    );
}

/// A whole ring through the lid: it rises 14 above the top and hangs 14
/// below the bottom.
#[test]
fn ring_through_a_lid() {
    let z = 5.0;
    lid_and_handle(
        "ring through lid",
        |topo| ring(topo, z),
        [2, 1, 2, 0],
        lid_volume() + torus_volume() - tube_slab(-z, 6.0 - z),
        &[
            (Point3::new(0.0, 0.0, z + BIG), true),
            (Point3::new(0.0, 0.0, z - BIG), true),
            (Point3::new(BIG, 0.0, 7.0), true),
            (Point3::new(BIG, 0.0, -1.0), true),
            (Point3::new(0.0, 0.0, 7.0), false),
            (Point3::new(0.0, 0.0, -1.0), false),
            (Point3::new(0.0, 6.0, z - BIG), false),
        ],
    );
}

/// `join-handle-loop-0` as the demo builds it: a lid whose top rim is
/// rounded (R2), fused with a lip below it, then the sunk arch.
#[test]
fn arch_sunk_into_a_rounded_lid_with_a_lip() {
    let mut topo = Topology::new();
    let lid = make_cylinder(&mut topo, 40.0, 6.0).unwrap();
    let rim: Vec<_> = solid_edges(&topo, lid)
        .unwrap()
        .into_iter()
        .filter(|&e| {
            let EdgeCurve::Circle(c) = topo.edge(e).unwrap().curve() else {
                return false;
            };
            (c.center().z() - 6.0).abs() < 1e-9
        })
        .collect();
    let lid = fillet_cascade(&mut topo, lid, &rim, 2.0).unwrap().solid;
    let lip = make_cylinder(&mut topo, 36.0, 4.0).unwrap();
    transform_solid(&mut topo, lip, &Mat4::translation(0.0, 0.0, -4.0)).unwrap();
    let base = boolean(&mut topo, BooleanOp::Fuse, lid, lip).unwrap();
    let handle = arch(&mut topo, 5.0);
    let body = boolean(&mut topo, BooleanOp::Fuse, base, handle).unwrap();
    // The round takes the spandrel between the rim's corner and its R2 arc
    // (area (1 − π/4)·4, centroid 2(10 − 3π)/(3(4 − π)) in from the corner)
    // round the rim, by Pappus.
    let spandrel = (1.0 - PI / 4.0) * 4.0;
    let inset = 2.0 * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    let rounded_lid = lid_volume() - 2.0 * PI * (40.0 - inset) * spandrel;
    check(
        "arch into rounded lid with lip",
        &topo,
        body,
        [3, 2, 2, 0],
        rounded_lid + PI * 36.0 * 36.0 * 4.0 + torus_volume() / 2.0 - tube_slab(0.0, 1.0),
        &[
            (Point3::new(0.0, 0.0, 20.0), true),
            (Point3::new(BIG, 0.0, 6.5), true),
            (Point3::new(0.0, 0.0, -2.0), true),
            (Point3::new(0.0, 0.0, 7.0), false),
            (Point3::new(39.9, 0.0, 5.9), false),
            (Point3::new(38.0, 0.0, -2.0), false),
        ],
    );
}

/// The slab integral against Pappus: the half beyond the axial plane is
/// half the torus.
#[test]
fn slab_integral_matches_pappus() {
    let half = tube_slab(0.0, BIG + SMALL);
    assert!((2.0 * half - torus_volume()).abs() < 1e-9 * torus_volume());
    assert!(
        (tube_slab(-(BIG + SMALL), BIG + SMALL) - torus_volume()).abs() < 1e-9 * torus_volume()
    );
}
