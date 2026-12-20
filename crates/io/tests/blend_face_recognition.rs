//! Per-face rolling-ball recognition with a whole-face bound (imported
//! feature editing, phase 4), on files read back with no history.
//!
//! - The equal-diameter pipe tee (`data/pipe-tee.step`) filleted fresh along
//!   its outer seam at R2, R4 and R10, written to STEP and read back: each
//!   run-out band is recognized at its radius with the two pipe walls as
//!   its candidate supports, concave, with a bound within the recognized
//!   tier.
//! - The R10 tee fixture (`data/pipe-tee-10-mm-fillet.step`, whose bands lie
//!   about 0.053 mm off a true R10 rolling ball) is read in the approximate
//!   tier with its bound reported.
//! - The hammer holder (`data/shapr3d_hammer_holder.step`) gets a reading or
//!   a typed refusal for every NURBS face. Its four R8 rounds lie within
//!   `t₁` of their rolling ball but turn off their cylinders by up to about
//!   0.07 rad near their run-out tips, over half a millimetre or more of
//!   rail: they are refused as not tangent, the turn seen both by the
//!   reader's witness and by an independent sample of the angle between the
//!   face's normal and the cylinder's along its boundary.
//!
//! Every bound is checked against an independent sampled distance: for the
//! tee, the distance from each sampled point to the closed-form centre curve
//! of a ball of the measured radius on both walls, `(±ρ cos φ, ρ sin φ,
//! ρ cos φ)` with `ρ = 15 + R`, compared with `R`. A sound bound is never
//! below it.

#![allow(
    clippy::expect_used,
    clippy::panic,
    clippy::print_stdout,
    clippy::unwrap_used
)]

use remus_io::step::reader::read_step;
use remus_io::step::writer::write_step;
use remus_math::vec::Point3;
use remus_operations::blend_face::{
    BLEND_FACE_TANGENT_ANGLE, BlendFaceReading, BlendFaceRefusalReason, BlendFaceTier,
    recognize_blend_faces,
};
use remus_operations::blend_ops::fillet_cascade;
use remus_operations::query::filter_filletable_edges;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

/// The pipes' outer radius.
const OUTER: f64 = 15.0;

/// Distance from `p` to the centre curve of a ball of radius `r` rolling on
/// both outer walls: two half ellipses in the planes `x = ±z`.
fn dist_to_centre_curve(p: Point3, r: f64) -> f64 {
    let rho = OUTER + r;
    let on_curve = |sign: f64, phi: f64| {
        let c = Point3::new(sign * rho * phi.cos(), rho * phi.sin(), rho * phi.cos());
        (p - c).length()
    };
    let half_pi = std::f64::consts::FRAC_PI_2;
    let mut best = f64::INFINITY;
    for sign in [-1.0, 1.0] {
        let samples = 4000;
        let step = std::f64::consts::PI / f64::from(samples);
        let (mut at, mut low) = (0, f64::INFINITY);
        for i in 0..=samples {
            let d = on_curve(sign, step.mul_add(f64::from(i), -half_pi));
            if d < low {
                (low, at) = (d, i);
            }
        }
        let centre = step.mul_add(f64::from(at), -half_pi);
        let (mut a, mut b) = ((centre - step).max(-half_pi), (centre + step).min(half_pi));
        let ratio = (5.0_f64.sqrt() - 1.0) / 2.0;
        for _ in 0..80 {
            let x1 = ratio.mul_add(-(b - a), b);
            let x2 = ratio.mul_add(b - a, a);
            if on_curve(sign, x1) < on_curve(sign, x2) {
                b = x2;
            } else {
                a = x1;
            }
        }
        best = best.min(low.min(on_curve(sign, a.midpoint(b))));
    }
    best
}

/// The largest sampled distance from a band to the tee's closed-form
/// rolling-ball surface of radius `r`.
fn sampled_tee_deviation(topo: &Topology, reading: &BlendFaceReading, r: f64) -> f64 {
    let FaceSurface::Nurbs(surface) = topo.face(reading.face).unwrap().surface() else {
        panic!("a reading is of a NURBS face");
    };
    let (u0, u1) = surface.domain_u();
    let (v0, v1) = surface.domain_v();
    let mut worst = 0.0_f64;
    for i in 0..=12 {
        for j in 0..=600 {
            let u = (f64::from(i) / 12.0).mul_add(u1 - u0, u0);
            let v = (f64::from(j) / 600.0).mul_add(v1 - v0, v0);
            let p = surface.evaluate(u, v);
            worst = worst.max((dist_to_centre_curve(p, r) - r).abs());
        }
    }
    worst
}

fn cylinder_radius(topo: &Topology, face: FaceId) -> Option<f64> {
    match topo.face(face).unwrap().surface() {
        FaceSurface::Cylinder(c) => Some(c.radius()),
        _ => None,
    }
}

/// The largest angle between a NURBS face's normal and a cylinder carrier
/// of the solid that its boundary lies on (within 1e-3), sampled just inside
/// each side of its parameter rectangle, leaving out the first and last
/// hundredth along it (where a run-out tip's normal is not defined).
fn sampled_contact_angle(topo: &Topology, solid: SolidId, face: FaceId) -> f64 {
    let FaceSurface::Nurbs(surface) = topo.face(face).unwrap().surface() else {
        panic!("not a NURBS face");
    };
    let cylinders: Vec<_> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter_map(|f| match topo.face(f).unwrap().surface() {
            FaceSurface::Cylinder(c) => Some(c.clone()),
            _ => None,
        })
        .collect();
    let ((u0, u1), (v0, v1)) = (surface.domain_u(), surface.domain_v());
    let inset = 1e-6;
    let mut largest = 0.0_f64;
    for side in 0..4 {
        for k in 1..=98 {
            let t = f64::from(k) / 99.0;
            let (u, v) = match side {
                0 => (u0 + inset * (u1 - u0), v0 + t * (v1 - v0)),
                1 => (u1 - inset * (u1 - u0), v0 + t * (v1 - v0)),
                2 => (u0 + t * (u1 - u0), v0 + inset * (v1 - v0)),
                _ => (u0 + t * (u1 - u0), v1 - inset * (v1 - v0)),
            };
            let point = surface.evaluate(u, v);
            let Ok(normal) = surface.normal(u, v) else {
                continue;
            };
            for cylinder in &cylinders {
                let (cu, cv) = cylinder.project_point(point);
                if (cylinder.evaluate(cu, cv) - point).length() < 1e-3 {
                    let cos = normal.dot(cylinder.normal(cu, cv)).abs().min(1.0);
                    largest = largest.max(cos.acos());
                }
            }
        }
    }
    largest
}

/// The tee filleted along its outer seam at `r`, then written to STEP and
/// read back with no history.
fn round_tripped_tee(r: f64) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let solid = read_step(include_str!("data/pipe-tee.step"), &mut topo).unwrap()[0];
    let edges: Vec<_> = solid_edges(&topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            matches!(topo.edge(edge).unwrap().curve(),
                EdgeCurve::Ellipse(ellipse) if (ellipse.semi_minor() - OUTER).abs() < 1e-9)
        })
        .collect();
    let edges = filter_filletable_edges(&topo, solid, &edges).unwrap();
    let filleted = fillet_cascade(&mut topo, solid, &edges, r).unwrap().solid;
    let text = write_step(&topo, &[filleted]).unwrap();
    let mut reread = Topology::new();
    let solids = read_step(&text, &mut reread).unwrap();
    assert_eq!(solids.len(), 1);
    (reread, solids[0])
}

#[test]
fn fresh_tee_fillets_round_tripped_through_step_are_recognized() {
    for r in [2.0, 4.0, 10.0] {
        let (topo, solid) = round_tripped_tee(r);
        let results = recognize_blend_faces(&topo, solid).unwrap();
        assert_eq!(
            results.len(),
            2,
            "R{r}: the two run-out bands are the NURBS faces"
        );
        for result in &results {
            let reading = result
                .as_ref()
                .unwrap_or_else(|refusal| panic!("R{r}: {refusal}"));
            println!(
                "R{r}: face {} radius {:.9} bound {:.3e} tier {:?} patches {}",
                reading.face.index(),
                reading.radius,
                reading.deviation_bound,
                reading.tier,
                reading.patches
            );
            assert_eq!(reading.tier, BlendFaceTier::Recognized, "R{r}: {reading:?}");
            assert!(reading.deviation_bound <= reading.limits.recognized);
            assert!(
                (reading.radius - r).abs() <= reading.limits.recognized,
                "R{r}: measured radius {}",
                reading.radius
            );
            assert!(!reading.convex, "R{r}: a fillet of the seam is concave");
            for support in reading.supports.iter().flatten() {
                assert_eq!(cylinder_radius(&topo, *support), Some(OUTER));
            }
            let sampled = sampled_tee_deviation(&topo, reading, reading.radius);
            assert!(
                sampled <= reading.deviation_bound,
                "R{r}: sampled deviation {sampled:.3e} above the bound {:.3e}",
                reading.deviation_bound
            );
        }
    }
}

#[test]
fn the_r10_fixture_is_approximate_with_its_bound_reported() {
    let mut topo = Topology::new();
    let solids = read_step(include_str!("data/pipe-tee-10-mm-fillet.step"), &mut topo).unwrap();
    let results = recognize_blend_faces(&topo, solids[0]).unwrap();
    assert_eq!(results.len(), 2);
    for result in &results {
        let reading = result
            .as_ref()
            .unwrap_or_else(|refusal| panic!("R10 fixture: {refusal}"));
        let sampled = sampled_tee_deviation(&topo, reading, reading.radius);
        println!(
            "R10 fixture: face {} radius {:.6} bound {:.4} sampled {:.4} tier {:?} patches {}",
            reading.face.index(),
            reading.radius,
            reading.deviation_bound,
            sampled,
            reading.tier,
            reading.patches
        );
        assert_eq!(reading.tier, BlendFaceTier::Approximate, "{reading:?}");
        assert!((reading.radius - 10.0).abs() < 0.1, "{reading:?}");
        assert!(reading.deviation_bound > reading.limits.recognized);
        assert!(reading.deviation_bound <= reading.limits.approximate);
        assert!(
            sampled <= reading.deviation_bound,
            "sampled {sampled} above the bound"
        );
        assert!(!reading.convex);
        for support in reading.supports.iter().flatten() {
            assert_eq!(cylinder_radius(&topo, *support), Some(OUTER));
        }
    }
}

#[test]
fn every_hammer_holder_nurbs_face_is_read_or_refused_by_name() {
    let mut topo = Topology::new();
    let solids = read_step(include_str!("data/shapr3d_hammer_holder.step"), &mut topo).unwrap();
    let mut readings = 0;
    let mut past_limit = 0;
    let mut not_tangent = Vec::new();
    let mut other_refusals = 0;
    let mut total = 0;
    for &solid in &solids {
        for result in recognize_blend_faces(&topo, solid).unwrap() {
            total += 1;
            match result {
                Ok(reading) => {
                    println!("{reading:?}");
                    readings += 1;
                }
                Err(refusal) => {
                    println!("{refusal}");
                    match refusal.reason {
                        // Every face the reader is given is a NURBS face.
                        BlendFaceRefusalReason::NotFreeform => {
                            panic!("a NURBS face refused as not freeform: {refusal}")
                        }
                        BlendFaceRefusalReason::NotWithinBound { bound, limit, .. } => {
                            assert!(bound > limit, "{refusal}");
                            past_limit += 1;
                        }
                        BlendFaceRefusalReason::NotTangent {
                            radius,
                            angle,
                            limit,
                            ..
                        } => {
                            // The reader's witness and an independent
                            // sample both see the side turn past the limit.
                            assert!(angle > limit, "{refusal}");
                            let sampled = sampled_contact_angle(&topo, solid, refusal.face);
                            println!("  sampled contact angle {sampled:.4}");
                            not_tangent.push((radius, sampled));
                        }
                        _ => other_refusals += 1,
                    }
                }
            }
        }
    }
    println!(
        "hammer holder: {total} NURBS faces, {readings} read, {past_limit} past the limit, \
         {} not tangent, {other_refusals} other refusals",
        not_tangent.len()
    );
    assert_eq!(total, 42);
    // The four R8 rounds: refused as not tangent, each genuinely turning off
    // its cylinder by more than the limit where it was sampled.
    assert_eq!(readings, 0);
    assert_eq!(not_tangent.len(), 4);
    for (radius, sampled) in not_tangent {
        assert!((radius - 8.0).abs() < 0.01, "R{radius}");
        assert!(sampled > BLEND_FACE_TANGENT_ANGLE, "sampled {sampled}");
    }
    assert_eq!(readings + past_limit + 4 + other_refusals, total);
}
