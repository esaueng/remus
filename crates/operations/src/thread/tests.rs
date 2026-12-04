#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::FRAC_PI_2;

use remus_math::mat::Mat4;

use super::*;
use crate::measure::solid_volume;
use crate::primitives::{make_box, make_cylinder};
use crate::tessellate::{is_watertight, tessellate_solid_with_tolerance};
use crate::transform::transform_solid;
use crate::validate::validate_solid;

fn cylinder_face(topo: &Topology, solid: SolidId, radius: f64) -> FaceId {
    let matches: Vec<_> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&f| match topo.face(f).unwrap().surface() {
            FaceSurface::Cylinder(c) => (c.radius() - radius).abs() < 1e-9,
            _ => false,
        })
        .collect();
    assert_eq!(matches.len(), 1, "one cylinder face of radius {radius}");
    matches[0]
}

fn volume(topo: &Topology, solid: SolidId) -> f64 {
    solid_volume(topo, solid, 1e-4).unwrap()
}

fn assert_valid_and_watertight(topo: &Topology, solid: SolidId) {
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{:?}", report.issues);
    let mesh = tessellate_solid_with_tolerance(topo, solid, 0.01, 0.2).unwrap();
    assert!(is_watertight(&mesh));
}

/// Area enclosed by the exact transverse outline, in closed form: an arc of
/// angle `Δθ` encloses `r²Δθ/2` with the axis, a linear spiral from `r₀` to
/// `r₁` encloses `Δθ(r₀² + r₀r₁ + r₁²)/6`, a radial step nothing. An axial
/// width `w` covers `Δθ = 2πw/lead`.
fn outline_area(form: &ThreadForm, crest: f64, root: f64) -> f64 {
    let lead = form.lead();
    let angle = |w: f64| TAU * w / lead;
    let depth = (crest - root).abs();
    let flank = |a: f64| {
        angle(depth * a.tan()) / 6.0 * root.mul_add(root, crest.mul_add(crest, crest * root))
    };
    let per_pitch = 0.5 * crest * crest * angle(form.crest_width)
        + 0.5 * root * root * angle(form.root_width())
        + flank(form.upper_flank_angle)
        + flank(form.lower_flank_angle);
    f64::from(form.starts) * per_pitch
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

fn boss(topo: &mut Topology, radius: f64, height: f64) -> (SolidId, FaceId) {
    let body = make_cylinder(topo, radius, height).unwrap();
    (body, cylinder_face(topo, body, radius))
}

/// A tube of `outer` radius with a bore of `bore` radius, `height` tall.
fn bored(topo: &mut Topology, outer: f64, bore: f64, height: f64) -> (SolidId, FaceId) {
    let blank = make_cylinder(topo, outer, height).unwrap();
    let hole = make_cylinder(topo, bore, height + 2.0).unwrap();
    transform_solid(topo, hole, &Mat4::translation(0.0, 0.0, -1.0)).unwrap();
    let body = boolean(topo, BooleanOp::Cut, blank, hole).unwrap();
    (body, cylinder_face(topo, body, bore))
}

fn tight(form: &ThreadForm) -> CylinderThreadOptions {
    CylinderThreadOptions {
        tolerance: Some(1e-7 * form.pitch),
        ..CylinderThreadOptions::default()
    }
}

#[test]
fn iso_m6_external_volume_is_the_outline_area_times_length() {
    let mut topo = Topology::new();
    let (r, h) = (3.0, 8.0);
    let (body, face) = boss(&mut topo, r, h);
    let form = ThreadForm::iso_metric(1.0, ThreadKind::External);
    let outcome = cut_thread(&mut topo, body, face, &form, &tight(&form)).unwrap();
    assert!(outcome.glued);
    let g = &outcome.geometry;
    assert_eq!(g.kind, ThreadKind::External);
    assert!((g.major_diameter - 6.0).abs() < 1e-12);
    assert!((g.minor_diameter - 2.0f64.mul_add(-form.depth, 6.0)).abs() < 1e-12);
    assert!((g.root_width - 0.25).abs() < 1e-12);
    assert!((g.turns - 8.0).abs() < 1e-12);
    assert!(outcome.deviation_bound < 1e-7);
    let expected = outline_area(&form, r, r - form.depth) * h;
    let got = volume(&topo, outcome.solid);
    assert!(rel(got, expected) < 1e-6, "{got} vs {expected}");
    assert_valid_and_watertight(&topo, outcome.solid);
}

#[test]
fn iso_m6_internal_volume_removes_the_outline_from_the_bore() {
    let mut topo = Topology::new();
    let form = ThreadForm::iso_metric(1.0, ThreadKind::Internal);
    let (outer, h) = (6.0, 6.0);
    let minor = 3.0 - form.depth;
    let (body, face) = bored(&mut topo, outer, minor, h);
    let outcome = cut_thread(&mut topo, body, face, &form, &tight(&form)).unwrap();
    assert!(outcome.glued);
    let g = &outcome.geometry;
    assert_eq!(g.kind, ThreadKind::Internal);
    assert!((g.major_diameter - 6.0).abs() < 1e-9);
    assert!((g.minor_diameter - 2.0 * minor).abs() < 1e-9);
    assert!((g.root_width - 0.125).abs() < 1e-12);
    let expected = PI * outer * outer * h - outline_area(&form, minor, 3.0) * h;
    let got = volume(&topo, outcome.solid);
    assert!(rel(got, expected) < 1e-6, "{got} vs {expected}");
    assert_valid_and_watertight(&topo, outcome.solid);
}

#[test]
fn turned_down_left_hand_two_start_band_keeps_collars() {
    let mut topo = Topology::new();
    let (r, h) = (5.0, 12.0);
    let (body, face) = boss(&mut topo, r, h);
    let form = ThreadForm {
        starts: 2,
        hand: ThreadHand::Left,
        ..ThreadForm::iso_metric(1.5, ThreadKind::External)
    };
    let (offset, length, major) = (2.0, 7.0, 9.6);
    let options = CylinderThreadOptions {
        major_diameter: Some(major),
        offset,
        length: Some(length),
        ..CylinderThreadOptions::default()
    };
    let outcome = cut_thread(&mut topo, body, face, &form, &options).unwrap();
    assert!(outcome.glued, "a turned-down band glues onto its collars");
    assert!((outcome.geometry.lead - 3.0).abs() < 1e-12);
    let crest = 0.5 * major;
    let expected =
        PI * r * r * (h - length) + outline_area(&form, crest, crest - form.depth) * length;
    let got = volume(&topo, outcome.solid);
    // The default tolerance: a deviation bound over roughly the thread's
    // swept area.
    assert!(rel(got, expected) < 2e-4, "{got} vs {expected}");
    assert_valid_and_watertight(&topo, outcome.solid);
    // The collars keep the boss diameter on either side of the band.
    for z in [1.0, 10.5] {
        let inside = Point3::new(r - 0.05, 0.0, z);
        assert_eq!(
            classify_point(&topo, outcome.solid, inside, 0.01, 1e-6).unwrap(),
            PointClassification::Inside
        );
    }
}

/// A print-oriented form: a 45° lower flank (no overhang steeper than 45°
/// with the axis up), a square upper flank and wide crest and root flats.
#[test]
fn print_form_with_square_flank_and_sharp_root_builds() {
    let mut topo = Topology::new();
    let (r, h) = (4.0, 6.0);
    let (body, face) = boss(&mut topo, r, h);
    let form = ThreadForm {
        pitch: 2.0,
        depth: 0.8,
        crest_width: 0.6,
        upper_flank_angle: 0.0,
        lower_flank_angle: PI / 4.0,
        starts: 1,
        hand: ThreadHand::Right,
    };
    assert!((form.root_width() - 0.6).abs() < 1e-12);
    let outcome = cut_thread(
        &mut topo,
        body,
        face,
        &form,
        &CylinderThreadOptions::default(),
    )
    .unwrap();
    let expected = outline_area(&form, r, r - form.depth) * h;
    let got = volume(&topo, outcome.solid);
    assert!(rel(got, expected) < 2e-4, "{got} vs {expected}");
    assert_valid_and_watertight(&topo, outcome.solid);

    // A sharp crest (no flat) also builds.
    let mut topo = Topology::new();
    let (body, face) = boss(&mut topo, r, h);
    let sharp = ThreadForm {
        crest_width: 0.0,
        ..form
    };
    let outcome = cut_thread(
        &mut topo,
        body,
        face,
        &sharp,
        &CylinderThreadOptions::default(),
    )
    .unwrap();
    let expected = outline_area(&sharp, r, r - sharp.depth) * h;
    let got = volume(&topo, outcome.solid);
    assert!(rel(got, expected) < 2e-4, "{got} vs {expected}");
    assert_valid_and_watertight(&topo, outcome.solid);
}

fn refusal(result: Result<ThreadOutcome, ThreadError>) -> ThreadRefusal {
    match result {
        Err(ThreadError::Refused { code, .. }) => code,
        Err(other) => panic!("expected a refusal, got {other}"),
        Ok(_) => panic!("expected a refusal, got a thread"),
    }
}

#[test]
fn refusals_leave_the_topology_unchanged() {
    let mut topo = Topology::new();
    let (body, face) = boss(&mut topo, 3.0, 8.0);
    let before = topo.num_faces();
    let iso = ThreadForm::iso_metric(1.0, ThreadKind::External);
    let defaults = CylinderThreadOptions::default();

    let closed = ThreadForm {
        crest_width: 0.9,
        ..iso.clone()
    };
    assert_eq!(
        refusal(cut_thread(&mut topo, body, face, &closed, &defaults)),
        ThreadRefusal::RootClosed
    );
    let big = CylinderThreadOptions {
        major_diameter: Some(6.5),
        ..defaults.clone()
    };
    assert_eq!(
        refusal(cut_thread(&mut topo, body, face, &iso, &big)),
        ThreadRefusal::CylinderTooSmall
    );
    let long = CylinderThreadOptions {
        offset: 2.0,
        length: Some(7.0),
        ..defaults.clone()
    };
    assert_eq!(
        refusal(cut_thread(&mut topo, body, face, &iso, &long)),
        ThreadRefusal::SpanOutsideFace
    );
    let deep = ThreadForm {
        depth: 3.5,
        upper_flank_angle: 0.0,
        lower_flank_angle: 0.0,
        ..iso.clone()
    };
    assert_eq!(
        refusal(cut_thread(&mut topo, body, face, &deep, &defaults)),
        ThreadRefusal::TooDeep
    );
    let cap = solid_faces(&topo, body)
        .unwrap()
        .into_iter()
        .find(|&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Plane { .. }))
        .unwrap();
    assert_eq!(
        refusal(cut_thread(&mut topo, body, cap, &iso, &defaults)),
        ThreadRefusal::NotACylinder
    );
    let reversed = CylinderThreadOptions {
        length: Some(-1.0),
        ..defaults
    };
    assert_eq!(
        refusal(cut_thread(&mut topo, body, face, &iso, &reversed)),
        ThreadRefusal::InvalidParameter
    );
    assert_eq!(before, topo.num_faces());
}

#[test]
fn cross_hole_in_the_band_refuses() {
    let mut topo = Topology::new();
    let (body, _) = boss(&mut topo, 3.0, 8.0);
    let slot = make_box(&mut topo, 10.0, 1.0, 1.0).unwrap();
    transform_solid(&mut topo, slot, &Mat4::translation(-5.0, -0.5, 3.5)).unwrap();
    let body = boolean(&mut topo, BooleanOp::Cut, body, slot).unwrap();
    let face = cylinder_face(&topo, body, 3.0);
    let iso = ThreadForm::iso_metric(1.0, ThreadKind::External);
    assert_eq!(
        refusal(cut_thread(
            &mut topo,
            body,
            face,
            &iso,
            &CylinderThreadOptions::default()
        )),
        ThreadRefusal::FeaturesInThreadRegion
    );
}

/// A long thread: twenty-four turns, so forty-eight ring segments.
#[test]
fn long_thread_stacks_segments() {
    let mut topo = Topology::new();
    let (r, h) = (2.5, 19.2);
    let (body, face) = boss(&mut topo, r, h);
    let form = ThreadForm::iso_metric(0.8, ThreadKind::External);
    let outcome = cut_thread(
        &mut topo,
        body,
        face,
        &form,
        &CylinderThreadOptions::default(),
    )
    .unwrap();
    assert!((outcome.geometry.turns - 24.0).abs() < 1e-12);
    let expected = outline_area(&form, r, r - form.depth) * h;
    let got = volume(&topo, outcome.solid);
    assert!(rel(got, expected) < 2e-4, "{got} vs {expected}");
    assert_valid_and_watertight(&topo, outcome.solid);
}

/// An internal thread over the middle of a bore glues onto the bore's
/// collars on both sides.
#[test]
fn internal_band_between_collars() {
    let mut topo = Topology::new();
    let form = ThreadForm::iso_metric(1.25, ThreadKind::Internal);
    let (outer, h) = (8.0, 12.0);
    let bore = 3.5;
    let (body, face) = bored(&mut topo, outer, bore, h);
    let major = 2.0 * (bore + 0.05 + form.depth);
    let options = CylinderThreadOptions {
        major_diameter: Some(major),
        offset: 3.0,
        length: Some(5.0),
        ..CylinderThreadOptions::default()
    };
    let outcome = cut_thread(&mut topo, body, face, &form, &options).unwrap();
    assert!(outcome.glued);
    let crest = 0.5 * major - form.depth;
    let expected = PI * (outer * outer - bore * bore) * h
        - (outline_area(&form, crest, 0.5 * major) - PI * bore * bore) * 5.0;
    let got = volume(&topo, outcome.solid);
    assert!(rel(got, expected) < 2e-4, "{got} vs {expected}");
    assert_valid_and_watertight(&topo, outcome.solid);
}

/// A crest flush with a collar (a bolt's shank at the major diameter, a
/// tapped hole whose bore continues past the thread) glues on, the step
/// splitting into crescents between the crest arcs.
#[test]
fn flush_collars_split_into_crescents() {
    for internal in [false, true] {
        for phase in [0.0, 1.0, 2.5] {
            let mut topo = Topology::new();
            let kind = if internal {
                ThreadKind::Internal
            } else {
                ThreadKind::External
            };
            let form = ThreadForm::iso_metric(1.0, kind);
            let h = 10.0;
            let (body, face) = if internal {
                bored(&mut topo, 6.0, 3.0 - form.depth, h)
            } else {
                boss(&mut topo, 3.0, h)
            };
            let (offset, length) = (2.0, 5.3);
            let options = CylinderThreadOptions {
                offset,
                length: Some(length),
                phase,
                ..CylinderThreadOptions::default()
            };
            let outcome = cut_thread(&mut topo, body, face, &form, &options).unwrap();
            assert!(outcome.glued, "internal={internal} phase={phase}");
            let expected = if internal {
                let minor = 3.0 - form.depth;
                PI * 36.0 * h
                    - PI * minor * minor * (h - length)
                    - outline_area(&form, minor, 3.0) * length
            } else {
                PI * 9.0 * (h - length) + outline_area(&form, 3.0, 3.0 - form.depth) * length
            };
            let got = volume(&topo, outcome.solid);
            assert!(
                rel(got, expected) < 2e-4,
                "internal={internal} phase={phase}: {got} vs {expected}"
            );
            assert_valid_and_watertight(&topo, outcome.solid);
        }
    }
}

/// The thread surface's radius at `(θ, z)` in the frame of a thread cut
/// with phase 0: the axial profile (crest flat, upper flank, root flat,
/// lower flank) at `z − θ/k`, independent of the kernel's outline code.
fn thread_radius(form: &ThreadForm, crest: f64, root: f64, theta: f64, z: f64) -> f64 {
    let k = match form.hand {
        ThreadHand::Right => TAU / form.lead(),
        ThreadHand::Left => -TAU / form.lead(),
    };
    let u = (z - theta / k).rem_euclid(form.pitch);
    let depth = (crest - root).abs();
    let upper = depth * form.upper_flank_angle.tan();
    let lower = depth * form.lower_flank_angle.tan();
    let a = form.crest_width;
    let b = a + upper;
    let c = b + form.root_width();
    if u < a {
        crest
    } else if u < b {
        crest + (root - crest) * (u - a) / upper
    } else if u < c {
        root
    } else {
        root + (crest - root) * (u - c) / lower
    }
}

/// Volume of a thread's material between radii `inner` and the thread
/// surface (external) or the thread surface and `outer` (internal) over
/// `[0, length]`, clipped by `cone(z)`, by midpoint quadrature in `θ` and
/// `z`.
fn chamfered_volume(
    form: &ThreadForm,
    kind: ThreadKind,
    crest: f64,
    root: f64,
    bound: f64,
    length: f64,
    cone: impl Fn(f64) -> f64,
) -> f64 {
    let (nz, nt) = (4000_usize, 4000_usize);
    let dz = length / nz as f64;
    let dt = TAU / nt as f64;
    let mut total = 0.0;
    for iz in 0..nz {
        let z = (iz as f64 + 0.5) * dz;
        let c = cone(z);
        let mut area = 0.0;
        for it in 0..nt {
            let theta = (it as f64 + 0.5) * dt;
            let r = thread_radius(form, crest, root, theta, z);
            area += match kind {
                ThreadKind::External => 0.5 * (r.min(c).powi(2) - bound * bound),
                ThreadKind::Internal => 0.5 * (bound * bound - r.max(c).powi(2)),
            } * dt;
        }
        total += area * dz;
    }
    total
}

/// As [`chamfered_volume`] for any end finishes: `clip(r, z)` is the radius
/// of the material's boundary where the thread's own is `r` at height `z`.
fn finished_volume(
    form: &ThreadForm,
    kind: ThreadKind,
    crest: f64,
    root: f64,
    bound: f64,
    length: f64,
    clip: impl Fn(f64, f64) -> f64,
) -> f64 {
    let (nz, nt) = (4000_usize, 4000_usize);
    let dz = length / nz as f64;
    let dt = TAU / nt as f64;
    let mut total = 0.0;
    for iz in 0..nz {
        let z = (iz as f64 + 0.5) * dz;
        let mut area = 0.0;
        for it in 0..nt {
            let theta = (it as f64 + 0.5) * dt;
            let r = clip(thread_radius(form, crest, root, theta, z), z);
            area += match kind {
                ThreadKind::External => 0.5 * (r * r - bound * bound),
                ThreadKind::Internal => 0.5 * (bound * bound - r * r),
            } * dt;
        }
        total += area * dz;
    }
    total
}

fn both_chamfers(angle: f64) -> CylinderThreadOptions {
    let chamfer = ThreadEnd::Chamfer { angle };
    CylinderThreadOptions {
        start: chamfer,
        end: chamfer,
        ..CylinderThreadOptions::default()
    }
}

#[test]
fn chamfered_external_ends_taper_into_the_cone() {
    let mut topo = Topology::new();
    let (r, h) = (3.0, 8.0);
    let (body, face) = boss(&mut topo, r, h);
    let form = ThreadForm::iso_metric(1.0, ThreadKind::External);
    let outcome = cut_thread(&mut topo, body, face, &form, &both_chamfers(PI / 4.0)).unwrap();
    assert!(outcome.glued);
    assert_valid_and_watertight(&topo, outcome.solid);
    let root = r - form.depth;
    let at_end = root - 0.05 * form.depth;
    let expected = chamfered_volume(&form, ThreadKind::External, r, root, 0.0, h, |z| {
        at_end + z.min(h - z)
    });
    // The face integrals measure the body (its shell closes, see
    // `chamfer_cones_integrate_their_own_region`): 6.2e-6 from the
    // quadrature, which itself sits within 4e-8 of its converged value.
    let got = volume(&topo, outcome.solid);
    assert!(rel(got, expected) < 2e-5, "{got} vs {expected}");
    // The two chamfers take about 1.9 volume units off the plain body.
    let plain = outline_area(&form, r, root) * h;
    assert!(plain - got > 1.5, "{plain} vs {got}");
    // On each end plane the chamfer clears the crest: a point just inside
    // the crest radius there is air, a point inside the cone is material.
    for z in [1e-3, h - 1e-3] {
        let air = Point3::new(r - 0.02, 0.0, z);
        let core = Point3::new(at_end - 0.02, 0.0, z);
        assert_eq!(
            classify_point(&topo, outcome.solid, air, 0.01, 1e-6).unwrap(),
            PointClassification::Outside
        );
        assert_eq!(
            classify_point(&topo, outcome.solid, core, 0.01, 1e-6).unwrap(),
            PointClassification::Inside
        );
    }
}

#[test]
fn chamfered_internal_ends_countersink_the_thread() {
    let mut topo = Topology::new();
    let form = ThreadForm::iso_metric(1.0, ThreadKind::Internal);
    let (outer, h) = (6.0, 6.0);
    let minor = 3.0 - form.depth;
    let (body, face) = bored(&mut topo, outer, minor, h);
    let outcome = cut_thread(&mut topo, body, face, &form, &both_chamfers(PI / 4.0)).unwrap();
    assert!(outcome.glued);
    assert_valid_and_watertight(&topo, outcome.solid);
    let at_end = 3.0 + 0.05 * form.depth;
    let expected = chamfered_volume(&form, ThreadKind::Internal, minor, 3.0, outer, h, |z| {
        at_end - z.min(h - z)
    });
    let got = volume(&topo, outcome.solid);
    assert!(rel(got, expected) < 1e-5, "{got} vs {expected}");
}

/// The vector area `½∮ x × dx` of `face`'s wires, densely sampled: the
/// face's oriented `∫ n dA`, which depends on its boundary alone.
fn boundary_vector_area(topo: &Topology, face: FaceId) -> remus_math::vec::Vec3 {
    use remus_math::vec::Vec3;
    use remus_topology::edge::EdgeCurve;
    let f = topo.face(face).unwrap();
    let mut sum = Vec3::new(0.0, 0.0, 0.0);
    for wire in std::iter::once(f.outer_wire()).chain(f.inner_wires().iter().copied()) {
        let mut points = Vec::new();
        for oe in topo.wire(wire).unwrap().edges() {
            let e = topo.edge(oe.edge()).unwrap();
            let start = topo.vertex(e.start()).unwrap().point();
            let end = topo.vertex(e.end()).unwrap().point();
            let (t0, t1) = if matches!(e.curve(), EdgeCurve::Line) {
                (0.0, 1.0)
            } else {
                e.strict_domain().unwrap()
            };
            let (a, b) = if oe.is_forward() { (t0, t1) } else { (t1, t0) };
            let n = 4000;
            points.extend((0..n).map(|k| {
                let t = (b - a).mul_add(k as f64 / f64::from(n), a);
                e.curve().evaluate_with_endpoints(t, start, end)
            }));
        }
        for (i, &p) in points.iter().enumerate() {
            let q = points[(i + 1) % points.len()];
            sum += Vec3::new(p.x(), p.y(), p.z()).cross(Vec3::new(q.x(), q.y(), q.z())) * 0.5;
        }
    }
    if f.is_reversed() { -sum } else { sum }
}

/// A chamfer cone is one full turn of the cone at the thread's foot plus a
/// tab that climbs between the flanks, past the end of that turn in the
/// cone's angle. Its integrated vector area must be its boundary's, and the
/// shell must close: the face integrator wrapped the tab back into one turn,
/// counted part of the cone twice, and read the external thread's first cone
/// 0.69 off its boundary (the shell 2.7e-3 of its area open), so the volume
/// fell back to the whole-solid mesh.
#[test]
fn chamfer_cones_integrate_their_own_region() {
    use remus_math::vec::Vec3;
    use remus_topology::face::FaceSurface;
    let mut topo = Topology::new();
    let (external, face) = boss(&mut topo, 3.0, 8.0);
    let form = ThreadForm::iso_metric(1.0, ThreadKind::External);
    let external = cut_thread(&mut topo, external, face, &form, &both_chamfers(PI / 4.0))
        .unwrap()
        .solid;
    let form = ThreadForm::iso_metric(1.0, ThreadKind::Internal);
    let (internal, face) = bored(&mut topo, 6.0, 3.0 - form.depth, 6.0);
    let internal = cut_thread(&mut topo, internal, face, &form, &both_chamfers(PI / 4.0))
        .unwrap()
        .solid;
    for (label, solid) in [("external", external), ("internal", internal)] {
        let reference = Point3::new(0.0, 0.0, 4.0);
        let (mut closure, mut area, mut cones) = (Vec3::new(0.0, 0.0, 0.0), 0.0, 0);
        for face in remus_topology::explorer::solid_faces(&topo, solid).unwrap() {
            let term = remus_check::properties::face_cache::integrate_face_volume_about_memoized(
                &topo, face, 5, reference,
            )
            .unwrap();
            let n = term.vector_area.unwrap();
            closure += n;
            area += term.area;
            if matches!(topo.face(face).unwrap().surface(), FaceSurface::Cone(_)) {
                cones += 1;
                let gap = (n - boundary_vector_area(&topo, face)).length();
                assert!(
                    gap <= 1e-3 * term.area,
                    "{label} cone: {gap:e} of {}",
                    term.area
                );
            }
        }
        assert_eq!(cones, 2, "{label}");
        assert!(
            closure.length() <= 1e-6 * area,
            "{label}: {:e} of {area}",
            closure.length()
        );
    }
}

#[test]
fn print_form_takes_a_start_chamfer_and_refuses_overlapping_ones() {
    let mut topo = Topology::new();
    let (r, h) = (4.0, 6.0);
    let (body, face) = boss(&mut topo, r, h);
    let form = ThreadForm {
        pitch: 2.0,
        depth: 0.8,
        crest_width: 0.6,
        upper_flank_angle: 0.0,
        lower_flank_angle: PI / 4.0,
        starts: 1,
        hand: ThreadHand::Left,
    };
    let options = CylinderThreadOptions {
        start: ThreadEnd::Chamfer { angle: PI / 6.0 },
        ..CylinderThreadOptions::default()
    };
    let outcome = cut_thread(&mut topo, body, face, &form, &options).unwrap();
    assert_valid_and_watertight(&topo, outcome.solid);
    let root = r - form.depth;
    let at_end = root - 0.05 * form.depth;
    let slope = (PI / 6.0).tan();
    let expected = chamfered_volume(&form, ThreadKind::External, r, root, 0.0, h, |z| {
        slope.mul_add(z, at_end)
    });
    let got = volume(&topo, outcome.solid);
    assert!(rel(got, expected) < 2e-4, "{got} vs {expected}");

    let ThreadEndGeometry::Chamfer { length: reach } = outcome.geometry.start else {
        panic!("a chamfer: {:?}", outcome.geometry.start);
    };
    // From just inside the root (a twentieth of the depth) to the crest.
    assert!((reach - 1.05 * form.depth / slope).abs() < 1e-12);
    assert_eq!(outcome.geometry.end, ThreadEndGeometry::Plain);

    // Chamfers longer than the thread refuse with their own code.
    let steep = CylinderThreadOptions {
        length: Some(1.5),
        ..both_chamfers(PI / 12.0)
    };
    assert_eq!(
        refusal(cut_thread(&mut topo, body, face, &form, &steep)),
        ThreadRefusal::EndsOverlap
    );
}

/// Volume of a runout zone's section from the axis, in closed form. At cone
/// radius `c` the section is the outline of the same form with its root
/// raised to `c`, whose area is a cubic in `c`; `c` is linear along the
/// zone, so Simpson's rule integrates it exactly. For an internal thread
/// that section is the air inside the thread.
fn runout_volume(form: &ThreadForm, crest: f64, root: f64, angle: f64) -> f64 {
    let height = (crest - root).abs() / angle.tan();
    let area = |c: f64| {
        let raised = ThreadForm {
            depth: (crest - c).abs(),
            ..form.clone()
        };
        outline_area(&raised, crest, c)
    };
    height / 6.0 * (4.0f64.mul_add(area(0.5 * (root + crest)), area(root)) + area(crest))
}

fn role_faces(outcome: &ThreadOutcome, role: ThreadFaceRole) -> Vec<FaceId> {
    outcome
        .face_roles
        .iter()
        .filter(|(_, r)| *r == role)
        .map(|(face, _)| *face)
        .collect()
}

/// Every role names a distinct face of the solid, lands are on cylinders at
/// their radius about the `z` axis (cones on a tapered thread), flanks are
/// swept and end cones are cones.
fn assert_roles_are_faces_of(topo: &Topology, outcome: &ThreadOutcome) {
    assert_roles(topo, outcome, false);
}

/// As [`assert_roles_are_faces_of`]. `long_finish` allows swept lands: the
/// zone of an end finish is one segment whatever its height, and a land
/// whose strip passes a full turn there is swept like a flank (on a straight
/// thread, still at its radius).
fn assert_roles(topo: &Topology, outcome: &ThreadOutcome, long_finish: bool) {
    let tapered = outcome.geometry.taper_angle > 0.0;
    let faces = solid_faces(topo, outcome.solid).unwrap();
    let geometry = &outcome.geometry;
    let (major, minor) = (0.5 * geometry.major_diameter, 0.5 * geometry.minor_diameter);
    let (crest, root) = match geometry.kind {
        ThreadKind::External => (major, minor),
        ThreadKind::Internal => (minor, major),
    };
    let mut seen = std::collections::BTreeSet::new();
    for &(face, role) in &outcome.face_roles {
        assert!(faces.contains(&face), "{} is not a face", role.name());
        assert!(seen.insert(face.index()), "{} twice", role.name());
        let surface = topo.face(face).unwrap().surface();
        match role {
            ThreadFaceRole::Crest | ThreadFaceRole::Root => {
                let radius = if role == ThreadFaceRole::Crest {
                    crest
                } else {
                    root
                };
                match surface {
                    FaceSurface::Cone(_) if tapered => {}
                    FaceSurface::Cylinder(c) if !tapered => {
                        assert!((c.radius() - radius).abs() < 1e-9, "{}", role.name());
                    }
                    FaceSurface::Nurbs(n) if long_finish => {
                        if tapered {
                            continue;
                        }
                        let ((u0, u1), (v0, v1)) = (n.domain_u(), n.domain_v());
                        for (a, b) in [(0.1, 0.3), (0.5, 0.5), (0.9, 0.7)] {
                            let p = n.evaluate(u0 + a * (u1 - u0), v0 + b * (v1 - v0));
                            let off = p.x().hypot(p.y()) - radius;
                            assert!(
                                off.abs() < outcome.deviation_bound + 1e-9,
                                "{} off its radius by {off}",
                                role.name()
                            );
                        }
                    }
                    other => panic!("{} on {other:?}", role.name()),
                }
            }
            ThreadFaceRole::UpperFlank | ThreadFaceRole::LowerFlank => {
                assert!(matches!(surface, FaceSurface::Nurbs(_)), "{}", role.name());
            }
            ThreadFaceRole::Chamfer(_) | ThreadFaceRole::Runout(_) => {
                assert!(matches!(surface, FaceSurface::Cone(_)), "{}", role.name());
            }
        }
    }
}

fn inside(topo: &Topology, solid: SolidId, point: Point3) -> bool {
    classify_point(topo, solid, point, 0.01, 1e-6).unwrap() == PointClassification::Inside
}

#[test]
fn plain_thread_reports_a_role_for_every_land_and_flank() {
    let mut topo = Topology::new();
    let (body, face) = boss(&mut topo, 3.0, 4.0);
    let form = ThreadForm {
        starts: 2,
        ..ThreadForm::iso_metric(1.0, ThreadKind::External)
    };
    let outcome = cut_thread(
        &mut topo,
        body,
        face,
        &form,
        &CylinderThreadOptions::default(),
    )
    .unwrap();
    assert!(outcome.glued);
    assert_roles_are_faces_of(&topo, &outcome);
    // Two turns of a two-start thread in half-turn segments: four segments
    // of two lobes each.
    for role in [
        ThreadFaceRole::Crest,
        ThreadFaceRole::Root,
        ThreadFaceRole::UpperFlank,
        ThreadFaceRole::LowerFlank,
    ] {
        assert_eq!(role_faces(&outcome, role).len(), 8, "{}", role.name());
    }
    assert_eq!(outcome.face_roles.len(), 32);
    // The upper flank faces the end of the thread: its outward normal has a
    // positive axial part, the lower flank's a negative one.
    for (role, sign) in [
        (ThreadFaceRole::UpperFlank, 1.0),
        (ThreadFaceRole::LowerFlank, -1.0),
    ] {
        for flank in role_faces(&outcome, role) {
            let data = topo.face(flank).unwrap();
            let FaceSurface::Nurbs(surface) = data.surface() else {
                panic!("flank is not swept");
            };
            let ((u0, u1), (v0, v1)) = (surface.domain_u(), surface.domain_v());
            let normal = surface.normal(0.5 * (u0 + u1), 0.5 * (v0 + v1)).unwrap();
            let outward = if data.is_reversed() { -normal } else { normal };
            assert!(sign * outward.z() > 0.1, "{}: {outward:?}", role.name());
        }
    }
}

/// A bolt: the thread stops short of the head end of the shank, which stays
/// at the major diameter. The chamfer asked for there is a runout.
#[test]
fn runout_fades_an_external_thread_into_a_flush_collar() {
    let mut topo = Topology::new();
    let (r, h, length) = (3.0, 10.0, 6.0);
    let (body, face) = boss(&mut topo, r, h);
    let form = ThreadForm::iso_metric(1.0, ThreadKind::External);
    let angle = PI / 4.0;
    let options = CylinderThreadOptions {
        length: Some(length),
        end: ThreadEnd::Chamfer { angle },
        ..tight(&form)
    };
    let outcome = cut_thread(&mut topo, body, face, &form, &options).unwrap();
    assert!(outcome.glued);
    assert_valid_and_watertight(&topo, outcome.solid);
    let root = r - form.depth;
    let reach = form.depth / angle.tan();
    assert_eq!(outcome.geometry.start, ThreadEndGeometry::Plain);
    let ThreadEndGeometry::Runout { length: reported } = outcome.geometry.end else {
        panic!(
            "the stopped-short end is a runout: {:?}",
            outcome.geometry.end
        );
    };
    assert!((reported - reach).abs() < 1e-12);
    let expected = outline_area(&form, r, root) * (length - reach)
        + runout_volume(&form, r, root, angle)
        + PI * r * r * (h - length);
    let got = volume(&topo, outcome.solid);
    assert!(rel(got, expected) < 1e-6, "{got} vs {expected}");
    // The runout puts back material the plain thread cuts away.
    assert!(got - (outline_area(&form, r, root) * length + PI * r * r * (h - length)) > 0.5);

    assert_roles_are_faces_of(&topo, &outcome);
    let pieces = role_faces(&outcome, ThreadFaceRole::Runout(ThreadEndSide::End));
    // The groove's patch turns 1.1 times about the axis: three pieces of at
    // most half a turn.
    assert!(pieces.len() >= 3, "{} pieces", pieces.len());
    assert!(role_faces(&outcome, ThreadFaceRole::Runout(ThreadEndSide::Start)).is_empty());
    assert!(role_faces(&outcome, ThreadFaceRole::Chamfer(ThreadEndSide::End)).is_empty());

    // No undercut: just under the end plane the groove is gone all the way
    // round, and the cone's line holds at every height of the zone.
    for k in 0..12 {
        let theta = TAU * f64::from(k) / 12.0 + 0.1;
        let at = |radius: f64, z: f64| Point3::new(radius * theta.cos(), radius * theta.sin(), z);
        assert!(inside(&topo, outcome.solid, at(r - 0.01, length - 2e-3)));
        for step in 1..4 {
            let z = length - reach * f64::from(step) / 4.0;
            let cone = r - (length - z);
            assert!(
                inside(&topo, outcome.solid, at(cone - 0.01, z)),
                "{theta} {z}"
            );
        }
    }
    // Below the zone the groove is at full depth somewhere round the axis.
    let z = length - reach - 0.3;
    let grooved = (0..24).any(|k| {
        let theta = TAU * f64::from(k) / 24.0;
        let radius = root + 0.02;
        !inside(
            &topo,
            outcome.solid,
            Point3::new(radius * theta.cos(), radius * theta.sin(), z),
        )
    });
    assert!(grooved);
}

/// A turned-down band between two collars, left hand and two starts, with
/// a runout at each end.
#[test]
fn runouts_at_both_ends_of_a_turned_down_band() {
    let mut topo = Topology::new();
    let (r, h) = (5.0, 12.0);
    let (body, face) = boss(&mut topo, r, h);
    let form = ThreadForm {
        starts: 2,
        hand: ThreadHand::Left,
        ..ThreadForm::iso_metric(1.5, ThreadKind::External)
    };
    let (offset, length, major) = (2.0, 7.0, 9.6);
    let angle = PI / 6.0;
    let chamfer = ThreadEnd::Chamfer { angle };
    let options = CylinderThreadOptions {
        major_diameter: Some(major),
        offset,
        length: Some(length),
        start: chamfer,
        end: chamfer,
        ..tight(&form)
    };
    let outcome = cut_thread(&mut topo, body, face, &form, &options).unwrap();
    assert!(outcome.glued);
    assert_valid_and_watertight(&topo, outcome.solid);
    let crest = 0.5 * major;
    let root = crest - form.depth;
    let reach = form.depth / angle.tan();
    for end in [outcome.geometry.start, outcome.geometry.end] {
        let ThreadEndGeometry::Runout { length: reported } = end else {
            panic!("a runout: {end:?}");
        };
        assert!((reported - reach).abs() < 1e-12);
    }
    let expected = PI * r * r * (h - length)
        + outline_area(&form, crest, root) * 2.0f64.mul_add(-reach, length)
        + 2.0 * runout_volume(&form, crest, root, angle);
    let got = volume(&topo, outcome.solid);
    assert!(rel(got, expected) < 1e-6, "{got} vs {expected}");
    assert_roles_are_faces_of(&topo, &outcome);
    for side in [ThreadEndSide::Start, ThreadEndSide::End] {
        // One patch per start.
        assert!(role_faces(&outcome, ThreadFaceRole::Runout(side)).len() >= 2);
    }
    // The groove is gone on both end planes, where the body steps up from
    // the crest to the collar.
    for z in [offset + 2e-3, offset + length - 2e-3] {
        for k in 0..8 {
            let theta = TAU * f64::from(k) / 8.0;
            let radius = crest - 0.01;
            assert!(inside(
                &topo,
                outcome.solid,
                Point3::new(radius * theta.cos(), radius * theta.sin(), z)
            ));
        }
    }
}

/// A tapped band in a bore that continues past it on both sides: once at
/// the thread's minor diameter (flush collars), once narrower.
#[test]
fn runouts_at_both_ends_of_an_internal_band() {
    for flush in [true, false] {
        let mut topo = Topology::new();
        let form = ThreadForm::iso_metric(1.25, ThreadKind::Internal);
        let (outer, h) = (8.0, 12.0);
        let bore = 3.5;
        let (body, face) = bored(&mut topo, outer, bore, h);
        let minor = if flush { bore } else { bore + 0.05 };
        let major = minor + form.depth;
        let (offset, length) = (3.0, 6.0);
        let angle = PI / 4.0;
        let chamfer = ThreadEnd::Chamfer { angle };
        let options = CylinderThreadOptions {
            major_diameter: Some(2.0 * major),
            offset,
            length: Some(length),
            start: chamfer,
            end: chamfer,
            ..tight(&form)
        };
        let outcome = cut_thread(&mut topo, body, face, &form, &options).unwrap();
        assert!(outcome.glued, "flush={flush}");
        assert_valid_and_watertight(&topo, outcome.solid);
        let reach = form.depth / angle.tan();
        // The air inside the band, less the bore that was there before.
        let air = outline_area(&form, minor, major) * 2.0f64.mul_add(-reach, length)
            + 2.0 * runout_volume(&form, minor, major, angle);
        let expected = PI * (outer * outer - bore * bore) * h - (air - PI * bore * bore * length);
        let got = volume(&topo, outcome.solid);
        assert!(
            rel(got, expected) < 1e-6,
            "flush={flush}: {got} vs {expected}"
        );
        assert_roles_are_faces_of(&topo, &outcome);
        for side in [ThreadEndSide::Start, ThreadEndSide::End] {
            assert!(!role_faces(&outcome, ThreadFaceRole::Runout(side)).is_empty());
        }
        // On each end plane the groove is gone: material right outside the
        // minor diameter all the way round.
        for z in [offset + 2e-3, offset + length - 2e-3] {
            for k in 0..8 {
                let theta = TAU * f64::from(k) / 8.0 + 0.2;
                let radius = minor + 0.01;
                assert!(
                    inside(
                        &topo,
                        outcome.solid,
                        Point3::new(radius * theta.cos(), radius * theta.sin(), z)
                    ),
                    "flush={flush} z={z} theta={theta}"
                );
            }
        }
    }
}

/// A stud on a flange: the thread runs out against the shoulder at the
/// start of the face, which only an explicit runout can ask for, and is
/// chamfered at its free end. The whole body against a quadrature of the
/// exact thread under both cones.
#[test]
fn explicit_runout_at_a_shoulder_with_a_chamfered_free_end() {
    let mut topo = Topology::new();
    let (flange, thick) = (6.0, 2.0);
    let (r, h) = (3.0, 7.0);
    let base = make_cylinder(&mut topo, flange, thick).unwrap();
    let stud = make_cylinder(&mut topo, r, thick + h).unwrap();
    let body = boolean(&mut topo, BooleanOp::Fuse, base, stud).unwrap();
    let face = cylinder_face(&topo, body, r);
    let form = ThreadForm::iso_metric(1.0, ThreadKind::External);
    let angle = PI / 4.0;
    let options = CylinderThreadOptions {
        start: ThreadEnd::Runout { angle },
        end: ThreadEnd::Chamfer { angle },
        ..CylinderThreadOptions::default()
    };
    let outcome = cut_thread(&mut topo, body, face, &form, &options).unwrap();
    assert_valid_and_watertight(&topo, outcome.solid);
    assert!(matches!(
        outcome.geometry.start,
        ThreadEndGeometry::Runout { .. }
    ));
    assert!(matches!(
        outcome.geometry.end,
        ThreadEndGeometry::Chamfer { .. }
    ));
    let root = r - form.depth;
    let at_end = root - 0.05 * form.depth;
    let thread = finished_volume(&form, ThreadKind::External, r, root, 0.0, h, |radius, z| {
        radius.min(at_end + (h - z)).max(r - z)
    });
    let expected = PI * flange * flange * thick + thread;
    let got = volume(&topo, outcome.solid);
    assert!(rel(got, expected) < 2e-4, "{got} vs {expected}");
    assert!(outcome.glued, "a runout at a shoulder glues on");
    assert_roles_are_faces_of(&topo, &outcome);
    assert!(!role_faces(&outcome, ThreadFaceRole::Runout(ThreadEndSide::Start)).is_empty());
    assert_eq!(
        role_faces(&outcome, ThreadFaceRole::Chamfer(ThreadEndSide::End)).len(),
        1
    );
    // No undercut at the shoulder.
    for k in 0..8 {
        let theta = TAU * f64::from(k) / 8.0;
        let radius = r - 0.01;
        assert!(inside(
            &topo,
            outcome.solid,
            Point3::new(radius * theta.cos(), radius * theta.sin(), thick + 2e-3)
        ));
    }
}

/// A sharp crest and a square flank: the patch's arc on the end plane is
/// the whole crest circle, and one of its sides is a helix about the axis.
#[test]
fn runout_of_a_sharp_crested_square_flanked_thread() {
    let mut topo = Topology::new();
    let (r, h, length) = (4.0, 9.0, 6.0);
    let (body, face) = boss(&mut topo, r, h);
    let form = ThreadForm {
        pitch: 2.0,
        depth: 0.8,
        crest_width: 0.0,
        upper_flank_angle: 0.0,
        lower_flank_angle: PI / 4.0,
        starts: 1,
        hand: ThreadHand::Right,
    };
    let angle = PI / 3.0;
    let options = CylinderThreadOptions {
        length: Some(length),
        end: ThreadEnd::Chamfer { angle },
        ..CylinderThreadOptions::default()
    };
    let outcome = cut_thread(&mut topo, body, face, &form, &options).unwrap();
    assert_valid_and_watertight(&topo, outcome.solid);
    let root = r - form.depth;
    let reach = form.depth / angle.tan();
    let expected = outline_area(&form, r, root) * (length - reach)
        + runout_volume(&form, r, root, angle)
        + PI * r * r * (h - length);
    let got = volume(&topo, outcome.solid);
    assert!(rel(got, expected) < 2e-4, "{got} vs {expected}");
}

#[test]
fn runouts_that_reach_past_each_other_refuse() {
    let mut topo = Topology::new();
    let (body, face) = boss(&mut topo, 3.0, 10.0);
    let before = topo.num_faces();
    let form = ThreadForm::iso_metric(1.0, ThreadKind::External);
    // Each runout reaches depth / tan 15° = 2.02 into a band 3 long.
    let chamfer = ThreadEnd::Chamfer { angle: PI / 12.0 };
    let options = CylinderThreadOptions {
        offset: 2.0,
        length: Some(3.0),
        start: chamfer,
        end: chamfer,
        ..CylinderThreadOptions::default()
    };
    let result = cut_thread(&mut topo, body, face, &form, &options);
    let Err(error) = &result else {
        panic!("expected a refusal");
    };
    assert!(
        error.to_string().starts_with("thread:ends-overlap:"),
        "{error}"
    );
    assert_eq!(refusal(result), ThreadRefusal::EndsOverlap);
    // A chamfer and a runout overlap the same way.
    let mixed = CylinderThreadOptions {
        offset: 0.0,
        ..options.clone()
    };
    assert_eq!(
        refusal(cut_thread(&mut topo, body, face, &form, &mixed)),
        ThreadRefusal::EndsOverlap
    );
    let flat = CylinderThreadOptions {
        end: ThreadEnd::Runout { angle: 0.5 * PI },
        ..CylinderThreadOptions::default()
    };
    assert_eq!(
        refusal(cut_thread(&mut topo, body, face, &form, &flat)),
        ThreadRefusal::InvalidParameter
    );
    assert_eq!(before, topo.num_faces());
    // Runouts that meet exactly, with no full-depth thread between, build.
    let reach = form.depth / (PI / 4.0).tan();
    let chamfer = ThreadEnd::Chamfer { angle: PI / 4.0 };
    let touching = CylinderThreadOptions {
        offset: 2.0,
        length: Some(2.0 * reach),
        start: chamfer,
        end: chamfer,
        ..CylinderThreadOptions::default()
    };
    let outcome = cut_thread(&mut topo, body, face, &form, &touching).unwrap();
    assert_valid_and_watertight(&topo, outcome.solid);
    let expected = PI * 9.0 * 2.0f64.mul_add(-reach, 10.0)
        + 2.0 * runout_volume(&form, 3.0, 3.0 - form.depth, PI / 4.0);
    let got = volume(&topo, outcome.solid);
    assert!(rel(got, expected) < 2e-4, "{got} vs {expected}");
}

/// The generators that cut a runout patch never split its root arc, keep
/// clear of its corners and leave no piece wider than the limit plus the
/// root arc.
#[test]
fn runout_cut_angles_keep_clear_of_the_patch_corners() {
    let max_width = PI;
    let mut cases = 0;
    for bottom in [0.0, 0.3, 1.5, 3.0, 5.5] {
        for lean in [-9.0, -4.1, -1.0, -0.2, -1e-3, 0.0, 1e-3, 0.2, 1.0, 4.1, 9.0] {
            for widening in [0.0, 1e-3, 0.4, 2.0] {
                for shift in [0.0, 0.31, 0.77] {
                    let t1: f64 = lean - shift * widening;
                    let t2 = t1 + bottom + widening;
                    if t2 - t1 > TAU || t2 <= t1 {
                        continue;
                    }
                    cases += 1;
                    let cuts = runout::cut_angles(bottom, (t1, t2), max_width);
                    let (lo, hi) = (t1.min(0.0), t2.max(bottom));
                    let label = format!("bottom={bottom} top=({t1}, {t2}): {cuts:?}");
                    #[allow(clippy::float_cmp)]
                    for &cut in &cuts {
                        assert!(cut > lo && cut < hi, "{label}");
                        assert!(!(cut > 0.0 && cut < bottom), "{label}");
                        let through = cut == 0.0 || cut == bottom;
                        for corner in [0.0, bottom, t1, t2] {
                            let clear = (cut - corner).abs() > 1e-3 * max_width;
                            assert!(clear || (through && cut == corner), "{label}");
                        }
                    }
                    let mut bounds = vec![lo];
                    bounds.extend(&cuts);
                    bounds.push(hi);
                    for pair in bounds.windows(2) {
                        assert!(pair[1] > pair[0], "{label}");
                        assert!(pair[1] - pair[0] <= bottom + 1.25 * max_width, "{label}");
                    }
                }
            }
        }
    }
    assert!(cases > 300, "{cases}");
}

/// A runout that takes the whole thread, beside a plain end: there is no
/// full-depth segment, so the plain end's cap is the runout zone's own far
/// plane. The ring used to be left open there and the build failed with
/// `ExactOnlyUnattainable`. Both ends, and both spellings of the finish.
#[test]
fn runout_that_takes_the_whole_thread_keeps_the_plain_end_cap() {
    let form = ThreadForm::iso_metric(1.0, ThreadKind::External);
    let angle = PI / 4.0;
    let (r, h, offset) = (3.0, 8.0, 2.0);
    let length = form.depth / angle.tan();
    for at_start in [true, false] {
        for finish in [ThreadEnd::Chamfer { angle }, ThreadEnd::Runout { angle }] {
            let mut topo = Topology::new();
            let (body, face) = boss(&mut topo, r, h);
            let (start, end) = if at_start {
                (finish, ThreadEnd::Plain)
            } else {
                (ThreadEnd::Plain, finish)
            };
            let options = CylinderThreadOptions {
                offset,
                length: Some(length),
                start,
                end,
                ..tight(&form)
            };
            let label = format!("at_start={at_start} {finish:?}");
            let outcome = cut_thread(&mut topo, body, face, &form, &options)
                .unwrap_or_else(|error| panic!("{label}: {error}"));
            assert_valid_and_watertight(&topo, outcome.solid);
            let (built, plain) = if at_start {
                (outcome.geometry.start, outcome.geometry.end)
            } else {
                (outcome.geometry.end, outcome.geometry.start)
            };
            assert!(matches!(built, ThreadEndGeometry::Runout { .. }), "{label}");
            assert_eq!(plain, ThreadEndGeometry::Plain, "{label}");
            let expected =
                PI * r * r * (h - length) + runout_volume(&form, r, r - form.depth, angle);
            let got = volume(&topo, outcome.solid);
            assert!(rel(got, expected) < 1e-6, "{label}: {got} vs {expected}");
            // The plain end is a full-depth wedge: just inside the zone's
            // plain plane the groove is open somewhere round the axis.
            let z = if at_start {
                offset + length - 2e-3
            } else {
                offset + 2e-3
            };
            let grooved = (0..24).any(|k| {
                let theta = TAU * f64::from(k) / 24.0;
                let radius = r - form.depth + 0.02;
                !inside(
                    &topo,
                    outcome.solid,
                    Point3::new(radius * theta.cos(), radius * theta.sin(), z),
                )
            });
            assert!(grooved, "{label}");
        }
    }
}

/// The axial widths `(upper flank, lower flank, root)` of a tapered form,
/// from the axial section alone: a flank at angle `α` from the plane across
/// the axis falls `cot α` per unit of height, and the crest and root lines
/// climb `rate` (toward the thread's material for `flank_rate > 0`), so the
/// flank closes the depth at `cot α ± flank_rate`.
fn taper_widths(form: &ThreadForm, flank_rate: f64) -> (f64, f64, f64) {
    let upper = form.depth / (1.0 / form.upper_flank_angle.tan() + flank_rate);
    let lower = form.depth / (1.0 / form.lower_flank_angle.tan() - flank_rate);
    (upper, lower, form.pitch - form.crest_width - upper - lower)
}

/// Area enclosed by a tapered thread's transverse outline with its crest at
/// `crest` and its root `form.depth` from it: as [`outline_area`], with the
/// tapered widths.
fn tapered_outline_area(form: &ThreadForm, flank_rate: f64, crest: f64, root: f64) -> f64 {
    let (upper, lower, root_width) = taper_widths(form, flank_rate);
    let angle = |w: f64| TAU * w / form.lead();
    let flank = |w: f64| angle(w) / 6.0 * root.mul_add(root, crest.mul_add(crest, crest * root));
    let per_pitch = 0.5 * crest * crest * angle(form.crest_width)
        + 0.5 * root * root * angle(root_width)
        + flank(upper)
        + flank(lower);
    f64::from(form.starts) * per_pitch
}

/// Volume from the axis under a tapered thread over `length`, its crest at
/// `crest` on the start plane and moving `rate` per unit of height. The
/// section area is a quadratic in the height, so Simpson's rule is exact.
fn tapered_volume(form: &ThreadForm, kind: ThreadKind, crest: f64, rate: f64, length: f64) -> f64 {
    let (flank_rate, depth) = match kind {
        ThreadKind::External => (rate, -form.depth),
        ThreadKind::Internal => (-rate, form.depth),
    };
    let area = |z: f64| {
        let c = rate.mul_add(z, crest);
        tapered_outline_area(form, flank_rate, c, c + depth)
    };
    length / 6.0 * (4.0f64.mul_add(area(0.5 * length), area(0.0)) + area(length))
}

const INCH: f64 = 25.4;

/// The largest and smallest radius of the body's boundary on the plane at
/// height `z`, over 36 angles, each bisected between `inner` (material) and
/// `outer` (air) to `1e-5`. Ten degrees apart is finer than any land here.
fn radial_extent(topo: &Topology, solid: SolidId, z: f64, inner: f64, outer: f64) -> (f64, f64) {
    let steps = 36;
    let at = |k: usize, radius: f64| {
        let theta = TAU * k as f64 / f64::from(steps) + 0.013;
        Point3::new(radius * theta.cos(), radius * theta.sin(), z)
    };
    let classify = |radii: &[f64]| -> Vec<bool> {
        let points: Vec<Point3> = radii.iter().enumerate().map(|(k, &r)| at(k, r)).collect();
        crate::classify::classify_points(topo, solid, &points, 0.01, 1e-6)
            .unwrap()
            .into_iter()
            .map(|class| class == PointClassification::Inside)
            .collect()
    };
    let mut lo = vec![inner; steps as usize];
    let mut hi = vec![outer; steps as usize];
    assert!(
        classify(&lo).iter().all(|&material| material),
        "inner bound"
    );
    assert!(
        classify(&hi).iter().all(|&material| !material),
        "outer bound"
    );
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let halvings = ((outer - inner) / 1e-5).log2().ceil() as usize;
    for _ in 0..halvings {
        let mid: Vec<f64> = lo.iter().zip(&hi).map(|(a, b)| 0.5 * (a + b)).collect();
        for (k, material) in classify(&mid).into_iter().enumerate() {
            if material {
                lo[k] = mid[k];
            } else {
                hi[k] = mid[k];
            }
        }
    }
    (
        lo.iter().copied().fold(f64::INFINITY, f64::min),
        hi.iter().copied().fold(0.0, f64::max),
    )
}

/// ASME B1.20.1 NPT: threads per inch, pitch diameter at the small end
/// `E0`, hand-tight length `L1` (the gauge plane, where the pitch diameter
/// is `E1`), effective length `L2` (pitch diameter `E2`) and the pipe's
/// outside diameter, in inches.
struct Npt {
    name: &'static str,
    tpi: f64,
    e0: f64,
    l1: f64,
    e1: f64,
    l2: f64,
    e2: f64,
    od: f64,
}

const NPT_SIZES: [Npt; 2] = [
    Npt {
        name: "1/4-18",
        tpi: 18.0,
        e0: 0.47739,
        l1: 0.2278,
        e1: 0.49163,
        l2: 0.4018,
        e2: 0.50250,
        od: 0.540,
    },
    Npt {
        name: "1/2-14",
        tpi: 14.0,
        e0: 0.75843,
        l1: 0.3200,
        e1: 0.77843,
        l2: 0.5337,
        e2: 0.79179,
        od: 0.840,
    },
];

/// A male NPT thread cut on a boss of the pipe's outside diameter, from the
/// pipe end up to the gauge plane, against the standard's table.
#[test]
fn npt_external_threads_match_the_standard() {
    for size in &NPT_SIZES {
        let pitch = INCH / size.tpi;
        let form = ThreadForm::npt(pitch);
        // Thread height 0.8·P; the truncations leave equal flats.
        let h = 0.8 * pitch;
        assert!((form.depth - h).abs() < 1e-12);
        let mut topo = Topology::new();
        let (r, height) = (0.5 * size.od * INCH, size.l2 * INCH + 6.0);
        let (body, face) = boss(&mut topo, r, height);
        let length = size.l1 * INCH;
        let options = CylinderThreadOptions {
            major_diameter: Some(size.e1 * INCH + h),
            length: Some(length),
            taper: Some(ThreadTaper {
                gauge_offset: Some(length),
                ..ThreadTaper::pipe(ThreadEndSide::Start)
            }),
            ..tight(&form)
        };
        let outcome = cut_thread(&mut topo, body, face, &form, &options).unwrap();
        assert!(outcome.glued, "{}", size.name);
        assert_valid_and_watertight(&topo, outcome.solid);
        let g = &outcome.geometry;
        // 1 in 16 on the diameter: a half-angle of 1°47'24".
        let half_angle = (1.0_f64 / 32.0).atan();
        assert!((g.taper_angle - half_angle).abs() < 1e-15);
        assert!((g.taper_angle.to_degrees() - (1.0 + 47.0 / 60.0 + 24.0 / 3600.0)).abs() < 1e-4);
        // The table's diameters are rounded to 1e-5 in.
        let table = 0.6e-5 * INCH;
        let pitch_diameter = |major: f64, minor: f64| 0.5 * (major + minor);
        assert!((g.major_diameter - (size.e1 * INCH + h)).abs() < 1e-12);
        assert!((g.major_diameter - g.minor_diameter - 2.0 * h).abs() < 1e-12);
        let at_start = pitch_diameter(g.start_major_diameter, g.start_minor_diameter);
        let at_end = pitch_diameter(g.end_major_diameter, g.end_minor_diameter);
        assert!(
            (at_start - size.e0 * INCH).abs() < table,
            "{}: E0",
            size.name
        );
        assert!((at_end - size.e1 * INCH).abs() < 1e-9, "{}: E1", size.name);
        // The same cone carried on to the effective length reaches E2.
        let e2 = at_start + size.l2 * INCH / 16.0;
        assert!((e2 - size.e2 * INCH).abs() < table, "{}: E2", size.name);

        // The body itself: on a plane across the axis the crest is the
        // largest radius of the boundary and the root the smallest, and both
        // climb 1 in 32.
        for fraction in [0.25, 0.5, 0.75] {
            let z = fraction * length;
            let major = 0.5 * g.start_major_diameter + z / 32.0;
            let (least, most) = radial_extent(&topo, outcome.solid, z, major - h - 0.2, r + 0.1);
            assert!(
                (most - major).abs() < 2e-5,
                "{}: crest {most} vs {major}",
                size.name
            );
            assert!(
                (least - (major - h)).abs() < 2e-5,
                "{}: root {least} vs {}",
                size.name,
                major - h
            );
        }
        // Crest and root lands are cones of that taper; flanks are swept.
        assert_roles_are_faces_of(&topo, &outcome);
        for role in [ThreadFaceRole::Crest, ThreadFaceRole::Root] {
            let lands = role_faces(&outcome, role);
            assert!(!lands.is_empty());
            for land in lands {
                let FaceSurface::Cone(cone) = topo.face(land).unwrap().surface() else {
                    panic!("{}: a {} that is not a cone", size.name, role.name());
                };
                // The cone's angle is measured from the plane across the axis.
                assert!((cone.half_angle() - (FRAC_PI_2 - half_angle)).abs() < 1e-12);
            }
        }
        let crest = 0.5 * g.start_major_diameter;
        let expected = tapered_volume(&form, ThreadKind::External, crest, 1.0 / 32.0, length)
            + PI * r * r * (height - length);
        let got = volume(&topo, outcome.solid);
        assert!(
            rel(got, expected) < 1e-6,
            "{}: {got} vs {expected}",
            size.name
        );
    }
}

/// ISO 7-1 / BS 21 R (BSPT): threads per inch, the major, pitch and minor
/// diameters on the gauge plane, the gauge length from the small end and
/// the pipe's outside diameter, in millimetres.
struct Bspt {
    name: &'static str,
    tpi: f64,
    major: f64,
    pitch_diameter: f64,
    minor: f64,
    gauge_length: f64,
    od: f64,
}

const BSPT_SIZES: [Bspt; 2] = [
    Bspt {
        name: "R 1/4-19",
        tpi: 19.0,
        major: 13.157,
        pitch_diameter: 12.301,
        minor: 11.445,
        gauge_length: 6.0,
        od: 13.5,
    },
    Bspt {
        name: "R 1/2-14",
        tpi: 14.0,
        major: 20.955,
        pitch_diameter: 19.793,
        minor: 18.631,
        gauge_length: 8.2,
        od: 21.3,
    },
];

/// A male BSPT thread on a boss of the pipe's outside diameter, running
/// two pitches past the gauge plane and out against the pipe.
#[test]
fn bspt_external_threads_match_the_standard_and_run_out() {
    for size in &BSPT_SIZES {
        let pitch = INCH / size.tpi;
        let form = ThreadForm::bspt(pitch);
        // Whitworth: thread height 0.640327·P, 55° included angle. The
        // standard's rounded crests and roots are flats of P/6 here.
        assert!((form.depth - 0.640_327 * pitch).abs() < 1e-12);
        assert!((form.upper_flank_angle.to_degrees() - 27.5).abs() < 1e-12);
        assert!((form.crest_width - pitch / 6.0).abs() < 1e-12);
        let mut topo = Topology::new();
        let (r, height) = (0.5 * size.od, 24.0);
        let (body, face) = boss(&mut topo, r, height);
        let length = 2.0f64.mul_add(pitch, size.gauge_length);
        let angle = PI / 6.0;
        let options = CylinderThreadOptions {
            major_diameter: Some(size.major),
            length: Some(length),
            taper: Some(ThreadTaper {
                gauge_offset: Some(size.gauge_length),
                ..ThreadTaper::pipe(ThreadEndSide::Start)
            }),
            end: ThreadEnd::Chamfer { angle },
            ..tight(&form)
        };
        let outcome = cut_thread(&mut topo, body, face, &form, &options).unwrap();
        assert!(outcome.glued, "{}", size.name);
        assert_valid_and_watertight(&topo, outcome.solid);
        let g = &outcome.geometry;
        // The table's diameters are rounded to 1e-3 mm.
        let table = 0.6e-3;
        assert!((g.major_diameter - size.major).abs() < 1e-12);
        assert!(
            (g.minor_diameter - size.minor).abs() < table,
            "{}: minor",
            size.name
        );
        let pitch_diameter = 0.5 * (g.major_diameter + g.minor_diameter);
        assert!(
            (pitch_diameter - size.pitch_diameter).abs() < table,
            "{}: pitch diameter",
            size.name
        );
        assert!((g.start_major_diameter - (size.major - size.gauge_length / 16.0)).abs() < 1e-12);
        assert!((g.end_major_diameter - (size.major + 2.0 * pitch / 16.0)).abs() < 1e-12);
        assert!((g.taper_angle - (1.0_f64 / 32.0).atan()).abs() < 1e-15);

        // On the gauge plane the body's crest and root are the table's.
        let (least, most) = radial_extent(
            &topo,
            outcome.solid,
            size.gauge_length,
            0.5 * size.minor - 0.2,
            r + 0.1,
        );
        assert!(
            (most - 0.5 * size.major).abs() < 2e-5,
            "{}: {most}",
            size.name
        );
        assert!(
            (least - 0.5 * size.minor).abs() < 0.5 * table + 2e-5,
            "{}: {least}",
            size.name
        );

        // The stopped-short end is a runout: its cone falls from the crest
        // on the end plane to the root cone, which climbs toward it.
        let ThreadEndGeometry::Runout { length: reach } = g.end else {
            panic!("{}: a runout, got {:?}", size.name, g.end);
        };
        let closing = angle.tan() - 1.0 / 32.0;
        assert!((reach - form.depth / closing).abs() < 1e-12);
        // The runout turns 1.2 times about the axis: its crest lands are
        // swept; the full thread's are cones.
        assert_roles(&topo, &outcome, true);
        let cone_lands = role_faces(&outcome, ThreadFaceRole::Crest)
            .into_iter()
            .filter(|&land| matches!(topo.face(land).unwrap().surface(), FaceSurface::Cone(_)))
            .count();
        assert!(cone_lands >= 8, "{}: {cone_lands} cone crests", size.name);
        assert!(!role_faces(&outcome, ThreadFaceRole::Runout(ThreadEndSide::End)).is_empty());
        // The whole body against a quadrature of the exact tapered thread
        // under the runout cone.
        let crest = 0.5 * g.start_major_diameter;
        let crest_end = 0.5 * g.end_major_diameter;
        let thread = tapered_finished_volume(
            &form,
            ThreadKind::External,
            crest,
            1.0 / 32.0,
            length,
            |radius, z| radius.max(crest_end - (length - z) * angle.tan()),
        );
        let expected = thread + PI * r * r * (height - length);
        let got = volume(&topo, outcome.solid);
        assert!(
            rel(got, expected) < 2e-5,
            "{}: {got} vs {expected}",
            size.name
        );
    }
}

/// The radius of a tapered thread's surface at `(θ, z)` for phase 0: the
/// axial profile with the tapered widths at `z − θ/k`, plus the taper.
fn tapered_thread_radius(
    form: &ThreadForm,
    kind: ThreadKind,
    crest: f64,
    rate: f64,
    theta: f64,
    z: f64,
) -> f64 {
    let (flank_rate, depth) = match kind {
        ThreadKind::External => (rate, -form.depth),
        ThreadKind::Internal => (-rate, form.depth),
    };
    let (upper, lower, root_width) = taper_widths(form, flank_rate);
    let k = match form.hand {
        ThreadHand::Right => TAU / form.lead(),
        ThreadHand::Left => -TAU / form.lead(),
    };
    let u = (z - theta / k).rem_euclid(form.pitch);
    let a = form.crest_width;
    let b = a + upper;
    let c = b + root_width;
    let profile = if u < a {
        0.0
    } else if u < b {
        depth * (u - a) / upper
    } else if u < c {
        depth
    } else {
        depth * (1.0 - (u - c) / lower)
    };
    rate.mul_add(z, crest) + profile
}

/// As [`finished_volume`] for a tapered thread, measured from the axis.
fn tapered_finished_volume(
    form: &ThreadForm,
    kind: ThreadKind,
    crest: f64,
    rate: f64,
    length: f64,
    clip: impl Fn(f64, f64) -> f64,
) -> f64 {
    let (nz, nt) = (4000_usize, 4000_usize);
    let dz = length / nz as f64;
    let dt = TAU / nt as f64;
    let mut total = 0.0;
    for iz in 0..nz {
        let z = (iz as f64 + 0.5) * dz;
        let mut area = 0.0;
        for it in 0..nt {
            let theta = (it as f64 + 0.5) * dt;
            let r = clip(tapered_thread_radius(form, kind, crest, rate, theta, z), z);
            area += 0.5 * r * r * dt;
        }
        total += area * dz;
    }
    total
}

/// A female NPT thread tapped into a bore from its mouth, the large end,
/// where the standard's gauge plane is: pitch diameter `E1` on the face.
#[test]
fn npt_internal_thread_opens_toward_the_mouth() {
    let size = &NPT_SIZES[0];
    let pitch = INCH / size.tpi;
    let form = ThreadForm::npt(pitch);
    let h = form.depth;
    let mut topo = Topology::new();
    let (outer, height) = (12.0, 14.0);
    let length = size.l2 * INCH;
    let minor_at_mouth = 0.5 * (size.e1 * INCH - h);
    let minor_small = minor_at_mouth - length / 32.0;
    // A bore a little under the thread's smallest minor diameter.
    let bore = minor_small - 0.1;
    let (body, face) = bored(&mut topo, outer, bore, height);
    let options = CylinderThreadOptions {
        major_diameter: Some(size.e1 * INCH + h),
        length: Some(length),
        taper: Some(ThreadTaper {
            gauge_offset: Some(length),
            ..ThreadTaper::pipe(ThreadEndSide::End)
        }),
        start: ThreadEnd::Chamfer { angle: PI / 4.0 },
        ..tight(&form)
    };
    let outcome = cut_thread(&mut topo, body, face, &form, &options).unwrap();
    assert!(outcome.glued);
    assert_valid_and_watertight(&topo, outcome.solid);
    let g = &outcome.geometry;
    assert_eq!(g.kind, ThreadKind::Internal);
    assert!((g.start_minor_diameter - 2.0 * minor_at_mouth).abs() < 1e-9);
    assert!((g.end_minor_diameter - 2.0 * minor_small).abs() < 1e-9);
    assert!(
        (0.5 * (g.start_major_diameter + g.start_minor_diameter) - size.e1 * INCH).abs() < 1e-9
    );
    assert!(matches!(g.start, ThreadEndGeometry::Chamfer { .. }));
    assert_roles_are_faces_of(&topo, &outcome);
    for land in role_faces(&outcome, ThreadFaceRole::Crest) {
        assert!(matches!(
            topo.face(land).unwrap().surface(),
            FaceSurface::Cone(_)
        ));
    }
    // The air inside the thread, countersunk at the mouth, against a
    // quadrature of the exact tapered thread over the chamfer cone.
    let root_at_mouth = minor_at_mouth + h;
    let at_end = root_at_mouth + 0.05 * h;
    let air = tapered_finished_volume(
        &form,
        ThreadKind::Internal,
        minor_at_mouth,
        -1.0 / 32.0,
        length,
        |radius, z| radius.max(at_end - z),
    );
    let expected = PI * outer * outer * height - air - PI * bore * bore * (height - length);
    let got = volume(&topo, outcome.solid);
    assert!(rel(got, expected) < 2e-5, "{got} vs {expected}");
}

/// A taper with a square lower flank, two starts and the left hand, small
/// end up, turned down from the boss: closed-form volume and the flank
/// widths the taper leaves.
#[test]
fn tapered_square_flanked_two_start_thread_small_end_up() {
    let mut topo = Topology::new();
    let (r, h) = (6.0, 10.0);
    let (body, face) = boss(&mut topo, r, h);
    let form = ThreadForm {
        pitch: 2.0,
        depth: 0.8,
        crest_width: 0.5,
        upper_flank_angle: PI / 4.0,
        lower_flank_angle: 0.0,
        starts: 2,
        hand: ThreadHand::Left,
    };
    let ratio = 0.125;
    let (offset, length) = (1.0, 7.0);
    let options = CylinderThreadOptions {
        offset,
        length: Some(length),
        taper: Some(ThreadTaper {
            ratio,
            small_end: ThreadEndSide::End,
            gauge_offset: None,
        }),
        ..tight(&form)
    };
    let outcome = cut_thread(&mut topo, body, face, &form, &options).unwrap();
    assert!(outcome.glued);
    assert_valid_and_watertight(&topo, outcome.solid);
    let g = &outcome.geometry;
    // Fitted to the boss: the crest is flush with it at the large end.
    assert!((g.start_major_diameter - 2.0 * r).abs() < 1e-12);
    assert!((g.end_major_diameter - ratio.mul_add(-length, 2.0 * r)).abs() < 1e-12);
    // The gauge plane defaults to the small end.
    assert!((g.major_diameter - g.end_major_diameter).abs() < 1e-12);
    // The radius falls 1/16 per unit up the axis: the upper flank, which
    // falls with it, is steeper against the profile and so narrower.
    let (upper, lower, root_width) = taper_widths(&form, -0.5 * ratio);
    assert!((upper - 0.8 / (1.0 - 0.0625)).abs() < 1e-12);
    assert!(lower.abs() < 1e-12);
    assert!((g.root_width - root_width).abs() < 1e-12);
    let expected = PI * r * r * (h - length)
        + tapered_volume(&form, ThreadKind::External, r, -0.5 * ratio, length);
    let got = volume(&topo, outcome.solid);
    assert!(rel(got, expected) < 1e-6, "{got} vs {expected}");
    assert_roles_are_faces_of(&topo, &outcome);
}

#[test]
fn taper_refusals() {
    let mut topo = Topology::new();
    let size = &NPT_SIZES[0];
    let pitch = INCH / size.tpi;
    let form = ThreadForm::npt(pitch);
    let h = form.depth;
    let r = 0.5 * size.od * INCH;
    let (body, face) = boss(&mut topo, r, 20.0);
    let before = topo.num_faces();
    let pipe = ThreadTaper::pipe(ThreadEndSide::Start);
    let with = |taper: ThreadTaper, major: Option<f64>, length: f64| CylinderThreadOptions {
        major_diameter: major,
        length: Some(length),
        taper: Some(taper),
        ..CylinderThreadOptions::default()
    };
    for ratio in [0.0, -0.0625, 1e-12, 0.999e-3, 0.3, f64::NAN] {
        let taper = ThreadTaper { ratio, ..pipe };
        assert_eq!(
            refusal(cut_thread(
                &mut topo,
                body,
                face,
                &form,
                &with(taper, None, 6.0)
            )),
            ThreadRefusal::TaperOutOfRange,
            "ratio {ratio}"
        );
    }
    // The standard thread carried to its effective length passes the pipe's
    // outside diameter before it gets there: the large end decides.
    let gauged = ThreadTaper {
        gauge_offset: Some(size.l1 * INCH),
        ..pipe
    };
    let major = Some(size.e1 * INCH + h);
    assert_eq!(
        refusal(cut_thread(
            &mut topo,
            body,
            face,
            &form,
            &with(gauged, major, size.l2 * INCH)
        )),
        ThreadRefusal::CylinderTooSmall
    );
    // A long taper on a small major diameter runs its root into the axis at
    // the small end.
    let deep = ThreadTaper {
        ratio: 0.25,
        small_end: ThreadEndSide::Start,
        gauge_offset: Some(19.0),
    };
    assert_eq!(
        refusal(cut_thread(
            &mut topo,
            body,
            face,
            &form,
            &with(deep, Some(6.0), 19.0)
        )),
        ThreadRefusal::TooDeep
    );
    // A chamfer shallower than the taper never clears the crest.
    let shallow = CylinderThreadOptions {
        start: ThreadEnd::Chamfer {
            angle: 1.0_f64.to_radians(),
        },
        ..with(pipe, None, 6.0)
    };
    assert_eq!(
        refusal(cut_thread(&mut topo, body, face, &form, &shallow)),
        ThreadRefusal::InvalidParameter
    );
    let nowhere = ThreadTaper {
        gauge_offset: Some(f64::INFINITY),
        ..pipe
    };
    assert_eq!(
        refusal(cut_thread(
            &mut topo,
            body,
            face,
            &form,
            &with(nowhere, None, 6.0)
        )),
        ThreadRefusal::InvalidParameter
    );
    assert_eq!(before, topo.num_faces());

    // In a bore, the small end decides: the bore must not be wider than the
    // thread's minor diameter there.
    let (outer, height) = (12.0, 14.0);
    let minor_at_mouth = 0.5 * (size.e1 * INCH - h);
    let (body, face) = bored(&mut topo, outer, minor_at_mouth - 0.05, height);
    let female = ThreadTaper {
        gauge_offset: Some(10.0),
        ..ThreadTaper::pipe(ThreadEndSide::End)
    };
    assert_eq!(
        refusal(cut_thread(
            &mut topo,
            body,
            face,
            &form,
            &with(female, Some(size.e1 * INCH + h), 10.0)
        )),
        ThreadRefusal::BoreTooLarge
    );
    // A cone face is not a cylinder.
    let cone = crate::primitives::make_cone(&mut topo, 4.0, 3.0, 8.0).unwrap();
    let side = solid_faces(&topo, cone)
        .unwrap()
        .into_iter()
        .find(|&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Cone(_)))
        .unwrap();
    assert_eq!(
        refusal(cut_thread(
            &mut topo,
            cone,
            side,
            &form,
            &with(pipe, None, 6.0)
        )),
        ThreadRefusal::NotACylinder
    );
}

/// A deep form under a 45° chamfer: on the NPT form (0.8·P deep) one flank's
/// trim turns 1.3 times about the axis between the cone's root and crest
/// crossings. The cone loop's winding was read off each trim's midpoint,
/// which loses a whole turn there: the cone's end circle came out wound
/// with the face it bounds, and the body failed validation.
#[test]
fn chamfer_trims_that_turn_more_than_once_keep_the_cone_loop_wound() {
    let pitch = 1.5;
    let form = ThreadForm::npt(pitch);
    for internal in [false, true] {
        let mut topo = Topology::new();
        let h = 8.0;
        let (body, face) = if internal {
            bored(&mut topo, 9.0, 4.0, h)
        } else {
            boss(&mut topo, 4.0 + form.depth, h)
        };
        let outcome = cut_thread(&mut topo, body, face, &form, &both_chamfers(PI / 4.0)).unwrap();
        assert!(outcome.glued, "internal={internal}");
        assert_valid_and_watertight(&topo, outcome.solid);
        let (crest, root) = if internal {
            (4.0, 4.0 + form.depth)
        } else {
            (4.0 + form.depth, 4.0)
        };
        let kind = if internal {
            ThreadKind::Internal
        } else {
            ThreadKind::External
        };
        let sign = if internal { 1.0 } else { -1.0 };
        let at_end = root + sign * 0.05 * form.depth;
        let bound = if internal { 9.0 } else { 0.0 };
        let expected = chamfered_volume(&form, kind, crest, root, bound, h, |z| {
            at_end - sign * z.min(h - z)
        });
        let got = volume(&topo, outcome.solid);
        assert!(
            rel(got, expected) < 2e-5,
            "internal={internal}: {got} vs {expected}"
        );
    }
}

/// A flank that covers more than half a turn of the outline (a 50° flank
/// on a deep single-start form): its own angular run was read as the
/// shorter way round, which sent its chamfer trim round the axis backwards.
#[test]
fn chamfer_on_a_flank_wider_than_half_a_turn() {
    let mut topo = Topology::new();
    let (r, h) = (5.0, 7.0);
    let (body, face) = boss(&mut topo, r, h);
    let form = ThreadForm {
        pitch: 2.0,
        depth: 1.0,
        crest_width: 0.05,
        upper_flank_angle: 50.0_f64.to_radians(),
        lower_flank_angle: 0.0,
        starts: 1,
        hand: ThreadHand::Right,
    };
    // The upper flank takes 0.596 of the lead.
    assert!(form.depth * form.upper_flank_angle.tan() > 0.5 * form.lead());
    let options = CylinderThreadOptions {
        start: ThreadEnd::Chamfer { angle: PI / 3.0 },
        end: ThreadEnd::Chamfer { angle: PI / 3.0 },
        ..CylinderThreadOptions::default()
    };
    let outcome = cut_thread(&mut topo, body, face, &form, &options).unwrap();
    assert_valid_and_watertight(&topo, outcome.solid);
    let root = r - form.depth;
    let at_end = root - 0.05 * form.depth;
    let slope = (PI / 3.0).tan();
    let expected = chamfered_volume(&form, ThreadKind::External, r, root, 0.0, h, |z| {
        slope.mul_add(z.min(h - z), at_end)
    });
    let got = volume(&topo, outcome.solid);
    assert!(rel(got, expected) < 2e-4, "{got} vs {expected}");
}

/// A thread run to the end of its face with no `length`: the span snaps to
/// the face's end, and whether that end stops short is read off the snapped
/// bound. Recomputing it as `offset + (faceLength - offset)` rounds a ulp
/// either side of the face length for some inputs: below it a chamfer there
/// became a runout, above it the thread was refused as reaching past the
/// face. Heights and offsets that hit both, including the review's
/// reproducer (30.3, 10.37).
#[test]
fn thread_run_to_the_face_end_keeps_its_chamfer_whatever_the_rounding() {
    // (radius, height, offset, pitch): the first two round below the face
    // length, the third above it.
    for (r, h, offset, pitch) in [
        (10.0, 30.3, 10.37, 2.5),
        (3.0, 2.6, 0.47, 1.0),
        (3.0, 2.6, 0.49, 1.0),
    ] {
        #[allow(clippy::float_cmp)]
        let rounds_off = offset + (h - offset) != h;
        assert!(rounds_off, "h={h} offset={offset} does not round off");
        let label = format!("h={h} offset={offset}");
        let mut topo = Topology::new();
        let (body, face) = boss(&mut topo, r, h);
        let form = ThreadForm::iso_metric(pitch, ThreadKind::External);
        let angle = PI / 4.0;
        let options = CylinderThreadOptions {
            offset,
            end: ThreadEnd::Chamfer { angle },
            ..CylinderThreadOptions::default()
        };
        let outcome = cut_thread(&mut topo, body, face, &form, &options)
            .unwrap_or_else(|error| panic!("{label}: {error}"));
        assert_eq!(outcome.geometry.start, ThreadEndGeometry::Plain, "{label}");
        let ThreadEndGeometry::Chamfer { length: reach } = outcome.geometry.end else {
            panic!(
                "{label}: the face end keeps its chamfer: {:?}",
                outcome.geometry.end
            );
        };
        assert!(reach > 0.0, "{label}");
        assert!(
            (outcome.geometry.length - (h - offset)).abs() < 1e-12,
            "{label}"
        );
        assert_valid_and_watertight(&topo, outcome.solid);
    }
}

/// B276: the M6-sized boss of the rounding test above with a pitch-0.5
/// thread, a 0.5 start collar and a 45° chamfer at the face end. The start
/// collar's shoulder is a crescent between the boss rim and the thread's
/// first crest, which leaves the rim at a small angle; at deflection 0.01
/// the rim's chord crossed the crest's samples near the tip, the planar
/// mesher fanned the self-crossing outline and wound the crescent inward
/// (221 open edges). The tessellator now bisects such chords on their
/// curves (`tessellate::planar_crossings`). Closed and sound at 0.01, 0.005
/// and the scale-derived deflection (bounding diagonal times 1e-5).
#[test]
fn fine_pitch_thread_with_a_start_collar_meshes_closed() {
    let (r, h, offset, pitch): (f64, f64, f64, f64) = (3.0, 2.6, 0.5, 0.5);
    let mut topo = Topology::new();
    let (body, face) = boss(&mut topo, r, h);
    let form = ThreadForm::iso_metric(pitch, ThreadKind::External);
    let options = CylinderThreadOptions {
        offset,
        end: ThreadEnd::Chamfer { angle: PI / 4.0 },
        ..CylinderThreadOptions::default()
    };
    let outcome = cut_thread(&mut topo, body, face, &form, &options).unwrap();
    let report = validate_solid(&topo, outcome.solid).unwrap();
    assert!(report.is_valid(), "{:?}", report.issues);
    let diagonal = (2.0 * r).hypot(2.0 * r).hypot(h);
    let expected = volume(&topo, outcome.solid);
    let deflections = [0.01, 0.005, diagonal * 1e-5];
    let unsound = unsound_meshes(&topo, outcome.solid, &deflections, expected, false);
    assert!(unsound.is_empty(), "unsound meshes: {unsound:?}");
}

/// The fuse fallback, forced: plain threads (on a whole boss, and on a
/// turned-down band between collars) through the exact fuse instead of the
/// glue. The volume is the closed form either way, and the faces the fuse
/// carries over one to one keep their roles.
#[test]
fn fused_plain_threads_match_the_glued_ones() {
    let form = ThreadForm::iso_metric(1.0, ThreadKind::External);
    let (r, h) = (3.0, 4.0);
    let root = r - form.depth;
    let whole = (tight(&form), outline_area(&form, r, root) * h);
    let (offset, length) = (1.0, 2.0);
    let band = (
        CylinderThreadOptions {
            offset,
            length: Some(length),
            ..tight(&form)
        },
        outline_area(&form, r, root) * length + PI * r * r * (h - length),
    );
    for (options, expected) in [whole, band] {
        let mut volumes = Vec::new();
        for try_glue in [true, false] {
            let label = format!("offset={} glue={try_glue}", options.offset);
            let mut topo = Topology::new();
            let (body, face) = boss(&mut topo, r, h);
            let outcome = cut_thread_joined(&mut topo, body, face, &form, &options, try_glue)
                .unwrap_or_else(|error| panic!("{label}: {error}"));
            assert_eq!(outcome.glued, try_glue, "{label}");
            assert_valid_and_watertight(&topo, outcome.solid);
            let got = volume(&topo, outcome.solid);
            assert!(rel(got, expected) < 1e-6, "{label}: {got} vs {expected}");
            volumes.push(got);
            assert_roles_are_faces_of(&topo, &outcome);
            for role in [
                ThreadFaceRole::Crest,
                ThreadFaceRole::Root,
                ThreadFaceRole::UpperFlank,
                ThreadFaceRole::LowerFlank,
            ] {
                assert!(
                    !role_faces(&outcome, role).is_empty(),
                    "{label}: no {} face",
                    role.name()
                );
            }
        }
        assert!(rel(volumes[0], volumes[1]) < 1e-9, "{volumes:?}");
    }
}

/// A sharp root (no root flat): the runout patch's bottom is a point, not
/// an arc. Runouts at both ends of a band, against the closed form.
#[test]
fn runouts_of_a_sharp_rooted_thread() {
    let mut topo = Topology::new();
    let (r, h) = (4.0, 9.0);
    let (body, face) = boss(&mut topo, r, h);
    let form = ThreadForm {
        pitch: 2.0,
        depth: 0.8,
        crest_width: 1.2,
        upper_flank_angle: 0.0,
        lower_flank_angle: PI / 4.0,
        starts: 1,
        hand: ThreadHand::Right,
    };
    assert!(form.root_width().abs() < 1e-12);
    let (offset, length) = (1.5, 5.0);
    let angle = PI / 4.0;
    let chamfer = ThreadEnd::Chamfer { angle };
    let options = CylinderThreadOptions {
        offset,
        length: Some(length),
        start: chamfer,
        end: chamfer,
        ..tight(&form)
    };
    let outcome = cut_thread(&mut topo, body, face, &form, &options).unwrap();
    assert!(outcome.glued);
    assert_valid_and_watertight(&topo, outcome.solid);
    let root = r - form.depth;
    let reach = form.depth / angle.tan();
    for end in [outcome.geometry.start, outcome.geometry.end] {
        assert!(matches!(end, ThreadEndGeometry::Runout { .. }), "{end:?}");
    }
    let expected = PI * r * r * (h - length)
        + outline_area(&form, r, root) * 2.0f64.mul_add(-reach, length)
        + 2.0 * runout_volume(&form, r, root, angle);
    let got = volume(&topo, outcome.solid);
    assert!(rel(got, expected) < 1e-6, "{got} vs {expected}");
    // The wide crest's strip passes a full turn across a runout zone, so
    // its lands there are swept (still at the crest radius).
    assert_roles(&topo, &outcome, true);
    for side in [ThreadEndSide::Start, ThreadEndSide::End] {
        assert!(!role_faces(&outcome, ThreadFaceRole::Runout(side)).is_empty());
    }
}

/// A runout at a small angle reaches several turns into the thread: its
/// zone's lands sweep more than a full turn.
#[test]
fn small_angle_runout_turns_several_times() {
    let mut topo = Topology::new();
    let (r, h, length) = (3.0, 10.0, 6.0);
    let (body, face) = boss(&mut topo, r, h);
    let form = ThreadForm::iso_metric(1.0, ThreadKind::External);
    let angle = 10.0_f64.to_radians();
    let options = CylinderThreadOptions {
        length: Some(length),
        end: ThreadEnd::Chamfer { angle },
        ..CylinderThreadOptions::default()
    };
    let outcome = cut_thread(&mut topo, body, face, &form, &options).unwrap();
    assert_valid_and_watertight(&topo, outcome.solid);
    let root = r - form.depth;
    let reach = form.depth / angle.tan();
    assert!(reach > 2.0 * form.lead());
    let expected = outline_area(&form, r, root) * (length - reach)
        + runout_volume(&form, r, root, angle)
        + PI * r * r * (h - length);
    let got = volume(&topo, outcome.solid);
    assert!(rel(got, expected) < 2e-4, "{got} vs {expected}");
    assert_roles(&topo, &outcome, true);
}

/// One finish longer than the thread, beside a plain end, is not two ends
/// overlapping: it refuses as a finish too long for the thread, naming it.
#[test]
fn a_finish_longer_than_the_thread_refuses_on_its_own() {
    let mut topo = Topology::new();
    let (body, face) = boss(&mut topo, 3.0, 10.0);
    let before = topo.num_faces();
    let form = ThreadForm::iso_metric(1.0, ThreadKind::External);
    for (start, end) in [
        (ThreadEnd::Runout { angle: PI / 12.0 }, ThreadEnd::Plain),
        (ThreadEnd::Plain, ThreadEnd::Runout { angle: PI / 12.0 }),
    ] {
        let options = CylinderThreadOptions {
            offset: 2.0,
            length: Some(1.5),
            start,
            end,
            ..CylinderThreadOptions::default()
        };
        let result = cut_thread(&mut topo, body, face, &form, &options);
        let Err(error) = &result else {
            panic!("expected a refusal");
        };
        let message = error.to_string();
        assert!(message.starts_with("thread:finish-too-long:"), "{message}");
        assert!(message.contains("runout"), "{message}");
        assert_eq!(refusal(result), ThreadRefusal::FinishTooLong);
    }
    assert_eq!(before, topo.num_faces());
}

/// A conical-helix trim that needs more spans than allowed refuses with
/// `thread:tolerance-too-tight`, like the flanks themselves, rather than a
/// bare resource error.
#[test]
fn a_trim_past_the_span_limit_refuses_as_too_tight() {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let (pa, pc) = (Point3::new(3.0, 0.0, 0.0), Point3::new(2.4, 0.0, 30.0));
    // Thirty turns at a nanometre.
    let result = chamfer::conical_helix(&frame, pa, pc, 30.0 * TAU, 1e-9);
    match result {
        Err(ThreadError::Refused { code, .. }) => {
            assert_eq!(code, ThreadRefusal::ToleranceTooTight);
        }
        Err(other) => panic!("expected tolerance-too-tight: {other}"),
        Ok(_) => panic!("expected tolerance-too-tight"),
    }
    // A single turn fits.
    let (_, bound) =
        chamfer::conical_helix(&frame, pa, Point3::new(2.4, 0.0, 1.0), TAU, 1e-6).unwrap();
    assert!(bound <= 1e-6 * (1.0 + 1e-9), "{bound}");
}

/// The largest distance from a cone land's boundary (its vertices and the
/// middle of every edge) to the cone it is said to lie on.
fn cone_land_residual(topo: &Topology, outcome: &ThreadOutcome) -> (usize, f64) {
    let (mut lands, mut worst) = (0, 0.0_f64);
    for &(face, role) in &outcome.face_roles {
        if !matches!(role, ThreadFaceRole::Crest | ThreadFaceRole::Root) {
            continue;
        }
        let data = topo.face(face).unwrap();
        let FaceSurface::Cone(cone) = data.surface() else {
            continue;
        };
        lands += 1;
        for oe in topo.wire(data.outer_wire()).unwrap().edges() {
            let edge = topo.edge(oe.edge()).unwrap();
            let start = topo.vertex(edge.start()).unwrap().point();
            let end = topo.vertex(edge.end()).unwrap().point();
            let (t0, t1) = edge.strict_domain().unwrap();
            let mid = edge
                .curve()
                .evaluate_with_endpoints(0.5 * (t0 + t1), start, end);
            for p in [start, mid, end] {
                let (u, v) = cone.project_point(p);
                worst = worst.max((cone.evaluate(u, v) - p).length());
            }
        }
    }
    (lands, worst)
}

/// A slight taper's lands are slender cones: the apex is `ρ/τ` away and
/// evaluating the cone loses about `ε·ρ/τ`. At a ratio of 1e-12, which was
/// accepted, the lands' own vertices sat 1.27e-3 off their cones under a
/// reported bound of 8.1e-5. The ratio now has a floor, and from the floor
/// up every land's boundary lies on its cone within the reported bound.
#[test]
fn slight_tapers_keep_their_cone_lands_within_the_reported_bound() {
    let form = ThreadForm::iso_metric(1.0, ThreadKind::External);
    for ratio in [MIN_TAPER_RATIO, 1.5e-3, 4e-3, 0.02, 1.0 / 16.0] {
        for small_end in [ThreadEndSide::Start, ThreadEndSide::End] {
            let mut topo = Topology::new();
            let (body, face) = boss(&mut topo, 6.0, 8.0);
            let options = CylinderThreadOptions {
                taper: Some(ThreadTaper {
                    ratio,
                    small_end,
                    gauge_offset: None,
                }),
                // The residual reads every helix at its middle, which lies
                // on the exact helix only where it is a knot of the fit: an
                // even number of spans, as at this tolerance (the default
                // before it was capped).
                tolerance: Some(DEFAULT_TOLERANCE_PER_PITCH * form.pitch),
                ..CylinderThreadOptions::default()
            };
            let outcome = cut_thread(&mut topo, body, face, &form, &options).unwrap();
            let (lands, residual) = cone_land_residual(&topo, &outcome);
            assert!(lands >= 32, "ratio {ratio}: {lands} cone lands");
            assert!(
                residual <= outcome.deviation_bound,
                "ratio {ratio} {small_end:?}: lands {residual:e} off their cones, bound {:e}",
                outcome.deviation_bound
            );
            // Far inside it, in fact: the cones are well conditioned here.
            assert!(residual < 1e-9, "ratio {ratio} {small_end:?}: {residual:e}");
            assert_valid_and_watertight(&topo, outcome.solid);
        }
    }
    // Below the floor the taper refuses, the reviewed ratio among them.
    let mut topo = Topology::new();
    let (body, face) = boss(&mut topo, 6.0, 8.0);
    for ratio in [1e-12, 1e-6, 0.99 * MIN_TAPER_RATIO] {
        let options = CylinderThreadOptions {
            taper: Some(ThreadTaper {
                ratio,
                ..ThreadTaper::pipe(ThreadEndSide::Start)
            }),
            ..CylinderThreadOptions::default()
        };
        assert_eq!(
            refusal(cut_thread(&mut topo, body, face, &form, &options)),
            ThreadRefusal::TaperOutOfRange,
            "ratio {ratio}"
        );
    }
}

/// The pipe form of the gauge-plane review: pitch 1.5, depth 0.92, crest
/// 0.1875, 30° flanks.
fn gauge_review_form() -> ThreadForm {
    ThreadForm {
        pitch: 1.5,
        depth: 0.92,
        crest_width: 0.1875,
        upper_flank_angle: PI / 6.0,
        lower_flank_angle: PI / 6.0,
        starts: 1,
        hand: ThreadHand::Right,
    }
}

/// A thread fitted to its cylinder (no major diameter) does not read the
/// gauge plane: far gauge planes, either side, build the body the default
/// gauge does radius for radius, and its volume is the closed form. Before
/// the fix the ring was placed at `crest + τ·(0 − g)` from a gauge-plane
/// crest `radius − τ·(L − g)`, so a far gauge cancelled two huge radii: at
/// `g = 1e17` an r6 boss came back with a ratio-0.1 taper and 7% less
/// volume, all of it valid and inside its reported deviation bound.
#[test]
fn a_fitted_taper_is_the_same_body_whatever_its_gauge_plane() {
    let form = gauge_review_form();
    let ratio = 0.0625;
    let (offset, length) = (2.0, 6.0);
    let options = |small_end, gauge_offset| CylinderThreadOptions {
        offset,
        length: Some(length),
        taper: Some(ThreadTaper {
            ratio,
            small_end,
            gauge_offset,
        }),
        ..tight(&form)
    };
    let rise = 0.5 * ratio * length;
    // (kind, small end, gauge offsets, crest radius on the start plane)
    let cases = [
        (
            ThreadKind::External,
            ThreadEndSide::Start,
            &[3.0, 37.5, -250.0, 599.0][..],
            6.0 - rise,
        ),
        (
            ThreadKind::External,
            ThreadEndSide::End,
            &[-480.0, 450.0][..],
            6.0,
        ),
        (
            ThreadKind::Internal,
            ThreadEndSide::Start,
            &[-599.0, 480.0][..],
            5.0,
        ),
    ];
    for (kind, small_end, gauges, crest) in cases {
        let build = |gauge: Option<f64>| {
            let mut topo = Topology::new();
            let (body, face) = match kind {
                ThreadKind::External => boss(&mut topo, 6.0, 10.0),
                ThreadKind::Internal => bored(&mut topo, 12.0, 5.0, 10.0),
            };
            let outcome =
                cut_thread(&mut topo, body, face, &form, &options(small_end, gauge)).unwrap();
            let got = volume(&topo, outcome.solid);
            (outcome.geometry, got)
        };
        // Closed form: the collar beyond the thread plus the tapered
        // thread's section integral (Simpson, exact for its quadratic area).
        let rate = match small_end {
            ThreadEndSide::Start => 0.5 * ratio,
            ThreadEndSide::End => -0.5 * ratio,
        };
        let thread = tapered_volume(&form, kind, crest, rate, length);
        let expected = match kind {
            ThreadKind::External => PI * 36.0 * (10.0 - length) + thread,
            ThreadKind::Internal => PI * 144.0 * 10.0 - PI * 25.0 * (10.0 - length) - thread,
        };
        let (reference, reference_volume) = build(None);
        assert!(
            rel(reference_volume, expected) < 1e-6,
            "{kind:?} {small_end:?}: {reference_volume} vs {expected}"
        );
        let outer = match kind {
            ThreadKind::External => crest,
            ThreadKind::Internal => crest + form.depth,
        };
        assert!((reference.start_major_diameter - 2.0 * outer).abs() < 1e-12);
        assert!((reference.end_major_diameter - 2.0 * (outer + rate * length)).abs() < 1e-12);
        for &gauge in gauges {
            let (g, got) = build(Some(gauge));
            for (a, b, name) in [
                (
                    g.start_major_diameter,
                    reference.start_major_diameter,
                    "start major",
                ),
                (
                    g.end_major_diameter,
                    reference.end_major_diameter,
                    "end major",
                ),
                (
                    g.start_minor_diameter,
                    reference.start_minor_diameter,
                    "start minor",
                ),
                (
                    g.end_minor_diameter,
                    reference.end_minor_diameter,
                    "end minor",
                ),
            ] {
                // Bit for bit: the fitted radii never pass through the
                // gauge plane.
                assert_eq!(
                    a.to_bits(),
                    b.to_bits(),
                    "{kind:?} {small_end:?} gauge {gauge}: {name} {a} vs {b}"
                );
            }
            assert!(
                rel(got, reference_volume) < 1e-12,
                "{kind:?} {small_end:?} gauge {gauge}: {got} vs {reference_volume}"
            );
            // The gauge plane moves only the reported gauge-plane diameter,
            // by the taper over the gauge offset from the small end.
            let small = match small_end {
                ThreadEndSide::Start => g.start_major_diameter,
                ThreadEndSide::End => g.end_major_diameter,
            };
            assert!(
                (g.major_diameter - ratio.mul_add(gauge, small)).abs()
                    < 1e-11 * gauge.abs().max(1.0),
                "{kind:?} {small_end:?} gauge {gauge}: {} vs {}",
                g.major_diameter,
                ratio.mul_add(gauge, small)
            );
        }
    }
}

/// A gauge plane more than `MAX_GAUGE_OFFSET_PER_SCALE` times the larger of
/// the thread's length and the cylinder's radius from the small end refuses
/// as an invalid parameter, with or without a major diameter, and leaves
/// the topology as it was. The far values are the review's, which used to
/// build quietly wrong bodies.
#[test]
fn a_gauge_plane_far_beyond_the_thread_refuses() {
    let form = gauge_review_form();
    let mut topo = Topology::new();
    let (body, face) = boss(&mut topo, 6.0, 10.0);
    let before = topo.num_faces();
    let reach = MAX_GAUGE_OFFSET_PER_SCALE * 6.0;
    for major in [None, Some(11.9)] {
        for gauge in [
            reach * (1.0 + 1e-12),
            -reach * 1.01,
            1e14,
            -3e15,
            3e15,
            1e17,
        ] {
            let options = CylinderThreadOptions {
                major_diameter: major,
                offset: 2.0,
                length: Some(6.0),
                taper: Some(ThreadTaper {
                    ratio: 0.0625,
                    small_end: ThreadEndSide::Start,
                    gauge_offset: Some(gauge),
                }),
                ..tight(&form)
            };
            assert_eq!(
                refusal(cut_thread(&mut topo, body, face, &form, &options)),
                ThreadRefusal::InvalidParameter,
                "gauge {gauge}, major {major:?}"
            );
        }
    }
    assert_eq!(before, topo.num_faces());
}

/// The display-mesh audit of `solid` at each deflection: closed, edge
/// manifold, enclosing `expected` to within the chord slab, and with no
/// inverted triangle on its planar, cylindrical, spherical or toroidal faces
/// (and on its cones too when `cones` is set). Returns the deflections that
/// fail, with what the audit read there.
fn unsound_meshes(
    topo: &Topology,
    solid: SolidId,
    deflections: &[f64],
    expected: f64,
    cones: bool,
) -> Vec<(f64, crate::tessellate::mesh_audit::MeshAudit)> {
    deflections
        .iter()
        .map(|&d| {
            (
                d,
                crate::tessellate::mesh_audit::audit_display_mesh(topo, solid, d, 0.2),
            )
        })
        .filter(|(d, audit)| {
            !if cones {
                audit.sound(*d, expected)
            } else {
                audit.sound_off_cones(*d, expected)
            }
        })
        .collect()
}

/// B277: a start collar flush with the crest is split into crescents
/// between the thread and the collar's rim (`flush_end`). Here (an r6 h10
/// boss, the gauge-review form, a 2 collar, a 6 thread, plain ends) the
/// exact body is valid, but at display deflections the shoulder at z = 2
/// (r 5.08 to 6) meshed with reversed triangles: 14, 45 and 198 open edges
/// at 0.3, 0.1 and 0.05. The crescent's rim chord crossed the crest's
/// samples near its tip, and the planar mesher fanned the self-crossing
/// outline. The tessellator now bisects such chords on their curves
/// (`tessellate::planar_crossings`). Closed and sound at 0.3, 0.1, 0.05,
/// 0.02 and the scale-derived deflection, tapered and untapered; the
/// untapered body reads its closed form.
#[test]
fn a_flush_start_collar_meshes_closed_at_display_deflections() {
    let form = gauge_review_form();
    let tapers = [
        Some(ThreadTaper {
            ratio: 0.0625,
            small_end: ThreadEndSide::End,
            gauge_offset: None,
        }),
        None,
    ];
    let (r, h, length): (f64, f64, f64) = (6.0, 10.0, 6.0);
    let diagonal = (2.0 * r).hypot(2.0 * r).hypot(h);
    let mut unsound = Vec::new();
    for taper in tapers {
        let mut topo = Topology::new();
        let (body, face) = boss(&mut topo, r, h);
        let options = CylinderThreadOptions {
            offset: 2.0,
            length: Some(length),
            taper,
            ..CylinderThreadOptions::default()
        };
        let outcome = cut_thread(&mut topo, body, face, &form, &options).unwrap();
        assert!(outcome.glued);
        let report = validate_solid(&topo, outcome.solid).unwrap();
        assert!(report.is_valid(), "{:?}", report.issues);
        let expected = volume(&topo, outcome.solid);
        if taper.is_none() {
            let closed =
                outline_area(&form, r, r - form.depth) * length + PI * r * r * (h - length);
            assert!(rel(expected, closed) < 1e-5, "{expected} vs {closed}");
        }
        let deflections = [0.3, 0.1, 0.05, 0.02, diagonal * 1e-5];
        let found = unsound_meshes(&topo, outcome.solid, &deflections, expected, false);
        for (deflection, audit) in found {
            unsound.push((taper.is_some(), deflection, audit));
        }
    }
    assert!(
        unsound.is_empty(),
        "unsound meshes [(tapered, deflection, audit)]: {unsound:?}"
    );
}

/// B289: the cone faces of the two bodies above (the B276 chamfer cone, the
/// tapered B277 thread's cones) meshed closed but kept a few inverted
/// slivers: 1 at deflection 0.005 and 4 to 44 at the scale-derived
/// deflection on the chamfer, 3 at 0.3, 0.1 and 0.05 on the taper. Each
/// joined two consecutive boundary samples of a cone face to an interior
/// grid point (`tessellate_nonplanar_cdt`'s base grid) a few 1e-8 inside
/// their chord in the chart: inside in the chart, but the cone's `(u, v)`
/// chart is no development, so the chord's image runs beside the 3D chord
/// and the point lay past it, turning the triangle over. The CDT now checks
/// its cone triangles against the cone's normal and triangulates again
/// without the interior points that turned one over
/// (`tessellate::nonplanar::cone_fold_repair`).
#[test]
fn thread_cone_faces_mesh_without_inverted_slivers() {
    let mut unsound = Vec::new();
    {
        let (r, h): (f64, f64) = (3.0, 2.6);
        let mut topo = Topology::new();
        let (body, face) = boss(&mut topo, r, h);
        let form = ThreadForm::iso_metric(0.5, ThreadKind::External);
        let options = CylinderThreadOptions {
            offset: 0.5,
            end: ThreadEnd::Chamfer { angle: PI / 4.0 },
            ..CylinderThreadOptions::default()
        };
        let solid = cut_thread(&mut topo, body, face, &form, &options)
            .unwrap()
            .solid;
        let diagonal = (2.0 * r).hypot(2.0 * r).hypot(h);
        let expected = volume(&topo, solid);
        let deflections = [0.01, 0.005, diagonal * 1e-5];
        unsound.extend(unsound_meshes(&topo, solid, &deflections, expected, true));
    }
    {
        let mut topo = Topology::new();
        let (body, face) = boss(&mut topo, 6.0, 10.0);
        let options = CylinderThreadOptions {
            offset: 2.0,
            length: Some(6.0),
            taper: Some(ThreadTaper {
                ratio: 0.0625,
                small_end: ThreadEndSide::End,
                gauge_offset: None,
            }),
            ..CylinderThreadOptions::default()
        };
        let solid = cut_thread(&mut topo, body, face, &gauge_review_form(), &options)
            .unwrap()
            .solid;
        let expected = volume(&topo, solid);
        let deflections = [0.3, 0.1, 0.05, 0.02];
        unsound.extend(unsound_meshes(&topo, solid, &deflections, expected, true));
    }
    assert!(unsound.is_empty(), "unsound meshes: {unsound:?}");
}

/// `solid_volume` of a long tapered thread with an end runout (an r6 h120
/// boss, the gauge-review form, a 119 thread from the face's start, small
/// end at the end, a runout at `atan(0.04)`) must not depend on the thread's
/// tolerance while the body does not (B278). Built at 1e-6 the body measures
/// 5625.755231 on its face integrals (right to 7e-8 relative). Built at 1e-8
/// its two runout-zone flanks are fitted with 2184 × 112 spans, and their
/// knot-aligned quadrature needs more than its 2¹⁸-cell work cap: the face
/// integrals refuse, and the volume used to come from the closed mesh
/// instead, 5625.696082, 1.05e-5 relative (0.059) low with no error. It is
/// now the integrator's typed refusal, as `mass_properties` gives.
#[test]
fn a_long_tapered_runout_measures_the_same_at_a_tight_tolerance() {
    let form = gauge_review_form();
    let build = |tolerance: f64| {
        let mut topo = Topology::new();
        let (body, face) = boss(&mut topo, 6.0, 120.0);
        let options = CylinderThreadOptions {
            length: Some(119.0),
            tolerance: Some(tolerance),
            end: ThreadEnd::Runout {
                angle: 0.04f64.atan(),
            },
            taper: Some(ThreadTaper {
                ratio: 0.0625,
                small_end: ThreadEndSide::End,
                gauge_offset: None,
            }),
            ..CylinderThreadOptions::default()
        };
        let outcome = cut_thread(&mut topo, body, face, &form, &options).unwrap();
        let report = validate_solid(&topo, outcome.solid).unwrap();
        assert!(report.is_valid(), "{:?}", report.issues);
        assert!(
            outcome.deviation_bound < tolerance,
            "{}",
            outcome.deviation_bound
        );
        (topo, outcome.solid)
    };
    // The body at 1e-6 is the reference: its face integrals measure it.
    let (topo, solid) = build(1e-6);
    let reference = volume(&topo, solid);
    assert!(
        rel(reference, 5_625.755_230_6) < 1e-7,
        "solid_volume at thread tolerance 1e-6: {reference}"
    );
    // At 1e-8 the same thread is refused, never measured on its mesh.
    let (topo, solid) = build(1e-8);
    let refused = |result: Result<f64, crate::OperationsError>, what: &str| match result {
        Err(crate::OperationsError::Check(error)) => assert!(
            remus_check::properties::face_integrator::is_knot_aligned_work_refusal(&error),
            "{what}: {error}"
        ),
        other => panic!("{what} at thread tolerance 1e-8: {other:?}, at 1e-6: {reference}"),
    };
    refused(solid_volume(&topo, solid, 1e-4), "solid_volume");
    refused(
        crate::measure::mass_properties(&topo, solid).map(|props| props.mass),
        "mass_properties",
    );
}

/// The largest tolerance stored on the solid's edges and on its vertices.
fn stored_tolerances(topo: &Topology, solid: SolidId) -> (f64, f64) {
    let mut edge_max: f64 = 0.0;
    let mut vertex_max: f64 = 0.0;
    for edge in remus_topology::explorer::solid_edges(topo, solid).unwrap() {
        let edge = topo.edge(edge).unwrap();
        edge_max = edge_max.max(edge.tolerance().unwrap_or(0.0));
    }
    for vertex in remus_topology::explorer::solid_vertices(topo, solid).unwrap() {
        vertex_max = vertex_max.max(topo.vertex(vertex).unwrap().tolerance());
    }
    (edge_max, vertex_max)
}

/// Every edge and vertex of the solid holds a tolerance within the kernel's
/// entity cap, and the solid survives the arena document every export reads
/// it back from. Returns the largest edge tolerance.
fn assert_stays_within_the_entity_cap(topo: &Topology, solid: SolidId, what: &str) -> f64 {
    let cap = remus_math::context::DEFAULT_MAX_ENTITY_TOLERANCE;
    let (edge_max, vertex_max) = stored_tolerances(topo, solid);
    assert!(
        edge_max <= cap,
        "{what}: an edge holds a tolerance of {edge_max:e}, over the cap of {cap:e}"
    );
    assert!(
        vertex_max <= cap,
        "{what}: a vertex holds a tolerance of {vertex_max:e}, over the cap of {cap:e}"
    );
    let bytes = remus_io::arena_io::serialize_solids(topo, &[solid])
        .unwrap_or_else(|error| panic!("{what}: serialize: {error}"));
    let mut reread = Topology::new();
    let solids = remus_io::arena_io::deserialize_solids(&bytes, &mut reread)
        .unwrap_or_else(|error| panic!("{what}: parse: {error}"));
    assert_eq!(solids.len(), 1, "{what}");
    let (reread_edge_max, reread_vertex_max) = stored_tolerances(&reread, solids[0]);
    assert_eq!(reread_edge_max.to_bits(), edge_max.to_bits(), "{what}");
    assert_eq!(reread_vertex_max.to_bits(), vertex_max.to_bits(), "{what}");
    edge_max
}

/// The printable form of the report: depth and crest a quarter of the pitch,
/// both flanks at 45°.
fn printable_form(pitch: f64) -> ThreadForm {
    ThreadForm {
        pitch,
        depth: pitch / 4.0,
        crest_width: pitch / 4.0,
        upper_flank_angle: PI / 4.0,
        lower_flank_angle: PI / 4.0,
        starts: 1,
        hand: ThreadHand::Right,
    }
}

fn both_ends(end: ThreadEnd) -> CylinderThreadOptions {
    CylinderThreadOptions {
        start: end,
        end,
        ..CylinderThreadOptions::default()
    }
}

/// At the default tolerance no edge holds more than three halves of
/// [`MAX_DEFAULT_TOLERANCE`], three quarters of the cap (with room for the
/// fits' rounding allowances).
fn assert_default_edge_bound(edge_max: f64, what: &str) {
    assert!(
        edge_max <= 1.5 * MAX_DEFAULT_TOLERANCE * (1.0 + 1e-6),
        "{what}: an edge holds a tolerance of {edge_max:e}"
    );
}

const END_FINISHES: [(&str, ThreadEnd); 3] = [
    ("plain", ThreadEnd::Plain),
    ("chamfered", ThreadEnd::Chamfer { angle: PI / 4.0 }),
    ("runout", ThreadEnd::Runout { angle: PI / 4.0 }),
];

/// A thread cut at the default tolerance is a solid every export can read:
/// no edge or vertex holds a tolerance over the kernel's entity cap, which
/// the arena reader refuses. An M12×1.75 thread with 45° chamfers used to
/// leave four flank trims at 2.3e-4 against the cap of 1e-4, and a plain
/// thread of 3 pitch its helices at 1.2e-4, so neither could be exported.
#[test]
fn default_threads_stay_within_the_entity_tolerance_cap() {
    for pitch in [0.5, 1.0, 1.25, 1.5, 1.75, 2.0, 3.0] {
        let form = printable_form(pitch);
        for kind in [ThreadKind::External, ThreadKind::Internal] {
            for (finish, end) in END_FINISHES {
                let mut topo = Topology::new();
                let (body, face) = match kind {
                    ThreadKind::External => boss(&mut topo, 5.9, 28.0),
                    ThreadKind::Internal => bored(&mut topo, 12.0, 6.1 - pitch / 4.0, 24.0),
                };
                let what = format!("pitch {pitch} {kind:?} {finish}");
                let outcome = cut_thread(&mut topo, body, face, &form, &both_ends(end))
                    .unwrap_or_else(|error| panic!("{what}: {error}"));
                let edge_max = assert_stays_within_the_entity_cap(&topo, outcome.solid, &what);
                assert_default_edge_bound(edge_max, &what);
            }
        }
    }
}

/// The same for the other thread paths: several starts, a long lead, a
/// collar that turns the chamfer into a runout, and pipe tapers of both
/// kinds with each end finish.
#[test]
fn multi_start_and_tapered_threads_stay_within_the_entity_tolerance_cap() {
    for (starts, hand) in [(2, ThreadHand::Left), (4, ThreadHand::Right)] {
        let form = ThreadForm {
            starts,
            hand,
            ..printable_form(3.0)
        };
        for (finish, end) in END_FINISHES {
            let mut topo = Topology::new();
            let (body, face) = boss(&mut topo, 12.0, 40.0);
            let options = CylinderThreadOptions {
                offset: 4.0,
                length: Some(30.0),
                ..both_ends(end)
            };
            let what = format!("{starts} starts {finish}");
            let outcome = cut_thread(&mut topo, body, face, &form, &options)
                .unwrap_or_else(|error| panic!("{what}: {error}"));
            let edge_max = assert_stays_within_the_entity_cap(&topo, outcome.solid, &what);
            assert_default_edge_bound(edge_max, &what);
        }
    }
    for tpi in [14.0, 8.0] {
        let form = ThreadForm::npt(INCH / tpi);
        for kind in [ThreadKind::External, ThreadKind::Internal] {
            for (finish, end) in END_FINISHES {
                let mut topo = Topology::new();
                let (body, face, side) = match kind {
                    ThreadKind::External => {
                        let (body, face) = boss(&mut topo, 30.0, 40.0);
                        (body, face, ThreadEndSide::Start)
                    }
                    ThreadKind::Internal => {
                        let (body, face) = bored(&mut topo, 40.0, 26.0, 40.0);
                        (body, face, ThreadEndSide::End)
                    }
                };
                let options = CylinderThreadOptions {
                    length: Some(24.0),
                    taper: Some(ThreadTaper::pipe(side)),
                    ..both_ends(end)
                };
                let what = format!("NPT {tpi} per inch {kind:?} {finish}");
                let outcome = cut_thread(&mut topo, body, face, &form, &options)
                    .unwrap_or_else(|error| panic!("{what}: {error}"));
                let edge_max = assert_stays_within_the_entity_cap(&topo, outcome.solid, &what);
                assert_default_edge_bound(edge_max, &what);
            }
        }
    }
}

/// The default tolerance follows the pitch up to its cap, and a caller's own
/// is never tightened behind their back: one that leaves an edge farther from
/// the exact thread than a solid's edge may hold refuses, and changes
/// nothing. The old default of `1e-4` of the pitch is such a tolerance for
/// the chamfered M12×1.75 thread and for a plain thread of 3 pitch.
#[test]
fn a_tolerance_too_loose_for_a_solid_refuses() {
    let cap = remus_math::context::DEFAULT_MAX_ENTITY_TOLERANCE;
    assert_eq!(default_tolerance(0.25).to_bits(), 2.5e-5_f64.to_bits());
    assert_eq!(default_tolerance(0.5).to_bits(), 5e-5_f64.to_bits());
    assert_eq!(default_tolerance(3.0).to_bits(), 5e-5_f64.to_bits());
    assert!(1.5 * MAX_DEFAULT_TOLERANCE < 0.8 * cap);

    let chamfered = ThreadEnd::Chamfer { angle: PI / 4.0 };
    let runout = ThreadEnd::Runout { angle: PI / 4.0 };
    for (pitch, end) in [(1.75, chamfered), (1.75, runout), (3.0, ThreadEnd::Plain)] {
        let form = printable_form(pitch);
        for kind in [ThreadKind::External, ThreadKind::Internal] {
            let mut topo = Topology::new();
            let (body, face) = match kind {
                ThreadKind::External => boss(&mut topo, 5.9, 28.0),
                ThreadKind::Internal => bored(&mut topo, 12.0, 6.1 - pitch / 4.0, 24.0),
            };
            let before = (topo.num_vertices(), topo.num_edges(), topo.num_faces());
            let loose = CylinderThreadOptions {
                tolerance: Some(DEFAULT_TOLERANCE_PER_PITCH * pitch),
                ..both_ends(end)
            };
            let what = format!("pitch {pitch} {kind:?} {end:?}");
            match cut_thread(&mut topo, body, face, &form, &loose) {
                Err(ThreadError::Refused { code, reason }) => {
                    assert_eq!(code, ThreadRefusal::ToleranceTooLoose, "{what}: {reason}");
                    assert_eq!(code.code(), "tolerance-too-loose");
                }
                Err(other) => panic!("{what}: expected tolerance-too-loose: {other}"),
                Ok(_) => panic!("{what}: expected tolerance-too-loose"),
            }
            assert_eq!(
                before,
                (topo.num_vertices(), topo.num_edges(), topo.num_faces()),
                "{what}"
            );

            // Two thirds of the cap fits: a trim holds three fits of half
            // the tolerance each. It builds and is used as given, looser than
            // the default.
            let fitting = CylinderThreadOptions {
                tolerance: Some(cap / 1.5 * (1.0 - 1e-9)),
                ..both_ends(end)
            };
            let outcome = cut_thread(&mut topo, body, face, &form, &fitting)
                .unwrap_or_else(|error| panic!("{what}: {error}"));
            assert_stays_within_the_entity_cap(&topo, outcome.solid, &what);
            let mut topo = Topology::new();
            let (body, face) = match kind {
                ThreadKind::External => boss(&mut topo, 5.9, 28.0),
                ThreadKind::Internal => bored(&mut topo, 12.0, 6.1 - pitch / 4.0, 24.0),
            };
            let default = cut_thread(&mut topo, body, face, &form, &both_ends(end))
                .unwrap_or_else(|error| panic!("{what}: {error}"));
            assert!(
                outcome.spans_along_axis <= default.spans_along_axis,
                "{what}: {} spans at the looser tolerance, {} at the default",
                outcome.spans_along_axis,
                default.spans_along_axis
            );
        }
    }
}

/// A boss with a start chamfer of `slope` (the tangent of its angle from
/// the axis) on the printable form of `pitch`, at `tolerance`.
fn shallow_chamfer(
    pitch: f64,
    slope: f64,
    height: f64,
    tolerance: Option<f64>,
) -> (Topology, Result<ThreadOutcome, ThreadError>) {
    let mut topo = Topology::new();
    let (body, face) = boss(&mut topo, 5.9, height);
    let options = CylinderThreadOptions {
        start: ThreadEnd::Chamfer {
            angle: slope.atan(),
        },
        tolerance,
        ..CylinderThreadOptions::default()
    };
    let result = cut_thread(&mut topo, body, face, &printable_form(pitch), &options);
    (topo, result)
}

/// A pitch-0.6 thread under a 1° start chamfer: its flank trims turn so
/// many times that at [`MAX_DEFAULT_TOLERANCE`] they pass their span limit,
/// while at the whole `1e-4` of the pitch the thread builds with every edge
/// within the cap (8.5e-5). Capping the default must not refuse what the
/// uncapped default built and could export: it is built at the whole
/// tolerance, as before.
#[test]
fn a_default_thread_the_capped_tolerance_cannot_fit_builds_at_the_whole_one() {
    let (pitch, slope, height) = (0.6, 0.0175, 12.0);
    let (_, capped) = shallow_chamfer(pitch, slope, height, Some(MAX_DEFAULT_TOLERANCE));
    assert_eq!(refusal(capped), ThreadRefusal::ToleranceTooTight);

    let what = "pitch 0.6 under a 1 degree chamfer";
    let (topo, default) = shallow_chamfer(pitch, slope, height, None);
    let default = default.unwrap_or_else(|error| panic!("{what}: {error}"));
    assert_stays_within_the_entity_cap(&topo, default.solid, what);
    assert_valid_and_watertight(&topo, default.solid);
    let default_edge = stored_tolerances(&topo, default.solid).0;

    let whole = DEFAULT_TOLERANCE_PER_PITCH * pitch;
    let (topo, explicit) = shallow_chamfer(pitch, slope, height, Some(whole));
    let explicit = explicit.unwrap_or_else(|error| panic!("{what}: {error}"));
    assert_eq!(default.spans_along_axis, explicit.spans_along_axis);
    assert_eq!(default.spans_per_flank, explicit.spans_per_flank);
    assert_eq!(
        default.deviation_bound.to_bits(),
        explicit.deviation_bound.to_bits()
    );
    assert_eq!(
        default_edge.to_bits(),
        stored_tolerances(&topo, explicit.solid).0.to_bits()
    );

    // A retry that fails for another reason (here the whole tolerance fits
    // the trims, but the thread turns past the turn limit) leaves the
    // capped attempt's refusal standing, reason and all.
    let tall = 650.0;
    let (_, capped) = shallow_chamfer(pitch, slope, tall, Some(MAX_DEFAULT_TOLERANCE));
    let Err(ThreadError::Refused { code, reason }) = capped else {
        panic!("a {tall} tall thread at {MAX_DEFAULT_TOLERANCE} must refuse");
    };
    assert_eq!(code, ThreadRefusal::ToleranceTooTight, "{reason}");
    let (_, retried) = shallow_chamfer(pitch, slope, tall, Some(whole));
    match retried {
        Err(ThreadError::Refused {
            code: retry_code, ..
        }) => assert_ne!(retry_code, ThreadRefusal::ToleranceTooTight),
        Err(_) => {}
        Ok(_) => panic!("the whole tolerance must fail here"),
    }
    let (_, default) = shallow_chamfer(pitch, slope, tall, None);
    match default {
        Err(ThreadError::Refused {
            code: default_code,
            reason: default_reason,
        }) => assert_eq!((default_code, default_reason), (code, reason)),
        Err(other) => panic!("a {tall} tall default thread: {other}"),
        Ok(_) => panic!("a {tall} tall default thread must refuse"),
    }
}

/// Over shallow chamfers and fine pitches the default builds every thread
/// that `1e-4` of the pitch builds with its tolerances within the cap, and
/// what it builds can be exported. Where the default refuses, that
/// tolerance gives no such body either.
#[test]
fn shallow_chamfers_build_by_default_wherever_the_whole_tolerance_fits() {
    let cap = remus_math::context::DEFAULT_MAX_ENTITY_TOLERANCE;
    let mut built = 0;
    for pitch in [0.55, 0.6, 0.75, 1.0] {
        for slope in [0.0175, 0.025, 0.04, 0.08] {
            let what = format!("pitch {pitch} chamfer slope {slope}");
            let (topo, default) = shallow_chamfer(pitch, slope, 40.0, None);
            match default {
                Ok(outcome) => {
                    assert_stays_within_the_entity_cap(&topo, outcome.solid, &what);
                    built += 1;
                }
                Err(ThreadError::Refused { code, reason }) => {
                    assert_eq!(code, ThreadRefusal::ToleranceTooTight, "{what}: {reason}");
                    let whole = DEFAULT_TOLERANCE_PER_PITCH * pitch;
                    let (topo, explicit) = shallow_chamfer(pitch, slope, 40.0, Some(whole));
                    if let Ok(outcome) = explicit {
                        let (edge_max, vertex_max) = stored_tolerances(&topo, outcome.solid);
                        panic!(
                            "{what}: refused by default ({reason}), but builds at {whole} with \
                             tolerances {edge_max:e} and {vertex_max:e} against the cap {cap:e}"
                        );
                    }
                }
                Err(other) => panic!("{what}: {other}"),
            }
        }
    }
    assert!(built >= 4, "only {built} of 16 threads built");
}

/// A saved, chamfered through-thread has no construction history to replay.
/// Both openings move independently. The opposite mouth retains its screw
/// phase and the volume changes by exactly one constant-section slice.
#[test]
fn offset_either_saved_thread_mouth_keeps_the_opposite_end_and_form() {
    for hand in [ThreadHand::Left, ThreadHand::Right] {
        check_saved_thread_mouth_offsets(hand);
    }
}

fn check_saved_thread_mouth_offsets(hand: ThreadHand) {
    use crate::prepared_move::PreparedFaceMove;
    use remus_io::arena_io::{deserialize_solid, serialize_solid};
    let mut original = Topology::new();
    let (outer, minor, height) = (8.0, 3.0, 8.0);
    let (body, face) = bored(&mut original, outer, minor, height);
    let form = ThreadForm {
        pitch: 2.0,
        depth: 0.5,
        crest_width: 0.45,
        upper_flank_angle: PI / 6.0,
        lower_flank_angle: PI / 4.0,
        starts: 1,
        hand,
    };
    let chamfer = ThreadEnd::Chamfer { angle: PI / 4.0 };
    let options = CylinderThreadOptions {
        start: chamfer,
        end: chamfer,
        phase: 0.4,
        ..Default::default()
    };
    let source = cut_thread(&mut original, body, face, &form, &options)
        .unwrap()
        .solid;
    let bytes = serialize_solid(&original, source).unwrap();
    let mut topo = Topology::new();
    let source = deserialize_solid(&bytes, &mut topo).unwrap();
    let caps: Vec<_> = solid_faces(&topo, source)
        .unwrap()
        .into_iter()
        .filter(|&f| topo.face(f).unwrap().effective_plane_normal().is_some())
        .collect();
    assert_eq!(caps.len(), 2);
    let seam_point = |topo: &Topology, cap: FaceId| {
        let rim = topo.face(cap).unwrap().inner_wires()[0];
        let edge = topo.wire(rim).unwrap().edges()[0].edge();
        topo.vertex(topo.edge(edge).unwrap().start())
            .unwrap()
            .point()
    };
    let original_volume = volume(&topo, source);
    let section = PI * outer * outer - outline_area(&form, minor, minor + form.depth);
    for (i, &cap) in caps.iter().enumerate() {
        let fixed = caps[1 - i];
        let before = seam_point(&topo, fixed);
        let normal = topo.face(cap).unwrap().effective_plane_normal().unwrap();
        let old_end = seam_point(&topo, cap);
        let mut prepared = PreparedFaceMove::prepare(&topo, source, &[cap]).unwrap();
        for distance in [-0.75, 0.75] {
            let moved = prepared.move_faces(&mut topo, distance).unwrap();
            assert_valid_and_watertight(&topo, moved.solid);
            assert!(moved.evolution.origin.is_exact());
            let successor = |f: FaceId| {
                topo.face_id_from_index(moved.evolution.modified[&f.index()][0])
                    .unwrap()
            };
            assert!((seam_point(&topo, successor(fixed)) - before).length() < 1e-7);
            assert!(
                ((seam_point(&topo, successor(cap)) - old_end).dot(normal) - distance).abs() < 1e-7
            );
            assert!(
                rel(
                    volume(&topo, moved.solid),
                    original_volume + distance * section
                ) < 1e-6
            );
            assert_eq!(serialize_solid(&topo, source).unwrap(), bytes);
        }
        assert!(prepared.move_faces(&mut topo, -height).is_err());
    }
}

#[test]
fn editing_a_flank_interior_disqualifies_the_through_thread_rebuild() {
    use remus_math::nurbs::NurbsSurface;
    let mut topo = Topology::new();
    let (blank, bore) = bored(&mut topo, 6.0, 2.5, 6.0);
    let form = ThreadForm::iso_metric(1.0, ThreadKind::Internal);
    let chamfer = ThreadEnd::Chamfer { angle: PI / 4.0 };
    let output = cut_thread(
        &mut topo,
        blank,
        bore,
        &form,
        &CylinderThreadOptions {
            start: chamfer,
            end: chamfer,
            ..Default::default()
        },
    )
    .unwrap();
    let cap = solid_faces(&topo, output.solid)
        .unwrap()
        .into_iter()
        .find(|&f| topo.face(f).unwrap().effective_plane_normal().is_some())
        .unwrap();
    let (face, _) = output
        .face_roles
        .into_iter()
        .find(|(_, role)| *role == ThreadFaceRole::UpperFlank)
        .unwrap();
    let FaceSurface::Nurbs(surface) = topo.face(face).unwrap().surface() else {
        panic!("thread flank")
    };
    let mut points = surface.control_points().to_vec();
    points[1][1] = points[1][1] + Vec3::new(0.0, 0.0, 0.01);
    let edited = NurbsSurface::new(
        surface.degree_u(),
        surface.degree_v(),
        surface.knots_u().to_vec(),
        surface.knots_v().to_vec(),
        points,
        surface.weights().to_vec(),
    )
    .unwrap();
    topo.face_mut(face)
        .unwrap()
        .set_surface(FaceSurface::Nurbs(edited));
    assert!(crate::push_pull::move_faces(&mut topo, output.solid, &[cap], 0.5).is_err());
}

#[test]
fn custom_fit_thread_move_tracks_the_opposite_rim_and_its_vertex() {
    use remus_topology::journal::EntityKey;
    let mut topo = Topology::new();
    let (outer, minor, h) = (8.0, 2.5, 6.0);
    let (blank, bore) = bored(&mut topo, outer, minor, h);
    let form = ThreadForm::iso_metric(1.0, ThreadKind::Internal);
    for (tolerance, angle, square) in [
        (Some(1e-7), PI / 4.0, false),
        (None, 20.0_f64.to_radians(), false),
        (Some(1e-7), 20.0_f64.to_radians(), false),
        (Some(1e-7), PI / 4.0, true),
    ] {
        let mut form = form.clone();
        if square {
            form.upper_flank_angle = 0.0;
            form.lower_flank_angle = 0.0;
        }
        let chamfer = ThreadEnd::Chamfer { angle };
        let source = cut_thread(
            &mut topo,
            blank,
            bore,
            &form,
            &CylinderThreadOptions {
                start: chamfer,
                end: chamfer,
                phase: 0.4,
                tolerance,
                ..Default::default()
            },
        )
        .unwrap()
        .solid;
        let caps: Vec<_> = solid_faces(&topo, source)
            .unwrap()
            .into_iter()
            .filter(|&f| topo.face(f).unwrap().effective_plane_normal().is_some())
            .collect();
        let rim = |topo: &Topology, cap| {
            let wire = topo.face(cap).unwrap().inner_wires()[0];
            topo.wire(wire).unwrap().edges()[0].edge()
        };
        let old = rim(&topo, caps[1]);
        let area = PI * outer * outer - outline_area(&form, minor, minor + form.depth);
        let initial = volume(&topo, source);
        for d in [-0.21, 0.37] {
            let (result, boundary) = crate::push_pull::move_faces_with_entity_evolution(
                &mut topo,
                source,
                &[caps[0]],
                d,
            )
            .unwrap();
            let next = topo
                .face_id_from_index(result.evolution.modified[&caps[1].index()][0])
                .unwrap();
            let new = rim(&topo, next);
            assert!(
                boundary.contains(&(EntityKey::edge(old.index()), EntityKey::edge(new.index())))
            );
            assert!(boundary.contains(&(
                EntityKey::vertex(topo.edge(old).unwrap().start().index()),
                EntityKey::vertex(topo.edge(new).unwrap().start().index())
            )));
            assert!(rel(volume(&topo, result.solid), initial + d * area) < 1e-6);
        }
    }
}

#[test]
fn a_cap_shared_by_two_thread_mouths_refuses_before_generic_offset() {
    let mut topo = Topology::new();
    let (blank, _) = bored(&mut topo, 16.0, 2.5, 5.0);
    let cutter = make_cylinder(&mut topo, 3.0, 7.0).unwrap();
    transform_solid(&mut topo, cutter, &Mat4::translation(9.0, 0.0, -1.0)).unwrap();
    let mut body = boolean(&mut topo, BooleanOp::Cut, blank, cutter).unwrap();
    let form = ThreadForm::iso_metric(1.0, ThreadKind::Internal);
    let end = ThreadEnd::Chamfer { angle: PI / 4.0 };
    for radius in [2.5, 3.0] {
        let bore = cylinder_face(&topo, body, radius);
        body = cut_thread(
            &mut topo,
            body,
            bore,
            &form,
            &CylinderThreadOptions {
                start: end,
                end,
                ..Default::default()
            },
        )
        .unwrap()
        .solid;
    }
    let cap = solid_faces(&topo, body)
        .unwrap()
        .into_iter()
        .find(|&f| topo.face(f).unwrap().inner_wires().len() == 2)
        .unwrap();
    let mut prepared =
        crate::prepared_move::PreparedFaceMove::prepare(&topo, body, &[cap]).unwrap();
    for distance in [-0.4, 0.4] {
        assert!(
            prepared
                .move_faces(&mut topo, distance)
                .unwrap_err()
                .to_string()
                .contains("multiple threaded mouths")
        );
    }
}

#[test]
fn grouped_display_preserves_a_modeled_threads_closed_face_ranges() {
    use crate::tessellate::{
        tessellate_solid_grouped_positions, tessellate_solid_grouped_with_tolerance,
    };

    let mut topo = Topology::new();
    let form = ThreadForm::iso_metric(1.0, ThreadKind::Internal);
    let (blank, bore) = bored(&mut topo, 6.0, 3.0 - form.depth, 6.0);
    let solid = cut_thread(
        &mut topo,
        blank,
        bore,
        &form,
        &both_ends(ThreadEnd::Chamfer { angle: PI / 4.0 }),
    )
    .unwrap()
    .solid;
    let (shaded, reference) =
        tessellate_solid_grouped_with_tolerance(&topo, solid, 0.01, 0.06).unwrap();
    let (display, ranges) = tessellate_solid_grouped_positions(&topo, solid, 0.01, 0.06).unwrap();
    assert!(is_watertight(&shaded) && is_watertight(&display));
    assert!(display.normals.is_empty());
    assert_eq!(ranges.len(), reference.len());
    assert_eq!(ranges.first(), Some(&0));
    assert_eq!(
        ranges.last().copied().unwrap() as usize,
        display.indices.len()
    );
    assert!(
        ranges
            .windows(2)
            .all(|r| r[1] > r[0] && (r[1] - r[0]) % 3 == 0)
    );
    assert!(
        display.indices.len() < shaded.indices.len(),
        "the thread must exercise display strip meshing"
    );
}

#[test]
fn ledge_beside_a_modeled_thread_offsets_in_both_directions() {
    let mut topo = Topology::new();
    let section = [
        (2.5, 0.0),
        (16.0, 0.0),
        (16.0, 4.0),
        (8.0, 4.0),
        (8.0, 8.0),
        (2.5, 8.0),
    ]
    .map(|(radius, z)| Point3::new(radius, 0.0, z));
    let wire = remus_topology::builder::make_polygon_wire(&mut topo, &section, 1e-7).unwrap();
    let face = remus_topology::builder::make_planar_face_from_wire(&mut topo, wire).unwrap();
    let blank = crate::revolve::revolve(
        &mut topo,
        face,
        Point3::new(0., 0., 0.),
        Vec3::new(0., 0., 1.),
        TAU,
    )
    .unwrap();
    let bore = cylinder_face(&topo, blank, 2.5);
    let form = ThreadForm::iso_metric(1.0, ThreadKind::Internal);
    let chamfer = ThreadEnd::Chamfer { angle: PI / 4.0 };
    let thread = cut_thread(
        &mut topo,
        blank,
        bore,
        &form,
        &CylinderThreadOptions {
            start: chamfer,
            end: chamfer,
            ..Default::default()
        },
    )
    .unwrap();
    let ledge = solid_faces(&topo, thread.solid)
        .unwrap()
        .into_iter()
        .find(|&f| {
            let Some(n) = topo.face(f).unwrap().effective_plane_normal() else {
                return false;
            };
            n.z() > 0.99
                && remus_topology::explorer::face_vertices(&topo, f)
                    .unwrap()
                    .iter()
                    .all(|v| (topo.vertex(*v).unwrap().point().z() - 4.0).abs() < 1e-8)
        })
        .unwrap();
    let initial = volume(&topo, thread.solid);
    for d in [-1.0, 1.0] {
        let result = crate::push_pull::move_faces(&mut topo, thread.solid, &[ledge], d).unwrap();
        assert_valid_and_watertight(&topo, result);
        assert!(
            rel(
                volume(&topo, result),
                initial + d * (16.0 * 16.0 - 8.0 * 8.0) * PI
            ) < 1e-6
        );
    }
}

#[test]
fn offset_thread_preserves_fixed_end_flanks_lands_and_their_boundaries() {
    use remus_topology::{
        explorer::{face_edges, face_vertices},
        journal::EntityKey,
    };
    let mut topo = Topology::new();
    let (blank, bore) = bored(&mut topo, 8.0, 2.5, 6.0);
    let form = ThreadForm::iso_metric(1.0, ThreadKind::Internal);
    let chamfer = ThreadEnd::Chamfer { angle: PI / 4.0 };
    let source = cut_thread(
        &mut topo,
        blank,
        bore,
        &form,
        &CylinderThreadOptions {
            start: chamfer,
            end: chamfer,
            ..Default::default()
        },
    )
    .unwrap();
    let cap = solid_faces(&topo, source.solid)
        .unwrap()
        .into_iter()
        .find(|&f| {
            topo.face(f)
                .unwrap()
                .effective_plane_normal()
                .is_some_and(|n| n.z() > 0.99)
        })
        .unwrap();
    let (result, history) =
        crate::push_pull::move_faces_with_entity_evolution(&mut topo, source.solid, &[cap], 0.2)
            .unwrap();
    for role in [
        ThreadFaceRole::UpperFlank,
        ThreadFaceRole::LowerFlank,
        ThreadFaceRole::Root,
    ] {
        let old = role_faces(&source, role)
            .into_iter()
            .min_by(|&a, &b| {
                let top = |f| {
                    face_vertices(&topo, f)
                        .unwrap()
                        .iter()
                        .map(|v| topo.vertex(*v).unwrap().point().z())
                        .fold(f64::NEG_INFINITY, f64::max)
                };
                top(a).total_cmp(&top(b))
            })
            .unwrap();
        assert!(!result.evolution.deleted.contains(&old.index()), "{role:?}");
        let [successor] = result.evolution.modified[&old.index()].as_slice() else {
            panic!("expected a unique successor for {role:?}")
        };
        let new = topo.face_id_from_index(*successor).unwrap();
        let new_edges = face_edges(&topo, new).unwrap();
        for old_edge in face_edges(&topo, old).unwrap() {
            let successors: Vec<_> = new_edges
                .iter()
                .filter(|e| {
                    history.contains(&(
                        EntityKey::edge(old_edge.index()),
                        EntityKey::edge(e.index()),
                    ))
                })
                .collect();
            let [edge] = successors.as_slice() else {
                panic!("expected one edge successor")
            };
            let a = topo.edge(old_edge).unwrap();
            let b = topo.edge(**edge).unwrap();
            for (v, w) in [(a.start(), b.start()), (a.end(), b.end())] {
                assert!(
                    history.contains(&(EntityKey::vertex(v.index()), EntityKey::vertex(w.index())))
                );
                assert!(
                    (topo.vertex(v).unwrap().point() - topo.vertex(w).unwrap().point()).length()
                        < 1e-8
                );
            }
        }
    }
}

#[test]
fn a_plain_conical_bore_with_a_spline_seam_uses_ordinary_face_move() {
    use remus_topology::explorer::face_edges;
    let mut topo = Topology::new();
    let blank = make_cylinder(&mut topo, 8.0, 6.0).unwrap();
    let cutter = crate::primitives::make_cone(&mut topo, 2.0, 4.0, 8.0).unwrap();
    transform_solid(&mut topo, cutter, &Mat4::translation(0.0, 0.0, -1.0)).unwrap();
    let solid = boolean(&mut topo, BooleanOp::Cut, blank, cutter).unwrap();
    let faces = solid_faces(&topo, solid).unwrap();
    let cap = *faces
        .iter()
        .find(|&&f| {
            topo.face(f)
                .unwrap()
                .effective_plane_normal()
                .is_some_and(|n| n.z() > 0.99)
        })
        .unwrap();
    let cone = *faces
        .iter()
        .find(|&&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Cone(_)))
        .unwrap();
    let seam = face_edges(&topo, cone)
        .unwrap()
        .into_iter()
        .find(|&e| matches!(topo.edge(e).unwrap().curve(), EdgeCurve::Line))
        .unwrap();
    let edge = topo.edge(seam).unwrap();
    let curve = remus_geometry::convert::line_to_nurbs(
        topo.vertex(edge.start()).unwrap().point(),
        topo.vertex(edge.end()).unwrap().point(),
    )
    .unwrap();
    let trim = curve.domain();
    let edge = topo.edge_mut(seam).unwrap();
    edge.set_curve(EdgeCurve::NurbsCurve(curve));
    edge.set_trim(Some(trim));
    assert!(!super::face_move::is_mouth(&topo, solid, &[cap]));
    assert!(
        super::face_move::rebuild(&mut topo, solid, &[cap], 0.2)
            .unwrap()
            .is_none()
    );
}

#[test]
fn threaded_cap_in_a_coplanar_selection_refuses_direct_and_prepared_moves() {
    let mut topo = Topology::new();
    // Two annular top faces separated by a recessed groove.
    let section = [
        (2.5, 0.),
        (12., 0.),
        (12., 6.),
        (9., 6.),
        (9., 4.),
        (6., 4.),
        (6., 6.),
        (2.5, 6.),
    ]
    .map(|(r, z)| Point3::new(r, 0., z));
    let wire = remus_topology::builder::make_polygon_wire(&mut topo, &section, 1e-7).unwrap();
    let face = remus_topology::builder::make_planar_face_from_wire(&mut topo, wire).unwrap();
    let blank = crate::revolve::revolve(
        &mut topo,
        face,
        Point3::new(0., 0., 0.),
        Vec3::new(0., 0., 1.),
        TAU,
    )
    .unwrap();
    let bore = cylinder_face(&topo, blank, 2.5);
    let form = ThreadForm::iso_metric(1., ThreadKind::Internal);
    let source = cut_thread(&mut topo, blank, bore, &form, &both_chamfers(PI / 4.))
        .unwrap()
        .solid;
    let caps: Vec<_> = solid_faces(&topo, source)
        .unwrap()
        .into_iter()
        .filter(|&f| {
            let FaceSurface::Plane { normal, d } = topo.face(f).unwrap().surface() else {
                return false;
            };
            (normal.z() * d - 6.).abs() < 1e-8
        })
        .collect();
    assert_eq!(caps.len(), 2);
    let mut prepared =
        crate::prepared_move::PreparedFaceMove::prepare(&topo, source, &caps).unwrap();
    for distance in [-0.75, 0.75] {
        let err = crate::push_pull::move_faces(&mut topo, source, &caps, distance).unwrap_err();
        assert!(err.to_string().contains("on its own"), "{err}");
        assert!(
            prepared
                .move_faces(&mut topo, distance)
                .unwrap_err()
                .to_string()
                .contains("on its own")
        );
    }
}

#[test]
fn external_thread_cap_refuses_ordinary_cone_extension() {
    let mut topo = Topology::new();
    let (blank, face) = boss(&mut topo, 3., 6.);
    let source = cut_thread(
        &mut topo,
        blank,
        face,
        &ThreadForm::iso_metric(1., ThreadKind::External),
        &both_chamfers(PI / 4.),
    )
    .unwrap()
    .solid;
    let cap = solid_faces(&topo, source)
        .unwrap()
        .into_iter()
        .find(|&f| topo.face(f).unwrap().effective_plane_normal().is_some())
        .unwrap();
    let err = crate::push_pull::move_faces(&mut topo, source, &[cap], 0.2).unwrap_err();
    assert!(err.to_string().contains("circular inner rim"), "{err}");
}

#[test]
fn reversed_plane_caps_keep_thread_rims_oriented_after_offset() {
    let mut topo = Topology::new();
    let (blank, bore) = bored(&mut topo, 8.0, 2.5, 6.);
    let source = cut_thread(
        &mut topo,
        blank,
        bore,
        &ThreadForm::iso_metric(1., ThreadKind::Internal),
        &both_chamfers(PI / 4.),
    )
    .unwrap()
    .solid;
    let caps: Vec<_> = solid_faces(&topo, source)
        .unwrap()
        .into_iter()
        .filter(|&f| topo.face(f).unwrap().effective_plane_normal().is_some())
        .collect();
    for &cap in &caps {
        let face = topo.face(cap).unwrap();
        let FaceSurface::Plane { normal, d } = *face.surface() else {
            panic!("expected planar cap")
        };
        assert!(!face.is_reversed());
        let reverse = |topo: &mut Topology, wire| {
            let edges = topo
                .wire(wire)
                .unwrap()
                .edges()
                .iter()
                .rev()
                .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward()))
                .collect();
            topo.add_wire(Wire::new(edges, true).unwrap())
        };
        let (outer, inner) = (face.outer_wire(), face.inner_wires()[0]);
        let (outer, inner) = (reverse(&mut topo, outer), reverse(&mut topo, inner));
        topo.set_face_boundary_wires(cap, outer, vec![inner])
            .unwrap();
        let face = topo.face_mut(cap).unwrap();
        face.set_surface(FaceSurface::Plane {
            normal: -normal,
            d: -d,
        });
        face.set_reversed(true);
    }
    assert_valid_and_watertight(&topo, source);
    for cap in caps {
        let out = crate::push_pull::move_faces(&mut topo, source, &[cap], 0.2).unwrap();
        assert_valid_and_watertight(&topo, out);
    }
}

#[test]
fn split_circular_thread_rim_cannot_fall_back_to_cone_extension() {
    let mut topo = Topology::new();
    let (blank, bore) = bored(&mut topo, 8., 2.5, 6.);
    let source = cut_thread(
        &mut topo,
        blank,
        bore,
        &ThreadForm::iso_metric(1.0, ThreadKind::Internal),
        &both_chamfers(PI / 4.),
    )
    .unwrap()
    .solid;
    let cap = solid_faces(&topo, source)
        .unwrap()
        .into_iter()
        .find(|&f| topo.face(f).unwrap().effective_plane_normal().is_some())
        .unwrap();
    let old_wire = topo.face(cap).unwrap().inner_wires()[0];
    let old_rim = topo.wire(old_wire).unwrap().edges()[0].edge();
    let adj = topo.build_adjacency(source).unwrap();
    let incident = adj.faces_for_edge(old_rim).to_vec();
    let edge = topo.edge(old_rim).unwrap().clone();
    let EdgeCurve::Circle(circle) = edge.curve() else {
        panic!("expected a circle")
    };
    let (a, b) = edge.strict_domain().unwrap();
    let mid = a.midpoint(b);
    let middle = topo.add_vertex(Vertex::new(circle.evaluate(mid), 1e-7));
    let parts =
        [(edge.start(), middle, a, mid), (middle, edge.end(), mid, b)].map(|(v, w, start, end)| {
            let mut part = Edge::new(v, w, edge.curve().clone());
            part.set_trim(Some((start, end)));
            topo.add_edge(part)
        });
    for face in incident {
        let f = topo.face(face).unwrap();
        let mut wires = vec![f.outer_wire()];
        wires.extend_from_slice(f.inner_wires());
        for w in &mut wires {
            let uses = topo.wire(*w).unwrap().edges();
            let Some(i) = uses.iter().position(|oe| oe.edge() == old_rim) else {
                continue;
            };
            let forward = uses[i].is_forward();
            let mut uses = uses.to_vec();
            let [first, last] = parts;
            let ordered = if forward {
                [first, last]
            } else {
                [last, first]
            };
            uses.splice(i..=i, ordered.map(|id| OrientedEdge::new(id, forward)));
            *w = topo.add_wire(Wire::new(uses, true).unwrap());
        }
        topo.set_face_boundary_wires(face, wires[0], wires[1..].to_vec())
            .unwrap();
    }
    assert!(validate_solid(&topo, source).unwrap().is_valid());
    assert!(super::face_move::is_mouth(&topo, source, &[cap]));
    let err = crate::push_pull::move_faces(&mut topo, source, &[cap], 0.2).unwrap_err();
    assert!(err.to_string().contains("circular inner rim"), "{err}");
}

#[test]
fn moving_a_single_threaded_pad_keeps_the_second_bore_on_its_fixed_cap() {
    let mut topo = Topology::new();
    let section = [
        (2.5, 0.),
        (16., 0.),
        (16., 4.),
        (7., 4.),
        (7., 8.),
        (2.5, 8.),
    ]
    .map(|(r, z)| Point3::new(r, 0., z));
    let wire = remus_topology::builder::make_polygon_wire(&mut topo, &section, 1e-7).unwrap();
    let face = remus_topology::builder::make_planar_face_from_wire(&mut topo, wire).unwrap();
    let blank = crate::revolve::revolve(
        &mut topo,
        face,
        Point3::new(0., 0., 0.),
        Vec3::new(0., 0., 1.),
        TAU,
    )
    .unwrap();
    let tool = make_cylinder(&mut topo, 2., 6.).unwrap();
    transform_solid(&mut topo, tool, &Mat4::translation(11., 0., -1.)).unwrap();
    let mut body = boolean(&mut topo, BooleanOp::Cut, blank, tool).unwrap();
    let form = ThreadForm::iso_metric(1., ThreadKind::Internal);
    for radius in [2.5, 2.] {
        let bore = cylinder_face(&topo, body, radius);
        body = cut_thread(&mut topo, body, bore, &form, &both_chamfers(PI / 4.))
            .unwrap()
            .solid;
    }
    let cap=solid_faces(&topo,body).unwrap().into_iter().find(|&f| matches!(topo.face(f).unwrap().surface(),FaceSurface::Plane{normal,d} if (normal.z()*d-8.).abs()<1e-8)).unwrap();
    let before = volume(&topo, body);
    let area = PI * 49. - outline_area(&form, 2.5, 2.5 + form.depth);
    for d in [-0.2, 0.2] {
        let moved = crate::push_pull::move_faces(&mut topo, body, &[cap], d).unwrap();
        assert!(validate_solid(&topo, moved).unwrap().is_valid());
        assert!(rel(volume(&topo, moved), before + d * area) < 1e-6);
        assert!(
            solid_faces(&topo, moved).unwrap().iter().any(|&f| topo
                .face(f)
                .unwrap()
                .inner_wires()
                .len()
                == 2)
        );
    }
}

/// A modeled thread's crest and root lands are short, wide cylinder strips
/// trimmed by the climbing flank helices. Squared into the parameter box,
/// each took `n_u` dense trim rows — rows forty times closer than its
/// columns, ~7.8k triangles a land on an M27-sized internal thread at a
/// display deflection, 1.1M triangles on one threaded part. Unrolled, each
/// land meshes isotropically: a few hundred triangles, closed, manifold,
/// within the chord slab of the exact volume, and its triangles still on
/// the cylinder to within the deflection.
#[test]
fn wide_thread_lands_mesh_isotropically_at_display_deflection() {
    let mut topo = Topology::new();
    let form = ThreadForm::iso_metric(1.5, ThreadKind::Internal);
    let (outer, h) = (20.0, 9.0);
    let minor = 13.5 - form.depth;
    let (body, face) = bored(&mut topo, outer, minor, h);
    let outcome = cut_thread(&mut topo, body, face, &form, &tight(&form)).unwrap();
    let solid = outcome.solid;
    let (deflection, angular) = (0.026, 0.06);
    let (mesh, offsets) = crate::tessellate::tessellate_solid_grouped_with_tolerance(
        &topo, solid, deflection, angular,
    )
    .unwrap();
    let faces = remus_topology::explorer::solid_faces(&topo, solid).unwrap();
    let mut lands = 0;
    for (index, &face) in faces.iter().enumerate() {
        let FaceSurface::Cylinder(cylinder) = topo.face(face).unwrap().surface() else {
            continue;
        };
        if cylinder.radius() > 13.5 + 1e-9 {
            continue;
        }
        lands += 1;
        let range = offsets[index] as usize..offsets[index + 1] as usize;
        let triangles = range.len() / 3;
        assert!(triangles <= 1_500, "land {index}: {triangles} triangles");
        for corner in range.step_by(3) {
            let points = [0, 1, 2].map(|k| mesh.positions[mesh.indices[corner + k] as usize]);
            let centroid = Point3::new(
                (points[0].x() + points[1].x() + points[2].x()) / 3.0,
                (points[0].y() + points[1].y() + points[2].y()) / 3.0,
                (points[0].z() + points[1].z() + points[2].z()) / 3.0,
            );
            let offset = centroid - cylinder.origin();
            let radial = offset - cylinder.axis() * offset.dot(cylinder.axis());
            assert!(
                (radial.length() - cylinder.radius()).abs() <= deflection,
                "land {index}: a chord {} off its cylinder",
                (radial.length() - cylinder.radius()).abs()
            );
        }
    }
    assert!(lands >= 8, "{lands} lands");
    let expected = volume(&topo, solid);
    let audit =
        crate::tessellate::mesh_audit::audit_display_mesh(&topo, solid, deflection, angular);
    assert!(audit.sound_off_cones(deflection, expected), "{audit:?}");
}

/// The M6 boss and bore of the two `iso_m6_*` tests, built at `scale` times
/// their millimetre size and threaded at `5e-5` of the pitch (the default at
/// a pitch of 1), so every scale fits the same relative tolerance. Returns
/// the face count and volume of each threaded solid, after checking it is
/// valid and closed at a scaled deflection.
fn scaled_m6_threads(scale: f64) -> [(usize, f64); 2] {
    let mut topo = Topology::new();
    let mut threaded = |kind: ThreadKind| {
        let form = ThreadForm::iso_metric(scale, kind);
        let (body, face) = match kind {
            ThreadKind::External => boss(&mut topo, 3.0 * scale, 8.0 * scale),
            ThreadKind::Internal => {
                let minor = 3.0f64.mul_add(scale, -form.depth);
                let blank = make_cylinder(&mut topo, 6.0 * scale, 6.0 * scale).unwrap();
                let hole = make_cylinder(&mut topo, minor, 8.0 * scale).unwrap();
                transform_solid(&mut topo, hole, &Mat4::translation(0.0, 0.0, -scale)).unwrap();
                let body = boolean(&mut topo, BooleanOp::Cut, blank, hole).unwrap();
                (body, cylinder_face(&topo, body, minor))
            }
        };
        let options = CylinderThreadOptions {
            tolerance: Some(5e-5 * form.pitch),
            ..CylinderThreadOptions::default()
        };
        let outcome = cut_thread(&mut topo, body, face, &form, &options)
            .unwrap_or_else(|e| panic!("{kind:?} M6 at scale {scale}: {e}"));
        assert_eq!(outcome.geometry.kind, kind);
        let solid = outcome.solid;
        let report = validate_solid(&topo, solid).unwrap();
        assert!(report.is_valid(), "scale {scale}: {:?}", report.issues);
        let mesh = tessellate_solid_with_tolerance(&topo, solid, 0.01 * scale, 0.2).unwrap();
        assert!(is_watertight(&mesh), "scale {scale}: {kind:?} mesh is open");
        (
            solid_faces(&topo, solid).unwrap().len(),
            solid_volume(&topo, solid, 1e-4 * scale).unwrap(),
        )
    };
    [
        threaded(ThreadKind::External),
        threaded(ThreadKind::Internal),
    ]
}

/// #2142: the boss/bore probe classified at an absolute `1e-6`, which is
/// coarser than its own probe offset once a part is modelled in metres, so
/// every thread there refused as neither boss nor bore. The same parts
/// thread at a thousandth of their size with the same faces, and their
/// volumes scale by the cube of the scale. (A thousand times larger is
/// refused on purpose: the same relative tolerance there is above the
/// absolute `DEFAULT_MAX_ENTITY_TOLERANCE` a stored edge may hold.) The
/// volumes are read at a deflection scaled with the part and agree with
/// the closed-form outline volume to `1e-6` at unit scale (the `iso_m6_*`
/// tests), so `1e-6` relative bounds the reading at every scale.
#[test]
fn m6_threads_are_scale_invariant() {
    let unit = scaled_m6_threads(1.0);
    for scale in [1e-3] {
        let scaled = scaled_m6_threads(scale);
        for (kind, (at_unit, at_scale)) in ["external", "internal"]
            .iter()
            .zip(unit.iter().zip(&scaled))
        {
            assert_eq!(at_scale.0, at_unit.0, "{kind} face count at scale {scale}");
            let expected = at_unit.1 * scale.powi(3);
            assert!(
                rel(at_scale.1, expected) < 1e-6,
                "{kind} volume at scale {scale}: {} vs {expected}",
                at_scale.1
            );
        }
    }
}

/// #2142's repro: an M6 × 20 thread on a boss modelled in metres, at the
/// default tolerance, as `cutThreadDetailed` asks for it. The default there
/// is the whole `DEFAULT_TOLERANCE_PER_PITCH` of the pitch, under the
/// absolute cap, so the same boss in millimetres threaded at that fraction
/// of its pitch is the same body a thousand times larger: same faces,
/// `1e9` times the volume (to the `1e-6` the volume reading holds).
#[test]
fn metre_scale_m6_threads_at_the_default_tolerance() {
    let threaded = |scale: f64, tolerance: Option<f64>| {
        let mut topo = Topology::new();
        let (body, face) = boss(&mut topo, 3.0 * scale, 20.0 * scale);
        let form = ThreadForm::iso_metric(scale, ThreadKind::External);
        let options = CylinderThreadOptions {
            tolerance,
            ..CylinderThreadOptions::default()
        };
        let outcome = cut_thread(&mut topo, body, face, &form, &options).unwrap();
        assert_eq!(outcome.geometry.kind, ThreadKind::External);
        (
            solid_faces(&topo, outcome.solid).unwrap().len(),
            solid_volume(&topo, outcome.solid, 1e-4 * scale).unwrap(),
        )
    };
    let (faces, volume) = threaded(1e-3, None);
    let (mm_faces, mm_volume) = threaded(1.0, Some(DEFAULT_TOLERANCE_PER_PITCH));
    assert_eq!(faces, mm_faces);
    assert!(
        rel(volume, 1e-9 * mm_volume) < 1e-6,
        "{volume} vs {}",
        1e-9 * mm_volume
    );
}

/// Review of #2142's fix: the probe band capped at the old `1e-6`. A face
/// only `8e-5` (or `0.008` at a hundred times the size) long puts the
/// material probe `4e-5` from a cap, which a band of a tenth of the probe
/// offset (`5.4e-5` here) read as on the boundary, refusing a boss and a
/// bore that thread on `main`.
#[test]
fn short_faces_still_pick_boss_or_bore() {
    let mut topo = Topology::new();
    let (body, face) = boss(&mut topo, 3.0, 8e-5);
    let form = ThreadForm::iso_metric(1.0, ThreadKind::External);
    let outcome = cut_thread(
        &mut topo,
        body,
        face,
        &form,
        &CylinderThreadOptions::default(),
    )
    .unwrap();
    assert_eq!(outcome.geometry.kind, ThreadKind::External);

    let mut topo = Topology::new();
    let (body, face) = bored(&mut topo, 400.0, 300.0, 0.008);
    let form = ThreadForm::iso_metric(100.0, ThreadKind::Internal);
    let outcome = cut_thread(
        &mut topo,
        body,
        face,
        &form,
        &CylinderThreadOptions::default(),
    )
    .unwrap();
    assert_eq!(outcome.geometry.kind, ThreadKind::Internal);
}

/// Review of #2142's fix: a groove's outer wall `2.5e-5` short of the
/// outward probe. Material lies on both sides of the central boss's face,
/// so the pick refuses, as on `main`; a band wider than `2.5e-5` read the
/// outward probe as on the boundary and cut an external thread.
#[test]
fn a_wall_just_past_the_probe_still_refuses() {
    let mut topo = Topology::new();
    let (inner, outer) = (3.0, 3.000_516_265_877_365);
    let blank = make_cylinder(&mut topo, 6.0, 10.0).unwrap();
    let ring = make_cylinder(&mut topo, outer, 6.0).unwrap();
    let core = make_cylinder(&mut topo, inner, 8.0).unwrap();
    transform_solid(&mut topo, core, &Mat4::translation(0.0, 0.0, -1.0)).unwrap();
    let groove = boolean(&mut topo, BooleanOp::Cut, ring, core).unwrap();
    transform_solid(&mut topo, groove, &Mat4::translation(0.0, 0.0, 5.0)).unwrap();
    let body = boolean(&mut topo, BooleanOp::Cut, blank, groove).unwrap();
    let face = cylinder_face(&topo, body, inner);
    let form = ThreadForm::iso_metric(1.0, ThreadKind::External);
    let probe_gap = 1e-3 * form.depth - (outer - inner);
    assert!((probe_gap - 2.5e-5).abs() < 1e-6, "{probe_gap}");
    let result = cut_thread(
        &mut topo,
        body,
        face,
        &form,
        &CylinderThreadOptions::default(),
    );
    assert_eq!(refusal(result), ThreadRefusal::NotABossOrBore);
}
