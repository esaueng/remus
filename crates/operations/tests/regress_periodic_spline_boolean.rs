//! A box clips the lower part of a smooth circular loft through its axis.
//! Both an off-surface chord and an inaccurate fitted trim can close an
//! apparent solid. Its volume must agree with independent disk slices.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::unreadable_literal,
    clippy::excessive_precision
)]

use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, BooleanQuality, boolean_with_context};
use remus_operations::loft::loft_through;
use remus_operations::measure::mass_properties;
use remus_operations::primitives::{make_box, make_cone, make_torus};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::builder::make_circle_edge;
use remus_topology::face::{Face, FaceSurface};
use remus_topology::wire::{OrientedEdge, Wire};

struct Loft<'a> {
    origin: Point3,
    x: Vec3,
    y: Vec3,
    z: Vec3,
    // Station height, centre in the section plane and radius.
    stations: &'a [[f64; 4]],
}

enum Window {
    ThroughAxis,
    AcrossBand,
    AtRim,
}

fn run(loft: &Loft, op: BooleanOp, swap: bool, window: Window) {
    let mut t = Topology::new();
    let Loft {
        origin,
        x,
        y,
        z,
        stations,
    } = *loft;
    let mut profiles = Vec::new();
    for &[h, u, v, r] in stations {
        let at = origin + z * h;
        let center = at + x * u + y * v;
        let rim = make_circle_edge(&mut t, center, z, r, 1e-7).unwrap();
        let wire = t.add_wire(Wire::new(vec![OrientedEdge::new(rim, true)], true).unwrap());
        let d = z.dot(at - Point3::new(0., 0., 0.));
        profiles.push(t.add_face(Face::new(wire, vec![], FaceSurface::Plane { normal: z, d })));
    }
    let a = loft_through(&mut t, &profiles).unwrap();
    let (top, left) = match window {
        Window::ThroughAxis => (0.5 * stations.last().unwrap()[0], 0.),
        Window::AcrossBand => (0.5 * stations[1][0], -10.),
        Window::AtRim => (stations[1][0], -10.),
    };
    let b = make_box(&mut t, 20., 40., top + 1.).unwrap();
    let p = origin + x * left - y * 20. - z;
    transform_solid(
        &mut t,
        b,
        &Mat4([
            [x.x(), y.x(), z.x(), p.x()],
            [x.y(), y.y(), z.y(), p.y()],
            [x.z(), y.z(), z.z(), p.z()],
            [0., 0., 0., 1.],
        ]),
    )
    .unwrap();
    let (first, second) = if swap { (b, a) } else { (a, b) };
    let mut ctx = OperationContext::new();
    ctx.fallback = FallbackPolicy::ExactOnly;
    let counts = |t: &Topology| {
        (
            t.num_vertices(),
            t.num_edges(),
            t.num_wires(),
            t.num_faces(),
            t.num_shells(),
            t.num_solids(),
        )
    };
    let before = counts(&t);
    let result = boolean_with_context(&mut t, op, first, second, &ctx);
    let volume = |s| mass_properties(&t, s).unwrap().mass;

    let (loft_volume, common) = volumes(loft, top, left, 2048);
    assert!((common - volumes(loft, top, left, 1024).1).abs() < 1e-8);
    let box_volume = 800. * (top + 1.);
    assert!((volume(a) - loft_volume).abs() < 1e-8);
    assert!((volume(b) - box_volume).abs() < 1e-8);
    match result {
        Ok(out) => {
            assert_eq!(out.quality, BooleanQuality::Exact);
            let expected = match op {
                BooleanOp::Cut if swap => box_volume - common,
                BooleanOp::Cut => loft_volume - common,
                BooleanOp::Fuse => box_volume + loft_volume - common,
                BooleanOp::Intersect => common,
            };
            let actual = volume(out.solid);
            assert!(
                (actual - expected).abs() < 1e-5,
                "{op:?}, swapped={swap}: {actual} vs {expected}"
            );
            assert!(validate_solid(&t, out.solid).unwrap().is_valid());
            check_wall(&t, out.solid, loft, ctx.tolerance.linear);
        }
        Err(OperationsError::ExactOnlyUnattainable { .. }) => {
            // Refusal must roll back all generated topology. The original
            // solids must also retain their volumes (checked above).
            assert!(
                !matches!(window, Window::AtRim),
                "lost an exact cut along a complete rim"
            );
            assert_eq!(before, counts(&t));
        }
        Err(e) => panic!("unexpected error {e:?}"),
    }
}

// Divide the radial residual at a fixed height by a Lipschitz bound
// for the implicit function to get a lower bound on the distance to
// any point on the wall.
// The derivative of the interpolation weight peaks at 3/2. This oracle
// does not project onto the surface or read the stored mesh.
fn check_wall(t: &Topology, solid: remus_topology::SolidId, loft: &Loft<'_>, floor: f64) {
    let slope = loft
        .stations
        .windows(2)
        .map(|pair| {
            let [a, x0, y0, r0] = pair[0];
            let [b, x1, y1, r1] = pair[1];
            1.5 * ((x1 - x0).hypot(y1 - y0) + (r1 - r0).abs()) / (b - a)
        })
        .fold(0.0_f64, f64::max);
    let lipschitz = slope.hypot(1.);
    let radial = |point: Point3| {
        let d = point - loft.origin;
        let h = d.dot(loft.z);
        let stations = loft.stations;
        let pair = stations
            .windows(2)
            .find(|pair| h <= pair[1][0])
            .unwrap_or_else(|| &stations[stations.len() - 2..]);
        let [a, x0, y0, r0] = pair[0];
        let [b, x1, y1, r1] = pair[1];
        let f = ((h - a) / (b - a)).clamp(0., 1.);
        let s = f * f * (3. - 2. * f);
        let u = d.dot(loft.x) - x0 - s * (x1 - x0);
        let v = d.dot(loft.y) - y0 - s * (y1 - y0);
        (u.hypot(v) - r0 - s * (r1 - r0)).abs()
    };
    for fid in remus_topology::explorer::solid_faces(t, solid).unwrap() {
        let face = t.face(fid).unwrap();
        if !matches!(face.surface(), FaceSurface::Nurbs(_)) {
            continue;
        }
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for oe in t.wire(wid).unwrap().edges() {
                let edge = t.edge(oe.edge()).unwrap();
                let (a, b) = (
                    t.vertex(edge.start()).unwrap(),
                    t.vertex(edge.end()).unwrap(),
                );
                let tol = edge
                    .effective_tolerance(a.tolerance().max(b.tolerance()))
                    .max(floor);
                let (lo, hi) = if matches!(edge.curve(), remus_topology::edge::EdgeCurve::Line) {
                    (0., 1.)
                } else {
                    remus_operations::tessellate::edge_param_span(t, edge).unwrap()
                };
                for i in 0..=128 {
                    let parameter = (hi - lo).mul_add(f64::from(i) / 128., lo);
                    let p = edge
                        .curve()
                        .evaluate_with_endpoints(parameter, a.point(), b.point());
                    let min_gap = radial(p) / lipschitz;
                    assert!(
                        min_gap <= tol,
                        "wall gap at least {min_gap}, tolerance {tol}"
                    );
                }
            }
        }
    }
}

// At each height, loft_through interpolates radius and centre by s=3t²−2t³.
// Integral of s² on [0,1] is 13/35. Up to the tool top, the part of each
// disc to the right of the box wall is a circular segment. Integrate its
// area independently by Simpson's rule, splitting the sum at the stations.
fn volumes(loft: &Loft, top: f64, left: f64, steps: u32) -> (f64, f64) {
    let mut full = 0.;
    let mut common = 0.;
    for pair in loft.stations.windows(2) {
        let [z0, x0, _, r0] = pair[0];
        let [z1, x1, _, r1] = pair[1];
        let h = z1 - z0;
        full += std::f64::consts::PI * h * (r0 * r1 + 13. / 35. * (r1 - r0).powi(2));
        if top <= z0 {
            continue;
        }
        let length = (top - z0).min(h);
        let dt = length / (h * f64::from(steps));
        let mut sum = 0.;
        for j in 0..=steps {
            let t = dt * f64::from(j);
            let s = t * t * (3. - 2. * t);
            let r = r0 + (r1 - r0) * s;
            let x = (x0 + (x1 - x0) * s - left).clamp(-r, r);
            let area = r * r * (-x / r).acos() + x * (r * r - x * x).sqrt();
            sum += area
                * if j == 0 || j == steps {
                    1.
                } else if j % 2 == 0 {
                    2.
                } else {
                    4.
                };
        }
        common += sum * length / (3. * f64::from(steps));
    }
    (full, common)
}

#[test]
fn a_cap_chord_must_not_close_a_loft_wall() {
    // The chord ran over a millimetre off the side. The cut retained
    // material inside the tool and exceeded the uncut volume by 18 mm³.
    run(&chord(), BooleanOp::Cut, false, Window::ThroughAxis);
}

#[test]
fn a_closed_shell_can_still_have_an_off_surface_trim() {
    // Both solids passed the closure and orientation checks. The fitted
    // section missed the loft by more than its edge tolerance.
    run(&section(), BooleanOp::Intersect, false, Window::ThroughAxis);
}

#[test]
fn subtracting_the_loft_checks_the_new_inner_wall_too() {
    run(&section(), BooleanOp::Cut, true, Window::ThroughAxis);
}

#[test]
fn a_split_plane_does_not_prove_the_tool_was_subtracted() {
    // The assembler dropped a two-face fragment of the tool, leaving
    // seven faces in the box but its entire original volume.
    let mut loft = chord();
    let mut stations = loft.stations.to_vec();
    for s in &mut stations {
        s[3] *= 0.875 + 2. * 0.03;
    }
    loft.stations = &stations;
    run(&loft, BooleanOp::Cut, true, Window::ThroughAxis);
}

#[test]
fn union_must_retain_the_material_outside_the_tool() {
    run(&union(), BooleanOp::Fuse, false, Window::ThroughAxis);
}

#[test]
fn a_cut_across_a_whole_band_needs_a_trim_on_the_wall() {
    // A fully enclosed section around the wall left a valid-looking box
    // with only a fraction of the required cavity removed.
    run(&section(), BooleanOp::Cut, true, Window::AcrossBand);
}

#[test]
fn a_cut_exactly_at_a_complete_rim_still_succeeds() {
    for op in [BooleanOp::Intersect, BooleanOp::Cut, BooleanOp::Fuse] {
        run(&union(), op, false, Window::AtRim);
    }
    run(&union(), BooleanOp::Cut, true, Window::AtRim);
}

// Rotate both bodies together. Changing the section radii at the same
// time exercises different intersections of the wall with the box.
fn tilted(loft: Loft<'_>, i: i32, op: BooleanOp) {
    let f = f64::from(i);
    let rot =
        Mat4::rotation_z(f * 0.814) * Mat4::rotation_x(f * 0.296) * Mat4::rotation_y(0.077 * f);
    let turn = |v: Vec3| rot.mul_point(Point3::new(v.x(), v.y(), v.z())) - Point3::new(0., 0., 0.);
    let origin = loft.origin + Vec3::new(3.125, -1.125, 1.7) * f64::from(i % 17 - 8);
    let mut stations = loft.stations.to_vec();
    for station in &mut stations {
        station[3] *= 0.85 + f64::from((i * 5) % 17) / 40.;
    }
    let tilted = Loft {
        origin,
        x: turn(loft.x),
        y: turn(loft.y),
        z: turn(loft.z),
        stations: &stations,
    };
    run(
        &tilted,
        op,
        matches!(op, BooleanOp::Cut),
        Window::ThroughAxis,
    );
}

#[test]
fn a_dropped_fragment_can_leave_a_union_without_the_loft() {
    // The box alone validated, but was missing about 148 mm³.
    tilted(chord(), 10, BooleanOp::Fuse);
}

#[test]
fn a_close_volume_can_hide_an_off_wall_trim() {
    // The two volume errors were each below 1e-5. The wall errors
    // exceeded the effective edge tolerances by factors of 55 and 8.
    for i in [32, 42] {
        tilted(section(), i, BooleanOp::Cut);
    }
}

#[test]
fn an_extra_plane_is_not_evidence_that_a_torus_was_subtracted() {
    // Only one box plane reaches this torus. The box covers at least half
    // the tool by central symmetry. The failed cut returned all 1728 mm³
    // of the box, split into seven faces. The centred control cuts exactly
    // half the torus and must still succeed.
    let turn = Mat4::rotation_y(0.03) * Mat4::rotation_x(3. * 0.2);
    for (r, depth) in [(1., 0.), (1.25, 1.)] {
        let mut t = Topology::new();
        let tool = make_torus(&mut t, 3., r, 32).unwrap();
        let blank = make_box(&mut t, 12., 12., 12.).unwrap();
        transform_solid(&mut t, blank, &(turn * Mat4::translation(-6., -6., -depth))).unwrap();
        let mut ctx = OperationContext::new();
        ctx.fallback = FallbackPolicy::ExactOnly;
        match boolean_with_context(&mut t, BooleanOp::Cut, blank, tool, &ctx) {
            Ok(out) => {
                assert_eq!(out.quality, BooleanQuality::Exact);
                let removed = 1728. - mass_properties(&t, out.solid).unwrap().mass;
                let half = 3. * std::f64::consts::PI.powi(2) * r * r;
                if depth == 0. {
                    assert!((removed - half).abs() < 1e-5);
                } else {
                    assert!((half..=2. * half).contains(&removed), "removed {removed}");
                }
            }
            Err(OperationsError::ExactOnlyUnattainable { .. }) if depth > 0. => {}
            Err(e) => panic!("unexpected error {e:?}"),
        }
    }
}

// The tube centre circle passes through (0, 3s, 0) in the cutter. The
// blank covers the whole positive half with respect to its lower plane's
// normal. A corner bore stays outside the entire torus even after rotation.
#[derive(Clone, Copy)]
enum CornerBore {
    None,
    InBlank,
    InTool,
}

fn cut_split_blank(scale: f64, side_in_scales: f64, bore: CornerBore) {
    use remus_operations::boolean::boolean;
    use remus_operations::classify::{PointClassification, classify_point};
    use remus_operations::primitives::make_cylinder;

    let mut t = Topology::new();
    let mut tool = make_torus(&mut t, 3. * scale, 1.25 * scale, 32).unwrap();
    let side = side_in_scales * scale;
    let mut blank = make_box(&mut t, side, side, side).unwrap();
    let pose = Mat4::rotation_y(0.12) * Mat4::translation(-side / 2., -side / 2., -1.25 * scale);
    if !matches!(bore, CornerBore::None) {
        let drill = make_cylinder(&mut t, 0.5 * scale, side + 8. * scale).unwrap();
        let position = Mat4::translation(scale, scale, -4. * scale);
        if matches!(bore, CornerBore::InBlank) {
            transform_solid(&mut t, drill, &position).unwrap();
            blank = boolean(&mut t, BooleanOp::Cut, blank, drill).unwrap();
        } else {
            transform_solid(&mut t, drill, &(pose * position)).unwrap();
            tool = boolean(&mut t, BooleanOp::Fuse, tool, drill).unwrap();
        }
    }
    transform_solid(&mut t, blank, &pose).unwrap();
    let mass = mass_properties(&t, blank).unwrap().mass;
    let p = Point3::new(0., 3. * scale, 0.);
    let inside = |t: &Topology, s| classify_point(t, s, p, 0.01 * scale, 1e-7).unwrap();
    assert_eq!(inside(&t, blank), PointClassification::Inside);
    assert_eq!(inside(&t, tool), PointClassification::Inside);
    let mut ctx = OperationContext::new();
    ctx.fallback = FallbackPolicy::ExactOnly;
    let before = t.num_faces();
    match boolean_with_context(&mut t, BooleanOp::Cut, blank, tool, &ctx) {
        Ok(out) => {
            assert_eq!(out.quality, BooleanQuality::Exact);
            assert_eq!(inside(&t, out.solid), PointClassification::Outside);
            let removed = mass - mass_properties(&t, out.solid).unwrap().mass;
            let half = 3. * std::f64::consts::PI.powi(2) * 1.25_f64.powi(2) * scale.powi(3);
            let bore_volume = if matches!(bore, CornerBore::InTool) {
                std::f64::consts::PI * (0.5 * scale).powi(2) * side
            } else {
                0.
            };
            assert!(
                (half..=2. * half).contains(&(removed - bore_volume)),
                "removed {removed}"
            );
        }
        Err(OperationsError::ExactOnlyUnattainable { .. }) => assert_eq!(t.num_faces(), before),
        Err(e) => panic!("unexpected error {e:?}"),
    }
}

#[test]
fn a_split_blank_at_small_scale_must_lose_the_tools_interior() {
    for scale in [0.1, 0.05] {
        cut_split_blank(scale, 12., CornerBore::None);
    }
}

#[test]
fn a_distant_bore_does_not_mask_a_missing_cut() {
    for scale in [1., 0.1] {
        cut_split_blank(scale, 12., CornerBore::InBlank);
    }
}

#[test]
fn a_small_tool_in_a_large_blank_must_leave_a_real_cut() {
    for side in [120., 1200.] {
        cut_split_blank(0.05, side, CornerBore::None);
        cut_split_blank(0.01, side, CornerBore::InBlank);
    }
}

#[test]
fn cutting_a_separate_hole_does_not_prove_the_main_cut_was_made() {
    for scale in [1., 0.1, 0.01] {
        cut_split_blank(scale, 12., CornerBore::InTool);
        cut_split_blank(scale, 120., CornerBore::InTool);
    }
}

#[derive(Clone, Copy)]
enum OtherCut {
    RemovePad,
    TrimGroove,
    ThroughTube,
}

// A separate feature can lower the face count even as the uncut blank
// acquires a split face. A bar crossing the ring is a single connected
// tool, so counting connected components cannot detect that loss either.
fn check_combined_cut(s: f64, other: OtherCut) {
    use remus_operations::boolean::boolean;
    use remus_operations::classify::{PointClassification, classify_point};
    use remus_operations::primitives::make_cylinder;

    let mut t = Topology::new();
    let (r, angle, depth) = match other {
        OtherCut::ThroughTube => (0.05, 0., 0.025),
        OtherCut::RemovePad | OtherCut::TrimGroove => (1.25, 0.12, 1.25),
    };
    let pose = Mat4::rotation_y(angle) * Mat4::translation(-6. * s, -6. * s, -depth * s);
    let block = |t: &mut Topology, [x, y, z]: [f64; 3], [a, b, c]: [f64; 3]| {
        let id = make_box(t, x * s, y * s, z * s).unwrap();
        transform_solid(t, id, &Mat4::translation(a * s, b * s, c * s)).unwrap();
        id
    };
    let ring = make_torus(&mut t, 3. * s, r * s, 32).unwrap();
    let mut blank = make_box(&mut t, 12. * s, 12. * s, 12. * s).unwrap();
    let second = match other {
        OtherCut::RemovePad => {
            let pad = block(&mut t, [3., 3., 2.], [4., 4., 11.]);
            blank = boolean(&mut t, BooleanOp::Fuse, blank, pad).unwrap();
            block(&mut t, [5., 5., 4.], [3., 3., 12.])
        }
        OtherCut::TrimGroove => {
            let groove = block(&mut t, [0.5, 14., 1.], [10.5, -1., -0.5]);
            blank = boolean(&mut t, BooleanOp::Cut, blank, groove).unwrap();
            block(&mut t, [2., 14., 14.], [10.75, -1., -1.])
        }
        OtherCut::ThroughTube => block(&mut t, [0.6, 0.6, 40.], [-0.3, 2.7, -20.]),
    };
    if !matches!(other, OtherCut::ThroughTube) {
        transform_solid(&mut t, second, &pose).unwrap();
    }
    let mut tool = boolean(&mut t, BooleanOp::Fuse, ring, second).unwrap();
    if matches!(other, OtherCut::TrimGroove) {
        let bore = make_cylinder(&mut t, 0.5 * s, 20. * s).unwrap();
        transform_solid(&mut t, bore, &(pose * Mat4::translation(s, s, -4. * s))).unwrap();
        tool = boolean(&mut t, BooleanOp::Fuse, tool, bore).unwrap();
    }
    transform_solid(&mut t, blank, &pose).unwrap();

    // The negative y extremum of the centre circle lies well inside
    // both solids, opposite the bar and clear of the other features.
    let p = Point3::new(0., -3. * s, 0.);
    let at = |t: &Topology, id| classify_point(t, id, p, 0.001 * s, 1e-7).unwrap();
    for id in [blank, tool] {
        assert_eq!(at(&t, id), PointClassification::Inside);
    }
    let counts = |t: &Topology| {
        (
            t.num_vertices(),
            t.num_edges(),
            t.num_faces(),
            t.num_solids(),
        )
    };
    let before = counts(&t);
    for policy in [FallbackPolicy::ExactOnly, OperationContext::new().fallback] {
        let mut arena = t.clone();
        let ctx = OperationContext::new().with_fallback(policy);
        match boolean_with_context(&mut arena, BooleanOp::Cut, blank, tool, &ctx) {
            Ok(out) => {
                if matches!(policy, FallbackPolicy::ExactOnly) {
                    assert_eq!(out.quality, BooleanQuality::Exact);
                }
                assert!(validate_solid(&arena, out.solid).unwrap().is_valid());
                assert_eq!(at(&arena, out.solid), PointClassification::Outside);
            }
            Err(OperationsError::ExactOnlyUnattainable { .. })
                if matches!(policy, FallbackPolicy::ExactOnly) =>
            {
                assert_eq!(counts(&arena), before);
            }
            Err(OperationsError::Unsupported {
                operation: "boolean",
                ..
            }) if s < 1.
                && matches!(other, OtherCut::ThroughTube)
                && matches!(policy, FallbackPolicy::AllowApproximate { .. }) =>
            {
                assert_eq!(counts(&arena), before);
                assert_eq!(at(&arena, blank), PointClassification::Inside);
                assert_eq!(at(&arena, tool), PointClassification::Inside);
            }
            Err(e) => panic!("scale {s}, policy {policy:?}: {e:?}"),
        }
    }
}

#[test]
fn removing_faces_elsewhere_does_not_certify_a_ring_cut() {
    check_combined_cut(1., OtherCut::RemovePad);
    check_combined_cut(0.1, OtherCut::TrimGroove);
}

#[test]
fn a_bar_through_a_thin_ring_does_not_hide_the_rest_of_the_tube() {
    for s in [1., 0.1, 0.01] {
        check_combined_cut(s, OtherCut::ThroughTube);
    }
}

// The lower plane of the box cuts a cap from the tube. Its entire
// centre circle is outside the box. In the thin case two torus faces
// survived, yet the high point of the cut remained in the material.
#[test]
fn a_shallow_oblique_cut_must_reach_the_tube() {
    use remus_operations::classify::{PointClassification, classify_point};

    let azimuth = 0.37_f64;
    let (sin, cos) = azimuth.sin_cos();
    for (r, angle, depth) in [(1.25, 0.12_f64, 0.23), (0.05, 0.03, 0.6)] {
        for s in [1., 0.01] {
            let mut t = Topology::new();
            let tool = make_torus(&mut t, 3. * s, r * s, 32).unwrap();
            let blank = make_box(&mut t, 12. * s, 12. * s, 12. * s).unwrap();
            let offset = s * (3. * angle.sin() + (1. - depth) * r);
            let pose = Mat4::rotation_z(azimuth)
                * Mat4::rotation_y(angle)
                * Mat4::translation(-6. * s, -6. * s, offset);
            transform_solid(&mut t, blank, &pose).unwrap();
            let probes = [0.3, 0.7].map(|fraction| {
                let reach = s * (1. - fraction * depth) * r;
                let radial = 3. * s + reach * angle.sin();
                Point3::new(radial * cos, radial * sin, reach * angle.cos())
            });
            let at = |t: &Topology, id, p| classify_point(t, id, p, r * s * 1e-4, 1e-7).unwrap();
            for p in probes {
                assert_eq!(at(&t, blank, p), PointClassification::Inside);
                assert_eq!(at(&t, tool, p), PointClassification::Inside);
            }
            let before = (t.num_faces(), t.num_solids());
            let ctx = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
            match boolean_with_context(&mut t, BooleanOp::Cut, blank, tool, &ctx) {
                Ok(out) => {
                    assert_eq!(out.quality, BooleanQuality::Exact);
                    assert!(validate_solid(&t, out.solid).unwrap().is_valid());
                    for p in probes {
                        assert_eq!(at(&t, out.solid, p), PointClassification::Outside);
                    }
                }
                Err(OperationsError::ExactOnlyUnattainable { .. }) => {
                    assert_eq!((t.num_faces(), t.num_solids()), before);
                    for p in probes {
                        assert_eq!(at(&t, blank, p), PointClassification::Inside);
                        assert_eq!(at(&t, tool, p), PointClassification::Inside);
                    }
                }
                Err(e) => panic!("radius {r}, scale {s}: {e:?}"),
            }
        }
    }
}

// One arc of the ring can be cut while another arc stays in the stock.
// A face on the ring's carrier then survives beside the retained one. The
// slot leaves the ring in several arcs. The points lie on or near the centre
// circle inside the arc that a build kept, between the fixed probe angles.
#[test]
fn a_surviving_patch_of_the_ring_does_not_vouch_for_its_other_arcs() {
    use remus_operations::boolean::boolean;
    use remus_operations::classify::{PointClassification, classify_point};

    for s in [30., 1., 0.1] {
        let mut t = Topology::new();
        let ring = make_torus(&mut t, 3. * s, 0.05 * s, 32).unwrap();
        let block = make_box(&mut t, 12. * s, 12. * s, 12. * s).unwrap();
        let slot = make_box(&mut t, 2. * s, 14. * s, 9. * s).unwrap();
        transform_solid(&mut t, slot, &Mat4::translation(5. * s, -s, -s)).unwrap();
        let blank = boolean(&mut t, BooleanOp::Cut, block, slot).unwrap();
        let pose = Mat4::rotation_z(0.37)
            * Mat4::rotation_y(0.03)
            * Mat4::translation(-6. * s, -6. * s, -0.065 * s);
        transform_solid(&mut t, blank, &pose).unwrap();
        // Azimuths 133.35° and 270°, both inside the tube and the stock.
        let probes = [
            Point3::new(-2.061_072_038_4 * s, 2.183_336_016_2 * s, 0.),
            Point3::new(0., -3. * s, 0.),
        ];
        let at = |t: &Topology, id, p| classify_point(t, id, p, 5e-5 * s, 1e-7).unwrap();
        for p in probes {
            assert_eq!(at(&t, blank, p), PointClassification::Inside);
            assert_eq!(at(&t, ring, p), PointClassification::Inside);
        }
        let before = (t.num_faces(), t.num_solids());
        let ctx = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
        match boolean_with_context(&mut t, BooleanOp::Cut, blank, ring, &ctx) {
            Ok(out) => {
                assert_eq!(out.quality, BooleanQuality::Exact);
                assert!(validate_solid(&t, out.solid).unwrap().is_valid());
                for p in probes {
                    assert_eq!(at(&t, out.solid, p), PointClassification::Outside);
                }
            }
            Err(OperationsError::ExactOnlyUnattainable { .. }) => {
                assert_eq!((t.num_faces(), t.num_solids()), before);
            }
            Err(e) => panic!("scale {s}: {e:?}"),
        }
    }
}

// A cone touches the top face of this box along one generator. Their
// interiors are disjoint. The splitter misses a spline on that plane,
// but selection keeps no faces and the independent separation proof
// confirms the empty intersection. No fragment was thrown away.
#[test]
fn tangent_spline_keeps_confirmed_empty_intersection() {
    let mut t = Topology::new();
    let blank = make_box(
        &mut t,
        10.904444562507829,
        9.124483711524343,
        5.375991671016564,
    )
    .unwrap();
    transform_solid(
        &mut t,
        blank,
        &Mat4([
            [
                -0.2512221698816075,
                0.7787044951082892,
                -0.5748971478952748,
                -22.630462867196755,
            ],
            [
                -0.25591691423509,
                -0.6262462623702487,
                -0.736425252062749,
                39.81273545077683,
            ],
            [
                -0.9334848442092495,
                -0.03788044568690069,
                0.3566105964020072,
                -34.281091438888254,
            ],
            [0.0, 0.0, 0.0, 1.0],
        ]),
    )
    .unwrap();
    let cone = make_cone(&mut t, 2.459166935114405, 0., 7.414436319167855).unwrap();
    transform_solid(
        &mut t,
        cone,
        &Mat4([
            [
                0.7787044951082892,
                -0.6247535222382672,
                -0.05746603996295302,
                -24.145069637388094,
            ],
            [
                -0.6262462623702487,
                -0.7795466879804666,
                -0.011071590941642562,
                30.90271720759143,
            ],
            [
                -0.03788044568690069,
                0.04460939037427575,
                -0.998286068281531,
                -33.50204313135878,
            ],
            [0.0, 0.0, 0.0, 1.0],
        ]),
    )
    .unwrap();
    let mut ctx = OperationContext::new();
    ctx.fallback = FallbackPolicy::ExactOnly;
    let out = boolean_with_context(&mut t, BooleanOp::Intersect, blank, cone, &ctx).unwrap();
    assert_eq!(out.quality, BooleanQuality::Exact);
    assert!(
        remus_topology::explorer::solid_faces(&t, out.solid)
            .unwrap()
            .is_empty()
    );
}

fn chord() -> Loft<'static> {
    Loft {
        origin: Point3::new(9.15325206875665, 9.140611984025398, 1.0626299011244953),
        x: Vec3::new(
            0.9999775320892326,
            0.005835310328548008,
            -0.003299162029554204,
        ),
        y: Vec3::new(
            4.336808689942018e-19,
            -0.4921638846653437,
            -0.8705025621048557,
        ),
        z: Vec3::new(
            -0.006703380992283766,
            0.8704830037309677,
            -0.49215282677110017,
        ),
        stations: &[
            [
                0.0,
                -0.07798030851497872,
                0.1808399912320725,
                1.1100252176282552,
            ],
            [
                3.1132838704150925,
                -0.031634467115750464,
                0.4509749653743894,
                1.5516789935881201,
            ],
            [
                5.774127756892515,
                0.07518471354964573,
                0.2092015240560432,
                1.4247005741014722,
            ],
            [
                10.324055270290334,
                -0.1828247571334949,
                -0.41468730953422095,
                1.3265602897674014,
            ],
            [
                12.55853724960511,
                0.45208532885373687,
                -0.06277446076138704,
                3.780965510218662,
            ],
        ],
    }
}

fn section() -> Loft<'static> {
    Loft {
        origin: Point3::new(-7.610461680934197, 4.268598708770623, -6.54022846292537),
        x: Vec3::new(
            0.4585098838948635,
            -0.8685118912175549,
            -0.18829705569770647,
        ),
        y: Vec3::new(0.0, -0.21188176112479346, 0.9772953081349856),
        z: Vec3::new(
            -0.8886893081222024,
            -0.4480995582639672,
            -0.09714988169276828,
        ),
        stations: &[
            [
                0.0,
                -0.21508824556615902,
                -0.4046942244001529,
                3.6672846238478867,
            ],
            [
                4.799997150131695,
                -0.47397161274356003,
                -0.08421397593826196,
                2.9402634155290315,
            ],
            [
                8.796094375347476,
                0.12316089655216977,
                -0.0563277402580159,
                2.809442091434889,
            ],
            [
                12.665884257976193,
                -0.22857905146642,
                0.3773952511375199,
                1.6826637482760636,
            ],
            [
                16.25936614004267,
                0.47977158109451035,
                -0.10360526520133151,
                1.4623012826317785,
            ],
        ],
    }
}

fn union() -> Loft<'static> {
    Loft {
        origin: Point3::new(-7.685662005758182, 7.10209175727103, 4.49346214605149),
        x: Vec3::new(0.5877926803576651, 0.21333547397400343, -0.7803766657597079),
        y: Vec3::new(
            -1.3877787807814457e-17,
            0.9646050417005886,
            0.26369890694844683,
        ),
        z: Vec3::new(0.809011597517583, -0.1550002873226141, 0.5669877829477064),
        stations: &[
            [
                0.0,
                0.03837625343057682,
                -0.007558710889842057,
                1.9382238008925499,
            ],
            [
                2.692343510911094,
                0.03390128498265932,
                0.24934921815974453,
                3.5365759510894823,
            ],
            [
                7.150757217940246,
                0.024175041011729292,
                0.19148570298534495,
                2.2934893578403464,
            ],
            [
                9.674111379424069,
                0.0914004608331479,
                0.15984110162348975,
                1.759435180370676,
            ],
        ],
    }
}
