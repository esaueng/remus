//! A torus pocket must remove the same region in every tube-angle branch.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::boolean::{BooleanOp, BooleanQuality, boolean_with_context};
use remus_operations::classify::{PointClassification, classify_points};
use remus_operations::measure::{mass_properties, mass_properties_with_options};
use remus_operations::primitives::{make_cylinder, make_sphere, make_torus};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::face::{Face, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::wire::Wire;

/// Exact overlap area of two discs; none of the kernel's measurement paths
/// participates in this independent horizontal-section oracle.
fn disc_overlap(a: f64, b: f64, distance: f64) -> f64 {
    if distance >= a + b {
        return 0.0;
    }
    if distance <= (a - b).abs() {
        return PI * a.min(b).powi(2);
    }
    let alpha = ((distance * distance + a * a - b * b) / (2.0 * distance * a))
        .clamp(-1.0, 1.0)
        .acos();
    let beta = ((distance * distance + b * b - a * a) / (2.0 * distance * b))
        .clamp(-1.0, 1.0)
        .acos();
    let four_triangle_area_sq =
        (-distance + a + b) * (distance + a - b) * (distance - a + b) * (distance + a + b);
    a * a * alpha + b * b * beta - 0.5 * four_triangle_area_sq.max(0.0).sqrt()
}

fn independent_cut_integrals(panels: usize) -> (f64, f64) {
    assert!(panels.is_multiple_of(2));
    let distance = 3.0_f64.hypot(1.5);
    // z = -0.5 + 2 sin(theta): only 0 <= z <= 1.5 reaches the
    // cylinder. Each section is an annulus minus its overlap with a disc.
    let (lo, hi) = (0.25_f64.asin(), PI / 2.0);
    let section = |theta: f64| {
        let half_width = 2.0 * theta.cos();
        let area_dz = (disc_overlap(5.0 + half_width, 5.5, distance)
            - disc_overlap(5.0 - half_width, 5.5, distance))
            * half_width;
        (area_dz, (-0.5 + 2.0 * theta.sin()) * area_dz)
    };
    let step = (hi - lo) / panels as f64;
    let ends = (section(lo), section(hi));
    let mut integral = (ends.0.0 + ends.1.0, ends.0.1 + ends.1.1);
    for i in 1..panels {
        let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
        let value = section(lo + i as f64 * step);
        integral.0 += weight * value.0;
        integral.1 += weight * value.1;
    }
    let full_volume = 40.0 * PI * PI;
    (
        full_volume - integral.0 * step / 3.0,
        -0.5 * full_volume - integral.1 * step / 3.0,
    )
}

fn independent_cut_volume(panels: usize) -> f64 {
    independent_cut_integrals(panels).0
}

fn placement(scale: f64, placed: bool) -> Mat4 {
    if placed {
        Mat4::translation(10.0 * scale, -7.0 * scale, 3.0 * scale)
            * Mat4::rotation_z(0.37)
            * Mat4::rotation_x(0.41)
    } else {
        Mat4::identity()
    }
}

fn retained_cut(topo: &mut Topology, scale: f64, placed: bool) -> SolidId {
    let torus = make_torus(topo, 5.0, 2.0, 16).unwrap();
    let cylinder = make_cylinder(topo, 5.5, 7.5).unwrap();
    transform_solid(topo, torus, &Mat4::translation(3.0, 1.5, -0.5)).unwrap();
    let operands = remus_io::arena_io::serialize_solids(topo, &[torus, cylinder]).unwrap();
    let result = boolean_with_context(
        topo,
        BooleanOp::Cut,
        torus,
        cylinder,
        &OperationContext::new().with_fallback(FallbackPolicy::ExactOnly),
    )
    .unwrap();
    assert_eq!(result.quality, BooleanQuality::Exact);
    // Qualify measurement under similarity transforms of the retained exact
    // body. Direct booleans built at 1e-3/1e3 scales already refuse on the
    // frozen source; broadening that independent GFA family is outside this fix.
    if scale.to_bits() != 1.0_f64.to_bits() || placed {
        let matrix = placement(scale, placed) * Mat4::scale(scale, scale, scale);
        transform_solid(topo, result.solid, &matrix).unwrap();
    }
    assert_eq!(
        remus_io::arena_io::serialize_solids(topo, &[torus, cylinder]).unwrap(),
        operands
    );
    let validation = remus_operations::validate::validate_solid(topo, result.solid).unwrap();
    assert!(validation.is_valid(), "{validation:?}");
    let mut carriers = [0; 3];
    for face in remus_topology::explorer::solid_faces(topo, result.solid).unwrap() {
        match topo.face(face).unwrap().surface() {
            FaceSurface::Plane { .. } => carriers[0] += 1,
            FaceSurface::Cylinder(_) => carriers[1] += 1,
            FaceSurface::Torus(_) => carriers[2] += 1,
            other => panic!("unexpected retained carrier: {other:?}"),
        }
    }
    assert_eq!(carriers, [1, 2, 1]);
    result.solid
}

#[test]
fn independent_annulus_disc_sections_converge() {
    let fine = independent_cut_volume(2048);
    assert!((fine - 336.286_642_360_514_2).abs() < 1e-10);
    assert!((independent_cut_volume(512) - fine).abs() < 1e-8);
    assert!((independent_cut_volume(1024) - fine).abs() < 1e-9);
}

#[test]
fn retained_torus_cylinder_mass_removes_its_periodic_pocket() {
    let mut topo = Topology::new();
    let solid = retained_cut(&mut topo, 1.0, false);
    let expected = independent_cut_volume(2048);
    let measured = mass_properties(&topo, solid).unwrap().mass;
    assert!(
        (measured - expected).abs() < expected * 1e-9,
        "periodic torus pocket: mass={measured}, independent volume={expected}"
    );
    // More Gauss points cannot recover an omitted hole. Every order must now
    // integrate the resolved pocket, with unchanged trim chording as residual.
    for gauss_order in [3, 5, 12, 20] {
        let options = remus_check::properties::PropertiesOptions {
            gauss_order,
            ..Default::default()
        };
        let value = mass_properties_with_options(&topo, solid, &options)
            .unwrap()
            .mass;
        assert!(
            (value - expected).abs() < expected * 1e-9,
            "order={gauss_order}, mass={value}"
        );
    }
}

#[test]
fn periodic_pocket_properties_survive_placement_and_scale() {
    let (volume, first_z) = independent_cut_integrals(2048);
    for scale in [1.0, 0.001, 1000.0] {
        for placed in [false, true] {
            let mut topo = Topology::new();
            let solid = retained_cut(&mut topo, scale, placed);
            let before = remus_io::arena_io::serialize_solids(&topo, &[solid]).unwrap();
            let measured = mass_properties(&topo, solid).unwrap();
            assert!(
                (measured.mass / scale.powi(3) - volume).abs() < volume * 1e-9,
                "scale={scale}, placed={placed}, mass={}",
                measured.mass
            );
            let center = placement(scale, placed)
                .inverse()
                .unwrap()
                .mul_point(measured.center);
            assert!((center.z() / scale - first_z / volume).abs() < 1e-8);

            let mut points = Vec::new();
            let mut expected = Vec::new();
            for x in [-3.7_f64, -0.7, 2.3, 5.3, 8.3, 10.3] {
                for y in [-4.7_f64, -1.7, 1.3, 4.3, 7.3] {
                    for z in [-2.3_f64, -1.1, 0.3, 1.1, 2.3] {
                        let in_torus =
                            ((x - 3.0).hypot(y - 1.5) - 5.0).powi(2) + (z + 0.5).powi(2) < 4.0;
                        let in_cutter = x * x + y * y < 5.5_f64.powi(2) && z > 0.0 && z < 7.5;
                        points.push(placement(scale, placed).mul_point(Point3::new(
                            x * scale,
                            y * scale,
                            z * scale,
                        )));
                        expected.push(if in_torus && !in_cutter {
                            PointClassification::Inside
                        } else {
                            PointClassification::Outside
                        });
                    }
                }
            }
            assert_eq!(
                classify_points(&topo, solid, &points, 0.1, 1e-7).unwrap(),
                expected
            );
            assert_eq!(
                remus_io::arena_io::serialize_solids(&topo, &[solid]).unwrap(),
                before
            );
        }
    }
}

#[test]
fn cyclic_torus_seam_starts_preserve_the_pocket_measurement() {
    let mut topo = Topology::new();
    let solid = retained_cut(&mut topo, 1.0, false);
    let expected = independent_cut_volume(2048);
    check_seam_starts(&mut topo, solid, expected, expected * 1e-9, 0..16);
}

fn check_seam_starts(
    topo: &mut Topology,
    solid: SolidId,
    expected: f64,
    tolerance: f64,
    starts: impl Iterator<Item = usize>,
) {
    let shell = topo
        .shell(topo.solid(solid).unwrap().outer_shell())
        .unwrap()
        .clone();
    let face_id = shell
        .faces()
        .iter()
        .copied()
        .find(|&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Torus(_)))
        .unwrap();
    let face = topo.face(face_id).unwrap().clone();
    let uses = topo.wire(face.outer_wire()).unwrap().edges().to_vec();
    assert_eq!(uses.len(), 16);
    for start in starts {
        let mut rotated = uses.clone();
        rotated.rotate_left(start);
        let outer = topo.add_wire(Wire::new(rotated, true).unwrap());
        // Construct new valid wire/face authority, rather than altering an
        // existing wire behind its stored coedges or persistent references.
        let mut shifted = Face::new(outer, face.inner_wires().to_vec(), face.surface().clone());
        shifted.set_reversed(face.is_reversed());
        let shifted = topo.add_face(shifted);
        let faces = shell
            .faces()
            .iter()
            .map(|&f| if f == face_id { shifted } else { f })
            .collect();
        let new_shell = topo.add_shell(Shell::new(faces).unwrap());
        let variant = topo.add_solid(Solid::new(new_shell, vec![]));
        assert!(
            remus_operations::validate::validate_solid(topo, variant)
                .unwrap()
                .is_valid()
        );
        let measured = mass_properties(topo, variant).unwrap().mass;
        assert!(
            (measured - expected).abs() < tolerance,
            "start={start}, mass={measured}"
        );
    }
}

#[test]
fn cylinder_and_sphere_closed_forms_remain_unchanged() {
    let mut topo = Topology::new();
    let cylinder = make_cylinder(&mut topo, 5.5, 7.5).unwrap();
    let sphere = make_sphere(&mut topo, 2.0, 16).unwrap();
    for (solid, volume) in [
        (cylinder, PI * 5.5_f64.powi(2) * 7.5),
        (sphere, 4.0 * PI * 8.0 / 3.0),
    ] {
        let measured = mass_properties(&topo, solid).unwrap().mass;
        assert!((measured - volume).abs() < volume * 1e-10);
    }
}

fn horn(topo: &mut Topology) -> SolidId {
    use remus_math::vec::Vec3;
    use remus_topology::{builder::make_circle_edge, wire::OrientedEdge};

    let normal = Vec3::new(0., -1., 0.);
    let c = make_circle_edge(topo, Point3::new(4., 0., 0.), normal, 4., 1e-7).unwrap();
    let w = topo.add_wire(Wire::new(vec![OrientedEdge::new(c, true)], true).unwrap());
    let f = topo.add_face(Face::new(w, vec![], FaceSurface::Plane { normal, d: 0. }));
    remus_operations::revolve::revolve(
        topo,
        f,
        Point3::new(0., 0., 0.),
        Vec3::new(0., 0., 1.),
        2. * PI,
    )
    .unwrap()
}

const TILT: f64 = 0.31;

fn in_horn(x: f64, y: f64, z: f64) -> bool {
    (x.hypot(y) - 4.).powi(2) + z * z < 16.
}

// Integrate chords along the drill axis over its unit disc. The mid-plane
// lies inside the tube, the ends outside. Throughout the possible overlap
// x > 0, and each ruling crosses the tube once on either side of the disc.
fn horn_overlap(n: u32) -> (f64, remus_math::vec::Vec3) {
    use remus_math::vec::Vec3;
    let (s, c) = TILT.sin_cos();
    let chord = |x: f64, y: f64| {
        let end = |mut outside: f64| {
            let mut inside = 0.;
            for _ in 0..48 {
                let t = f64::midpoint(inside, outside);
                if in_horn(4. + c * x + s * t, 1. + y, c * t - s * x) {
                    inside = t;
                } else {
                    outside = t;
                }
            }
            inside
        };
        let (bottom, top) = (end(-8.), end(8.));
        let mid = f64::midpoint(bottom, top);
        (
            top - bottom,
            Vec3::new(4. + c * x + s * mid, 1. + y, c * mid - s * x),
        )
    };
    // Simpson in radius, periodic trapezoids in azimuth.
    let step = 1. / f64::from(n);
    let mut volume = 0.;
    let mut moment = Vec3::new(0., 0., 0.);
    for i in 1..=n {
        let r = step * f64::from(i);
        let weight = if i == n {
            1.
        } else if i.is_multiple_of(2) {
            2.
        } else {
            4.
        };
        for j in 0..n {
            let (a, b) = (2. * PI * step * f64::from(j)).sin_cos();
            let (length, center) = chord(r * a, r * b);
            let dv = weight * r * length;
            volume += dv;
            moment += center * dv;
        }
    }
    let scale = 2. * PI * step * step / 3.;
    (volume * scale, moment * scale)
}

#[test]
fn paired_horn_seams_keep_both_drill_pockets() {
    use remus_math::vec::Vec3;
    let (common, common_moment) = horn_overlap(64);
    let (coarse, coarse_moment) = horn_overlap(32);
    assert!((common - coarse).abs() < 1e-8);
    assert!((common_moment - coarse_moment).length() < 1e-6);
    let whole = 2. * PI * PI * 4_f64.powi(3);
    let drill = 16. * PI;
    let (s, c) = TILT.sin_cos();
    for (index, pose) in [
        Mat4::identity(),
        Mat4::translation(7., -9., 3.) * Mat4::rotation_x(0.37) * Mat4::rotation_z(0.56),
    ]
    .into_iter()
    .enumerate()
    {
        let mut topo = Topology::new();
        let a = horn(&mut topo);
        let b = make_cylinder(&mut topo, 1., 16.).unwrap();
        transform_solid(&mut topo, a, &pose).unwrap();
        transform_solid(
            &mut topo,
            b,
            &(pose
                * Mat4::translation(4., 1., 0.)
                * Mat4::rotation_y(TILT)
                * Mat4::translation(0., 0., -8.)),
        )
        .unwrap();
        for (left, right) in [(a, b), (b, a)] {
            for (op, volume) in [
                (BooleanOp::Fuse, whole + drill - common),
                (BooleanOp::Intersect, common),
                (
                    BooleanOp::Cut,
                    if left == a { whole } else { drill } - common,
                ),
            ] {
                let result = boolean_with_context(
                    &mut topo,
                    op,
                    left,
                    right,
                    &OperationContext::new().with_fallback(FallbackPolicy::ExactOnly),
                )
                .unwrap();
                assert_eq!(result.quality, BooleanQuality::Exact);
                let mut points = Vec::new();
                let mut expected = Vec::new();
                for x in [-3., 0.1, 2.1, 3.9, 5.5, 7.8] {
                    for y in [-1.5, 0.6, 1.3, 2.2] {
                        for z in [-5.1, -3.6, 0.2, 3.6, 5.1] {
                            let torus = in_horn(x, y, z);
                            let cylinder = (c * (x - 4.) - s * z).hypot(y - 1.) < 1.
                                && (s * (x - 4.) + c * z).abs() < 8.;
                            let inside = match op {
                                BooleanOp::Fuse => torus || cylinder,
                                BooleanOp::Intersect => torus && cylinder,
                                BooleanOp::Cut if left == a => torus && !cylinder,
                                BooleanOp::Cut => cylinder && !torus,
                            };
                            points.push(pose.mul_point(Point3::new(x, y, z)));
                            expected.push(if inside {
                                PointClassification::Inside
                            } else {
                                PointClassification::Outside
                            });
                        }
                    }
                }
                let got = classify_points(&topo, result.solid, &points, 0.1, 1e-7).unwrap();
                for ((p, g), e) in points.iter().zip(got).zip(expected) {
                    assert_eq!(g, e, "{op:?} {left:?} {p:?}");
                }
                if index == 0 && op == BooleanOp::Fuse && left == a {
                    check_seam_starts(&mut topo, result.solid, volume, 1e-4, [1, 6].into_iter());
                    check_invalid_holes_refused(&mut topo, result.solid, a, b);
                }
                let props = mass_properties(&topo, result.solid).unwrap();
                let mass = props.mass;
                let drill_moment = Vec3::new(4., 1., 0.) * drill;
                // The complete torus has zero first moment in this frame.
                let moment = match op {
                    BooleanOp::Intersect => common_moment,
                    BooleanOp::Fuse => drill_moment - common_moment,
                    BooleanOp::Cut if left == a => -common_moment,
                    BooleanOp::Cut => drill_moment - common_moment,
                };
                let centroid = pose.mul_point(Point3::new(0., 0., 0.) + moment * volume.recip());
                let origin = Point3::new(0., 0., 0.);
                let residual =
                    ((props.center - origin) * mass - (centroid - origin) * volume).length();
                assert!(
                    residual < 1e-3,
                    "{op:?} {left:?} first moment error {residual}"
                );
                assert!(
                    (mass - volume).abs() < 1e-4,
                    "{op:?} {left:?}: {mass} vs {volume}"
                );
            }
        }
    }
}

// Replace the pockets by a single turn around the axis. This cannot
// bound a pocket, and dropping it would silently measure a whole torus.
fn check_invalid_holes_refused(topo: &mut Topology, solid: SolidId, a: SolidId, b: SolidId) {
    use remus_check::properties::face_integrator::integrate_face;
    use remus_topology::{builder::make_circle_edge, wire::OrientedEdge};
    let face = remus_topology::explorer::solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .map(|id| topo.face(id).unwrap())
        .find(|face| matches!(face.surface(), FaceSurface::Torus(_)))
        .unwrap()
        .clone();
    // Revolve a second copy of a drilled pocket a small angle around
    // the horn axis. Each loop closes by itself but the two loops cross.
    let other = boolean_with_context(
        topo,
        BooleanOp::Fuse,
        a,
        b,
        &OperationContext::new().with_fallback(FallbackPolicy::ExactOnly),
    )
    .unwrap()
    .solid;
    transform_solid(topo, other, &Mat4::rotation_z(0.04)).unwrap();
    let shifted = remus_topology::explorer::solid_faces(topo, other)
        .unwrap()
        .into_iter()
        .map(|id| topo.face(id).unwrap())
        .find(|f| matches!(f.surface(), FaceSurface::Torus(_)))
        .unwrap();
    let crossed = Face::new(
        face.outer_wire(),
        vec![face.inner_wires()[0], shifted.inner_wires()[0]],
        face.surface().clone(),
    );
    let crossed = topo.add_face(crossed);
    assert!(matches!(
        remus_check::properties::face_integrator::integrate_face(topo, crossed, 8),
        Err(remus_check::CheckError::IntegrationFailed(_))
    ));
    // Move the other pair to the far side of the axis. Each half of
    // the torus now has two disjoint pockets. The removed area doubles.
    transform_solid(topo, other, &Mat4::rotation_z(PI - 0.04)).unwrap();
    let opposite = remus_topology::explorer::solid_faces(topo, other)
        .unwrap()
        .into_iter()
        .map(|id| topo.face(id).unwrap())
        .find(|f| matches!(f.surface(), FaceSurface::Torus(_)))
        .unwrap();
    let mut both = face.inner_wires().to_vec();
    both.extend_from_slice(opposite.inner_wires());
    assert_eq!(both.len(), 4);
    let four = topo.add_face(Face::new(face.outer_wire(), both, face.surface().clone()));
    let two = topo.add_face(Face::new(
        face.outer_wire(),
        face.inner_wires().to_vec(),
        face.surface().clone(),
    ));
    let area = integrate_face(topo, four, 8).unwrap().area;
    let previous = integrate_face(topo, two, 8).unwrap().area;
    let full = 4. * PI * PI * 16.;
    assert!(area < previous && previous < full);
    assert!(
        (area - (2. * previous - full)).abs() < 1e-4,
        "{area} {previous}"
    );
    let FaceSurface::Torus(torus) = face.surface() else {
        unreachable!()
    };
    let edge = make_circle_edge(
        topo,
        torus.center(),
        torus.z_axis(),
        torus.major_radius() + torus.minor_radius(),
        1e-7,
    )
    .unwrap();
    let hole = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
    let invalid = topo.add_face(Face::new(
        face.outer_wire(),
        vec![hole],
        face.surface().clone(),
    ));
    assert!(matches!(
        remus_check::properties::face_integrator::integrate_face(topo, invalid, 8),
        Err(remus_check::CheckError::IntegrationFailed(_))
    ));
}
