//! Whole-wall exterior resizes of pipe tees: natively built tees whose branch
//! is larger than the run, resized to equal radii (the run grown or the
//! branch shrunk) from every patch of the resized wall, held to an
//! independent volume oracle, validation, a closed mesh, the bore and caps
//! left as they were and material probes (each of which today's
//! `resize_cylindrical_face` refuses); and the resizes it declines: every
//! exterior resize of both #2456 fixtures (their crossings need a carrier
//! edges do not store), a buried branch end the result would uncover,
//! unequal targets, bores, and tees with a feature inside them (a blind hole
//! in an end cap, a cavity).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, PI};

use remus_math::mat::Mat4;

use super::*;
use crate::boolean::{BooleanOp, boolean};
use crate::classify::{PointClassification, classify_point};
use crate::measure::solid_volume;
use crate::primitives::make_cylinder;
use crate::tessellate::{tessellate_solid, welded_mesh_quality};
use crate::transform::transform_solid;

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

/// The run spans `-RUN_HALF..RUN_HALF` along x, the branch `0..TOP` along z.
const RUN_HALF: f64 = 50.0;
const TOP: f64 = 50.0;

/// A cylinder of `radius` along x over `from..from + length`.
fn along_x(topo: &mut Topology, radius: f64, from: f64, length: f64) -> SolidId {
    let solid = make_cylinder(topo, radius, length).unwrap();
    let placement = Mat4::translation(from, 0.0, 0.0) * Mat4::rotation_y(FRAC_PI_2);
    transform_solid(topo, solid, &placement).unwrap();
    solid
}

/// A cylinder of `radius` along z over `from..to`, its seam facing +y.
fn along_z(topo: &mut Topology, radius: f64, from: f64, to: f64) -> SolidId {
    let solid = make_cylinder(topo, radius, to - from).unwrap();
    let placement = Mat4::translation(0.0, 0.0, from) * Mat4::rotation_z(FRAC_PI_2);
    transform_solid(topo, solid, &placement).unwrap();
    solid
}

/// The tee of exterior radii `outer` (run, branch) by booleans, less bores of
/// radii `bore` (run, branch) when given.
fn native_tee(topo: &mut Topology, outer: (f64, f64), bore: Option<(f64, f64)>) -> SolidId {
    let run = along_x(topo, outer.0, -RUN_HALF, 2.0 * RUN_HALF);
    let branch = along_z(topo, outer.1, 0.0, TOP);
    let body = boolean(topo, BooleanOp::Fuse, run, branch).unwrap();
    let Some(bore) = bore else {
        return body;
    };
    let run_bore = along_x(topo, bore.0, -RUN_HALF - 2.0, 2.0 * RUN_HALF + 4.0);
    let body = boolean(topo, BooleanOp::Cut, body, run_bore).unwrap();
    let branch_bore = along_z(topo, bore.1, 0.0, TOP + 2.0);
    boolean(topo, BooleanOp::Cut, body, branch_bore).unwrap()
}

/// The area of the disc of radius `big_r` within `|y| ≤ a`.
fn disc_within_strip(a: f64, big_r: f64) -> f64 {
    if a >= big_r {
        return PI * big_r * big_r;
    }
    2.0 * (a * (big_r * big_r - a * a).sqrt() + big_r * big_r * (a / big_r).asin())
}

/// The volume of `run ∪ branch` (the run over `|x| ≤ RUN_HALF` about x of
/// radius `run`, the branch over `0 ≤ z ≤ TOP` about z of radius `branch`),
/// sliced along z: the overlap is `∫₀^run A(√(run² − z²), branch) dz`, by
/// composite Simpson in `z = run sin θ`, split where the strip meets the
/// disc.
fn union_volume(run: f64, branch: f64) -> f64 {
    let integrand = |theta: f64| disc_within_strip(run * theta.cos(), branch) * run * theta.cos();
    let simpson = |from: f64, to: f64| {
        const PANELS: usize = 1 << 14;
        #[allow(clippy::cast_precision_loss)]
        let h = (to - from) / PANELS as f64;
        let mut sum = integrand(from) + integrand(to);
        for i in 1..PANELS {
            #[allow(clippy::cast_precision_loss)]
            let t = (i as f64).mul_add(h, from);
            sum += if i % 2 == 1 { 4.0 } else { 2.0 } * integrand(t);
        }
        sum * h / 3.0
    };
    let overlap = if run > branch {
        let kink = (branch / run).acos();
        simpson(0.0, kink) + simpson(kink, FRAC_PI_2)
    } else {
        simpson(0.0, FRAC_PI_2)
    };
    2.0 * RUN_HALF * PI * run * run + TOP * PI * branch * branch - overlap
}

/// The tee's volume: the exterior's union less the bore's.
fn tee_volume(outer: (f64, f64), bore: Option<(f64, f64)>) -> f64 {
    union_volume(outer.0, outer.1) - bore.map_or(0.0, |bore| union_volume(bore.0, bore.1))
}

/// Whether `p` is material of the tee, and its least distance to any
/// primitive's boundary.
fn material(outer: (f64, f64), bore: Option<(f64, f64)>, p: Point3) -> (bool, f64) {
    let (x, y, z) = (p.x(), p.y(), p.z());
    let (run_r, branch_r) = (y.hypot(z), x.hypot(y));
    let in_run = |r: f64| x.abs() <= RUN_HALF && run_r <= r;
    let in_branch = |r: f64| (0.0..=TOP).contains(&z) && branch_r <= r;
    let bore_air = bore.is_some_and(|bore| in_run(bore.0) || in_branch(bore.1));
    let inside = (in_run(outer.0) || in_branch(outer.1)) && !bore_air;
    let mut margins = vec![
        (run_r - outer.0).abs(),
        (branch_r - outer.1).abs(),
        (x.abs() - RUN_HALF).abs(),
        z.abs(),
        (z - TOP).abs(),
    ];
    if let Some(bore) = bore {
        margins.extend([(run_r - bore.0).abs(), (branch_r - bore.1).abs()]);
    }
    (inside, margins.into_iter().fold(f64::INFINITY, f64::min))
}

/// The cylindrical faces of `solid` of `radius` with an axis along `axis`.
fn cylinder_faces(topo: &Topology, solid: SolidId, radius: f64, axis: Vec3) -> Vec<FaceId> {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| match topo.face(face).unwrap().surface() {
            FaceSurface::Cylinder(cylinder) => {
                (cylinder.radius() - radius).abs() < 1e-9
                    && cylinder.axis().cross(axis).length() < 1e-9
            }
            _ => false,
        })
        .collect()
}

/// The surfaces of `solid`'s faces, in face order, as debug text.
fn surfaces(topo: &Topology, solid: SolidId) -> Vec<String> {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .map(|face| format!("{:?}", topo.face(face).unwrap().surface()))
        .collect()
}

/// The faces of `solid` on cylinders of `radius` along `axis`, each its
/// carrier and orientation as debug text, sorted.
fn wall_text(topo: &Topology, solid: SolidId, radius: f64, axis: Vec3) -> Vec<String> {
    let mut faces: Vec<String> = cylinder_faces(topo, solid, radius, axis)
        .into_iter()
        .map(|face| {
            let data = topo.face(face).unwrap();
            format!("{:?} {}", data.surface(), data.is_reversed())
        })
        .collect();
    faces.sort();
    faces
}

/// Hold `result`, the tee resized to `outer` with `bore`, to the bar: valid,
/// a closed mesh of one handle, the oracle's volume, exterior cylinders of
/// the new radius only and the bore's carriers unchanged, and the oracle's
/// material at probes clear of every boundary.
fn assert_tee(
    topo: &Topology,
    source: SolidId,
    result: SolidId,
    outer: (f64, f64),
    bore: Option<(f64, f64)>,
    label: &str,
) {
    let report = crate::validate::validate_solid(topo, result).unwrap();
    assert!(report.is_valid(), "{label}: invalid: {:?}", report.issues);
    let quality = welded_mesh_quality(&tessellate_solid(topo, result, 0.05).unwrap());
    assert_eq!(quality.boundary_edges, 0, "{label}: mesh open");
    assert_eq!(quality.non_manifold_edges, 0, "{label}: mesh non-manifold");
    let expected_euler = if bore.is_some() { -2 } else { 2 };
    assert_eq!(
        quality.euler_characteristic, expected_euler,
        "{label}: mesh Euler characteristic"
    );

    let volume = solid_volume(topo, result, 0.01).unwrap();
    let oracle = tee_volume(outer, bore);
    assert!(
        (volume - oracle).abs() <= 1e-6 * oracle,
        "{label}: volume {volume}, oracle {oracle}"
    );

    // The exterior is exact cylinders of the new radius, one per pipe, and
    // the bore's faces and carriers are the source's.
    assert_eq!(cylinder_faces(topo, result, outer.0, X).len(), 1, "{label}");
    assert_eq!(cylinder_faces(topo, result, outer.1, Z).len(), 1, "{label}");
    if let Some(bore) = bore {
        for (radius, axis) in [(bore.0, X), (bore.1, Z)] {
            assert_eq!(
                wall_text(topo, result, radius, axis),
                wall_text(topo, source, radius, axis),
                "{label}: the bore is kept"
            );
        }
    }

    // Material at a lattice of probes clear of every boundary.
    let mut probed = 0;
    for i in -6..=6 {
        for j in -6..=6 {
            for k in -4..=12 {
                let p = Point3::new(f64::from(i) * 4.7, f64::from(j) * 2.9, f64::from(k) * 3.1);
                let (inside, margin) = material(outer, bore, p);
                if margin < 0.3 {
                    continue;
                }
                let class = classify_point(topo, result, p, 0.01, 1e-7).unwrap();
                let expected = if inside {
                    PointClassification::Inside
                } else {
                    PointClassification::Outside
                };
                assert_eq!(class, expected, "{label}: material at {p:?}");
                probed += 1;
            }
        }
    }
    assert!(probed > 500, "{label}: {probed} probes");
}

#[test]
fn branch_larger_tees_resize_to_equal_radii() {
    // (label, source exterior (run, branch), bore (run, branch), resized
    // pipe, new radius)
    for (label, outer, bore, pipe, radius) in [
        ("solid run grown", (12.0, 15.0), None, X, 15.0),
        ("solid branch shrunk", (12.0, 15.0), None, Z, 12.0),
        ("bored run grown", (12.0, 15.0), Some((9.0, 9.0)), X, 15.0),
        (
            "bored branch shrunk",
            (12.0, 15.0),
            Some((9.0, 9.0)),
            Z,
            12.0,
        ),
        (
            "larger bore branch",
            (12.0, 15.0),
            Some((8.0, 10.0)),
            Z,
            12.0,
        ),
        ("larger bore run", (12.0, 15.0), Some((10.0, 8.0)), X, 15.0),
    ] {
        let mut topo = Topology::new();
        let source = native_tee(&mut topo, outer, bore);
        let source_surfaces = surfaces(&topo, source);
        let old = if pipe == X { outer.0 } else { outer.1 };
        let target = if pipe == X {
            (radius, outer.1)
        } else {
            (outer.0, radius)
        };
        let patches = cylinder_faces(&topo, source, old, pipe);
        assert!(!patches.is_empty(), "{label}: patches");
        for &patch in &patches {
            let case = format!("{label} face {}", patch.index());
            let before = topo.clone();
            let mut scratch = topo.clone();
            assert!(
                crate::push_pull::resize_cylindrical_face(&mut scratch, source, patch, radius)
                    .is_err(),
                "{case}: the shipped resize refuses it"
            );
            let result = remus_topology::transaction::run_transacted(&mut topo, |topo| {
                resize_tee_exterior(topo, source, patch, radius)
            })
            .unwrap_or_else(|error| panic!("{case}: {error}"))
            .unwrap_or_else(|| panic!("{case}: declined"));
            assert_ne!(result, source, "{case}");
            assert_eq!(
                surfaces(&topo, source),
                source_surfaces,
                "{case}: source kept"
            );
            assert_eq!(
                solid_faces(&topo, source).unwrap(),
                solid_faces(&before, source).unwrap(),
                "{case}: source handles kept"
            );
            assert_tee(&topo, source, result, target, bore, &case);
            topo = before;
        }
    }
}

/// The two #2456 fixtures.
const FIXTURES: [(&str, &str); 2] = [
    (
        "remus export",
        include_str!("../../../../io/tests/data/pipe-tee.step"),
    ),
    (
        "independent",
        include_str!("../../../../io/tests/data/pipe-tee-independent.step"),
    ),
];

#[test]
fn unequal_crossings_are_declined() {
    // Every exterior resize of both fixtures crosses unequal radii: the
    // quartic their walls meet in has no stored edge carrier, so the resize
    // is declined.
    for (label, text) in FIXTURES {
        let mut topo = Topology::new();
        let read = remus_io::step::read_step_structure(text, &mut topo).unwrap();
        let solid = read.solids[0];
        for axis in [X, Z] {
            for face in cylinder_faces(&topo, solid, 15.0, axis) {
                for diameter in [28.0, 31.0, 40.0, 50.0] {
                    let mut scratch = topo.clone();
                    assert!(
                        resize_tee_exterior(&mut scratch, solid, face, diameter / 2.0)
                            .unwrap()
                            .is_none(),
                        "{label} face {} to {diameter}",
                        face.index()
                    );
                }
            }
        }
    }

    // A branch-larger tee resized to other unequal radii.
    let mut topo = Topology::new();
    let solid = native_tee(&mut topo, (12.0, 15.0), Some((9.0, 9.0)));
    for (axis, old, radius) in [
        (X, 12.0, 13.0),
        (X, 12.0, 18.0),
        (Z, 15.0, 13.0),
        (Z, 15.0, 10.0),
    ] {
        for face in cylinder_faces(&topo, solid, old, axis) {
            let mut scratch = topo.clone();
            assert!(
                resize_tee_exterior(&mut scratch, solid, face, radius)
                    .unwrap()
                    .is_none(),
                "{radius}"
            );
        }
    }
}

#[test]
fn ambiguous_feet_bores_and_foreign_faces_are_left_alone() {
    // A larger run hides the branch's end anywhere it covers it: equal radii
    // would uncover it, so neither the run shrunk nor the branch grown to
    // match is taken.
    let mut topo = Topology::new();
    let solid = native_tee(&mut topo, (20.0, 15.0), Some((9.0, 9.0)));
    for (axis, old, radius) in [(X, 20.0, 15.0), (Z, 15.0, 20.0)] {
        for face in cylinder_faces(&topo, solid, old, axis) {
            let mut scratch = topo.clone();
            assert!(
                resize_tee_exterior(&mut scratch, solid, face, radius)
                    .unwrap()
                    .is_none(),
                "buried foot, {radius}"
            );
        }
    }

    // A bore is no exterior.
    let mut topo = Topology::new();
    let solid = native_tee(&mut topo, (15.0, 15.0), Some((9.0, 11.0)));
    for face in cylinder_faces(&topo, solid, 9.0, X) {
        let mut scratch = topo.clone();
        assert!(
            resize_tee_exterior(&mut scratch, solid, face, 11.0)
                .unwrap()
                .is_none(),
            "bore"
        );
    }

    // A feature inside that is not the bore: a blind hole drilled into the
    // run's end cap (its rim a hole of the cap, well within the new wall).
    let mut topo = Topology::new();
    let tee = native_tee(&mut topo, (12.0, 15.0), None);
    let drill = along_x(&mut topo, 2.0, RUN_HALF - 5.0, 10.0);
    let solid = boolean(&mut topo, BooleanOp::Cut, tee, drill).unwrap();
    for face in cylinder_faces(&topo, solid, 12.0, X) {
        let mut scratch = topo.clone();
        assert!(
            resize_tee_exterior(&mut scratch, solid, face, 15.0)
                .unwrap()
                .is_none(),
            "blind hole"
        );
    }

    // A sphere's cavity in the run.
    let mut topo = Topology::new();
    let tee = native_tee(&mut topo, (12.0, 15.0), None);
    let ball = crate::primitives::make_sphere(&mut topo, 2.0, 16).unwrap();
    transform_solid(&mut topo, ball, &Mat4::translation(-30.0, 0.0, 0.0)).unwrap();
    let solid = boolean(&mut topo, BooleanOp::Cut, tee, ball).unwrap();
    for face in cylinder_faces(&topo, solid, 12.0, X) {
        let mut scratch = topo.clone();
        assert!(
            resize_tee_exterior(&mut scratch, solid, face, 15.0)
                .unwrap()
                .is_none(),
            "cavity"
        );
    }
}

#[test]
fn branch_in_run_matches_the_slices() {
    // The module's overlap against the test's independent slicing.
    for (run, branch) in [
        (12.0, 15.0),
        (15.0, 12.0),
        (15.0, 15.0),
        (20.0, 3.0),
        (3.0, 20.0),
    ] {
        let module = exterior_volume((run, branch), 2.0 * RUN_HALF, TOP);
        let slices = union_volume(run, branch);
        assert!(
            (module - slices).abs() <= 1e-9 * slices,
            "{run} {branch}: {module} vs {slices}"
        );
    }
}
