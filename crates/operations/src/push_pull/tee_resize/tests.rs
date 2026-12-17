//! Whole-wall exterior resizes of native pipe tees and every exterior
//! patch of the two #2456 fixtures. Exercise the checked private edit,
//! exact trim geometry and independent material and volume oracles.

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

/// [`native_tee`] with the run turned onto x by an exact quarter turn (a
/// permutation, not a rounded cosine), so the two stored axes are exactly
/// square and meet exactly.
fn square_tee(topo: &mut Topology, outer: (f64, f64), bore: Option<(f64, f64)>) -> SolidId {
    let along_x = |topo: &mut Topology, radius: f64, from: f64, length: f64| {
        let solid = make_cylinder(topo, radius, length).unwrap();
        let quarter = Mat4([
            [0.0, 0.0, 1.0, from],
            [0.0, 1.0, 0.0, 0.0],
            [-1.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 1.0],
        ]);
        transform_solid(topo, solid, &quarter).unwrap();
        solid
    };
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
        let source = square_tee(&mut topo, outer, bore);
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
            let result =
                crate::push_pull::resize_cylindrical_face(&mut topo, source, patch, radius)
                    .unwrap_or_else(|error| panic!("{case}: {error}"));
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
fn almost_perpendicular_native_axes_are_not_squared_for_quartics() {
    // The native setup uses a trigonometric quarter turn, whose cosine
    // is nonzero. Recognition within tolerance cannot certify a quartic,
    // nor the ellipses of equal radii.
    let mut topo = Topology::new();
    let solid = native_tee(&mut topo, (12.0, 15.0), Some((9.0, 9.0)));
    for (axis, old, radius) in [
        (X, 12.0, 13.0),
        (X, 12.0, 18.0),
        (Z, 15.0, 13.0),
        (Z, 15.0, 10.0),
        (X, 12.0, 15.0),
        (Z, 15.0, 12.0),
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

/// Check handles, not just coincident endpoints, and check the actual
/// spatial trim on each incident support independently of the section API.
fn check_boundary(topo: &Topology, solid: SolidId, (run, branch): (f64, f64)) {
    let mut uses = BTreeMap::<EdgeId, Vec<bool>>::new();
    let mut sides = [0.0; 2];
    for face in solid_faces(topo, solid).unwrap() {
        let data = topo.face(face).unwrap();
        let bore =
            matches!(data.surface(),FaceSurface::Cylinder(c) if (c.radius()-12.).abs()<1e-10);
        for wire in std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied()) {
            let edges = topo.wire(wire).unwrap().edges();
            for (usage, next) in edges.iter().zip(edges.iter().cycle().skip(1)) {
                let edge = topo.edge(usage.edge()).unwrap();
                assert_eq!(
                    usage.oriented_end(edge),
                    next.oriented_start(topo.edge(next.edge()).unwrap())
                );
                uses.entry(usage.edge())
                    .or_default()
                    .push(usage.is_forward() != data.is_reversed());
                if bore
                    || (matches!(data.surface(), FaceSurface::Plane { .. })
                        && wire != data.outer_wire())
                {
                    continue;
                }
                let start = topo.vertex(edge.start()).unwrap().point();
                let end = topo.vertex(edge.end()).unwrap().point();
                let (a, b) = edge.strict_domain().unwrap();
                assert_eq!(edge.trim(), Some((a, b)));
                let at = |t| edge.curve().evaluate_with_endpoints(t, start, end);
                assert!((at(a) - start).length() < 1e-10 && (at(b) - end).length() < 1e-10);
                if let EdgeCurve::PerpendicularCylinderSection(curve) = edge.curve() {
                    let side = curve.data().side.sign();
                    sides[usize::from(side < 0.)] += b - a;
                    let mid = at((a + b) * 0.5);
                    let along = if run > branch {
                        mid.z()
                    } else {
                        mid.x() * curve.data().small_axis.x()
                    };
                    assert!(side * along > 0.);
                }
                for i in 0..=32 {
                    let p = at(a + (b - a) * f64::from(i) / 32.);
                    let residual = match data.surface() {
                        FaceSurface::Plane { normal, d } => {
                            normal.dot(p - Point3::new(0., 0., 0.)) - d
                        }
                        FaceSurface::Cylinder(c) if c.axis().x().abs() > 0.99 => {
                            p.y().hypot(p.z()) - run
                        }
                        FaceSurface::Cylinder(_) => p.x().hypot(p.y()) - branch,
                        _ => panic!("foreign support"),
                    };
                    assert!(residual.abs() < 1e-10);
                    if matches!(edge.curve(), EdgeCurve::PerpendicularCylinderSection(_)) {
                        assert!(p.z() >= -1e-10);
                    }
                }
            }
        }
    }
    for (edge, directions) in uses {
        assert_eq!(directions.len(), 2, "{edge:?}");
        assert_ne!(directions[0], directions[1], "{edge:?}");
    }
    // Both incident cylinders use the same edge, hence twice the angle.
    let expected = if run > branch {
        [2. * TAU, 0.]
    } else {
        [TAU, TAU]
    };
    for (angle, want) in sides.into_iter().zip(expected) {
        assert!((angle - want).abs() < 1e-10);
    }
}

/// Flux of position through a cylindrical wall about the origin.
/// With axial coordinate v and azimuth u, Green's theorem gives
/// integral r² du dv = -integral v (p × dp)·axis over its oriented wires.
/// This reads the actual result, independently of the tee overlap formula
/// and of the production measurement and UV paths.
fn wall_flux(topo: &Topology, wall: FaceId) -> f64 {
    let data = topo.face(wall).unwrap();
    let FaceSurface::Cylinder(cylinder) = data.surface() else {
        panic!("missing cylinder")
    };
    assert!(!data.is_reversed());
    let axis = cylinder.axis();
    let mut flux = 0.0;
    for wire in std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied()) {
        let mut integral = 0.0;
        for usage in topo.wire(wire).unwrap().edges() {
            let edge = topo.edge(usage.edge()).unwrap();
            let (a, b) = edge.strict_domain().unwrap();
            let sign = if usage.is_forward() { 1.0 } else { -1.0 };
            // Lines are generators or foot chords at v varying and u fixed.
            if matches!(edge.curve(), EdgeCurve::Line) {
                continue;
            }
            let step = (b - a) / 16.0;
            for i in 0..16 {
                for q in gauss_legendre_points(20) {
                    let t = a + (f64::from(i) + (1.0 + q.x) * 0.5) * step;
                    let (p, dp) = match edge.curve() {
                        EdgeCurve::Circle(c) => (c.evaluate(t), c.tangent(t) * c.radius()),
                        EdgeCurve::PerpendicularCylinderSection(c) => (c.evaluate(t), c.tangent(t)),
                        _ => panic!("unexpected wall edge"),
                    };
                    let offset = p - Point3::new(0., 0., 0.);
                    integral -=
                        sign * q.w * step * 0.5 * offset.dot(axis) * offset.cross(dp).dot(axis);
                }
            }
        }
        assert_eq!(integral > 0.0, wire == data.outer_wire(), "wrong winding");
        flux += integral;
    }
    flux
}

fn check_feet(topo: &Topology, built: &Construction, (run, branch): (f64, f64)) {
    assert_eq!(built.new_feet.len(), if branch > run { 2 } else { 0 });
    let mut sides = BTreeSet::new();
    for &foot in &built.new_feet {
        let data = topo.face(foot).unwrap();
        assert_eq!(data.effective_plane_normal(), Some(-Z));
        assert!(data.inner_wires().is_empty());
        let edges = topo.wire(data.outer_wire()).unwrap().edges();
        assert_eq!(edges.len(), 2);
        let chord = topo.edge(edges[0].edge()).unwrap();
        assert!(matches!(chord.curve(), EdgeCurve::Line));
        let start = topo.vertex(chord.start()).unwrap().point();
        assert!((start.y().abs() - run).abs() < 1e-10);
        assert!(sides.insert(start.y().is_sign_positive()));
        let arc = topo.edge(edges[1].edge()).unwrap();
        let EdgeCurve::Circle(circle) = arc.curve() else {
            panic!("foot rim")
        };
        let (a, b) = arc.strict_domain().unwrap();
        let mid = circle.evaluate((a + b) * 0.5);
        assert!((mid.y() - branch.copysign(start.y())).abs() < 1e-10);
        assert!(!edges[1].is_forward());
        let segment =
            branch * branch * (run / branch).acos() - run * (branch * branch - run * run).sqrt();
        let area = crate::measure::face_area(topo, foot, 0.01).unwrap();
        assert!(
            (area - segment).abs() < segment * 1e-8,
            "foot area {area} != {segment}"
        );
    }
}

fn check_material(topo: &Topology, result: SolidId, target: (f64, f64)) {
    let mut probes = Vec::new();
    for i in -5..=5 {
        for j in -5..=5 {
            for k in -5..=8 {
                probes.push(Point3::new(
                    f64::from(i) * 5.1,
                    f64::from(j) * 4.9,
                    f64::from(k) * 5.7,
                ));
            }
        }
    }
    if target.1 > target.0 {
        for sign in [-1., 1.] {
            for z in [-0.5, 0.5] {
                probes.push(Point3::new(0., sign * (target.0 + target.1) * 0.5, z));
            }
        }
    }
    probes.retain(|&p| material(target, Some((12., 12.)), p).1 > 0.2);
    let classes = crate::classify::classify_points(topo, result, &probes, 0.01, 1e-7).unwrap();
    assert_eq!(probes.len(), classes.len());
    for (p, class) in probes.into_iter().zip(classes) {
        let inside = material(target, Some((12., 12.)), p).0;
        assert_eq!(
            class,
            if inside {
                PointClassification::Inside
            } else {
                PointClassification::Outside
            },
            "{target:?} {p:?}"
        );
    }
}

#[test]
fn all_fixture_exterior_patches_construct_exact_sections() {
    for (label, text) in FIXTURES {
        let mut source = Topology::new();
        let solid = remus_io::step::read_step_structure(text, &mut source)
            .unwrap()
            .solids[0];
        let original = remus_io::arena_io::serialize_solid(&source, solid).unwrap();
        let faces = solid_faces(&source, solid).unwrap();
        let mut counts = [0; 2];
        for axis in [X, Z] {
            let patches = cylinder_faces(&source, solid, 15., axis);
            assert_eq!(patches.len(), if axis == X { 4 } else { 1 });
            for patch in patches {
                for radius in [14., 15.5, 20., 25.] {
                    let mut topo = source.clone();
                    let target = if axis == X {
                        (radius, 15.)
                    } else {
                        (15., radius)
                    };
                    let case = format!("{label}, {patch:?}, {target:?}");
                    let built = resize_tee_exterior_with_map(&mut topo, solid, patch, radius)
                        .unwrap()
                        .unwrap_or_else(|| panic!("{case}"));
                    counts[usize::from(target.1 > target.0)] += 1;
                    let result = built.solid;
                    assert_ne!(solid, result);
                    assert_eq!(
                        remus_io::arena_io::serialize_solid(&topo, solid).unwrap(),
                        original
                    );
                    assert_eq!(solid_faces(&topo, solid).unwrap(), faces);
                    assert!(built.old_feet.is_empty());
                    assert_eq!(built.face_map.len(), faces.len());
                    let mut walls = Vec::new();
                    for (dir, r) in [(X, target.0), (Z, target.1)] {
                        let rebuilt = cylinder_faces(&topo, result, r, dir);
                        assert_eq!(rebuilt.len(), 1);
                        for old in cylinder_faces(&source, solid, 15., dir) {
                            assert_eq!(built.face_map[&old], rebuilt[0]);
                        }
                        assert_eq!(
                            wall_text(&topo, result, 12., dir),
                            wall_text(&source, solid, 12., dir)
                        );
                        walls.push(rebuilt[0]);
                    }
                    for &old in &faces {
                        if let FaceSurface::Plane { .. } = source.face(old).unwrap().surface() {
                            let copy = topo.face(built.face_map[&old]).unwrap();
                            assert_eq!(
                                format!("{:?}", copy.surface()),
                                format!("{:?}", source.face(old).unwrap().surface())
                            );
                            assert_eq!(copy.inner_wires().len(), 1);
                        }
                    }
                    check_boundary(&topo, result, target);
                    check_feet(&topo, &built, target);
                    let caps = PI * (2. * RUN_HALF * target.0.powi(2) + TOP * target.1.powi(2));
                    let volume =
                        (caps + wall_flux(&topo, walls[0]) + wall_flux(&topo, walls[1])) / 3.;
                    let oracle = union_volume(target.0, target.1);
                    assert!(
                        (volume - oracle).abs() < 1e-9 * oracle,
                        "{case} {volume} != {oracle}"
                    );
                    assert!(
                        (built.volume_delta + union_volume(15., 15.) - oracle).abs()
                            < 1e-9 * oracle
                    );
                    assert!(
                        crate::validate::validate_solid(&topo, result)
                            .unwrap()
                            .is_valid()
                    );
                    check_material(&topo, result, target);
                    let expected = oracle - union_volume(12., 12.);
                    let measured = solid_volume(&topo, result, 0.01).unwrap();
                    assert!(
                        (measured - expected).abs() < 1e-6 * expected,
                        "{case} {measured} vs {expected}"
                    );
                    for deflection in [0.02, 0.005] {
                        let quality = welded_mesh_quality(
                            &tessellate_solid(&topo, result, deflection).unwrap(),
                        );
                        assert!(
                            quality.is_watertight(),
                            "{case} at {deflection}: {quality:?}"
                        );
                        assert_eq!(quality.euler_characteristic, -2, "{case}");
                    }
                }
            }
        }
        assert_eq!(counts, [13, 7]);
    }
}

#[test]
fn run_wall_must_clear_the_branch_bore_at_the_foot() {
    let mut topo = Topology::new();
    let solid = native_tee(&mut topo, (12., 15.), Some((8., 10.)));
    let patch = cylinder_faces(&topo, solid, 12., X)[0];
    let tee = pipe_tee(&topo, solid, patch).unwrap().unwrap();
    assert!(matches!(tee.foot, BranchFoot::Plane(_)));
    let tol = Tolerance::new();
    // Check eligibility separately so a refusal later in the construction
    // (e.g. a floating rotation missing exact perpendicularity) cannot mask it.
    let eligible = |r| {
        tee_faces(
            &topo,
            solid,
            &tee,
            (tee.run.cylinder.axis(), tee.branch_direction),
            (r, 15.),
            (12., 15.),
            tol,
        )
        .unwrap()
        .is_some()
    };
    assert!(eligible(11.));
    for radius in [9., 10., 10. + 0.5 * tol.linear] {
        assert!(!eligible(radius));
        let mut scratch = topo.clone();
        assert!(
            resize_tee_exterior(&mut scratch, solid, patch, radius)
                .unwrap()
                .is_none()
        );
    }
}

/// Each pipe's bore clears its own wall, and the branch's bore the run's
/// as well. A run bore wider than the new branch is still inside the run.
#[test]
fn bores_clear_their_own_walls_and_the_branch_bore_the_run() {
    let tol = Tolerance::new();
    // (exterior, bore, resized pipe, accepted radii, refused radii)
    let cases = [
        // The branch shrinks below the run's bore, but clears its own.
        (
            (12.0, 15.0),
            (10.0, 8.0),
            Z,
            vec![9.0, 8.5],
            vec![8.0, 8.0 + 0.5 * tol.linear, 7.0],
        ),
        // The run's bore bounds the run's wall alone.
        (
            (12.0, 15.0),
            (10.0, 8.0),
            X,
            vec![11.0, 10.5],
            vec![10.0, 10.0 + 0.5 * tol.linear],
        ),
        // The branch's bore still bounds the run at the exposed foot.
        (
            (12.0, 15.0),
            (8.0, 10.0),
            X,
            vec![11.0],
            vec![9.0, 10.0, 10.0 + 0.5 * tol.linear],
        ),
    ];
    for (outer, bore, pipe, accepted, refused) in cases {
        let mut topo = Topology::new();
        let source = square_tee(&mut topo, outer, Some(bore));
        let old = if pipe == X { outer.0 } else { outer.1 };
        let patches = cylinder_faces(&topo, source, old, pipe);
        assert!(!patches.is_empty());
        let tee = pipe_tee(&topo, source, patches[0]).unwrap().unwrap();
        assert!(matches!(tee.foot, BranchFoot::Plane(_)));
        let target = |radius: f64| {
            if pipe == X {
                (radius, outer.1)
            } else {
                (outer.0, radius)
            }
        };
        let eligible = |topo: &Topology, radius: f64| {
            let radii = target(radius);
            tee_faces(
                topo,
                source,
                &tee,
                (tee.run.cylinder.axis(), tee.branch_direction),
                radii,
                (outer.0.max(radii.0), outer.1.max(radii.1)),
                tol,
            )
            .unwrap()
            .is_some()
        };
        for &patch in &patches {
            for &radius in &accepted {
                let case = format!("{outer:?} {bore:?} face {} to {radius}", patch.index());
                assert!(eligible(&topo, radius), "{case}");
                let before = topo.clone();
                let result =
                    crate::push_pull::resize_cylindrical_face(&mut topo, source, patch, radius)
                        .unwrap_or_else(|error| panic!("{case}: {error}"));
                assert_tee(&topo, source, result, target(radius), Some(bore), &case);
                topo = before.clone();
                let (journaled, route) =
                    crate::journal_ops::resize_cylindrical_face_journaled_routed(
                        &mut topo, source, patch, radius,
                    )
                    .unwrap_or_else(|error| panic!("{case} journaled: {error}"));
                assert_eq!(route, crate::journal_ops::ResizeRoute::Local, "{case}");
                assert_tee(
                    &topo,
                    source,
                    journaled.solid,
                    target(radius),
                    Some(bore),
                    &case,
                );
                topo = before;
            }
            for &radius in &refused {
                let case = format!("{outer:?} {bore:?} face {} to {radius}", patch.index());
                assert!(!eligible(&topo, radius), "{case}");
                let slots = topo.allocated_slot_count();
                let journal = topo.journal().entries().to_vec();
                assert!(
                    resize_tee_exterior(&mut topo, source, patch, radius)
                        .unwrap()
                        .is_none(),
                    "{case}"
                );
                assert_eq!(topo.allocated_slot_count(), slots, "{case}");
                assert_eq!(topo.journal().entries(), journal, "{case}");
                let mut scratch = topo.clone();
                assert!(
                    crate::push_pull::resize_cylindrical_face(&mut scratch, source, patch, radius)
                        .is_err(),
                    "{case}"
                );
            }
        }
    }
}

#[test]
fn exposed_feet_can_move_but_a_buried_end_cannot_be_guessed() {
    let mut topo = Topology::new();
    let solid = remus_io::step::read_step_structure(FIXTURES[0].1, &mut topo)
        .unwrap()
        .solids[0];
    let branch = cylinder_faces(&topo, solid, 15., Z)[0];
    let exposed = resize_tee_exterior_with_map(&mut topo, solid, branch, 20.)
        .unwrap()
        .unwrap();
    check_feet(&topo, &exposed, (15., 20.));
    let patch = exposed.face_map[&branch];
    let again = resize_tee_exterior_with_map(&mut topo, exposed.solid, patch, 18.)
        .unwrap()
        .unwrap();
    assert_eq!(again.old_feet.len(), 2);
    check_feet(&topo, &again, (15., 18.));
    let buried = resize_tee_exterior_with_map(&mut topo, exposed.solid, patch, 14.)
        .unwrap()
        .unwrap();
    assert_eq!(buried.old_feet.len(), 2);
    assert!(buried.new_feet.is_empty());
    let patch = buried.face_map[&patch];
    let recognized = pipe_tee(&topo, buried.solid, patch).unwrap().unwrap();
    assert!(matches!(recognized.foot, BranchFoot::Buried));
    for radius in [14.5, 15., 16., 12., 0., f64::NAN, f64::INFINITY] {
        let slots = topo.allocated_slot_count();
        assert!(
            resize_tee_exterior(&mut topo, buried.solid, patch, radius)
                .unwrap()
                .is_none()
        );
        assert_eq!(topo.allocated_slot_count(), slots);
    }
    assert!(
        resize_tee_exterior(&mut topo, buried.solid, patch, 13.)
            .unwrap()
            .is_some()
    );
}

#[test]
fn near_equal_is_never_snapped_or_skew_recentered() {
    let mut topo = Topology::new();
    let solid = remus_io::step::read_step_structure(FIXTURES[1].1, &mut topo)
        .unwrap()
        .solids[0];
    let patch = cylinder_faces(&topo, solid, 15., Z)[0];
    for radius in [15.0_f64.next_up(), 15.0_f64.next_down(), 50.] {
        assert!(
            resize_tee_exterior(&mut topo, solid, patch, radius)
                .unwrap()
                .is_none()
        );
    }
    let origin = Point3::new(0., 0., 0.);
    let run = CylindricalSurface::with_ref_dir(origin, X, 15., -Z).unwrap();
    for (base, axis) in [
        (Point3::new(0., 1e-10, 0.), Z),
        (origin, Vec3::new(1e-13, 0., 1.)),
    ] {
        let branch = CylindricalSurface::with_ref_dir(base, axis, 16., X).unwrap();
        assert!(
            unequal_junction(&mut topo, &run, &branch)
                .unwrap()
                .is_none()
        );
    }
}

// Journal every entity of the import so references are real operation
// outputs and any missing history severs a reference.
mod journal {
    use super::*;
    use crate::journal_ops::{
        JournaledSolidOp, ResizeRoute, begin_scoped, resize_cylindrical_face_journaled_routed,
        solid_entity_keys,
    };
    use remus_topology::explorer::{face_edges, face_vertices};
    use remus_topology::journal::{
        EntityEvent, EntityKey, EntityKind, EntryPayload, EventDraft, EvolutionDraft, OpId,
    };
    use remus_topology::naming::{PersistentRef, Provenance, Resolution, resolve};

    type Keys = BTreeMap<EntityKey, PersistentRef>;

    fn outputs(topo: &Topology, solid: SolidId, op: OpId) -> Keys {
        let mut refs = Keys::new();
        for kind in [EntityKind::Face, EntityKind::Edge, EntityKind::Vertex] {
            for i in 0.. {
                let reference = PersistentRef::operation_output(op, kind, i);
                match resolve(topo, &reference) {
                    Resolution::Bound {
                        entity,
                        provenance: Provenance::Construction,
                    } => {
                        assert!(refs.insert(entity, reference).is_none());
                    }
                    Resolution::NoMatch { .. } => break,
                    other => panic!("{kind:?} output {i}: {other:?}"),
                }
            }
        }
        assert_eq!(
            refs.keys().copied().collect::<BTreeSet<_>>(),
            solid_entity_keys(topo, solid)
                .unwrap()
                .into_iter()
                .collect()
        );
        refs
    }

    fn anchor(topo: &mut Topology, solid: SolidId) -> Keys {
        let pending = begin_scoped(topo, "import", &[solid]).unwrap();
        let mut draft = EvolutionDraft::construction();
        for key in solid_entity_keys(topo, solid).unwrap() {
            draft.push(
                key,
                EventDraft::Generated {
                    sources: Vec::new(),
                },
            );
        }
        let op = topo.journal_record_evolution(pending, draft).unwrap();
        outputs(topo, solid, op)
    }

    fn image(topo: &Topology, refs: &Keys, from: EntityKey) -> EntityKey {
        let Resolution::Bound {
            entity,
            provenance: Provenance::Construction,
        } = resolve(topo, &refs[&from])
        else {
            panic!("no unique construction image of {from:?}");
        };
        entity
    }

    fn edit(topo: &mut Topology, solid: SolidId, face: FaceId, radius: f64) -> JournaledSolidOp {
        let before = remus_io::arena_io::serialize_solid(topo, solid).unwrap();
        let keys = solid_entity_keys(topo, solid).unwrap();
        let history = topo.journal().clone();
        let (result, route) =
            resize_cylindrical_face_journaled_routed(topo, solid, face, radius).unwrap();
        assert_eq!(route, ResizeRoute::Local);
        assert_eq!(topo.journal().len(), history.len() + 1);
        assert_eq!(
            &topo.journal().entries()[..history.len()],
            history.entries()
        );
        assert_eq!(topo.journal().entries().last().unwrap().op(), result.op);
        assert_eq!(solid_entity_keys(topo, solid).unwrap(), keys);
        // Arena documents include the lineage closure, including the
        // operation we just appended. Compare the entire source document
        // at the same journal revision, leaving the real journal intact.
        let mut at_source = topo.clone();
        at_source.load_journal(history);
        assert_eq!(
            remus_io::arena_io::serialize_solid(&at_source, solid).unwrap(),
            before
        );
        assert!(result.map.origin.is_exact());
        assert!(result.map.unresolved.is_empty());
        result
    }

    fn assert_carried(
        topo: &Topology,
        solid: SolidId,
        refs: &Keys,
        result: &JournaledSolidOp,
        tee: &PipeTee,
    ) {
        let faces = solid_faces(topo, result.solid).unwrap();
        for old in solid_faces(topo, solid).unwrap() {
            let target = image(topo, refs, EntityKey::face(old.index()));
            assert_eq!(result.map.modified[&old.index()], [target.index]);
            let new = *faces.iter().find(|f| f.index() == target.index).unwrap();
            if tee.run.faces.contains(&old) || tee.branch.faces.contains(&old) {
                let axis = if tee.run.faces.contains(&old) { X } else { Z };
                let radius = if axis == X { 15. } else { 20. };
                assert_eq!(cylinder_faces(topo, result.solid, radius, axis), [new]);
                continue;
            }
            let data = topo.face(old).unwrap();
            if matches!(data.surface(), FaceSurface::Plane { .. }) {
                let rims = wire_edges(topo, topo.face(new).unwrap().outer_wire()).unwrap();
                assert_eq!(rims.len(), 1);
                for edge in wire_edges(topo, data.outer_wire()).unwrap() {
                    assert_eq!(
                        image(topo, refs, EntityKey::edge(edge.index())),
                        EntityKey::edge(rims.first().unwrap().index())
                    );
                }
            } else {
                // All the bore edges and vertices stay on their copied faces.
                for edge in face_edges(topo, old).unwrap() {
                    let output = image(topo, refs, EntityKey::edge(edge.index()));
                    assert!(
                        face_edges(topo, new)
                            .unwrap()
                            .iter()
                            .any(|e| e.index() == output.index)
                    );
                }
                for vertex in face_vertices(topo, old).unwrap() {
                    let output = image(topo, refs, EntityKey::vertex(vertex.index()));
                    let copied = topo.vertex_id_from_index(output.index).unwrap();
                    assert_eq!(
                        topo.vertex(vertex).unwrap().point(),
                        topo.vertex(copied).unwrap().point()
                    );
                }
            }
        }
        for &edge in tee
            .run
            .seams
            .iter()
            .chain(&tee.branch.seams)
            .chain(tee.run.crossings.iter().map(|c| &c.edge))
        {
            assert_eq!(
                resolve(topo, &refs[&EntityKey::edge(edge.index())]),
                Resolution::Dangling {
                    deleted_at: result.op
                }
            );
        }
    }

    #[test]
    fn split_move_and_merge_both_feet() {
        for (_, text) in FIXTURES {
            let mut topo = Topology::new();
            let solid = remus_io::step::read_step_structure(text, &mut topo)
                .unwrap()
                .solids[0];
            let branch = cylinder_faces(&topo, solid, 15., Z)[0];
            let tee = pipe_tee(&topo, solid, branch).unwrap().unwrap();
            let refs = anchor(&mut topo, solid);
            let split = edit(&mut topo, solid, branch, 20.);
            let parts = outputs(&topo, split.solid, split.op);
            assert_carried(&topo, solid, &refs, &split, &tee);
            let wall = cylinder_faces(&topo, split.solid, 20., Z)[0];
            let exposed = pipe_tee(&topo, split.solid, wall).unwrap().unwrap();
            let BranchFoot::Plane(feet) = &exposed.foot else {
                panic!("no feet")
            };
            assert_eq!(feet.len(), 2);
            let mut retire = BTreeSet::new();
            let EntryPayload::Evolution { events, .. } =
                topo.journal().entries().last().unwrap().payload()
            else {
                panic!()
            };
            for foot in feet {
                assert!(split.map.generated[&branch.index()].contains(&foot.index()));
                retire.insert(EntityKey::face(foot.index()));
                for edge in face_edges(&topo, *foot).unwrap() {
                    retire.insert(EntityKey::edge(edge.index()));
                }
            }
            assert_eq!(retire.len(), 6);
            assert_eq!(exposed.run.crossings.len(), 4);
            for key in retire.iter().copied().chain(
                exposed
                    .run
                    .crossings
                    .iter()
                    .map(|c| EntityKey::edge(c.edge.index())),
            ) {
                let ordinal = topo.journal().ordinal_of(key).unwrap();
                let (_, event) = events.iter().find(|(id, _)| *id == ordinal).unwrap();
                let EntityEvent::Generated { sources } = event else {
                    panic!("{key:?}: {event:?}")
                };
                assert_eq!(sources.len(), tee.run.faces.len() + tee.branch.faces.len());
            }
            for &junction in &tee.junctions {
                let Resolution::BoundMany {
                    entities,
                    provenance: Provenance::Construction,
                } = resolve(&topo, &refs[&EntityKey::vertex(junction.index())])
                else {
                    panic!("not split")
                };
                let y = topo.vertex(junction).unwrap().point().y();
                assert_eq!(entities.len(), 2);
                assert!(feet.iter().any(|&foot| {
                    let vertices = face_vertices(&topo, foot).unwrap();
                    vertices.len() == 2
                        && vertices.iter().all(|v| {
                            entities.contains(&EntityKey::vertex(v.index()))
                                && (topo.vertex(*v).unwrap().point().y() - y).abs() < 1e-9
                        })
                }));
            }
            let moved = edit(&mut topo, split.solid, wall, 18.);
            let moved_keys = outputs(&topo, moved.solid, moved.op);
            for key in &retire {
                assert!(moved_keys.contains_key(&image(&topo, &parts, *key)));
            }
            let wall = cylinder_faces(&topo, moved.solid, 18., Z)[0];
            let merged = edit(&mut topo, moved.solid, wall, 15.);
            outputs(&topo, merged.solid, merged.op);
            assert_eq!(merged.map.deleted.len(), 2);
            for key in retire {
                assert_eq!(
                    resolve(&topo, &parts[&key]),
                    Resolution::Dangling {
                        deleted_at: merged.op
                    }
                );
            }
            for vertex in tee.junctions {
                let key = image(&topo, &refs, EntityKey::vertex(vertex.index()));
                let v = topo.vertex_id_from_index(key.index).unwrap();
                assert!(
                    (topo.vertex(v).unwrap().point() - topo.vertex(vertex).unwrap().point())
                        .length()
                        < 1e-9
                );
            }
        }
    }

    /// The vertices of `tee`'s crossing edges.
    fn crossing_vertices(topo: &Topology, tee: &PipeTee) -> BTreeSet<VertexId> {
        let mut vertices = BTreeSet::new();
        for oriented in tee.chains.iter().flat_map(|chain| &chain.edges) {
            let edge = topo.edge(oriented.edge()).unwrap();
            vertices.extend([edge.start(), edge.end()]);
        }
        vertices
    }

    /// The source's two tangent junctions, anchored before a branch shrink
    /// to 14 and another to 13, bind the smaller branch's closest approach
    /// on their own side after each: the same signed extremum, carried from
    /// cut to cut by the section's trims, not by position.
    #[test]
    fn repeated_shrinks_carry_both_signed_closest_approaches() {
        for (label, text) in FIXTURES {
            let mut topo = Topology::new();
            let solid = remus_io::step::read_step_structure(text, &mut topo)
                .unwrap()
                .solids[0];
            let mut wall = cylinder_faces(&topo, solid, 15., Z)[0];
            let tee = pipe_tee(&topo, solid, wall).unwrap().unwrap();
            let refs = anchor(&mut topo, solid);
            let across = tee.run.cylinder.axis().cross(tee.branch_direction);
            let junctions = [tee.junctions[0], tee.junctions[1]];
            for (junction, sign) in junctions.into_iter().zip([1., -1.]) {
                let offset = topo.vertex(junction).unwrap().point() - tee.centre;
                assert!((offset.dot(across) - sign * 15.).abs() < 1e-9, "{label}");
            }
            let mut current = solid;
            for radius in [14., 13.] {
                let case = format!("{label} to {radius}");
                let result = edit(&mut topo, current, wall, radius);
                outputs(&topo, result.solid, result.op);
                wall = cylinder_faces(&topo, result.solid, radius, Z)[0];
                let shrunk = pipe_tee(&topo, result.solid, wall).unwrap().unwrap();
                assert!(matches!(shrunk.foot, BranchFoot::Buried), "{case}");
                let crossing = crossing_vertices(&topo, &shrunk);
                let proven = history::closest_approaches(&topo, &shrunk).unwrap();
                let rise = (15_f64 * 15. - radius * radius).sqrt();
                for ((junction, sign), ends) in junctions.into_iter().zip([1., -1.]).zip(proven) {
                    let key = image(&topo, &refs, EntityKey::vertex(junction.index()));
                    let vertex = topo.vertex_id_from_index(key.index).unwrap();
                    assert!(crossing.contains(&vertex), "{case}");
                    assert_eq!(ends.unwrap().vertices(), [vertex; 2], "{case}");
                    let offset = topo.vertex(vertex).unwrap().point() - shrunk.centre;
                    assert!((offset.dot(across) - sign * radius).abs() < 1e-9, "{case}");
                    assert!(offset.dot(tee.run.cylinder.axis()).abs() < 1e-9, "{case}");
                    assert!(
                        (offset.dot(tee.branch_direction) - rise).abs() < 1e-9,
                        "{case}"
                    );
                }
                current = result.solid;
            }
        }
    }

    /// Unwrapped trims prove no quarter turn on that side, so it carries
    /// nothing and its source vertex retires. A vertex read at the other
    /// side's quarter turn is a refusal that leaves everything as it was.
    #[test]
    fn unproven_closest_approaches_retire_and_contradictions_refuse() {
        let mut topo = Topology::new();
        let solid = remus_io::step::read_step_structure(FIXTURES[1].1, &mut topo)
            .unwrap()
            .solids[0];
        let wall = cylinder_faces(&topo, solid, 15., Z)[0];
        anchor(&mut topo, solid);
        let shrunk = edit(&mut topo, solid, wall, 14.);
        let wall = cylinder_faces(&topo, shrunk.solid, 14., Z)[0];
        let tee = pipe_tee(&topo, shrunk.solid, wall).unwrap().unwrap();
        let [Some(plus), Some(minus)] = history::closest_approaches(&topo, &tee).unwrap() else {
            panic!("both closest approaches")
        };
        let (plus, minus) = (plus.vertices()[0], minus.vertices()[0]);
        // The two section edges through the positive quarter, t = 3π/2.
        let three_quarters = 3.0 * FRAC_PI_2;
        let mut into = None;
        let mut out_of = None;
        for oriented in tee.chains.iter().flat_map(|chain| &chain.edges) {
            let edge = topo.edge(oriented.edge()).unwrap();
            let (from, to) = edge.trim().unwrap();
            if to.to_bits() == three_quarters.to_bits() {
                assert_eq!(edge.end(), plus);
                into = Some((oriented.edge(), (from, to)));
            }
            if from.to_bits() == three_quarters.to_bits() {
                assert_eq!(edge.start(), plus);
                out_of = Some((oriented.edge(), (from, to)));
            }
        }
        let (into, into_trim) = into.unwrap();
        let (out_of, out_of_trim) = out_of.unwrap();

        // Contradiction: the edge into the positive quarter claims to end at
        // the negative one.
        let mut contradicted = topo.clone();
        contradicted
            .edge_mut(into)
            .unwrap()
            .set_trim(Some((into_trim.0, FRAC_PI_2)));
        assert!(history::closest_approaches(&contradicted, &tee).is_err());
        let journal = contradicted.journal().entries().to_vec();
        let live = counts(&contradicted);
        assert!(
            resize_cylindrical_face_journaled_routed(&mut contradicted, shrunk.solid, wall, 13.)
                .is_err()
        );
        assert_eq!(counts(&contradicted), live);
        assert_eq!(contradicted.journal().entries(), journal);

        // The same points on unwrapped trims: no quarter turn is proven on
        // the positive side.
        for (edge, (from, to)) in [(into, into_trim), (out_of, out_of_trim)] {
            topo.edge_mut(edge)
                .unwrap()
                .set_trim(Some((from - TAU, to - TAU)));
        }
        let [None, Some(other)] = history::closest_approaches(&topo, &tee).unwrap() else {
            panic!("only the negative side is proven")
        };
        assert_eq!(other.vertices(), [minus; 2]);
        // Restating trims outside an operation severs history at a barrier:
        // anchor the restated body anew.
        let refs = anchor(&mut topo, shrunk.solid);
        let next = edit(&mut topo, shrunk.solid, wall, 13.);
        outputs(&topo, next.solid, next.op);
        assert_eq!(
            resolve(&topo, &refs[&EntityKey::vertex(plus.index())]),
            Resolution::Dangling {
                deleted_at: next.op
            }
        );
        let carried = image(&topo, &refs, EntityKey::vertex(minus.index()));
        let wall = cylinder_faces(&topo, next.solid, 13., Z)[0];
        let result = pipe_tee(&topo, next.solid, wall).unwrap().unwrap();
        let [_, Some(expected)] = history::closest_approaches(&topo, &result).unwrap() else {
            panic!("the negative side continues")
        };
        assert_eq!(EntityKey::vertex(expected.vertices()[0].index()), carried);
    }

    fn counts(topo: &Topology) -> [usize; 8] {
        [
            topo.num_vertices(),
            topo.num_edges(),
            topo.num_wires(),
            topo.num_loops(),
            topo.num_coedges(),
            topo.num_faces(),
            topo.num_shells(),
            topo.num_solids(),
        ]
    }

    #[test]
    fn late_decline_and_refusal_discard_the_complete_construction() {
        let mut topo = Topology::new();
        let solid = remus_io::step::read_step_structure(FIXTURES[0].1, &mut topo)
            .unwrap()
            .solids[0];
        let wall = cylinder_faces(&topo, solid, 15., Z)[0];
        let refs = anchor(&mut topo, solid);
        let journal = topo.journal().entries().to_vec();
        let live = counts(&topo);
        for decline in [true, false] {
            let mut allocated = None;
            let attempt = rebuild(&mut topo, solid, wall, 20., |topo, built| {
                assert!(topo.solid(built.solid).is_ok());
                allocated = Some(built.solid);
                if decline {
                    Ok(None::<()>)
                } else {
                    Err(crate::OperationsError::EditRefused {
                        kind: crate::RefusalKind::Unproven,
                        reason: "forced late refusal".into(),
                    })
                }
            });
            if decline {
                assert!(attempt.unwrap().is_none());
            } else {
                assert!(attempt.is_err());
            }
            assert!(topo.solid(allocated.unwrap()).is_err());
            assert_eq!(counts(&topo), live);
            assert_eq!(topo.journal().entries(), journal);
            let key = EntityKey::face(wall.index());
            assert_eq!(image(&topo, &refs, key), key);
        }
    }

    /// Replace the carrier of `face`, a cylinder, by `change` of it.
    fn restate(
        topo: &mut Topology,
        face: FaceId,
        change: impl FnOnce(&CylindricalSurface) -> CylindricalSurface,
    ) {
        let FaceSurface::Cylinder(cylinder) = topo.face(face).unwrap().surface() else {
            panic!("not a cylinder")
        };
        let surface = FaceSurface::Cylinder(change(cylinder));
        topo.face_mut(face).unwrap().set_surface(surface);
    }

    /// Distance from `point` to the axis line of `cylinder`.
    fn off_axis(cylinder: &CylindricalSurface, point: Point3) -> f64 {
        let offset = point - cylinder.origin();
        let axis = cylinder.axis();
        (offset - axis * offset.dot(axis)).length()
    }

    /// The independent fixture with its branch grown to 20, then the stored
    /// carriers restated: equal targets for either pipe are qualified on
    /// those lines exactly, never on recognition's projected centre.
    #[test]
    fn equal_targets_qualify_the_stored_axis_lines() {
        // (label, branch carrier change, run carrier change, accepted). The
        // tilt keeps both lines in one plane: only squareness fails.
        type Change = fn(&CylindricalSurface) -> CylindricalSurface;
        let cases: [(&str, Change, Change, bool); 6] = [
            (
                "skew",
                |c| c.translated(Vec3::new(0., 5e-8, 0.)),
                Clone::clone,
                false,
            ),
            (
                "skew run",
                Clone::clone,
                |c| c.translated(Vec3::new(0., 5e-8, 0.)),
                false,
            ),
            // Up the branch's axis the lines still cross, a little higher.
            (
                "run raised",
                Clone::clone,
                |c| c.translated(Vec3::new(0., 0., 5e-8)),
                true,
            ),
            (
                "tilt",
                |c| {
                    CylindricalSurface::with_ref_dir(
                        c.origin(),
                        Vec3::new(1e-12, 0., 1.),
                        c.radius(),
                        X,
                    )
                    .unwrap()
                },
                Clone::clone,
                false,
            ),
            (
                "along",
                |c| c.translated(c.axis() * 3.),
                |c| c.translated(c.axis() * -7.),
                true,
            ),
            ("unchanged", Clone::clone, Clone::clone, true),
        ];
        for (label, branch_change, run_change, accepted) in cases {
            let mut topo = Topology::new();
            let solid = remus_io::step::read_step_structure(FIXTURES[1].1, &mut topo)
                .unwrap()
                .solids[0];
            let branch = cylinder_faces(&topo, solid, 15., Z)[0];
            anchor(&mut topo, solid);
            let grown = edit(&mut topo, solid, branch, 20.);
            let branch = cylinder_faces(&topo, grown.solid, 20., Z)[0];
            let run = cylinder_faces(&topo, grown.solid, 15., X)[0];
            restate(&mut topo, branch, branch_change);
            restate(&mut topo, run, run_change);
            // Restating carriers outside an operation is journaled as a
            // barrier when the next operation begins. Record it now, so an
            // edit that is refused leaves the journal exactly as it is.
            drop(topo.journal_begin("restate"));
            assert!(
                pipe_tee(&topo, grown.solid, branch).unwrap().is_some(),
                "{label}: still a tee within tolerance"
            );
            // Either selection reaches the same equal target.
            for (face, radius) in [(branch, 15.), (run, 20.)] {
                let case = format!("{label}, face {}, {radius}", face.index());
                if accepted {
                    let mut scratch = topo.clone();
                    let result = edit(&mut scratch, grown.solid, face, radius);
                    let wall = cylinder_faces(&scratch, result.solid, radius, Z)[0];
                    let tee = pipe_tee(&scratch, result.solid, wall).unwrap().unwrap();
                    assert_eq!(
                        tee.order,
                        crate::push_pull::connected_wall::RadiusOrder::Equal,
                        "{case}"
                    );
                    assert_eq!(tee.junctions.len(), 2, "{case}");
                    // Every crossing vertex lies on both new carriers.
                    for chain in &tee.chains {
                        for oriented in &chain.edges {
                            let edge = scratch.edge(oriented.edge()).unwrap();
                            for vertex in [edge.start(), edge.end()] {
                                let point = scratch.vertex(vertex).unwrap().point();
                                for wall in [&tee.run.cylinder, &tee.branch.cylinder] {
                                    assert!(
                                        (off_axis(wall, point) - radius).abs() < 1e-12,
                                        "{case}: {point:?}"
                                    );
                                }
                            }
                        }
                    }
                    continue;
                }
                let document = remus_io::arena_io::serialize_solid(&topo, grown.solid).unwrap();
                let journal = topo.journal().entries().to_vec();
                let live = counts(&topo);
                let slots = topo.allocated_slot_count();
                assert!(
                    resize_tee_exterior(&mut topo, grown.solid, face, radius)
                        .unwrap()
                        .is_none(),
                    "{case}"
                );
                assert_eq!(topo.allocated_slot_count(), slots, "{case}");
                assert!(
                    resize_cylindrical_face_journaled_routed(&mut topo, grown.solid, face, radius)
                        .is_err(),
                    "{case}"
                );
                assert!(
                    crate::push_pull::resize_cylindrical_face(&mut topo, grown.solid, face, radius)
                        .is_err(),
                    "{case}"
                );
                assert_eq!(counts(&topo), live, "{case}");
                assert_eq!(topo.journal().entries(), journal, "{case}");
                assert_eq!(
                    remus_io::arena_io::serialize_solid(&topo, grown.solid).unwrap(),
                    document,
                    "{case}"
                );
            }
        }
    }

    #[test]
    fn hidden_end_refuses_and_complete_edit_rolls_back() {
        for (_, text) in FIXTURES {
            let mut topo = Topology::new();
            let solid = remus_io::step::read_step_structure(text, &mut topo)
                .unwrap()
                .solids[0];
            let wall = cylinder_faces(&topo, solid, 15., X)[0];
            let refs = anchor(&mut topo, solid);
            let result = edit(&mut topo, solid, wall, 20.);
            let keys = outputs(&topo, result.solid, result.op);
            let run = image(&topo, &refs, EntityKey::face(wall.index()));
            let wall = topo.face_id_from_index(run.index).unwrap();
            let before = remus_io::arena_io::serialize_solid(&topo, result.solid).unwrap();
            let journal = topo.journal().entries().to_vec();
            let live = counts(&topo);
            for radius in [19., 15., 14.] {
                assert!(
                    crate::push_pull::resize_cylindrical_face(
                        &mut topo,
                        result.solid,
                        wall,
                        radius
                    )
                    .is_err()
                );
                assert!(
                    resize_cylindrical_face_journaled_routed(&mut topo, result.solid, wall, radius)
                        .is_err()
                );
                assert_eq!(counts(&topo), live);
                assert_eq!(topo.journal().entries(), journal);
            }
            assert_eq!(
                remus_io::arena_io::serialize_solid(&topo, result.solid).unwrap(),
                before
            );
            let mut expected = topo.clone();
            let mut history = topo.journal().snapshot();
            let rolled = remus_topology::transaction::run_transacted(&mut topo, |topo| {
                let next = edit(topo, result.solid, wall, 25.);
                let issued = outputs(topo, next.solid, next.op);
                // The operation and every fresh result ordinal stay
                // retired forever, even after the entry rolls back.
                history.next_op += 1;
                history.next_ordinal += u64::try_from(issued.len()).unwrap();
                assert_ne!(image(topo, &keys, run), run);
                Err::<(), _>(next.solid)
            })
            .unwrap_err();
            assert!(topo.solid(rolled).is_err());
            assert_eq!(counts(&topo), live);
            assert_eq!(topo.journal().entries(), journal);
            assert_eq!(image(&topo, &keys, run), run);
            assert_eq!(topo.journal().snapshot(), history);
            expected
                .load_journal(remus_topology::journal::Journal::from_snapshot(history).unwrap());
            assert_eq!(
                remus_io::arena_io::serialize_solid(&topo, result.solid).unwrap(),
                remus_io::arena_io::serialize_solid(&expected, result.solid).unwrap()
            );
        }
    }
}
