//! `shell` refused a plain closed cylinder (#2280).
//!
//! `shell(make_cylinder(5, 10), 1.0, &[])` returned `Unsupported`
//! ("self-intersection removal failed: ... outside the qualified uniform-L
//! collapse cell") at every thickness, although nothing folds: the hollow is
//! a cylinder r4 over z in [1, 9], `pi * (25 * 10 - 16 * 8)`.
//!
//! A closed hollow of a hole-free lump routes its planar faces through the
//! fold remover (`remus_offset::remove_folded_uniform_l_prism_region`), which
//! calls a face folded when its boundary encloses no area along its normal.
//! It measured that area on one vertex per edge, so a cap bounded by a single
//! closed circle (one vertex) enclosed nothing, both lumps of the hollow read
//! as folded, and the remover refused the layout as outside its cell. The
//! remover now traces curved edges when it measures area. Its threshold was
//! also an absolute 1e-7 for bodies under one unit, which read a sound
//! 1e-4 cavity face of a 1e-3 body (a cube or a slender cylinder) as folded;
//! it is now a sliver one tolerance wide along the component's own extent.
//! That still swamps a narrow face of a long component (an r0.005 cap of a
//! 1000-high cylinder, the ends of a 10:1 box at 1e-3), which refuses as
//! before (#2294): only compact cavities are claimed here. The area was also
//! summed about the world origin, and a cap placed at 1e9 lost it all to
//! cancellation; it is summed about the face's first point now.
//!
//! A cylinder that genuinely folds (twice the thickness reaching the height,
//! or the thickness reaching the radius) still refuses typed with the source
//! unchanged.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::print_stderr,
    missing_docs
)]

use std::f64::consts::PI;

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::compact_sort::CompactSort;
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::OperationsError;
use remus_operations::measure::{solid_bounding_box, solid_volume};
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::shell_op::shell;
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::{Severity, validate_solid};
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

const SCALES: [f64; 3] = [1e-3, 1.0, 1e3];

/// Where a body is put after it is built at scale `s`.
#[derive(Clone, Copy, Debug)]
enum Place {
    Origin,
    Moved,
    Turned,
}

const PLACES: [Place; 3] = [Place::Origin, Place::Moved, Place::Turned];

impl Place {
    fn matrix(self, s: f64) -> Mat4 {
        match self {
            Self::Origin => Mat4::identity(),
            Self::Moved => Mat4::translation(1e3 * s, -2e3 * s, 5e2 * s),
            Self::Turned => {
                Mat4::translation(3e2 * s, 1e2 * s, -4e2 * s)
                    * Mat4::rotation_x(0.7)
                    * Mat4::rotation_z(-1.1)
            }
        }
    }
}

fn cylinder(topo: &mut Topology, r: f64, h: f64, place: Place, s: f64) -> SolidId {
    let c = make_cylinder(topo, r, h).unwrap();
    transform_solid(topo, c, &place.matrix(s)).unwrap();
    c
}

fn hollow_volume(r: f64, h: f64, t: f64) -> f64 {
    PI * (r * r * h - (r - t) * (r - t) * (h - 2.0 * t))
}

fn harness_deflection(topo: &Topology, solid: SolidId) -> f64 {
    let bb = solid_bounding_box(topo, solid).unwrap();
    ((bb.max - bb.min).length() * 4e-5).max(1e-7) * 4.0
}

fn assert_closed_mesh(topo: &Topology, solid: SolidId, s: f64, what: &str) {
    for d in [0.1 * s, 0.01 * s, harness_deflection(topo, solid)] {
        let mesh = tessellate_solid(topo, solid, d).unwrap();
        assert_eq!(boundary_edge_count(&mesh), 0, "{what}: open mesh at {d}");
        assert_eq!(non_manifold_edge_count(&mesh), 0, "{what}: at {d}");
    }
}

/// Strict errors other than the disconnected-shell report every closed
/// `shell` result carries (B368).
fn strict_errors_beyond_disconnection(topo: &Topology, solid: SolidId) -> Vec<String> {
    validate_solid(topo, solid)
        .unwrap()
        .issues
        .into_iter()
        .filter(|i| i.severity == Severity::Error)
        .map(|i| i.description)
        .filter(|d| !d.starts_with("shell is disconnected"))
        .collect()
}

fn classify(topo: &Topology, solid: SolidId, p: Point3) -> PointClassification {
    classify_point(topo, solid, p, &ClassifyOptions::default()).unwrap()
}

/// Surface census of a solid: (planes, cylinders, anything else).
fn census(topo: &Topology, solid: SolidId) -> (usize, usize, usize) {
    let mut counts = (0, 0, 0);
    for f in solid_faces(topo, solid).unwrap() {
        match topo.face(f).unwrap().surface() {
            FaceSurface::Plane { .. } => counts.0 += 1,
            FaceSurface::Cylinder(_) => counts.1 += 1,
            _ => counts.2 += 1,
        }
    }
    counts
}

/// `shell` refuses typed and leaves the source alone.
///
/// `wall_collapse` marks a body whose wall offset reaches the axis (t >= r).
/// At scale 1e3 turned, `main` refuses those with an untyped topology error
/// ("empty wire") instead of `Unsupported`, independent of this fix
/// (#2289); that one kind is admitted for them until it is typed.
fn assert_refused(topo: &mut Topology, body: SolidId, t: f64, wall_collapse: bool, what: &str) {
    let before = remus_io::arena_io::serialize_solid(topo, body).unwrap();
    let err = shell(topo, body, t, &[]).expect_err(what);
    assert!(
        matches!(err, OperationsError::Unsupported { .. })
            || (wall_collapse && matches!(err, OperationsError::Topology(_))),
        "{what}: expected a typed Unsupported refusal, got {err}"
    );
    let after = remus_io::arena_io::serialize_solid(topo, body).unwrap();
    assert_eq!(before, after, "{what}: the refusal changed the source");
}

/// The issue's body: r5 h10 shelled closed at 1 is the r4 cavity over
/// z in [1, 9], exactly.
#[test]
fn the_reported_cylinder_hollows_exactly() {
    let mut topo = Topology::new();
    let c = make_cylinder(&mut topo, 5.0, 10.0).unwrap();
    let hollow = shell(&mut topo, c, 1.0, &[]).expect("closed cylinder shell");
    let expected = PI * (25.0 * 10.0 - 16.0 * 8.0);
    let v = solid_volume(&topo, hollow, 1e-4).unwrap();
    assert!((v - expected).abs() < 1e-9 * expected, "{v} vs {expected}");
    assert_eq!(census(&topo, hollow), (4, 2, 0));
    let errors = strict_errors_beyond_disconnection(&topo, hollow);
    assert!(errors.is_empty(), "{errors:?}");
    assert_closed_mesh(&topo, hollow, 1.0, "reported");

    // The cavity is the r4 cylinder over z in [1, 9]: empty inside it and
    // just past each of its walls, material in each wall.
    let p = |x, y, z| Point3::new(x, y, z);
    for (q, want) in [
        (p(0.0, 0.0, 5.0), PointClassification::Outside),
        (p(3.9, 0.0, 5.0), PointClassification::Outside),
        (p(0.0, 0.0, 1.1), PointClassification::Outside),
        (p(0.0, 0.0, 8.9), PointClassification::Outside),
        (p(4.5, 0.0, 5.0), PointClassification::Inside),
        (p(0.0, -4.5, 5.0), PointClassification::Inside),
        (p(0.0, 0.0, 0.5), PointClassification::Inside),
        (p(0.0, 0.0, 9.5), PointClassification::Inside),
        (p(5.5, 0.0, 5.0), PointClassification::Outside),
    ] {
        assert_eq!(classify(&topo, hollow, q), want, "probe {q:?}");
    }
}

/// Every scale, placement and thickness short of a fold builds the exact
/// analytic hollow: two cylinders and four planes, closed both ways.
#[test]
fn closed_cylinders_hollow_exactly_at_every_scale_and_placement() {
    for s in SCALES {
        for place in PLACES {
            for (r, h, t) in [
                (5.0, 10.0, 0.5),
                (5.0, 10.0, 1.0),
                (5.0, 10.0, 4.0),
                (5.0, 4.0, 1.9),
                (2.0, 10.0, 1.9),
            ] {
                let what = format!("r{r} h{h} t{t} at {s} {place:?}");
                let mut topo = Topology::new();
                let c = cylinder(&mut topo, r * s, h * s, place, s);
                let hollow = shell(&mut topo, c, t * s, &[]).expect(&what);
                let expected = hollow_volume(r, h, t) * s * s * s;
                let v = solid_volume(&topo, hollow, harness_deflection(&topo, hollow)).unwrap();
                assert!(
                    (v - expected).abs() < 1e-9 * expected,
                    "{what}: volume {v} vs {expected}"
                );
                assert_eq!(census(&topo, hollow), (4, 2, 0), "{what}: census");
                let errors = strict_errors_beyond_disconnection(&topo, hollow);
                assert!(errors.is_empty(), "{what}: {errors:?}");
                assert_closed_mesh(&topo, hollow, s, &what);
            }
        }
    }
}

/// The inner cylinder is the source cylinder's own carrier shrunk by `t`:
/// coaxial, radius r - t, not a NURBS stand-in.
#[test]
fn the_cavity_wall_is_the_coaxial_cylinder() {
    for s in SCALES {
        let mut topo = Topology::new();
        let c = cylinder(&mut topo, 5.0 * s, 10.0 * s, Place::Turned, s);
        let hollow = shell(&mut topo, c, s, &[]).unwrap();
        let mut radii: Vec<f64> = solid_faces(&topo, hollow)
            .unwrap()
            .into_iter()
            .filter_map(|f| match topo.face(f).unwrap().surface() {
                FaceSurface::Cylinder(cyl) => Some(cyl.radius()),
                _ => None,
            })
            .collect();
        radii.compact_sort_by(f64::total_cmp);
        assert_eq!(radii.len(), 2, "at {s}");
        assert!((radii[0] - 4.0 * s).abs() < 1e-12 * s, "at {s}: {radii:?}");
        assert!((radii[1] - 5.0 * s).abs() < 1e-12 * s, "at {s}: {radii:?}");
    }
}

/// A cylinder that folds still refuses, typed, with the source unchanged:
/// the caps' offsets meet (2t >= h with t < r), the wall's offset reaches
/// the axis (t >= r with 2t < h), or both.
#[test]
fn folding_cylinders_still_refuse() {
    for s in SCALES {
        for place in PLACES {
            for (r, h, t) in [
                (5.0, 4.0, 2.0),
                (5.0, 4.0, 2.001),
                (5.0, 4.0, 2.5),
                (2.0, 10.0, 2.0),
                (2.0, 10.0, 2.001),
                (2.0, 10.0, 3.0),
                (5.0, 10.0, 5.0),
                (5.0, 10.0, 6.0),
            ] {
                let what = format!("r{r} h{h} t{t} at {s} {place:?}");
                let mut topo = Topology::new();
                let c = cylinder(&mut topo, r * s, h * s, place, s);
                assert_refused(&mut topo, c, t * s, t >= r, &what);
            }
        }
    }
}

/// The remover's area threshold followed a unit-floored scale, so a sound
/// 1e-4 cavity face of a 1e-3 cube read as folded; at scale 1 the same
/// cube built. A compact cavity builds at every scale now; a long thin one
/// still depends on scale (#2294).
#[test]
fn a_small_compact_cavity_hollows_like_a_large_one() {
    for s in SCALES {
        for place in PLACES {
            let what = format!("cube at {s} {place:?}");
            let mut topo = Topology::new();
            let b = make_box(&mut topo, s, s, s).unwrap();
            transform_solid(&mut topo, b, &place.matrix(s)).unwrap();
            let hollow = shell(&mut topo, b, 0.45 * s, &[]).expect(&what);
            let expected = (1.0 - 0.1 * 0.1 * 0.1) * s * s * s;
            let v = solid_volume(&topo, hollow, harness_deflection(&topo, hollow)).unwrap();
            assert!(
                (v - expected).abs() < 1e-9 * expected,
                "{what}: volume {v} vs {expected}"
            );
            assert_eq!(census(&topo, hollow), (12, 0, 0), "{what}");
            let errors = strict_errors_beyond_disconnection(&topo, hollow);
            assert!(errors.is_empty(), "{what}: {errors:?}");
        }
    }
}

/// The open cup that always built still builds the same cup.
#[test]
fn the_open_cup_is_unchanged() {
    let mut topo = Topology::new();
    let c = make_cylinder(&mut topo, 5.0, 10.0).unwrap();
    let top = solid_faces(&topo, c)
        .unwrap()
        .into_iter()
        .find(|f| {
            let face = topo.face(*f).unwrap();
            let FaceSurface::Plane { normal, .. } = face.surface() else {
                return false;
            };
            let n = if face.is_reversed() {
                -*normal
            } else {
                *normal
            };
            n.z() > 0.5
        })
        .unwrap();
    let cup = shell(&mut topo, c, 1.0, &[top]).unwrap();
    let expected = PI * (25.0 * 10.0 - 16.0 * 9.0);
    let v = solid_volume(&topo, cup, 1e-4).unwrap();
    assert!((v - expected).abs() < 1e-9 * expected, "{v} vs {expected}");
}

/// Far from the origin the cap area was lost to cancellation: r5 h10 at
/// (1e9, -1e9, 5e8) refused while the same body built at 1e6. Measure the
/// hollow where it was built to catch the volume drift in #2295. Coordinates
/// near 1e9 carry a 1.2e-7 ulp, 2.4e-8 of the radius, so the volume is held to
/// 1e-7 relative.
/// Turned as well as moved that far, the cavity wall's miter misses its
/// carrier by more than the 1e-7 bound before this pass runs, as on `main`,
/// so the turned body is placed at 1e6.
#[test]
fn a_cylinder_far_from_the_origin_hollows_and_still_refuses_its_folds() {
    let placements = [
        [1e9, -1e9, 5e8, 0.0],
        [1e8, -1e8, 5e7, 0.0],
        [1e7, -1e7, 5e6, 0.0],
        [1e6, -1e6, 5e5, 0.0],
        [1e6, -1e6, 5e5, 1.0],
    ];
    for (i, [x, y, z, turn]) in placements.into_iter().enumerate() {
        let m = Mat4::translation(x, y, z)
            * Mat4::rotation_x(0.7 * turn)
            * Mat4::rotation_z(-1.1 * turn);
        let what = format!("r5 h10 t1 placement {i}");
        let mut topo = Topology::new();
        let c = make_cylinder(&mut topo, 5.0, 10.0).unwrap();
        transform_solid(&mut topo, c, &m).unwrap();
        let hollow = shell(&mut topo, c, 1.0, &[]).expect(&what);
        assert_eq!(census(&topo, hollow), (4, 2, 0), "{what}");
        let errors = strict_errors_beyond_disconnection(&topo, hollow);
        assert!(errors.is_empty(), "{what}: {errors:?}");
        let expected = hollow_volume(5.0, 10.0, 1.0);
        let v = solid_volume(&topo, hollow, 1e-4).unwrap();
        assert!(
            (v - expected).abs() < 1e-7 * expected,
            "{what}: volume {v} vs {expected}"
        );
        for (point, expected) in [
            (Point3::new(0.0, 0.0, 5.0), PointClassification::Outside),
            (Point3::new(4.5, 0.0, 5.0), PointClassification::Inside),
            (Point3::new(0.0, 0.0, 0.5), PointClassification::Inside),
        ] {
            assert_eq!(
                classify(&topo, hollow, m.mul_point(point)),
                expected,
                "{what}: {point:?}"
            );
        }

        for (r, h, t) in [(5.0, 4.0, 2.5), (5.0, 10.0, 5.0)] {
            let what = format!("r{r} h{h} t{t} placement {i}");
            let mut topo = Topology::new();
            let c = make_cylinder(&mut topo, r, h).unwrap();
            transform_solid(&mut topo, c, &m).unwrap();
            assert_refused(&mut topo, c, t, t >= r, &what);
        }
    }
}
