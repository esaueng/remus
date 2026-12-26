//! Whole meshes: shapes, random hard surfaces, properties and refusals.
#![allow(clippy::unwrap_used, clippy::panic, missing_docs)]

mod support;

use proptest::prelude::*;
use remus_math::vec::Point3;
use remus_tetra::{TetMesh, TetraError, TetraOptions, TriangleSurface, tetrahedralize};
use support::check::{check, enclosed, pieces};

fn sized(h: f64) -> TetraOptions {
    TetraOptions {
        target_size: Some(h),
        ..TetraOptions::default()
    }
}

fn mesh(s: &TriangleSurface, options: &TetraOptions) -> TetMesh {
    let m = tetrahedralize(s, options).unwrap();
    check(s, &m).unwrap();
    m
}

fn shape(name: &str) -> (TriangleSurface, f64) {
    let (_, s, h) = support::shapes().into_iter().find(|x| x.0 == name).unwrap();
    (s, h)
}

#[test]
fn every_shape_comes_back_whole() {
    for (name, s, h) in support::shapes() {
        // The largest two are for measuring.
        if name == "box-20" || name == "sphere-coarse-in" {
            continue;
        }
        let m = tetrahedralize(&s, &sized(h)).unwrap_or_else(|e| panic!("{name}: {e}"));
        check(&s, &m).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(
            pieces(&m),
            if name == "two-boxes" { 2 } else { 1 },
            "{name}"
        );
        assert!((m.report.volume - m.report.surface_volume).abs() <= 1e-9 * m.report.volume);
    }
}

#[test]
fn well_shaped_surfaces_give_well_shaped_tets() {
    for name in [
        "box-6",
        "bar",
        "l-shape",
        "sphere",
        "hollow-sphere",
        "cylinder",
        "bored-block",
        "torus",
        "cavity",
        "box-shaken",
        "torus-shaken",
    ] {
        let (s, h) = shape(name);
        let q = mesh(&s, &sized(h)).report.quality;
        assert!(q.min > 0.25, "{name}: {q:?}");
        assert!(q.first_percentile > 0.45, "{name}: {q:?}");
        assert!(q.median > 0.8, "{name}: {q:?}");
    }
}

#[test]
fn volumes_of_known_bodies() {
    let m = mesh(&support::block([2.0, 3.0, 0.5], [4, 6, 1]), &sized(0.5));
    assert!((m.report.volume - 3.0).abs() < 1e-12);
    let m = mesh(&support::l_shape(1.0, 2.0, 3, 6), &sized(0.35));
    assert!((m.report.volume - 6.0).abs() < 1e-12);
    // A cavity takes its volume away.
    let m = mesh(&support::hollow_sphere(1.0, 0.5, 3), &sized(0.2));
    let full = std::f64::consts::TAU * 2.0 / 3.0;
    let ideal = full * (1.0 - 0.125);
    assert!(m.report.volume < ideal && m.report.volume > 0.97 * ideal);
}

#[test]
fn random_hard_surfaces_come_back_whole() {
    // The later seeds once ran for ever or were refused.
    for seed in (0..40).chain([215, 263, 308, 815, 911]) {
        let (name, s) = support::hard(seed);
        let m =
            tetrahedralize(&s, &TetraOptions::default()).unwrap_or_else(|e| panic!("{name}: {e}"));
        check(&s, &m).unwrap_or_else(|e| panic!("{name}: {e}"));
    }
}

#[test]
fn what_rounding_hides_is_refused_by_name() {
    // The body is 10^-9 of its distance from the origin and full of slits.
    let (_, s) = support::hard(631);
    let known = |t: u32| (t as usize) < s.triangles.len();
    match tetrahedralize(&s, &TetraOptions::default()) {
        Ok(m) => check(&s, &m).unwrap(),
        Err(
            TetraError::EdgeNotRecovered { triangle, .. }
            | TetraError::TriangleNotRecovered { triangle }
            | TetraError::HelperPointStuck { triangle, .. },
        ) => assert!(known(triangle)),
        Err(e) => panic!("{e}"),
    }
}

#[test]
fn a_twisted_prism_needs_a_point_inside() {
    // The three-sided prism of Schönhardt has no filling without new points.
    let (s, _) = shape("schoenhardt");
    let m = mesh(&s, &sized(10.0));
    assert!(m.report.recovery_points > 0);
    assert!(m.positions.len() > s.positions.len());
}

#[test]
fn the_same_input_gives_the_same_bytes() {
    for name in ["bored-block", "plate", "schoenhardt-45"] {
        let (s, h) = shape(name);
        let bits = |m: &TetMesh| -> Vec<[u64; 3]> {
            m.positions
                .iter()
                .map(|p| [p.x(), p.y(), p.z()].map(f64::to_bits))
                .collect()
        };
        let (a, b) = (mesh(&s, &sized(h)), mesh(&s, &sized(h)));
        assert_eq!(a.tets, b.tets);
        assert_eq!(bits(&a), bits(&b));
    }
}

#[test]
fn sizes_grow_from_the_surface_to_the_target() {
    let s = support::sphere(1.0, 3);
    let count = |h: f64, grading: f64| {
        let options = TetraOptions {
            grading,
            ..sized(h)
        };
        mesh(&s, &options).tets.len()
    };
    assert!(count(0.08, 0.3) > 2 * count(0.15, 0.3));
    assert!(count(1.0, 0.1) > count(1.0, 1.0));
    // Longest edges stay near the target.
    let m = mesh(&s, &sized(0.15));
    let mut long = 0;
    for t in &m.tets {
        for i in 0..4 {
            for j in 0..i {
                let (p, q) = (m.positions[t[i] as usize], m.positions[t[j] as usize]);
                let d = [p.x() - q.x(), p.y() - q.y(), p.z() - q.z()];
                let l = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
                long += usize::from(l > 0.3);
            }
        }
    }
    assert!(long * 1000 < 6 * m.tets.len(), "{long} long edges");
}

#[test]
fn bars_get_points_inside_and_plates_do_not() {
    // One element thick both ways: every node is on an edge of the bar.
    let bar = support::block([12.0, 1.0, 1.0], [12, 1, 1]);
    let filled = mesh(&bar, &sized(1.0));
    assert!(filled.report.inside_points >= 8, "{:?}", filled.report);
    // Without tags the edges of the bar are not known.
    let mut plain = bar;
    plain.tags.fill(0);
    let filled = mesh(&plain, &sized(1.0));
    assert!(filled.report.inside_points <= 4, "{:?}", filled.report);
    let plate = support::block([12.0, 12.0, 1.0], [12, 12, 1]);
    let filled = mesh(&plate, &sized(1.0));
    assert!(filled.report.inside_points <= 4, "{:?}", filled.report);
}

#[test]
fn work_limits_are_errors() {
    let (s, h) = shape("box-6");
    let options = TetraOptions {
        max_tets: 100,
        ..sized(h)
    };
    assert!(matches!(
        tetrahedralize(&s, &options),
        Err(TetraError::WorkLimit { limit: 100, .. })
    ));
    let (s, h) = shape("schoenhardt");
    let options = TetraOptions {
        max_recovery_points: 0,
        ..sized(h)
    };
    assert!(matches!(
        tetrahedralize(&s, &options),
        Err(TetraError::WorkLimit { limit: 0, .. })
    ));
}

#[test]
fn wrong_options_are_errors() {
    let (s, _) = shape("tetra");
    for h in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            tetrahedralize(&s, &sized(h)),
            Err(TetraError::InvalidOption {
                name: "target_size"
            })
        );
    }
    for grading in [0.0, -0.5, 1.5, f64::NAN] {
        let options = TetraOptions {
            grading,
            ..TetraOptions::default()
        };
        assert_eq!(
            tetrahedralize(&s, &options),
            Err(TetraError::InvalidOption { name: "grading" })
        );
    }
}

/// The error for a changed unit box.
fn refusal(change: impl FnOnce(&mut TriangleSurface)) -> TetraError {
    let mut s = support::block([1.0; 3], [2; 3]);
    change(&mut s);
    tetrahedralize(&s, &TetraOptions::default()).unwrap_err()
}

#[test]
fn wrong_surfaces_are_errors() {
    use TetraError as E;
    assert_eq!(
        tetrahedralize(&TriangleSurface::default(), &TetraOptions::default()),
        Err(E::EmptySurface)
    );
    assert!(matches!(
        refusal(|s| {
            s.tags.pop();
        }),
        E::TagCount { .. }
    ));
    assert_eq!(
        refusal(|s| s.positions[3] = Point3::new(f64::NAN, 0.0, 0.0)),
        E::NonFinitePosition { vertex: 3 }
    );
    assert!(matches!(
        refusal(|s| s.triangles[5][1] = 999),
        E::IndexOutOfRange {
            triangle: 5,
            vertex: 999
        }
    ));
    assert_eq!(
        refusal(|s| s.positions.push(Point3::new(0.5, 0.5, 0.5))),
        E::UnusedPosition { vertex: 26 }
    );
    assert!(matches!(
        refusal(|s| {
            s.triangles.remove(7);
            s.tags.remove(7);
        }),
        E::OpenEdge { .. }
    ));
    assert!(matches!(
        refusal(|s| s.triangles[7].swap(0, 1)),
        E::NonManifoldEdge { triangle: 7.., .. }
    ));
    assert!(matches!(
        refusal(|s| s.triangles[7][2] = s.triangles[7][1]),
        E::DegenerateTriangle { triangle: 7 }
    ));
}

#[test]
fn an_inside_out_shell_is_an_error() {
    let error = refusal(|s| {
        for t in &mut s.triangles {
            t.swap(1, 2);
        }
    });
    assert!(matches!(error, TetraError::WrongOrientation { .. }));
    // A body inside a body, both facing out.
    let mut b = support::Builder::default();
    support::add_block(&mut b, [0.0; 3], [3.0; 3], [3; 3]);
    support::add_block(&mut b, [1.0; 3], [1.0; 3], [1; 3]);
    assert!(matches!(
        tetrahedralize(&b.surface, &TetraOptions::default()),
        Err(TetraError::WrongOrientation { .. })
    ));
}

#[test]
fn coinciding_positions_are_an_error() {
    // Two boxes that share a corner position under two indices.
    let mut s = support::block([1.0; 3], [1; 3]);
    let other = support::stretched(support::block([1.0; 3], [1; 3]), [1.0; 3], [1.0; 3]);
    let n = s.positions.len() as u32;
    s.positions.extend(&other.positions);
    s.triangles
        .extend(other.triangles.iter().map(|t| t.map(|v| v + n)));
    s.tags.extend(&other.tags);
    assert!(matches!(
        tetrahedralize(&s, &TetraOptions::default()),
        Err(TetraError::DuplicatePosition { .. })
    ));
}

#[test]
fn surfaces_that_cut_themselves_are_errors() {
    let pair = |to: [f64; 3]| {
        let mut b = support::Builder::default();
        support::add_block(&mut b, [0.0; 3], [1.0; 3], [2; 3]);
        support::add_block(&mut b, to, [1.0; 3], [2; 3]);
        tetrahedralize(&b.surface, &TetraOptions::default()).unwrap_err()
    };
    for to in [[0.3, 0.4, 0.7], [0.3, 0.25, 1.0], [1.0, 0.1, 0.2]] {
        let error = pair(to);
        assert!(
            matches!(
                error,
                TetraError::SelfIntersection { .. } | TetraError::VertexOnTriangle { .. }
            ),
            "{to:?}: {error}"
        );
    }
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(24))]

    /// Any star-shaped body, whatever its place, scale and vertex order.
    #[test]
    fn star_shaped_bodies_come_back_whole(
        seed in 0_u64..1_000_000,
        low in 0.2..0.9_f64,
        power in -3.0..3.0_f64,
        far in -10.0..10.0_f64,
        order in any::<u64>(),
    ) {
        let k = 10_f64.powf(power);
        let mut s = support::stretched(
            support::spiky(2, low, seed),
            [k; 3],
            [far * k, -far * k, 0.3 * far * k],
        );
        // Another numbering of the positions.
        let n = s.positions.len();
        let step = (order % n as u64) as usize;
        let place: Vec<usize> = (0..n).map(|i| (i + step) % n).collect();
        let mut positions = s.positions.clone();
        for (i, &p) in place.iter().enumerate() {
            positions[p] = s.positions[i];
        }
        s.positions = positions;
        for t in &mut s.triangles {
            *t = t.map(|v| place[v as usize] as u32);
        }
        for (i, tag) in s.tags.iter_mut().enumerate() {
            *tag = (i % 7) as u32;
        }
        let m = tetrahedralize(&s, &TetraOptions::default()).unwrap();
        prop_assert_eq!(check(&s, &m), Ok(()));
        prop_assert!((m.report.volume - enclosed(&s)).abs() < 1e-8 * m.report.volume);
    }

    /// A shaken lattice surface has many nearly coplanar and nearly
    /// cospherical points.
    #[test]
    fn shaken_boxes_come_back_whole(
        seed in 0_u64..1_000_000,
        power in -17.0..-1.5_f64,
        n in 1_usize..5,
    ) {
        let s = support::shaken(support::block([1.0; 3], [n; 3]), 10_f64.powf(power), seed);
        let m = tetrahedralize(&s, &TetraOptions::default()).unwrap();
        prop_assert_eq!(check(&s, &m), Ok(()));
    }
}
