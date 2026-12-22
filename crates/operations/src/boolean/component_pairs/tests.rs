//! Compare every candidate, including its position in the traversal, with
//! the original exhaustive loop. Degenerate inputs need no intersection oracle.
use super::*;
use std::cell::Cell;

thread_local! {
    pub(super) static BUILDS: Cell<usize> = const { Cell::new(0) };
}

fn exhaustive(left: &[Triangle], right: &[Triangle]) -> Vec<(usize, usize)> {
    let eps = COMPONENT_OVERLAP_MARGIN_MM;
    let triangle_bounds = |tri: Triangle| {
        tri.into_iter().fold(
            (
                Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY),
                Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY),
            ),
            |(min, max), p| {
                (
                    Point3::new(min.x().min(p.x()), min.y().min(p.y()), min.z().min(p.z())),
                    Point3::new(max.x().max(p.x()), max.y().max(p.y()), max.z().max(p.z())),
                )
            },
        )
    };
    let mut pairs = vec![];
    for (i, &a) in left.iter().enumerate() {
        let (a_min, a_max) = triangle_bounds(a);
        for (j, &b) in right.iter().enumerate() {
            let (b_min, b_max) = triangle_bounds(b);
            if a_min.x() > b_max.x() + eps
                || a_max.x() + eps < b_min.x()
                || a_min.y() > b_max.y() + eps
                || a_max.y() + eps < b_min.y()
                || a_min.z() > b_max.z() + eps
                || a_max.z() + eps < b_min.z()
            {
                continue;
            }
            pairs.push((i, j));
        }
    }
    pairs
}

fn compare(left: &[Triangle], right: &[Triangle]) {
    let expected = exhaustive(left, right);
    let mut pairs = vec![];
    assert!(all_candidates(left, right, |i, j| {
        pairs.push((i, j));
        true
    }));
    assert_eq!(pairs, expected);
    if !expected.is_empty() {
        let stop = expected.len() / 2;
        pairs.clear();
        assert!(!all_candidates(left, right, |i, j| {
            pairs.push((i, j));
            pairs.len() <= stop
        }));
        assert_eq!(pairs, expected[..=stop]);
    }
}

#[test]
fn ordered_candidates_across_the_margin() {
    let eps = COMPONENT_OVERLAP_MARGIN_MM;
    let points = [
        0.0,
        -0.0,
        eps.next_down(),
        eps,
        eps.next_up(),
        -eps,
        -eps.next_up(),
        f64::MIN_POSITIVE,
        1.0,
        1.0 + eps,
        (1.0 + eps).next_up(),
        1e16,
        f64::MAX,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NAN,
    ];
    for axis in 0..3 {
        let mut triangles = vec![];
        for x in points {
            let mut p = [0.0; 3];
            p[axis] = x;
            triangles.push([Point3::new(p[0], p[1], p[2]); 3]);
        }
        triangles.push([
            Point3::new(f64::NAN, 0., 0.),
            Point3::new(0., 0., 0.),
            Point3::new(1., 1., 1.),
        ]);
        compare(&triangles, &triangles);
        // Give each boundary value a turn at the edge of the union.
        for t in &triangles {
            compare(&triangles, std::slice::from_ref(t));
        }
        compare(&triangles, &[]);
        compare(&[], &triangles);
    }
}

#[test]
fn ordered_candidates_on_skewed_meshes() {
    let mut state = 1357_u32;
    let mut random = || {
        state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        f64::from(state) / f64::from(u32::MAX) - 0.5
    };
    for (scale, offset) in [(1e-7, 0.), (1., -4.), (1e5, 1e14)] {
        let mut mesh = |len| {
            (0..len)
                .map(|_| {
                    let x = random() * scale;
                    std::array::from_fn(|_| {
                        Point3::new(
                            offset + x + random() * scale * 0.05,
                            random() * scale,
                            offset + random() * scale,
                        )
                    })
                })
                .collect::<Vec<Triangle>>()
        };
        let a = mesh(73);
        let b = mesh(257);
        compare(&a, &b);
        compare(&b, &a);
        compare(&a[..1], &b);
        compare(&b, &a[..1]);
    }
}

#[test]
fn shared_contacts_and_budget_stop_at_the_same_pair() {
    let flat = [
        Point3::new(0., 0., 0.),
        Point3::new(2., 0., 0.),
        Point3::new(0., 2., 0.),
    ];
    let across = [
        Point3::new(0.5, 0., -1.),
        Point3::new(0.5, 0., 1.),
        Point3::new(0.5, 4., 0.),
    ];
    let contacts = [Point3::new(0.5, 0., 0.), Point3::new(0.5, 1.5, 0.)];
    let far = [Point3::new(3., 3., 3.); 3];
    let left = [flat, [Point3::new(-3., -3., -3.); 3], flat];
    let mut right = [far; 35];
    right[15] = across;
    right[34] = across;
    let limit = MAX_COMPONENT_TRIANGLE_TESTS;
    for (shared, remaining, clear, charged) in [
        (2, 4, true, 4),
        (2, 3, false, 3),
        (1, 4, false, 1),
        (0, 4, false, 1),
        (2, 0, false, 0),
    ] {
        let mut tests = limit - remaining;
        assert_eq!(
            surfaces_clear(&left, &right, &contacts[..shared], &mut tests),
            clear
        );
        assert_eq!(tests, limit - remaining + charged);
    }
    let mut tests = limit;
    assert!(surfaces_clear(&left, &[far; 35], &[], &mut tests));
    assert_eq!(tests, limit);
}

#[test]
fn a_miss_skips_only_whole_rows_and_never_reads_past_a_stop() {
    let near = [Point3::new(1., 2., 3.); 3];
    let far = [Point3::new(4., 2., 3.); 3];
    let mut left = [far; 100];
    left[90] = near;
    let right = [near; 80];
    compare(&left, &right);
    BUILDS.set(0);
    let mut calls = 0;
    assert!(all_candidates(&left, &right, |_, _| {
        calls += 1;
        true
    }));
    assert_eq!(calls, right.len());
    assert_eq!(BUILDS.get(), left.len() + 2 * right.len());

    BUILDS.set(0);
    assert!(!all_candidates(&right, &right, |_, _| false));
    assert_eq!(BUILDS.get(), 2);
}
