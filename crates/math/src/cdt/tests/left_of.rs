//! [`Cdt::triangles_left_of`] against a point-in-polygon test of every
//! triangle, on squares with round and star-shaped holes.

use std::f64::consts::TAU;

use super::super::Cdt;
use super::hole_grid;
use crate::vec::Point2;

/// Whether `p` lies inside `ring`, by crossings.
fn within(ring: &[Point2], p: Point2) -> bool {
    let mut inside = false;
    for (i, &a) in ring.iter().enumerate() {
        let b = ring[(i + 1) % ring.len()];
        if (a.y() <= p.y()) != (b.y() <= p.y())
            && p.x() < (b.x() - a.x()).mul_add((p.y() - a.y()) / (b.y() - a.y()), a.x())
        {
            inside = !inside;
        }
    }
    inside
}

/// The square less its holes: star-shaped ones of `deep` amplitude, or the
/// grid's own round ones.
fn rings(deep: f64) -> Vec<Vec<Point2>> {
    let (points, wires) = hole_grid::layout();
    wires
        .iter()
        .enumerate()
        .map(|(k, &(from, to))| {
            let ring = &points[from..to];
            if k == 0 {
                return ring.to_vec();
            }
            let centre = hole_grid::centre(k - 1);
            ring.iter()
                .enumerate()
                .map(|(i, &p)| centre + (p - centre) * if i % 2 == 0 { 1.0 } else { 1.0 - deep })
                .collect()
        })
        .collect()
}

fn mesh(rings: &[Vec<Point2>]) -> (Cdt, Vec<(usize, usize)>) {
    let mut cdt = Cdt::new((Point2::new(0.0, 0.0), Point2::new(100.0, 100.0)));
    let mut boundary = Vec::new();
    for ring in rings {
        let ids = cdt.insert_points_hilbert(ring).unwrap();
        for i in 0..ids.len() {
            let segment = (ids[i], ids[(i + 1) % ids.len()]);
            cdt.insert_constraint(segment.0, segment.1).unwrap();
            boundary.push(segment);
        }
    }
    let scattered: Vec<Point2> = (1..900_u32)
        .map(|i| {
            let along = (f64::from(i) * 0.618_033_988_75).fract();
            Point2::new(100.0 * along, f64::from(i) / 9.0)
        })
        .collect();
    cdt.insert_points_hilbert(&scattered).unwrap();
    (cdt, boundary)
}

#[test]
fn the_region_left_of_its_loops_is_the_one_inside_them() {
    for deep in [0.0, 0.4, 0.9] {
        let rings = rings(deep);
        let (cdt, boundary) = mesh(&rings);
        let points = cdt.vertices();
        let expected: Vec<[usize; 3]> = cdt
            .triangles()
            .into_iter()
            .map(|(a, b, c)| [a, b, c])
            .filter(|t| {
                let [a, b, c] = t.map(|v| points[v]);
                let middle = a + ((b - a) + (c - a)) * (1.0 / 3.0);
                rings.iter().filter(|ring| within(ring, middle)).count() == 1
            })
            .collect();
        assert_eq!(cdt.triangles_left_of(&boundary), expected, "{deep}");
        assert!(expected.len() > 1000);
    }
}

/// A loop run the other way bounds everything round it, which nothing closes.
#[test]
fn a_loop_run_the_other_way_bounds_nothing() {
    let ring: Vec<Point2> = (0..12)
        .map(|i| {
            let turn = -f64::from(i) * TAU / 12.0;
            Point2::new(
                20.0f64.mul_add(turn.cos(), 50.0),
                20.0f64.mul_add(turn.sin(), 50.0),
            )
        })
        .collect();
    let (cdt, boundary) = mesh(&[ring]);
    assert!(cdt.triangles_left_of(&boundary).is_empty());
}
