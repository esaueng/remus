//! One surface through the stages, with a look at the mesh after each.
//!
//! The surface is a twisted prism, which has no filling without new points.

#![allow(clippy::unwrap_used)]

use remus_math::compact_sort::CompactSort;
use remus_math::vec::Point3;

use crate::geom::{Rng, volume6, xyz};
use crate::improve::Improver;
use crate::mesh::{Mesh, NONE, triple};
use crate::recover::{Part, Recovery};
use crate::{TriangleSurface, carve, insert, quality, refine, suppress};

/// Prism over a regular `n`-gon with the top turned by `turn` radians.
fn twisted(n: u32, turn: f64) -> TriangleSurface {
    let mut positions = Vec::new();
    for (z, by) in [(0.0, 0.0), (1.0, turn)] {
        for i in 0..n {
            let a = by + std::f64::consts::TAU * f64::from(i) / f64::from(n);
            positions.push(Point3::new(a.cos(), a.sin(), z));
        }
    }
    let mut triangles = Vec::new();
    for i in 0..n {
        let j = (i + 1) % n;
        // The diagonal that bends the side inwards.
        triangles.extend([[i, j, n + i], [j, n + j, n + i]]);
        if i > 1 {
            triangles.extend([[0, i, i - 1], [n, n + i - 1, n + i]]);
        }
    }
    let tags = vec![0; triangles.len()];
    TriangleSurface {
        positions,
        triangles,
        tags,
    }
}

fn volume(m: &Mesh) -> f64 {
    let six = |t| {
        let [a, b, c, d] = m.corners(t).map(xyz);
        volume6(a, b, c, d)
    };
    m.live_tets().map(six).sum::<f64>() / 6.0
}

/// Every tet is positive and the adjacency is consistent.
fn sound(m: &Mesh) {
    m.audit().unwrap();
    assert!(m.live_tets().all(|t| m.positive(m.tet(t))));
}

fn worst(m: &Mesh) -> f64 {
    m.live_tets()
        .map(|t| quality::tet_sicn(m, m.tet(t)))
        .fold(1.0, f64::min)
}

/// Outer faces, smallest corner first.
fn outside(m: &Mesh) -> Vec<[u32; 3]> {
    let mut out: Vec<[u32; 3]> = m
        .live_tets()
        .flat_map(|t| (0..4).map(move |f| (t, f)))
        .filter(|&(t, f)| m.adj(t, f) == NONE)
        .map(|(t, f)| triple(m.face(t, f)))
        .collect();
    out.compact_sort_unstable();
    out
}

#[test]
fn a_twisted_prism_through_the_stages() {
    for (n, turn) in [(3, 0.5), (3, 0.8), (4, 0.4), (7, 0.2)] {
        let surface = twisted(n, turn);
        let facts = surface.examine().unwrap();
        let (mut m, outer) = insert::delaunay(&surface.positions, &mut Rng::new(1)).unwrap();
        sound(&m);

        let mut r = Recovery::new(&mut m, &surface.triangles, 1, 1000);
        r.run().unwrap();
        let (parts, helpers) = (r.parts, r.helpers);
        sound(&m);
        // The marked faces are the input triangles or parts of them.
        let area = |p: [Point3; 3]| {
            let [a, b, c] = p.map(xyz);
            crate::geom::norm(crate::geom::cross(
                crate::geom::sub(b, a),
                crate::geom::sub(c, a),
            ))
        };
        for i in 0..surface.triangles.len() {
            let own = parts.iter().filter(|p: &&Part| p.orig == i as u32);
            let sum: f64 = own.map(|p| area(p.v.map(|v| m.p(v)))).sum();
            assert!((sum - area(surface.corners(i))).abs() < 1e-12);
        }

        carve::carve(&mut m, &parts, outer).unwrap();
        sound(&m);
        assert!((volume(&m) - facts.volume).abs() < 1e-12);
        assert_eq!(outside(&m).len(), parts.len());

        suppress::lift_all(&mut m, &helpers, &mut |_, _| ()).unwrap();
        sound(&m);
        let mut wanted: Vec<[u32; 3]> = surface.triangles.iter().map(|&t| triple(t)).collect();
        wanted.compact_sort_unstable();
        assert_eq!(outside(&m), wanted);
        assert!((volume(&m) - facts.volume).abs() < 1e-12);

        let before = m.len();
        let mut sizes = refine::Sizes::new(vec![0.2; facts.size.len()], 0.2, 0.3);
        refine::refine(&mut m, &mut sizes, &surface, 100_000).unwrap();
        sound(&m);
        assert!(m.len() > 2 * before);

        let low = worst(&m);
        Improver::new(&m, surface.positions.len() as u32, &[]).run(&mut m, 4);
        sound(&m);
        assert!(worst(&m) >= low);
        assert_eq!(outside(&m), wanted);
        assert!((volume(&m) - facts.volume).abs() < 1e-12);
    }
}
