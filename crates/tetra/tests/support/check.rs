//! A checker that shares no code with the crate under test.

use std::collections::BTreeMap;

use remus_math::compact_sort::CompactSort;
use remus_math::vec::Point3;
use remus_tetra::{TetMesh, TriangleSurface};

fn volume6(p: [Point3; 4]) -> f64 {
    let d = |a: Point3, b: Point3| [b.x() - a.x(), b.y() - a.y(), b.z() - a.z()];
    let (u, v, w) = (d(p[0], p[1]), d(p[0], p[2]), d(p[0], p[3]));
    u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0])
        + u[2] * (v[0] * w[1] - v[1] * w[0])
}

/// Volume enclosed by a surface, by the divergence theorem.
pub fn enclosed(s: &TriangleSurface) -> f64 {
    let o = s.positions[0];
    s.triangles
        .iter()
        .map(|t| volume6([o, s.at(t[0]), s.at(t[1]), s.at(t[2])]) / 6.0)
        .sum()
}

trait At {
    fn at(&self, i: u32) -> Point3;
}

impl At for TriangleSurface {
    fn at(&self, i: u32) -> Point3 {
        self.positions[i as usize]
    }
}

/// Smallest index first, turning sense kept.
fn rotated(t: [u32; 3]) -> [u32; 3] {
    let k = (0..3).min_by_key(|&k| t[k]).unwrap();
    [t[k], t[(k + 1) % 3], t[(k + 2) % 3]]
}

/// Everything the crate promises about a mesh, or the first broken promise.
pub fn check(s: &TriangleSurface, m: &TetMesh) -> Result<(), String> {
    let n = s.positions.len();
    if m.positions[..n] != s.positions[..] {
        return Err("input positions changed".into());
    }
    if m.boundary.triangles != s.triangles || m.boundary.tags != s.tags {
        return Err("boundary triangles or tags changed".into());
    }
    let mut used = vec![false; m.positions.len()];
    let mut faces: BTreeMap<[u32; 3], Vec<usize>> = BTreeMap::new();
    let mut volume = 0.0;
    for (i, t) in m.tets.iter().enumerate() {
        for v in t {
            used[*v as usize] = true;
        }
        let p = t.map(|v| m.positions[v as usize]);
        // `orient3d` is negative for finite-element order.
        if remus_math::predicates::orient3d(p[0], p[1], p[2], p[3]) >= 0.0 {
            return Err(format!("tet {i} is flat or inverted"));
        }
        volume += volume6(p) / 6.0;
        let [a, b, c, d] = *t;
        for f in [[a, c, b], [a, b, d], [b, c, d], [a, d, c]] {
            faces.entry(rotated(f)).or_default().push(i);
        }
    }
    if let Some(v) = used.iter().position(|u| !u) {
        return Err(format!("node {v} is unused"));
    }
    let mut places: Vec<[u64; 3]> = m
        .positions
        .iter()
        .map(|p| [p.x(), p.y(), p.z()].map(|c| (c + 0.0).to_bits()))
        .collect();
    places.compact_sort_unstable();
    places.dedup();
    if places.len() != m.positions.len() {
        return Err("two nodes coincide".into());
    }
    // Faces with no partner in the opposite sense are the surface.
    let mut group: Vec<usize> = (0..m.tets.len()).collect();
    let mut outer = Vec::new();
    for (f, owners) in &faces {
        if owners.len() != 1 {
            return Err(format!("face {f:?} has two tets on one side"));
        }
        match faces.get(&rotated([f[0], f[2], f[1]])) {
            None => outer.push(*f),
            Some(other) => {
                let (a, b) = (root(&mut group, owners[0]), root(&mut group, other[0]));
                group[a] = b;
            }
        }
    }
    let mut wanted: Vec<[u32; 3]> = s.triangles.iter().map(|&t| rotated(t)).collect();
    wanted.compact_sort_unstable();
    if outer != wanted {
        return Err("the outer faces are not the input triangles".into());
    }
    let want = enclosed(s);
    if (volume - want).abs() > 1e-8 * want.abs() + 1e-13 * size(s).powi(3) {
        return Err(format!("volume {volume} instead of {want}"));
    }
    if !(0.0..=1.0).contains(&m.report.quality.min) {
        return Err("quality out of range".into());
    }
    Ok(())
}

/// Number of connected pieces of a mesh.
pub fn pieces(m: &TetMesh) -> usize {
    let mut group: Vec<usize> = (0..m.tets.len()).collect();
    let mut seen: BTreeMap<[u32; 3], usize> = BTreeMap::new();
    for (i, t) in m.tets.iter().enumerate() {
        for k in 0..4 {
            let mut f: Vec<u32> = (0..4).filter(|&j| j != k).map(|j| t[j]).collect();
            f.compact_sort_unstable();
            if let Some(&j) = seen.get(&[f[0], f[1], f[2]]) {
                let (a, b) = (root(&mut group, i), root(&mut group, j));
                group[a] = b;
            } else {
                seen.insert([f[0], f[1], f[2]], i);
            }
        }
    }
    (0..group.len())
        .filter(|&i| root(&mut group, i) == i)
        .count()
}

/// Largest coordinate, which sets the rounding of volumes far from the origin.
fn size(s: &TriangleSurface) -> f64 {
    s.positions
        .iter()
        .flat_map(|p| [p.x().abs(), p.y().abs(), p.z().abs()])
        .fold(0.0, f64::max)
}

fn root(group: &mut [usize], mut i: usize) -> usize {
    while group[i] != i {
        group[i] = group[group[i]];
        i = group[i];
    }
    i
}
