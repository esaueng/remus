//! The checks every mesh passes before it is returned.
//!
//! They look only at the finished arrays, not at the data structures that
//! made them. Positive tets whose outer faces are exactly the input triangles
//! cover each point as often as the surface winds around it, so for a proper
//! surface they tile the material without gap or overlap. The volume check
//! repeats that in numbers.

use remus_math::compact_sort::CompactSort;
use remus_math::vec::Point3;

use crate::error::TetraError;
use crate::geom::{orient, sub, volume6, xyz};
use crate::mesh::{FACE, triple};
use crate::surface::{SurfaceFacts, TriangleSurface};

const fn fail(check: &'static str) -> TetraError {
    TetraError::Verification { check }
}

/// Verify `tets` over `positions` against the input. Returns the volume of
/// the tets.
///
/// # Errors
///
/// [`TetraError::Verification`] with the first check that fails.
pub fn verify(
    surface: &TriangleSurface,
    facts: &SurfaceFacts,
    positions: &[Point3],
    tets: &[[u32; 4]],
) -> Result<f64, TetraError> {
    let given = &surface.positions;
    if positions.len() < given.len() || positions[..given.len()] != given[..] {
        return Err(fail("input positions unchanged"));
    }
    // Nodes: finite, all used, none twice.
    let mut used = vec![false; positions.len()];
    for v in tets.iter().flatten() {
        match used.get_mut(*v as usize) {
            Some(u) => *u = true,
            None => return Err(fail("node index in range")),
        }
    }
    if used.iter().any(|u| !u) {
        return Err(fail("no unused node"));
    }
    if positions
        .iter()
        .any(|p| !xyz(*p).iter().all(|c| c.is_finite()))
    {
        return Err(fail("finite nodes"));
    }
    let mut order: Vec<u32> = (0..positions.len() as u32).collect();
    let by_place = |a: &u32, b: &u32| {
        let (p, q) = (xyz(positions[*a as usize]), xyz(positions[*b as usize]));
        p.partial_cmp(&q)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then(a.cmp(b))
    };
    order.compact_sort_unstable_by(by_place);
    if order
        .windows(2)
        .any(|w| positions[w[0] as usize] == positions[w[1] as usize])
    {
        return Err(fail("no duplicate node"));
    }
    // Orientation.
    for t in tets {
        let [a, b, c, d] = t.map(|v| positions[v as usize]);
        let o = orient(a, b, c, d);
        if o.is_nan() || o <= 0.0 {
            return Err(fail("positive orientation"));
        }
    }
    // Faces: inner ones twice in opposite turns, outer ones the input.
    // Key, turn, owner.
    let mut faces: Vec<([u32; 3], bool, u32)> = Vec::with_capacity(4 * tets.len());
    for (i, t) in tets.iter().enumerate() {
        for f in FACE {
            // Seen from outside the tet.
            let v = [t[f[0]], t[f[2]], t[f[1]]];
            faces.push((triple(v), even(v), i as u32));
        }
    }
    faces.compact_sort_unstable();
    let mut wanted: Vec<([u32; 3], bool)> = surface
        .triangles
        .iter()
        .map(|&v| (triple(v), even(v)))
        .collect();
    wanted.compact_sort_unstable();
    let mut group: Vec<u32> = (0..tets.len() as u32).collect();
    let mut outer = 0;
    let mut i = 0;
    while i < faces.len() {
        let same = faces[i..].iter().take_while(|x| x.0 == faces[i].0).count();
        match same {
            1 => {
                if wanted.get(outer) != Some(&(faces[i].0, faces[i].1)) {
                    return Err(fail("outer faces are the input triangles"));
                }
                outer += 1;
            }
            2 => {
                if faces[i].1 == faces[i + 1].1 {
                    return Err(fail("inner faces join opposite sides"));
                }
                let (a, b) = (
                    find(&mut group, faces[i].2),
                    find(&mut group, faces[i + 1].2),
                );
                group[a.max(b) as usize] = a.min(b);
            }
            _ => return Err(fail("a face joins at most two tets")),
        }
        i += same;
    }
    if outer != wanted.len() {
        return Err(fail("outer faces are the input triangles"));
    }
    // One connected piece per body.
    let pieces = (0..tets.len() as u32)
        .filter(|&t| find(&mut group, t) == t)
        .count();
    if pieces != facts.bodies {
        return Err(fail("one connected piece per body"));
    }
    // Volume.
    let (mut sum, mut lost) = (0.0_f64, 0.0_f64);
    for t in tets {
        let [a, b, c, d] = t.map(|v| xyz(positions[v as usize]));
        let x = volume6(a, b, c, d) / 6.0;
        let s = sum + x;
        lost += if sum.abs() >= x.abs() {
            (sum - s) + x
        } else {
            (x - s) + sum
        };
        sum = s;
    }
    let volume = sum + lost;
    let off = (volume - facts.volume).abs();
    if off.is_nan() || off > volume_tolerance(positions, facts) {
        return Err(fail("volume of the tets equals the enclosed volume"));
    }
    Ok(volume)
}

/// Rounding allowance of the volume comparison: relative to the gross volume,
/// plus what coordinates rounded far from the origin cost a thin body.
fn volume_tolerance(positions: &[Point3], facts: &SurfaceFacts) -> f64 {
    let (low, high) = crate::insert::bounds(positions.iter().copied());
    let d = sub(high, low);
    1e-9 * facts.gross + 1e-14 * d[0].max(d[1]).max(d[2]).powi(3)
}

/// `v` turns like its sorted triple.
const fn even(v: [u32; 3]) -> bool {
    (v[0] < v[1]) as u8 + (v[1] < v[2]) as u8 + (v[2] < v[0]) as u8 == 2
}

fn find(group: &mut [u32], mut i: u32) -> u32 {
    while group[i as usize] != i {
        let up = group[group[i as usize] as usize];
        group[i as usize] = up;
        i = up;
    }
    i
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;

    /// An octahedron about a centre node: eight tets, one inside node.
    fn octahedron() -> (TriangleSurface, Vec<Point3>, Vec<[u32; 4]>) {
        let positions: Vec<Point3> = [
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [-1.0, 0.0, 0.0],
            [0.0, -1.0, 0.0],
            [0.0, 0.0, 1.0],
            [0.0, 0.0, -1.0],
        ]
        .map(crate::geom::point)
        .to_vec();
        let mut triangles = Vec::new();
        for i in 0..4 {
            let j = (i + 1) % 4;
            triangles.extend([[i, j, 4], [j, i, 5]]);
        }
        let mut nodes = positions.clone();
        nodes.push(Point3::new(0.1, 0.0, 0.0));
        let tets = triangles.iter().map(|&[a, b, c]| [a, c, b, 6]).collect();
        let tags = vec![0; triangles.len()];
        let surface = TriangleSurface {
            positions,
            triangles,
            tags,
        };
        (surface, nodes, tets)
    }

    /// The check that fails after a change to a good mesh.
    fn broken(
        change: impl FnOnce(
            &mut TriangleSurface,
            &mut SurfaceFacts,
            &mut Vec<Point3>,
            &mut Vec<[u32; 4]>,
        ),
    ) -> &'static str {
        let (mut surface, mut nodes, mut tets) = octahedron();
        let mut facts = surface.examine().unwrap();
        let volume = verify(&surface, &facts, &nodes, &tets).unwrap();
        assert!((volume - 4.0 / 3.0).abs() < 1e-14);
        change(&mut surface, &mut facts, &mut nodes, &mut tets);
        match verify(&surface, &facts, &nodes, &tets) {
            Err(TetraError::Verification { check }) => check,
            other => unreachable!("{other:?}"),
        }
    }

    #[test]
    fn an_inverted_or_flat_tet_fails() {
        assert_eq!(
            broken(|_, _, _, tets| tets[3].swap(0, 1)),
            "positive orientation"
        );
        // The inside node on, and then beyond, a boundary triangle.
        assert_eq!(
            broken(|_, _, nodes, _| nodes[6] = Point3::new(0.5, 0.25, 0.25)),
            "positive orientation"
        );
        assert_eq!(
            broken(|_, _, nodes, _| nodes[6] = Point3::new(0.6, 0.3, 0.3)),
            "positive orientation"
        );
    }

    #[test]
    fn a_changed_boundary_fails() {
        assert_eq!(
            broken(|surface, _, _, _| surface.triangles[2].swap(0, 1)),
            "outer faces are the input triangles"
        );
        assert_eq!(
            broken(|surface, _, _, _| {
                surface.triangles.pop();
            }),
            "outer faces are the input triangles"
        );
        assert_eq!(
            broken(|_, _, _, tets| {
                tets.pop();
            }),
            "outer faces are the input triangles"
        );
        // One triangle more than the mesh has, last in order.
        assert_eq!(
            broken(|surface, _, _, _| surface.triangles.push([3, 4, 5])),
            "outer faces are the input triangles"
        );
        assert_eq!(
            broken(|surface, _, _, _| surface.positions[2] = Point3::new(-1.0, 1e-12, 0.0)),
            "input positions unchanged"
        );
    }

    #[test]
    fn a_doubled_tet_fails() {
        let check = broken(|_, _, _, tets| tets.push(tets[0]));
        assert_eq!(check, "inner faces join opposite sides");
        let check = broken(|_, _, _, tets| tets.extend([tets[0], tets[0]]));
        assert_eq!(check, "a face joins at most two tets");
        // A second tet beside the inside of a boundary triangle.
        let check = broken(|_, _, nodes, tets| {
            nodes.push(Point3::new(0.0, 0.1, 0.0));
            let [a, b, c, _] = tets[0];
            tets.push([a, b, c, 7]);
        });
        assert_eq!(check, "inner faces join opposite sides");
    }

    #[test]
    fn a_wrong_volume_fails() {
        assert_eq!(
            broken(|_, facts, _, _| facts.volume *= 1.0 + 1e-7),
            "volume of the tets equals the enclosed volume"
        );
    }

    #[test]
    fn wrong_nodes_fail() {
        assert_eq!(
            broken(|_, _, nodes, _| nodes.push(Point3::new(0.0, 0.0, 0.0))),
            "no unused node"
        );
        assert_eq!(
            broken(|_, _, nodes, tets| {
                nodes.push(nodes[6]);
                tets[0][3] = 7;
            }),
            "no duplicate node"
        );
        assert_eq!(
            broken(|_, _, _, tets| tets[0][3] = 9),
            "node index in range"
        );
        assert_eq!(
            broken(|_, _, nodes, _| nodes[6] = Point3::new(f64::NAN, 0.0, 0.0)),
            "finite nodes"
        );
    }

    #[test]
    fn a_wrong_number_of_pieces_fails() {
        assert_eq!(
            broken(|_, facts, _, _| facts.bodies = 2),
            "one connected piece per body"
        );
    }
}
