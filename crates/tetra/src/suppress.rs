//! Move the helper points of boundary recovery off the surface.
//!
//! A helper point `s` on the surface sees every other face of the tets around
//! it, so it still sees them after a small enough move into the material. The
//! gap that opens between the old surface around `s` and the moved point is
//! filled with tets from `s` to a new triangulation of the surface polygon
//! around it, without `s`. Once all helper points are gone each input
//! triangle is whole again. After P. L. George, H. Borouchaki and E. Saltel,
//! "'Ultimate' robustness in meshing an arbitrary polyhedron", IJNME 58,
//! 2003.

use crate::error::TetraError;
use crate::flip::{Polygon, Worth};
use crate::geom::{V3, add, axpy, cross, norm, orient, point, sub, unit, xyz};
use crate::mesh::{Mesh, NONE};
use crate::quality::sicn;

/// The surface polygons around a helper point, one per input triangle, each
/// in counter-clockwise order seen from outside.
type Polygons = Vec<(Vec<u32>, u32)>;

/// A valid new place of a helper point: worst quality around it, the place,
/// the tets that fill the gap and their triangle ids.
struct Place {
    quality: f64,
    at: V3,
    tets: Vec<[u32; 4]>,
    marks: Vec<u32>,
}

/// Move helper point `s` inside. `false` when no position was found.
pub fn lift(mesh: &mut Mesh, s: u32) -> bool {
    let mut star = Vec::new();
    mesh.star(s, &mut star);
    let mut open = Vec::new();
    for &t in &star {
        for f in 0..4 {
            if mesh.adj(t, f) == NONE && mesh.tet(t)[f] != s {
                open.push((t, f));
            }
        }
    }
    let Some(polygons) = polygons(mesh, s, &open) else {
        return false;
    };
    let at = xyz(mesh.p(s));
    // Faces that `s` must keep seeing, and how far away they are.
    let far: Vec<[u32; 3]> = star
        .iter()
        .map(|&t| mesh.face(t, mesh.local(t, s) & 3))
        .collect();
    let mut centre = [0.0; 3];
    let mut reach = 0.0;
    for f in &far {
        for &v in f {
            let p = xyz(mesh.p(v));
            centre = add(centre, sub(p, at));
            reach += norm(sub(p, at));
        }
    }
    reach /= 3.0 * far.len() as f64;
    // Away from the surface: against the sum of the outward unit normals.
    let mut inward = [0.0; 3];
    for (verts, _) in &polygons {
        let mut n = [0.0; 3];
        for k in 0..verts.len() {
            let a = sub(xyz(mesh.p(verts[k])), at);
            let b = sub(xyz(mesh.p(verts[(k + 1) % verts.len()])), at);
            n = add(n, cross(a, b));
        }
        inward = axpy(inward, -1.0, unit(n));
    }
    let directions = [
        unit(inward),
        unit(centre),
        unit(add(unit(inward), unit(centre))),
    ];
    let mut polygon = Polygon::default();
    let mut best: Option<Place> = None;
    for d in directions {
        let mut step = 1.0;
        for k in 0..24 {
            step *= if k < 12 { 0.7 } else { 0.25 };
            let x = axpy(at, step * reach, d);
            let floor = best.as_ref().map_or(f64::NEG_INFINITY, |b| b.quality);
            let found = trial(mesh, s, x, &far, &polygons, &mut polygon, floor);
            best = found.or(best);
        }
    }
    let Some(Place {
        at: x, tets, marks, ..
    }) = best
    else {
        return false;
    };
    let old = mesh.p(s);
    mesh.pos[s as usize] = point(x);
    if mesh.attach(&open, &tets, &marks) {
        return true;
    }
    mesh.pos[s as usize] = old;
    false
}

/// Worst quality around `s` when it is moved to `x`, with the tets that fill
/// the gap, if that is valid and better than `floor`.
fn trial(
    mesh: &Mesh,
    s: u32,
    x: V3,
    far: &[[u32; 3]],
    polygons: &Polygons,
    polygon: &mut Polygon,
    floor: f64,
) -> Option<Place> {
    let px = point(x);
    let quality = |a: u32, b: u32, c: u32| {
        let (pa, pb, pc) = (mesh.p(a), mesh.p(b), mesh.p(c));
        let q = sicn(xyz(pa), xyz(pb), xyz(pc), x);
        // The exact test alone lets through volumes that only exist in the
        // last bits; the quality test alone may be wrong there.
        (q > 0.0 && orient(pa, pb, pc, px) > 0.0).then_some(q)
    };
    let mut worst = f64::INFINITY;
    for &[a, b, c] in far {
        worst = worst.min(quality(a, b, c)?);
        if worst <= floor {
            return None;
        }
    }
    let (mut tets, mut marks) = (Vec::new(), Vec::new());
    for (verts, orig) in polygons {
        let worth = polygon.solve(
            verts.len(),
            |i, k, j| {
                quality(verts[k], verts[i], verts[j]).map(|quality| Worth { count: 0, quality })
            },
            |_, _| 0,
        )?;
        worst = worst.min(worth.quality);
        if worst <= floor {
            return None;
        }
        for &[i, k, j] in &polygon.tris {
            tets.push([verts[k], verts[i], verts[j], s]);
            marks.push(*orig);
        }
    }
    Some(Place {
        quality: worst,
        at: x,
        tets,
        marks,
    })
}

/// Walk round `s` on the surface and split the loop by input triangle.
fn polygons(mesh: &Mesh, s: u32, open: &[(u32, usize)]) -> Option<Polygons> {
    // Outward triangle `(s, x, y)` gives the step `x -> y`.
    let mut steps: Vec<(u32, u32, u32)> = Vec::with_capacity(open.len());
    for &(t, f) in open {
        let [a, b, c] = mesh.face(t, f);
        let (x, y) = if a == s {
            (c, b)
        } else if b == s {
            (a, c)
        } else {
            (b, a)
        };
        steps.push((x, y, mesh.mark(t, f)));
    }
    let n = steps.len();
    if n < 3 {
        return None;
    }
    let mut round = vec![steps[0]];
    while round.len() < n {
        let last = round[round.len() - 1].1;
        let next = *steps.iter().find(|x| x.0 == last)?;
        if next == steps[0] {
            return None;
        }
        round.push(next);
    }
    if round[n - 1].1 != round[0].0 {
        return None;
    }
    let starts: Vec<usize> = (0..n)
        .filter(|&i| round[i].2 != round[(i + n - 1) % n].2)
        .collect();
    match starts.len() {
        0 => Some(vec![(round.iter().map(|x| x.0).collect(), round[0].2)]),
        2 => {
            let mut out = Vec::new();
            for (from, to) in [(starts[0], starts[1]), (starts[1], starts[0] + n)] {
                let mut verts: Vec<u32> = (from..to).map(|i| round[i % n].0).collect();
                verts.push(round[to % n].0);
                out.push((verts, round[from].2));
            }
            Some(out)
        }
        _ => None,
    }
}

/// Move every helper point inside, in an order that keeps trying the ones
/// that were stuck as long as others move. `improve` is called between
/// rounds.
///
/// # Errors
///
/// The input triangle a helper point could not leave.
pub fn lift_all(
    mesh: &mut Mesh,
    helpers: &[u32],
    improve: &mut dyn FnMut(&mut Mesh, &[u32]),
) -> Result<(), TetraError> {
    let mut left: Vec<u32> = helpers.to_vec();
    for round in 0..6 {
        let before = left.len();
        left.retain(|&s| !lift(mesh, s));
        if left.is_empty() {
            return Ok(());
        }
        if left.len() == before && round > 1 {
            break;
        }
        improve(mesh, &left);
    }
    let mut star = Vec::new();
    mesh.star(left[0], &mut star);
    let triangle = star
        .iter()
        .flat_map(|&t| (0..4).map(move |f| (t, f)))
        .find(|&(t, f)| mesh.adj(t, f) == NONE && mesh.tet(t)[f] != left[0])
        .map_or(0, |(t, f)| mesh.mark(t, f));
    Err(TetraError::HelperPointStuck { triangle })
}
