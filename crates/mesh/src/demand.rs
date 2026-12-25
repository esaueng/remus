//! Where small elements are needed: curved faces and edges, thin walls,
//! narrow strips of a face, and short edges of the solid.

use remus_math::aabb::Aabb3;
use remus_math::bvh::Bvh;
use remus_math::vec::{Point3, Vec3};

use crate::MeshOptions;
use crate::carrier::{EdgeCarrier, distance};
use crate::size::SizeDemand;
use crate::work::{Kind, Work};

/// Sharpest turn a mesh may make across one element, in radians, whatever
/// the smallest size is. Beyond it a triangle no longer follows the surface.
pub const MAX_TURN: f64 = 1.3;

/// The smallest size anything may ask for, as a part of `min_size`. Short
/// edges, tight bends and cone tips may go below `min_size`, but not without
/// end.
pub const FINEST: f64 = 0.1;

/// Demands from the curvature of the solid's edges.
#[must_use]
pub fn edge_demands(carrier: &EdgeCarrier, options: &MeshOptions) -> Vec<SizeDemand> {
    let samples = carrier.curvatures();
    let length = carrier.length();
    let mut out = Vec::new();
    if samples.is_empty() || length <= 0.0 {
        return out;
    }
    // Average the turning over a window, so that the small kinks of a fitted
    // curve do not read as tight bends.
    let half = 0.5 * options.min_size.max(length / 64.0);
    let turn = |i: usize| {
        let before = if i > 0 { samples[i - 1].0 } else { 0.0 };
        let after = samples.get(i + 1).map_or(length, |s| s.0);
        samples[i].2 * 0.5 * (after - before)
    };
    let (mut lo, mut hi, mut sum) = (0_usize, 0_usize, 0.0_f64);
    let mut last = f64::NEG_INFINITY;
    for (i, &(s, at, _)) in samples.iter().enumerate() {
        while hi < samples.len() && samples[hi].0 <= s + half {
            sum += turn(hi);
            hi += 1;
        }
        while samples[lo].0 < s - half {
            sum -= turn(lo);
            lo += 1;
        }
        let window = (s + half).min(length) - (s - half).max(0.0);
        let k = sum.max(0.0) / window;
        if k <= 0.0 {
            continue;
        }
        let size = curvature_size(k, options);
        if size < options.max_size && (s - last >= 0.5 * size || i + 1 == samples.len()) {
            last = s;
            out.push(SizeDemand {
                at,
                size,
                reach: 0.5 * size,
            });
        }
    }
    out
}

/// Edge length for a normal curvature.
fn curvature_size(k: f64, options: &MeshOptions) -> f64 {
    (std::f64::consts::TAU / (options.elements_per_circle * k))
        .max(options.min_size)
        .min(MAX_TURN / k)
        .max(FINEST * options.min_size)
}

/// Demands from the curvature of the faces, read at every node.
pub fn face_demands(work: &Work<'_>, options: &MeshOptions, out: &mut Vec<SizeDemand>) {
    for v in 0..work.pos.len() {
        if work.kind[v] == Kind::Dead {
            continue;
        }
        let mut worst = 0.0_f64;
        for side in &work.sides[v] {
            let face = &work.faces[side.tag as usize];
            if face.is_planar() {
                continue;
            }
            let mut k = face.max_curvature(side.uv);
            if face.is_fitted() {
                // A fitted surface can ripple far below the element size.
                // The normals of neighbouring nodes show the bend that counts.
                k = k.min(1.5 * bend(work, v as u32, side.tag));
            }
            worst = worst.max(k);
        }
        if worst > 0.0 {
            let size = curvature_size(worst, options);
            out.push(SizeDemand {
                at: work.pos[v],
                size,
                reach: 0.5 * size,
            });
        }
    }
}

/// Largest turn of the normal per unit length to a neighbour on face `tag`.
fn bend(work: &Work<'_>, v: u32, tag: u32) -> f64 {
    let normal = |x: u32| {
        work.sides[x as usize]
            .iter()
            .find(|s| s.tag == tag)
            .and_then(|s| s.normal)
    };
    let Some(n) = normal(v) else {
        return f64::INFINITY;
    };
    let mut worst = 0.0_f64;
    for &t in work.ring(v) {
        if work.tags[t as usize] != tag {
            continue;
        }
        for x in work.tris[t as usize] {
            if x == v {
                continue;
            }
            if let Some(m) = normal(x) {
                let turn = n.cross(m).length().atan2(n.dot(m));
                let gap = distance(work.pos[v as usize], work.pos[x as usize]);
                if gap > 0.0 {
                    worst = worst.max(turn / gap);
                }
            }
        }
    }
    worst
}

/// Demands from the distance between opposite sheets of the boundary.
pub fn wall_demands(work: &Work<'_>, options: &MeshOptions, out: &mut Vec<SizeDemand>) {
    if options.thickness_factor <= 0.0 {
        return;
    }
    let live: Vec<usize> = (0..work.tris.len()).filter(|&t| work.is_live(t)).collect();
    let corners = |t: usize| work.tris[t].map(|v| work.pos[v as usize]);
    let boxes: Vec<(usize, Aabb3)> = live
        .iter()
        .map(|&t| (t, Aabb3::from_points(corners(t))))
        .collect();
    let bvh = Bvh::build(&boxes);
    let reach = options.max_size / options.thickness_factor;
    let mut hits = Vec::new();
    for &t in &live {
        let [a, b, c] = corners(t);
        let Ok(normal) = (b - a).cross(c - a).normalize() else {
            continue;
        };
        let at = a + ((b - a) + (c - a)) * (1.0 / 3.0);
        let into = -normal;
        // Only the part of the ray that could matter.
        let span = Aabb3::from_points([at, at + into * reach]);
        bvh.query_overlap_into(&span, &mut hits);
        let mut nearest = f64::INFINITY;
        for &h in &hits {
            if h == t || shares_edge(work, t, h) {
                continue;
            }
            let [p, q, r] = corners(h);
            let Ok(other) = (q - p).cross(r - p).normalize() else {
                continue;
            };
            // The far sheet faces the other way, within 25 degrees; sheets
            // that meet at an edge are a wedge, not a wall, unless nearly
            // parallel.
            let facing = other.dot(into);
            let limit = if adjacent_faces(work, work.tags[t], work.tags[h]) {
                0.985
            } else {
                0.9
            };
            if facing < limit {
                continue;
            }
            if let Some(d) = ray_hit(at, into, p, q, r) {
                if d > 0.0 {
                    nearest = nearest.min(d);
                }
            }
        }
        if nearest < reach {
            let size = (nearest * options.thickness_factor).max(options.min_size);
            let radius = distance(at, a).max(distance(at, b)).max(distance(at, c));
            out.push(SizeDemand {
                at,
                size,
                reach: (0.5 * size).min(radius),
            });
        }
    }
}

fn shares_edge(work: &Work<'_>, t: usize, h: usize) -> bool {
    work.tris[t]
        .iter()
        .filter(|v| work.tris[h].contains(v))
        .count()
        >= 2
}

fn adjacent_faces(work: &Work<'_>, f: u32, g: u32) -> bool {
    f != g && work.meet(f, g)
}

/// Distance along `dir` from `from` to a triangle, if it is hit.
fn ray_hit(from: Point3, dir: Vec3, a: Point3, b: Point3, c: Point3) -> Option<f64> {
    // Moller and Trumbore, "Fast, minimum storage ray-triangle intersection",
    // Journal of Graphics Tools 2(1), 1997.
    let (e1, e2) = (b - a, c - a);
    let p = dir.cross(e2);
    let det = e1.dot(p);
    if det == 0.0 {
        return None;
    }
    let t = from - a;
    let u = t.dot(p) / det;
    let q = t.cross(e1);
    let v = dir.dot(q) / det;
    let slack = 1e-9;
    if u < -slack || v < -slack || u + v > 1.0 + slack {
        return None;
    }
    Some(e2.dot(q) / det)
}

/// Demands from narrow strips: mesh edges that cross a face from one of its
/// edges to another one that does not meet the first.
pub fn strip_demands(work: &Work<'_>, options: &MeshOptions, out: &mut Vec<SizeDemand>) {
    if options.strip_factor <= 0.0 {
        return;
    }
    for (a, b) in work.edges() {
        if work.chain_of(a, b).is_some() || !work.spans_strip(a, b) {
            continue;
        }
        let (p, q) = (work.pos[a as usize], work.pos[b as usize]);
        let width = distance(p, q);
        let size = (width * options.strip_factor).max(options.min_size);
        if size < options.max_size {
            out.push(SizeDemand {
                at: p + (q - p) * 0.5,
                size,
                reach: 0.5 * size.max(width),
            });
        }
    }
}
