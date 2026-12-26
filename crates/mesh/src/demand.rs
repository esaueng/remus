//! Where small elements are needed: curved faces and edges, thin walls,
//! narrow strips of a face, and short edges of the solid.

use remus_math::aabb::Aabb3;
use remus_math::vec::{Point3, Vec3};

use crate::MeshOptions;
use crate::carrier::{EdgeCarrier, distance};
use crate::size::SizeDemand;
use crate::tree::{BoxTree, triangle_box};
use crate::work::{Kind, Work};

/// Sharpest turn a mesh may make across one element, in radians, whatever
/// the smallest size is. Beyond it a triangle no longer follows the surface.
pub const MAX_TURN: f64 = 0.8;

/// The smallest size anything may ask for, as a part of `min_size`. Short
/// edges, tight bends and cone tips may go below `min_size`, but not without
/// end.
pub const FINEST: f64 = 0.1;

/// Demands from the curvature of the solid's edges.
#[must_use]
#[allow(clippy::while_float)] // Both sides grow to a known end.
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
    // Turning at a sample, and the length it stands for.
    let cell = |i: usize| {
        let before = if i > 0 { samples[i - 1].0 } else { 0.0 };
        let after = samples.get(i + 1).map_or(length, |s| s.0);
        let part = 0.5 * (after - before);
        (samples[i].2 * part, part)
    };
    let (mut lo, mut hi) = (0_usize, 0_usize);
    let (mut turned, mut covered) = (0.0_f64, 0.0_f64);
    let mut last = f64::NEG_INFINITY;
    for (i, &(s, at, _)) in samples.iter().enumerate() {
        while hi < samples.len() && samples[hi].0 <= s + half {
            let (turn, part) = cell(hi);
            turned += turn;
            covered += part;
            hi += 1;
        }
        while samples[lo].0 < s - half {
            let (turn, part) = cell(lo);
            turned -= turn;
            covered -= part;
            lo += 1;
        }
        if turned <= 0.0 || covered <= 0.0 {
            continue;
        }
        let k = turned / covered;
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
    let tree = BoxTree::new(live.iter().map(|&t| triangle_box(corners(t))).collect());
    let reach = options.max_size / options.thickness_factor;
    for &t in &live {
        let [a, b, c] = corners(t);
        let Ok(normal) = (b - a).cross(c - a).normalize() else {
            continue;
        };
        let at = a + ((b - a) + (c - a)) * (1.0 / 3.0);
        let into = -normal;
        // Only the part of the ray that could matter.
        let span = Aabb3::from_points([at, at + into * reach]);
        let mut nearest = f64::INFINITY;
        tree.visit(span, |i| {
            let h = live[i as usize];
            let [p, q, r] = corners(h);
            let other = (q - p).cross(r - p);
            if h == t || other.dot(into) <= 0.0 || shares_edge(work, t, h) {
                return;
            }
            let Ok(other) = other.normalize() else {
                return;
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
                return;
            }
            if let Some(d) = ray_hit(at, into, p, q, r)
                && d > 0.0
            {
                nearest = nearest.min(d);
            }
        });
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
///
/// Without them a strip between two long edges keeps triangles as long as the
/// size allows and as thin as the strip, on ledges, rims and the walls of
/// slots, where walls and curvature ask for nothing. They leave alone a crack
/// so narrow that elements of a tenth of `min_size` would still be stretched
/// further than `strip_factor`: no size the caller could want helps there.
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
        let wanted = width * options.strip_factor;
        let size = wanted.max(options.min_size);
        if wanted >= FINEST * options.min_size && size < options.max_size {
            out.push(SizeDemand {
                at: p + (q - p) * 0.5,
                size,
                reach: 0.5 * size.max(width),
            });
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::f64::consts::PI;

    use remus_operations::primitives::{make_box, make_cylinder};
    use remus_topology::Topology;

    use super::*;
    use crate::seed::seed_solid;
    use crate::size::SizeField;

    #[test]
    fn a_circle_asks_for_its_elements() {
        let mut topo = Topology::new();
        let solid = make_cylinder(&mut topo, 3.0, 40.0).unwrap();
        let mut options = MeshOptions::new(8.0);
        options.min_size = 0.5;
        let seed = seed_solid(&topo, solid, 8.0).unwrap();
        let wanted = 2.0 * PI * 3.0 / 12.0;
        for run in &seed.chains {
            let demands = edge_demands(&run.carrier, &options);
            assert!(demands.len() > 10);
            for d in demands {
                assert!((d.size / wanted - 1.0).abs() < 0.01, "{}", d.size);
            }
        }
        let field = SizeField::new(8.0, 0.3, Vec::new());
        let work = Work::new(seed, field).unwrap();
        let mut out = Vec::new();
        face_demands(&work, &options, &mut out);
        assert!(out.iter().all(|d| (d.size / wanted - 1.0).abs() < 1e-9));
        // Every node is on the round face.
        assert_eq!(out.len(), work.pos.len());
    }

    #[test]
    fn walls_ask_for_a_multiple_of_their_thickness() {
        let mut topo = Topology::new();
        for (height, found) in [(1.0, true), (3.0, true), (3.5, false)] {
            let solid = make_box(&mut topo, 60.0, 50.0, height).unwrap();
            let seed = seed_solid(&topo, solid, 10.0).unwrap();
            let field = SizeField::new(10.0, 0.3, Vec::new());
            let work = Work::new(seed, field).unwrap();
            let mut out = Vec::new();
            wall_demands(&work, &MeshOptions::new(10.0), &mut out);
            assert_eq!(!out.is_empty(), found, "{height}");
            assert!(out.iter().all(|d| (d.size - 3.0 * height).abs() < 1e-9));
        }
    }

    /// The smallest demand of a box `width` thick, meshed coarsely.
    fn least_strip_demand(width: f64) -> f64 {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 60.0, width, 50.0).unwrap();
        let seed = seed_solid(&topo, solid, 10.0).unwrap();
        let mut work = Work::new(seed, SizeField::new(10.0, 0.3, Vec::new())).unwrap();
        // Nodes along the strips, so that edges run straight across.
        for _ in 0..3 {
            for (a, b) in work.edges() {
                if work.chain_of(a, b).is_some() && work.metric(a, b) > 1.0 {
                    work.split(a, b).unwrap();
                }
            }
            for (a, b) in work.edges() {
                work.flip(a, b);
            }
        }
        let mut out = Vec::new();
        strip_demands(&work, &MeshOptions::new(10.0), &mut out);
        out.iter().map(|d| d.size).fold(f64::INFINITY, f64::min)
    }

    #[test]
    fn strips_ask_for_a_multiple_of_their_width_and_cracks_for_nothing() {
        let least = least_strip_demand(1.5);
        assert!((4.5..7.0).contains(&least), "{least}");
        // `min_size` is 2, so a tenth of it is three times 0.067.
        let floor = least_strip_demand(0.1);
        assert!((floor - 2.0).abs() < 1e-12, "{floor}");
        assert!(least_strip_demand(0.001).is_infinite());
    }

    #[test]
    fn rays_hit_what_is_in_front() {
        let tri = [
            Point3::new(0.0, 0.0, 5.0),
            Point3::new(4.0, 0.0, 5.0),
            Point3::new(0.0, 4.0, 5.0),
        ];
        let up = Vec3::new(0.0, 0.0, 1.0);
        let hit =
            |x: f64, y: f64, d: Vec3| ray_hit(Point3::new(x, y, 2.0), d, tri[0], tri[1], tri[2]);
        assert_eq!(hit(1.0, 1.0, up), Some(3.0));
        assert_eq!(hit(1.0, 1.0, -up), Some(-3.0));
        assert_eq!(hit(3.0, 3.0, up), None);
        assert_eq!(hit(1.0, 1.0, Vec3::new(1.0, 0.0, 0.0)), None);
    }
}
