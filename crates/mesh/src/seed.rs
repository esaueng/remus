//! The starting point: Remus's watertight triangulation, with every triangle
//! tagged by face and every chain of edges between two faces tied to its
//! exact B-Rep edge.

use remus_math::det_hash::{DetLookupHashMap, DetLookupHashSet};
use remus_math::vec::Point3;
use remus_operations::tessellate::tessellate_solid_grouped_with_tolerance;
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::explorer::{face_edges, solid_faces, solid_vertices};
use remus_topology::solid::SolidId;

use crate::MeshError;
use crate::carrier::{EdgeCarrier, FaceCarrier, distance};

/// A maximal run of mesh edges between the same two faces, from one fixed
/// node to another, on one exact edge.
#[derive(Debug, Clone)]
pub struct Chain {
    /// The exact edge.
    pub edge: EdgeId,
    /// Its geometry.
    pub carrier: EdgeCarrier,
    /// The faces on both sides, lower index first.
    pub faces: [u32; 2],
    /// Mesh nodes along the edge, both ends included.
    pub nodes: Vec<u32>,
    /// Arc length of each node, strictly increasing.
    pub s: Vec<f64>,
}

/// The tagged starting triangulation.
#[derive(Debug)]
pub struct Seed<'a> {
    /// Exact surfaces in face order.
    pub faces: Vec<FaceCarrier<'a>>,
    /// Node positions.
    pub positions: Vec<Point3>,
    /// Triangles, counter-clockwise seen from outside.
    pub triangles: Vec<[u32; 3]>,
    /// Face index per triangle.
    pub tags: Vec<u32>,
    /// Nodes that never move: vertices of the solid where faces meet, and one
    /// node on every closed edge without such a vertex.
    pub fixed: Vec<bool>,
    /// All edges between two different faces.
    pub chains: Vec<Chain>,
}

/// Edges of the solid no longer than this part of the element size are drawn
/// together into one node. They are leftovers of trimming, far below what a
/// mesh can carry, and an element on one would have no usable shape.
const TINY_EDGE: f64 = 1e-5;

/// Triangulate `solid` for elements of about `size` and tie the
/// triangulation to the exact topology.
///
/// # Errors
/// Refuses a triangulation that is open or touches itself, and one whose
/// edges between faces do not lie on the solid's edges.
pub fn seed_solid(topo: &Topology, solid: SolidId, size: f64) -> Result<Seed<'_>, MeshError> {
    let face_ids = solid_faces(topo, solid)?;
    let faces = face_ids
        .iter()
        .map(|&f| FaceCarrier::new(topo, f))
        .collect::<Result<Vec<_>, _>>()?;
    let (mesh, offsets) = tessellate_solid_grouped_with_tolerance(topo, solid, 0.02 * size, 0.2)?;

    // Keep only the nodes the triangles use, numbered by first use.
    let mut new_id = vec![u32::MAX; mesh.positions.len()];
    let mut positions = Vec::new();
    let mut triangles = Vec::new();
    let mut tags = Vec::new();
    for (face, range) in offsets.windows(2).enumerate() {
        for t in mesh.indices[range[0] as usize..range[1] as usize].chunks_exact(3) {
            if t[0] == t[1] || t[1] == t[2] || t[0] == t[2] {
                continue;
            }
            let tri = [t[0], t[1], t[2]].map(|v| {
                let slot = &mut new_id[v as usize];
                if *slot == u32::MAX {
                    *slot = positions.len() as u32;
                    positions.push(mesh.positions[v as usize]);
                }
                *slot
            });
            triangles.push(tri);
            tags.push(face as u32);
        }
    }

    // Edges of the solid by the pair of faces they separate.
    let mut edges_of: DetLookupHashMap<[u32; 2], Vec<EdgeId>> = DetLookupHashMap::default();
    let mut owner: DetLookupHashMap<EdgeId, Vec<u32>> = DetLookupHashMap::default();
    let mut ends = Vec::new();
    for (i, &face) in face_ids.iter().enumerate() {
        for edge in face_edges(topo, face)? {
            let owners = owner.entry(edge).or_default();
            for &j in owners.iter() {
                if j != i as u32 {
                    let pair = [j, i as u32];
                    let list = edges_of.entry(pair).or_default();
                    if !list.contains(&edge) {
                        list.push(edge);
                        let edge = topo.edge(edge)?;
                        for v in [edge.start(), edge.end()] {
                            ends.push((pair, topo.vertex(v)?.point()));
                        }
                    }
                }
            }
            owners.push(i as u32);
        }
    }

    edge_sides(&triangles)?;
    if let Some(node) = split_node(positions.len(), &triangles) {
        return Err(MeshError::NonManifold {
            at: positions[node as usize],
        });
    }
    place_vertices(&ends, &mut positions, &mut triangles, &mut tags)?;
    let sides = edge_sides(&triangles)?;

    // Edges between two faces, as an adjacency over nodes.
    let mut links: DetLookupHashMap<u32, Vec<(u32, [u32; 2])>> = DetLookupHashMap::default();
    for (t, tri) in triangles.iter().enumerate() {
        for k in 0..3 {
            let (a, b) = (tri[k], tri[(k + 1) % 3]);
            if a > b {
                continue;
            }
            let Some(&other) = sides.get(&(b, a)) else {
                continue;
            };
            let (f, g) = (tags[t], tags[other as usize]);
            if f != g {
                let pair = [f.min(g), f.max(g)];
                links.entry(a).or_default().push((b, pair));
                links.entry(b).or_default().push((a, pair));
            }
        }
    }

    let mut fixed = vec![false; positions.len()];
    let nearest = NearestNode::new(&positions);
    for vertex in solid_vertices(topo, solid)? {
        let p = topo.vertex(vertex)?.point();
        if let Some(node) = nearest.find(&positions, p) {
            // A vertex inside a face (a seam end) is not a corner, unless the
            // surface has no normal there.
            if links.contains_key(&node) || is_apex(&faces, &triangles, &tags, node, p) {
                fixed[node as usize] = true;
            }
        }
    }
    for node in 0..positions.len() as u32 {
        if let Some(l) = links.get(&node)
            && (l.len() != 2 || l[0].1 != l[1].1)
        {
            fixed[node as usize] = true;
        }
    }

    let chains = trace_chains(topo, &positions, &links, &mut fixed, &edges_of)?;
    let mut seed = Seed {
        faces,
        positions,
        triangles,
        tags,
        fixed,
        chains,
    };
    seed.contract(TINY_EDGE * size);
    Ok(seed)
}

impl Seed<'_> {
    /// Draw every edge of the solid up to `tiny` long together into one node,
    /// where the surface stays a closed manifold.
    fn contract(&mut self, tiny: f64) {
        let mut c = 0;
        while c < self.chains.len() {
            let run = &self.chains[c];
            let (keep, last) = (run.nodes[0], run.nodes[run.nodes.len() - 1]);
            if run.carrier.length() > tiny || keep == last {
                c += 1;
                continue;
            }
            let dropped = run.nodes[1..].to_vec();
            let map = |v: u32| if dropped.contains(&v) { keep } else { v };
            let mut triangles = Vec::with_capacity(self.triangles.len());
            let mut tags = Vec::with_capacity(self.tags.len());
            for (t, &tag) in self.triangles.iter().zip(&self.tags) {
                let t = t.map(map);
                if t[0] != t[1] && t[1] != t[2] && t[0] != t[2] {
                    triangles.push(t);
                    tags.push(tag);
                }
            }
            if edge_sides(&triangles).is_err()
                || split_node(self.positions.len(), &triangles).is_some()
            {
                c += 1;
                continue;
            }
            self.triangles = triangles;
            self.tags = tags;
            self.chains.remove(c);
            for run in &mut self.chains {
                for v in &mut run.nodes {
                    *v = map(*v);
                }
            }
        }
    }
}

/// Map from directed edge to its triangle. Fails when an edge is not shared by
/// exactly two triangles running opposite ways.
fn edge_sides(triangles: &[[u32; 3]]) -> Result<DetLookupHashMap<(u32, u32), u32>, MeshError> {
    let mut sides = DetLookupHashMap::default();
    let mut bad = 0;
    for (t, tri) in triangles.iter().enumerate() {
        for k in 0..3 {
            if sides.insert((tri[k], tri[(k + 1) % 3]), t as u32).is_some() {
                bad += 1;
            }
        }
    }
    for tri in triangles {
        for k in 0..3 {
            if !sides.contains_key(&(tri[(k + 1) % 3], tri[k])) {
                bad += 1;
            }
        }
    }
    if bad > 0 {
        return Err(MeshError::OpenBoundary { open_edges: bad });
    }
    Ok(sides)
}

/// The first node whose triangles do not form a single fan.
#[must_use]
pub fn split_node(nodes: usize, triangles: &[[u32; 3]]) -> Option<u32> {
    let mut degree = vec![0_u32; nodes];
    let mut next: DetLookupHashMap<(u32, u32), u32> = DetLookupHashMap::default();
    for tri in triangles {
        for k in 0..3 {
            degree[tri[k] as usize] += 1;
            next.insert((tri[k], tri[(k + 1) % 3]), tri[(k + 2) % 3]);
        }
    }
    let mut seen = vec![false; nodes];
    for tri in triangles {
        for k in 0..3 {
            let v = tri[k];
            if std::mem::replace(&mut seen[v as usize], true) {
                continue;
            }
            let start = tri[(k + 1) % 3];
            let mut at = start;
            let mut steps = 0;
            loop {
                let Some(&n) = next.get(&(v, at)) else {
                    return Some(v);
                };
                at = n;
                steps += 1;
                if at == start || steps > degree[v as usize] {
                    break;
                }
            }
            if steps != degree[v as usize] {
                return Some(v);
            }
        }
    }
    None
}

/// Whether `node` is a point where one of its surfaces has no normal.
fn is_apex(
    faces: &[FaceCarrier<'_>],
    triangles: &[[u32; 3]],
    tags: &[u32],
    node: u32,
    p: Point3,
) -> bool {
    let mut checked = DetLookupHashSet::default();
    triangles
        .iter()
        .zip(tags)
        .filter(|(t, _)| t.contains(&node))
        .any(|(_, &tag)| {
            checked.insert(tag)
                && faces[tag as usize]
                    .project(p, None)
                    .is_none_or(|foot| foot.normal.is_none())
        })
}

/// Grid lookup of the mesh node at a vertex of the solid.
struct NearestNode {
    cells: DetLookupHashMap<[i64; 3], Vec<u32>>,
    cell: f64,
}

impl NearestNode {
    fn new(positions: &[Point3]) -> Self {
        let mut size = 0.0_f64;
        for p in positions {
            size = p.0.iter().fold(size, |s, c| s.max(c.abs()));
        }
        // Vertex tolerances of imported parts reach about 1e-5 of the part.
        let cell = (size * 1e-5).max(1e-6);
        let mut cells: DetLookupHashMap<[i64; 3], Vec<u32>> = DetLookupHashMap::default();
        for (i, p) in positions.iter().enumerate() {
            cells
                .entry(p.0.map(|c| (c / cell).round() as i64))
                .or_default()
                .push(i as u32);
        }
        Self { cells, cell }
    }

    fn find(&self, positions: &[Point3], p: Point3) -> Option<u32> {
        let base = p.0.map(|c| (c / self.cell).round() as i64);
        let mut best: Option<(f64, u32)> = None;
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let key = [base[0] + dx, base[1] + dy, base[2] + dz];
                    for &i in self.cells.get(&key).map_or(&[][..], Vec::as_slice) {
                        let d = distance(positions[i as usize], p);
                        if best.is_none_or(|b| (d, i) < b) {
                            best = Some((d, i));
                        }
                    }
                }
            }
        }
        best.map(|b| b.1)
    }
}

/// Give every vertex between two faces a node.
///
/// Remus samples a circle that several edges of the solid share as one curve,
/// and then the vertices between those edges may have none. The nearest node
/// of the curve moves there, or the curve gets a new one.
fn place_vertices(
    ends: &[([u32; 2], Point3)],
    positions: &mut Vec<Point3>,
    triangles: &mut Vec<[u32; 3]>,
    tags: &mut Vec<u32>,
) -> Result<(), MeshError> {
    let nearest = NearestNode::new(positions);
    let mut held = vec![false; positions.len()];
    let mut missing = Vec::new();
    for &(pair, p) in ends {
        match nearest.find(positions, p) {
            Some(node) => held[node as usize] = true,
            None => missing.push((pair, p)),
        }
    }
    let mut done: Vec<Point3> = Vec::new();
    for (pair, p) in missing {
        if done.iter().any(|q| distance(*q, p) <= nearest.cell) {
            continue;
        }
        done.push(p);
        // The closest edge between the two faces, with the triangle on it
        // that belongs to the first.
        let sides = edge_sides(triangles)?;
        let mut best: Option<(f64, f64, [u32; 2], [u32; 2])> = None;
        for (t, tri) in triangles.iter().enumerate() {
            if tags[t] != pair[0] {
                continue;
            }
            for k in 0..3 {
                let (a, b) = (tri[k], tri[(k + 1) % 3]);
                let Some(&other) = sides.get(&(b, a)) else {
                    continue;
                };
                if tags[other as usize] != pair[1] {
                    continue;
                }
                let (from, to) = (positions[a as usize], positions[b as usize]);
                let along = to - from;
                let f = ((p - from).dot(along) / along.dot(along)).clamp(0.0, 1.0);
                let d = distance(from + along * f, p);
                if best.is_none_or(|b| d < b.0) {
                    best = Some((d, f, [a, b], [t as u32, other]));
                }
            }
        }
        let Some((_, f, [a, b], [t1, t2])) = best else {
            // No mesh edge between these faces at all; matching the chains to
            // the edges reports it.
            continue;
        };
        let near = if f < 0.5 { a } else { b };
        if !held[near as usize] {
            positions[near as usize] = p;
            held[near as usize] = true;
            continue;
        }
        let m = positions.len() as u32;
        positions.push(p);
        held.push(true);
        for t in [t1, t2] {
            let old = triangles[t as usize];
            let half = |from: u32| old.map(|v| if v == from { m } else { v });
            triangles[t as usize] = half(a);
            triangles.push(half(b));
            tags.push(tags[t as usize]);
        }
    }
    Ok(())
}

/// Follow the edges between faces from fixed node to fixed node.
fn trace_chains(
    topo: &Topology,
    positions: &[Point3],
    links: &DetLookupHashMap<u32, Vec<(u32, [u32; 2])>>,
    fixed: &mut [bool],
    edges_of: &DetLookupHashMap<[u32; 2], Vec<EdgeId>>,
) -> Result<Vec<Chain>, MeshError> {
    let mut carriers: DetLookupHashMap<EdgeId, EdgeCarrier> = DetLookupHashMap::default();
    let mut used: DetLookupHashSet<(u32, u32)> = DetLookupHashSet::default();
    let mut chains = Vec::new();
    // Runs that start at a fixed node first, then closed runs without one.
    for closed_runs in [false, true] {
        for start in 0..positions.len() as u32 {
            let Some(list) = links.get(&start) else {
                continue;
            };
            if !closed_runs && !fixed[start as usize] {
                continue;
            }
            for &(first, pair) in list {
                if used.contains(&(start, first)) {
                    continue;
                }
                fixed[start as usize] = true;
                let mut nodes = vec![start, first];
                used.insert((start, first));
                used.insert((first, start));
                while let Some(&at) = nodes.last() {
                    if fixed[at as usize] {
                        break;
                    }
                    let from = nodes[nodes.len() - 2];
                    let Some(&(to, _)) =
                        links.get(&at).and_then(|l| l.iter().find(|x| x.0 != from))
                    else {
                        break;
                    };
                    used.insert((at, to));
                    used.insert((to, at));
                    nodes.push(to);
                }
                chains.push(match_edge(
                    topo,
                    positions,
                    nodes,
                    pair,
                    edges_of,
                    &mut carriers,
                )?);
            }
        }
    }
    Ok(chains)
}

/// Pick the exact edge a run of nodes lies on, and measure the nodes on it.
fn match_edge(
    topo: &Topology,
    positions: &[Point3],
    nodes: Vec<u32>,
    faces: [u32; 2],
    edges_of: &DetLookupHashMap<[u32; 2], Vec<EdgeId>>,
    carriers: &mut DetLookupHashMap<EdgeId, EdgeCarrier>,
) -> Result<Chain, MeshError> {
    let points: Vec<Point3> = nodes.iter().map(|&n| positions[n as usize]).collect();
    let run: f64 = points.windows(2).map(|w| distance(w[0], w[1])).sum();
    let mut best: Option<(f64, EdgeId)> = None;
    for &edge in edges_of.get(&faces).map_or(&[][..], Vec::as_slice) {
        if let std::collections::hash_map::Entry::Vacant(e) = carriers.entry(edge) {
            e.insert(EdgeCarrier::new(topo, edge)?);
        }
        let Some(carrier) = carriers.get(&edge) else {
            continue;
        };
        // Compare the run and the edge at both ends, along the way and in
        // length: two edges between the same faces can share end points.
        let mut cost = (carrier.length() - run).abs() * 0.1;
        let stride = (points.len() / 8).max(1);
        for p in points.iter().step_by(stride).chain(points.last()) {
            cost = cost.max(carrier.locate(*p).1);
        }
        let middle = points[0] + (points[1] - points[0]) * 0.5;
        cost += carrier.locate(middle).1 * 0.1;
        if best.is_none_or(|b| cost < b.0) {
            best = Some((cost, edge));
        }
    }
    let unmatched = |distance| MeshError::UnmatchedEdge { faces, distance };
    let Some((_, edge)) = best else {
        return Err(unmatched(f64::INFINITY));
    };
    let Some(carrier) = carriers.get(&edge).cloned() else {
        return Err(unmatched(f64::INFINITY));
    };

    let length = carrier.length();
    let mut worst = 0.0_f64;
    let mut s: Vec<f64> = points
        .iter()
        .map(|&p| {
            let (s, d) = carrier.locate(p);
            worst = worst.max(d);
            s
        })
        .collect();
    let last = s.len() - 1;
    let mut nodes = nodes;
    // Direction: the interior tells it; with none, the ends do.
    let reversed = if last >= 3 {
        s[1] > s[last - 1]
    } else if last == 2 {
        distance(points[0], carrier.at(0.0)) > distance(points[0], carrier.at(length))
    } else {
        s[0] > s[1]
    };
    if reversed {
        nodes.reverse();
        s.reverse();
    }
    s[0] = 0.0;
    s[last] = length;
    let bound = 1e-3 * run.max(length);
    if worst > bound || s.windows(2).any(|w| w[0] >= w[1]) {
        return Err(unmatched(worst));
    }
    Ok(Chain {
        edge,
        carrier,
        faces,
        nodes,
        s,
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use remus_operations::primitives::{make_box, make_cylinder, make_sphere};

    use super::*;

    #[test]
    fn chains_follow_the_edges_of_the_solid() {
        let mut topo = Topology::new();
        let solid = make_cylinder(&mut topo, 5.0, 9.0).unwrap();
        let seed = seed_solid(&topo, solid, 2.0).unwrap();
        // The seam is an edge of one face only and not a chain.
        assert_eq!(seed.chains.len(), 2);
        for run in &seed.chains {
            assert_eq!(run.nodes.first(), run.nodes.last());
            assert!((run.carrier.length() - 10.0 * std::f64::consts::PI).abs() < 1e-2);
            for (&v, &s) in run.nodes.iter().zip(&run.s) {
                let p = seed.positions[v as usize];
                assert!(distance(run.carrier.at(s), p) < 1e-9);
            }
        }
    }

    #[test]
    fn vertices_without_a_node_get_one() {
        // The sphere's equator has 16 vertices and is sampled as one circle.
        let mut topo = Topology::new();
        for segments in [16, 90] {
            let solid = make_sphere(&mut topo, 8.0, segments).unwrap();
            let seed = seed_solid(&topo, solid, 4.0).unwrap();
            assert_eq!(seed.chains.len(), segments);
            assert_eq!(seed.fixed.iter().filter(|f| **f).count(), segments);
            assert!(edge_sides(&seed.triangles).is_ok());
            assert_eq!(split_node(seed.positions.len(), &seed.triangles), None);
        }
    }

    #[test]
    fn tiny_edges_are_drawn_together() {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 8.0, 5.0, 1e-3).unwrap();
        let mut seed = seed_solid(&topo, solid, 2.0).unwrap();
        let count = |seed: &Seed<'_>| {
            let mut seen = DetLookupHashSet::default();
            seed.triangles
                .iter()
                .flatten()
                .filter(|v| seen.insert(**v))
                .count()
        };
        assert_eq!((seed.chains.len(), count(&seed)), (12, 8));
        // Three of the four upright edges go; the last would flatten the box.
        seed.contract(2e-3);
        assert!(seed.chains.len() < 12);
        assert_eq!(count(&seed), seed.chains.len() - 4);
        assert!(edge_sides(&seed.triangles).is_ok());
        assert_eq!(seed.triangles.len(), seed.tags.len());
    }

    #[test]
    fn open_and_pinched_triangulations_are_found() {
        let tet = [[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]];
        assert!(edge_sides(&tet).is_ok());
        assert_eq!(split_node(4, &tet), None);
        assert!(matches!(
            edge_sides(&tet[..3]),
            Err(MeshError::OpenBoundary { open_edges: 3 })
        ));
        // Two tetrahedra that share node 3 only.
        let mut two = tet.to_vec();
        two.extend(tet.map(|t| t.map(|v| if v == 3 { 3 } else { v + 4 })));
        assert!(edge_sides(&two).is_ok());
        assert_eq!(split_node(7, &two), Some(3));
    }
}
