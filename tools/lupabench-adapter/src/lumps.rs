//! Split a body into its lumps: the connected pieces of material a part
//! may hold several of.
//!
//! An exact boolean whose result falls apart (a cut through a plate, a
//! fuse of two profiles that do not touch) returns one Remus solid whose
//! outer shell holds every piece's faces. Such a shell is not connected, so
//! both validators read the solid as invalid, although each piece is sound
//! and the reference reads the same part as several solids. The adapter
//! therefore measures each piece as its own solid: the faces of one
//! connected component of the outer shell, with the cavities that lie
//! inside it. Nothing is copied or changed; the lumps reuse the body's
//! faces. A connected body is its own single lump, so validation still
//! sees everything the kernel built, and a shell that is wrong in any other
//! way is still reported invalid.
//!
//! Faces sharing an edge or a vertex belong to one lump, so a body pinched
//! at a point stays one lump (which the validators reject). Splitting never
//! judges how the pieces lie against each other (overlapping or nested
//! pieces, a wall between two): the caller validates the unsplit solid for
//! that first.

use std::collections::{BTreeMap, BTreeSet};

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::face::FaceId;
use remus_topology::shell::{Shell, ShellId};
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::VertexId;

/// The edges bounding `face`, every wire's.
fn face_edges(topo: &Topology, face: FaceId) -> Result<Vec<EdgeId>, String> {
    let face = topo.face(face).map_err(|e| e.to_string())?;
    let mut edges = Vec::new();
    for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        let wire = topo.wire(wire).map_err(|e| e.to_string())?;
        edges.extend(
            wire.edges()
                .iter()
                .map(remus_topology::wire::OrientedEdge::edge),
        );
    }
    Ok(edges)
}

/// Points on a cavity shell: each of its vertices once, and the middle of
/// each of its edges.
fn cavity_points(topo: &Topology, cavity: ShellId) -> Result<Vec<Point3>, String> {
    let shell = topo.shell(cavity).map_err(|e| e.to_string())?;
    let mut edges = BTreeSet::new();
    for &face in shell.faces() {
        edges.extend(face_edges(topo, face)?);
    }
    let mut vertices = BTreeSet::new();
    let mut points = Vec::new();
    for edge in edges {
        let edge = topo.edge(edge).map_err(|e| e.to_string())?;
        let p0 = topo
            .vertex(edge.start())
            .map_err(|e| e.to_string())?
            .point();
        let p1 = topo.vertex(edge.end()).map_err(|e| e.to_string())?.point();
        for (vertex, p) in [(edge.start(), p0), (edge.end(), p1)] {
            if vertices.insert(vertex) {
                points.push(p);
            }
        }
        let (t0, t1) = edge.domain_with_endpoints(p0, p1);
        points.push(
            edge.curve()
                .evaluate_with_endpoints(0.5f64.mul_add(t1 - t0, t0), p0, p1),
        );
    }
    if points.is_empty() {
        return Err("a cavity shell has no edge".to_owned());
    }
    Ok(points)
}

fn find(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

fn union(parent: &mut [usize], i: usize, j: usize) {
    let (a, b) = (find(parent, i), find(parent, j));
    parent[a.max(b)] = a.min(b);
}

/// The faces of `faces` grouped into components connected through shared
/// edges or vertices, each in the shell's order, the components ordered by
/// their first face.
fn components(topo: &Topology, faces: &[FaceId]) -> Result<Vec<Vec<FaceId>>, String> {
    let mut parent: Vec<usize> = (0..faces.len()).collect();
    let mut edge_user: BTreeMap<EdgeId, usize> = BTreeMap::new();
    let mut vertex_user: BTreeMap<VertexId, usize> = BTreeMap::new();
    for (i, &face) in faces.iter().enumerate() {
        for edge_id in face_edges(topo, face)? {
            let other = *edge_user.entry(edge_id).or_insert(i);
            union(&mut parent, i, other);
            let edge = topo.edge(edge_id).map_err(|e| e.to_string())?;
            for vertex in [edge.start(), edge.end()] {
                let other = *vertex_user.entry(vertex).or_insert(i);
                union(&mut parent, i, other);
            }
        }
    }
    let mut groups: BTreeMap<usize, Vec<FaceId>> = BTreeMap::new();
    for (i, &face) in faces.iter().enumerate() {
        let root = find(&mut parent, i);
        groups.entry(root).or_default().push(face);
    }
    Ok(groups.into_values().collect())
}

/// How a solid splits into lumps.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Lumps {
    /// The lumps: none for an empty solid, `[solid]` itself when its outer
    /// shell is connected, otherwise one new solid per connected piece of
    /// the outer shell, each with the cavities inside it.
    Pieces(Vec<SolidId>),
    /// The solid has several pieces but a cavity that does not lie inside
    /// exactly one of them, which no sound body has: the solid is measured
    /// whole and reported invalid for this reason.
    Defect(String),
}

/// Split `solid` into its lumps.
///
/// A cavity belongs to a piece when every point of it read (each vertex,
/// each edge's middle) lies strictly inside that piece and no other.
///
/// # Errors
///
/// A topology lookup or classification failure.
pub fn lumps(topo: &mut Topology, solid: SolidId) -> Result<Lumps, String> {
    if topo.is_empty_solid(solid) {
        return Ok(Lumps::Pieces(Vec::new()));
    }
    let (outer, inner) = {
        let data = topo.solid(solid).map_err(|e| e.to_string())?;
        (data.outer_shell(), data.inner_shells().to_vec())
    };
    let faces = topo
        .shell(outer)
        .map_err(|e| e.to_string())?
        .faces()
        .to_vec();
    let pieces = components(topo, &faces)?;
    if pieces.len() <= 1 {
        return Ok(Lumps::Pieces(vec![solid]));
    }
    let mut lumps = Vec::with_capacity(pieces.len());
    for piece in pieces {
        let shell = topo.add_shell(Shell::new(piece).map_err(|e| e.to_string())?);
        lumps.push(topo.add_solid(Solid::new(shell, Vec::new())));
    }
    let options = ClassifyOptions::default();
    let mut cavities: Vec<Vec<ShellId>> = vec![Vec::new(); lumps.len()];
    for (c, &cavity) in inner.iter().enumerate() {
        let mut holder: Option<usize> = None;
        for probe in cavity_points(topo, cavity)? {
            let mut holders = Vec::new();
            for (k, &lump) in lumps.iter().enumerate() {
                match classify_point(topo, lump, probe, &options).map_err(|e| e.to_string())? {
                    PointClassification::Inside => holders.push(k),
                    PointClassification::Outside => {}
                    PointClassification::OnBoundary => {
                        return Ok(Lumps::Defect(format!(
                            "cavity {} touches the boundary of lump {} of {}",
                            c + 1,
                            k + 1,
                            lumps.len()
                        )));
                    }
                }
            }
            let held = match holders.as_slice() {
                [k] if holder.is_none_or(|h| h == *k) => *k,
                [_] => {
                    return Ok(Lumps::Defect(format!(
                        "cavity {} reaches into two of {} lumps",
                        c + 1,
                        lumps.len()
                    )));
                }
                _ => {
                    return Ok(Lumps::Defect(format!(
                        "a point of cavity {} lies inside {} of {} lumps",
                        c + 1,
                        holders.len(),
                        lumps.len()
                    )));
                }
            };
            holder = Some(held);
        }
        if let Some(k) = holder {
            cavities[k].push(cavity);
        }
    }
    for (&lump, held) in lumps.iter().zip(cavities) {
        for cavity in held {
            topo.solid_mut(lump)
                .map_err(|e| e.to_string())?
                .add_inner_shell(cavity);
        }
    }
    Ok(Lumps::Pieces(lumps))
}
