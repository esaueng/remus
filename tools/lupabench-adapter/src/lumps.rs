//! Split a body into its lumps: the connected pieces of material a part
//! may hold several of.
//!
//! An exact boolean whose result falls apart (a cut through a plate, a
//! fuse of two profiles that do not touch) returns one Remus solid whose
//! outer shell holds every piece's faces. Such a shell is not connected, so
//! both validators read the solid as invalid, although each piece is sound
//! and the reference reads the same part as several solids. The adapter
//! therefore measures each piece as its own solid: the faces of one
//! edge-connected component of the outer shell, with the cavities that lie
//! inside it. Nothing is copied or changed; the lumps reuse the body's
//! faces. A connected body is its own single lump, so validation still
//! sees everything the kernel built, and a shell that is wrong in any other
//! way is still reported invalid.

use std::collections::BTreeMap;

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::face::FaceId;
use remus_topology::shell::{Shell, ShellId};
use remus_topology::solid::{Solid, SolidId};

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

/// A vertex of a cavity shell: its first face's first boundary vertex.
fn cavity_point(topo: &Topology, cavity: ShellId) -> Result<Point3, String> {
    let shell = topo.shell(cavity).map_err(|e| e.to_string())?;
    let face = *shell
        .faces()
        .first()
        .ok_or_else(|| "a cavity shell has no face".to_owned())?;
    let edge = *face_edges(topo, face)?
        .first()
        .ok_or_else(|| "a cavity face has no edge".to_owned())?;
    let vertex = topo.edge(edge).map_err(|e| e.to_string())?.start();
    Ok(topo.vertex(vertex).map_err(|e| e.to_string())?.point())
}

fn find(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

/// The faces of `faces` grouped into edge-connected components, each in
/// the shell's order, the components ordered by their first face.
fn components(topo: &Topology, faces: &[FaceId]) -> Result<Vec<Vec<FaceId>>, String> {
    let mut parent: Vec<usize> = (0..faces.len()).collect();
    let mut first_use: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for (i, &face) in faces.iter().enumerate() {
        for edge in face_edges(topo, face)? {
            let other = *first_use.entry(edge).or_insert(i);
            let (a, b) = (find(&mut parent, i), find(&mut parent, other));
            parent[a.max(b)] = a.min(b);
        }
    }
    let mut groups: BTreeMap<usize, Vec<FaceId>> = BTreeMap::new();
    for (i, &face) in faces.iter().enumerate() {
        let root = find(&mut parent, i);
        groups.entry(root).or_default().push(face);
    }
    Ok(groups.into_values().collect())
}

/// The lumps of `solid`: none for an empty solid, `[solid]` itself when
/// its outer shell is connected, otherwise one new solid per connected
/// piece of the outer shell, each with the cavities inside it.
///
/// # Errors
///
/// A topology lookup failure, or a cavity that does not lie inside
/// exactly one piece (it cannot be given to a lump without guessing).
pub fn lumps(topo: &mut Topology, solid: SolidId) -> Result<Vec<SolidId>, String> {
    if topo.is_empty_solid(solid) {
        return Ok(Vec::new());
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
        return Ok(vec![solid]);
    }
    let mut lumps = Vec::with_capacity(pieces.len());
    for piece in pieces {
        let shell = topo.add_shell(Shell::new(piece).map_err(|e| e.to_string())?);
        lumps.push(topo.add_solid(Solid::new(shell, Vec::new())));
    }
    // Each cavity goes to the one piece its boundary lies inside.
    let options = ClassifyOptions::default();
    let mut cavities: Vec<Vec<_>> = vec![Vec::new(); lumps.len()];
    for cavity in inner {
        let probe = cavity_point(topo, cavity)?;
        let mut holders = Vec::new();
        for (k, &lump) in lumps.iter().enumerate() {
            match classify_point(topo, lump, probe, &options).map_err(|e| e.to_string())? {
                PointClassification::Inside => holders.push(k),
                PointClassification::Outside => {}
                PointClassification::OnBoundary => {
                    return Err("a cavity touches a lump's outer boundary".to_owned());
                }
            }
        }
        let [k] = holders.as_slice() else {
            return Err(format!(
                "a cavity lies inside {} of {} lumps",
                holders.len(),
                lumps.len()
            ));
        };
        cavities[*k].push(cavity);
    }
    for (&lump, held) in lumps.iter().zip(cavities) {
        for cavity in held {
            topo.solid_mut(lump)
                .map_err(|e| e.to_string())?
                .add_inner_shell(cavity);
        }
    }
    Ok(lumps)
}
