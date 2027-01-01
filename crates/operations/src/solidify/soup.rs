//! Faces as plain numbers: corners, curve strands and patches that can be
//! joined, split and turned without touching the arena they came from.

use remus_math::det_hash::DetHashMap;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::coedge::PeriodicWinding;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::pcurve::PCurve;
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire};

use crate::OperationsError;
use crate::face_sense::{LoopSense, face_loop_sense};

/// The kernel's linear tolerance, which a vertex states at least.
pub(super) const LINEAR: f64 = 1e-7;

/// A vertex.
#[derive(Debug, Clone, Copy)]
pub(super) struct Corner {
    pub(super) point: Point3,
    pub(super) tolerance: f64,
}

/// An edge.
#[derive(Debug, Clone)]
pub(super) struct Strand {
    pub(super) curve: EdgeCurve,
    /// Runs from the first end to the second, up or down.
    pub(super) trim: (f64, f64),
    pub(super) ends: [usize; 2],
    pub(super) tolerance: Option<f64>,
    /// Nothing about it has changed since it was read.
    pub(super) untouched: bool,
}

/// One use of a strand by a loop.
#[derive(Debug, Clone)]
pub(super) struct Use {
    pub(super) strand: usize,
    pub(super) forward: bool,
    /// Its image on the surface, good while the strand is untouched.
    pub(super) image: Option<Image>,
}

/// What a use states in the parameters of its surface.
#[derive(Debug, Clone)]
pub(super) struct Image {
    pcurve: PCurve,
    /// The whole periods it was lifted by.
    winding: PeriodicWinding,
}

/// A face. Its loops run counter-clockwise about the surface normal
/// wherever that can be told, and `reversed` turns both together.
#[derive(Debug, Clone)]
pub(super) struct Patch {
    pub(super) surface: FaceSurface,
    pub(super) reversed: bool,
    pub(super) loops: Vec<Vec<Use>>,
    /// The face it was read from; `None` for one that was added.
    pub(super) source: Option<FaceId>,
}

/// Faces, and what bounds them.
#[derive(Debug, Clone, Default)]
pub(super) struct Soup {
    pub(super) corners: Vec<Corner>,
    pub(super) strands: Vec<Strand>,
    pub(super) patches: Vec<Patch>,
}

impl Soup {
    /// Read `faces`. What they share stays shared.
    pub(super) fn read(topo: &Topology, faces: &[FaceId]) -> Result<Self, OperationsError> {
        let mut soup = Self::default();
        let mut corners: DetHashMap<VertexId, usize> = DetHashMap::default();
        let mut strands: DetHashMap<EdgeId, usize> = DetHashMap::default();
        for &face_id in faces {
            let face = topo.face(face_id)?;
            let contradicts = face_loop_sense(topo, face_id)? == LoopSense::Contradicts;
            let mut loops = Vec::with_capacity(1 + face.inner_wires().len());
            for &id in face.boundary_loops() {
                let mut uses = Vec::new();
                for &coedge in topo.face_loop(id)?.coedges() {
                    let coedge = topo.coedge(coedge)?;
                    let id = coedge.edge();
                    let strand = if let Some(&strand) = strands.get(&id) {
                        strand
                    } else {
                        let strand = soup.read_strand(topo, id, &mut corners)?;
                        strands.insert(id, strand);
                        strand
                    };
                    let image = coedge.pcurve().map(|pcurve| Image {
                        pcurve: pcurve.clone(),
                        winding: coedge.periodic_winding(),
                    });
                    uses.push(Use {
                        strand,
                        forward: coedge.is_forward() != contradicts,
                        image: image.filter(|_| !contradicts),
                    });
                }
                if contradicts {
                    uses.reverse();
                }
                loops.push(uses);
            }
            soup.patches.push(Patch {
                surface: face.surface().clone(),
                reversed: face.is_reversed(),
                loops,
                source: Some(face_id),
            });
        }
        Ok(soup)
    }

    fn read_strand(
        &mut self,
        topo: &Topology,
        id: EdgeId,
        corners: &mut DetHashMap<VertexId, usize>,
    ) -> Result<usize, OperationsError> {
        let edge = topo.edge(id)?;
        let mut ends = [0; 2];
        for (end, vertex) in ends.iter_mut().zip([edge.start(), edge.end()]) {
            *end = if let Some(&corner) = corners.get(&vertex) {
                corner
            } else {
                let read = topo.vertex(vertex)?;
                self.corners.push(Corner {
                    point: read.point(),
                    tolerance: read.tolerance(),
                });
                corners.insert(vertex, self.corners.len() - 1);
                self.corners.len() - 1
            };
        }
        // Its ends alone do not say which part of a curve an edge is: two
        // points of a circle bound two arcs.
        let trim = edge
            .strict_domain()
            .map_err(|error| OperationsError::InvalidInput {
                reason: format!("an edge does not say which part of its curve it is: {error}"),
            })?;
        self.strands.push(Strand {
            curve: edge.curve().clone(),
            trim,
            ends,
            tolerance: edge.tolerance(),
            untouched: true,
        });
        Ok(self.strands.len() - 1)
    }

    /// The point of `strand` a share `fraction` of its trim along.
    pub(super) fn at(&self, strand: usize, fraction: f64) -> Point3 {
        let strand = &self.strands[strand];
        self.evaluate(
            strand,
            (strand.trim.1 - strand.trim.0).mul_add(fraction, strand.trim.0),
        )
    }

    pub(super) fn evaluate(&self, strand: &Strand, t: f64) -> Point3 {
        strand.curve.evaluate_with_endpoints(
            t,
            self.corners[strand.ends[0]].point,
            self.corners[strand.ends[1]].point,
        )
    }

    /// Unit direction of `strand` at `fraction`, the way it runs.
    pub(super) fn direction(&self, strand: usize, fraction: f64) -> Vec3 {
        let strand = &self.strands[strand];
        let t = (strand.trim.1 - strand.trim.0).mul_add(fraction, strand.trim.0);
        let along = strand.curve.tangent_with_endpoints(
            t,
            self.corners[strand.ends[0]].point,
            self.corners[strand.ends[1]].point,
        );
        if strand.trim.1 < strand.trim.0 {
            -along
        } else {
            along
        }
    }

    /// How often each strand is used.
    pub(super) fn counts(&self) -> Vec<usize> {
        let mut counts = vec![0; self.strands.len()];
        for used in self
            .patches
            .iter()
            .flat_map(|patch| patch.loops.iter().flatten())
        {
            counts[used.strand] += 1;
        }
        counts
    }

    /// The patches that use each strand, one entry a use.
    pub(super) fn patches_of_strands(&self) -> Vec<Vec<usize>> {
        let mut patches = vec![Vec::new(); self.strands.len()];
        for (index, patch) in self.patches.iter().enumerate() {
            for used in patch.loops.iter().flatten() {
                patches[used.strand].push(index);
            }
        }
        patches
    }

    /// Groups of patches held together by strands they share.
    pub(super) fn components(&self) -> Vec<Vec<usize>> {
        let mut strands = self.patches_of_strands();
        let mut group = vec![usize::MAX; self.patches.len()];
        let mut components = Vec::new();
        for first in 0..self.patches.len() {
            if group[first] != usize::MAX {
                continue;
            }
            group[first] = components.len();
            let mut members = vec![first];
            let mut next = 0;
            while let Some(&patch) = members.get(next) {
                next += 1;
                for used in self.patches[patch].loops.iter().flatten() {
                    // All of a strand are reached at once.
                    for other in std::mem::take(&mut strands[used.strand]) {
                        if group[other] == usize::MAX {
                            group[other] = components.len();
                            members.push(other);
                        }
                    }
                }
            }
            components.push(members);
        }
        components
    }

    /// Allocate `patches` as faces that share what the soup shares.
    pub(super) fn build(
        &self,
        topo: &mut Topology,
        patches: &[usize],
    ) -> Result<Vec<FaceId>, OperationsError> {
        let mut vertices: DetHashMap<usize, VertexId> = DetHashMap::default();
        let mut edges: DetHashMap<usize, EdgeId> = DetHashMap::default();
        let mut faces = Vec::with_capacity(patches.len());
        for &index in patches {
            let patch = &self.patches[index];
            let mut wires = Vec::with_capacity(patch.loops.len());
            for uses in &patch.loops {
                let mut oriented = Vec::with_capacity(uses.len());
                for used in uses {
                    let edge = if let Some(&edge) = edges.get(&used.strand) {
                        edge
                    } else {
                        let edge = self.build_edge(topo, used.strand, &mut vertices)?;
                        edges.insert(used.strand, edge);
                        edge
                    };
                    oriented.push(OrientedEdge::new(edge, used.forward));
                }
                wires.push(topo.add_wire(Wire::new(oriented, true)?));
            }
            let Some((&outer, inner)) = wires.split_first() else {
                return Err(OperationsError::InvalidInput {
                    reason: "a face without a boundary cannot be joined to others".into(),
                });
            };
            let surface = patch.surface.clone();
            let face = topo.add_face(if patch.reversed {
                Face::new_reversed(outer, inner.to_vec(), surface)
            } else {
                Face::new(outer, inner.to_vec(), surface)
            });
            for (index, uses) in patch.loops.iter().enumerate() {
                let own = topo.face(face)?.boundary_loops()[index];
                for (place, used) in uses.iter().enumerate() {
                    let Some(image) = used
                        .image
                        .as_ref()
                        .filter(|_| self.strands[used.strand].untouched)
                    else {
                        continue;
                    };
                    let coedge = topo.face_loop(own)?.coedges()[place];
                    topo.set_coedge_pcurve(coedge, image.pcurve.clone())?;
                    topo.set_coedge_periodic_winding(coedge, image.winding)?;
                }
            }
            faces.push(face);
        }
        Ok(faces)
    }

    fn build_edge(
        &self,
        topo: &mut Topology,
        strand: usize,
        vertices: &mut DetHashMap<usize, VertexId>,
    ) -> Result<EdgeId, OperationsError> {
        let strand = &self.strands[strand];
        let [start, end] = strand.ends.map(|corner| {
            *vertices.entry(corner).or_insert_with(|| {
                let Corner { point, tolerance } = self.corners[corner];
                topo.add_vertex(Vertex::new(point, tolerance))
            })
        });
        let mut edge = Edge::new(start, end, strand.curve.clone());
        if !matches!(strand.curve, EdgeCurve::Line) {
            edge.set_trim(Some(strand.trim));
        }
        edge.set_tolerance(strand.tolerance)?;
        Ok(topo.add_edge(edge))
    }
}

/// The point of `surface` nearest `point`, and the normal there.
pub(super) fn foot(surface: &FaceSurface, point: Point3) -> Option<(Point3, Vec3)> {
    if let FaceSurface::Plane { normal, d } = surface {
        let length = normal.length();
        let unit = *normal * length.recip();
        let height = (point - Point3::new(0.0, 0.0, 0.0)).dot(unit) - d / length;
        return Some((point - unit * height, unit));
    }
    let (u, v) = surface.project_point(point)?;
    Some((surface.evaluate(u, v)?, surface.normal(u, v)))
}
