//! What a solid just built says against itself.
//!
//! The reader builds each face as the file states it. Three contradictions
//! survive that and change what the body measures:
//!
//! - an edge does not lie on the surface of a face it bounds. The face is
//!   then not the region its boundary encloses, two faces meeting there
//!   leave a gap or overlap, and different ways to measure the body give
//!   different answers. A trimmed surface's `PCURVE`s are held to their
//!   edges only at the ends, and an edge without one was held to nothing;
//! - the shell of a solid is not closed: a face is missing, or two faces
//!   that should meet do not. The body encloses nothing, and its volume
//!   depends on where it stands;
//! - a face's normal points into the material. ISO 10303-42 asks for the
//!   opposite of every face of a `CLOSED_SHELL`, and a writer that sets one
//!   `ADVANCED_FACE.same_sense` wrong leaves every edge used once each way,
//!   so nothing else in the import can see it, while the volume counts the
//!   face with the wrong sign. The same check finds a shell written inside
//!   out as a whole and a void wound outward.
//!
//! Each is reported ([`StepImportDiagnostic::EdgesOffFaces`],
//! [`StepImportDiagnostic::ShellNotClosed`],
//! [`StepImportDiagnostic::FaceNormalsInward`]) and none is repaired: the
//! solid imports exactly as before.

use std::collections::{HashMap, HashSet};

use remus_math::nurbs::NurbsSurface;
use remus_math::nurbs::projection::{project_point_to_surface, project_point_to_surface_seeded};
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_operations::face_sense::{
    InwardFaces, JoinedEdges, LoopSense, face_loop_sense, faces_folding_back, inward_faces_joined,
    separate_parts,
};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use super::free_edges::{Boundary, FreeEdges, Used, match_free_edges};
use super::{IoError, StepBuilder, StepImportDiagnostic};

/// Boundary uses and control points one body may cost the audit, those of a
/// high degree counting for more. Each is sampled or projected a bounded
/// number of times, so this caps the time a hostile file can spend there; a
/// larger body is imported unaudited. Matching
/// unshared edges and placing normals carry limits of their own
/// (`match_free_edges`, `inward_faces_joined`), past which they say nothing.
const MAX_AUDIT_WORK: usize = 1 << 21;

/// Gap between an edge and its face's surface below which nothing is
/// reported, in millimetres, unless the file declares a coarser uncertainty.
/// Files routinely carry gaps of a micrometre; those of the reported size
/// move a volume or a mesh.
pub(super) const REPORTED_GAP_MM: f64 = 1e-3;

/// Points of an edge measured against a surface, ends left out: they are the
/// vertices, which other checks hold.
const GAP_FRACTIONS: [f64; 3] = [0.25, 0.5, 0.75];

/// Gaps on B-spline surfaces confirmed by a dense search per body, a surface
/// of a high degree counting as several ([`evaluating`]). A gap a single
/// projection finds past this many is not reported.
const MAX_CONFIRMED_GAPS: usize = 64;

/// Whether the shells of a solid enclose something.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Closure {
    /// Every edge bounds two faces that lie on opposite sides of it, or lies
    /// on edges of other faces all along.
    Closed,
    /// Some stretch of an edge bounds one face, or a face hangs inside.
    Open,
    /// Edges bound one face each and matching them costs too much, or faces
    /// use an edge in ways that fit no solid ([`fits_a_solid`]).
    Undecided,
}

/// What the audit found of one solid.
#[derive(Debug, Clone)]
pub(super) struct SolidFinding {
    pub(super) closure: Closure,
    /// Faces whose normal points into the material, of a closed solid.
    pub(super) inward: Vec<FaceId>,
    /// Faces of a closed solid of which that could not be told.
    pub(super) undecided: Vec<FaceId>,
    /// Whether faces of it on a ball or a ring fold back on their neighbours,
    /// so that they are hardly the regions that were meant.
    pub(super) folds_back: bool,
    /// For each face the separate part of the solid it belongs to, if the
    /// body is judged ([`separate_parts`]).
    pub(super) parts: HashMap<FaceId, usize>,
    /// Edges that leave the surface of a face they bound.
    pub(super) off_faces: OffFaces,
}

/// Edges that leave the surface of a face they bound.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub(in crate::step) struct OffFaces {
    /// How many, each counted with every face it leaves.
    pub(in crate::step) edges: usize,
    /// The widest gap, in millimetres.
    pub(in crate::step) gap: f64,
}

impl OffFaces {
    fn of(gaps: &[Gap]) -> Self {
        Self {
            edges: gaps.len(),
            gap: gaps.iter().map(|gap| gap.distance).fold(0.0, f64::max),
        }
    }

    /// Both together.
    pub(in crate::step) fn add(&mut self, other: Self) {
        self.edges += other.edges;
        self.gap = self.gap.max(other.gap);
    }
}

/// Whether the faces round every edge can be those of a solid, once `found`
/// has said which of them look into it.
///
/// An even number of uses says nothing of that: a shell that lacks a face and
/// has every other twice has one of each edge. A face whose outer side points
/// beside it have told is one of a solid. Any other may share an edge with
/// one other face only, and where that one is undecided too, the two have to
/// use the edge in opposite directions, as their normals have it when those
/// that look inward are turned.
pub(super) fn fits_a_solid(
    topo: &Topology,
    faces: &[FaceId],
    joined: &[JoinedEdges],
    found: &InwardFaces,
) -> Result<bool, IoError> {
    /// The uses of an edge: all of them, and those by undecided faces against
    /// and along it.
    #[derive(Default)]
    struct Uses {
        all: usize,
        undecided: [usize; 2],
    }
    if found.undecided.is_empty() {
        return Ok(true);
    }
    let mut uses: HashMap<EdgeId, Uses> = HashMap::new();
    for &face in &found.undecided {
        let contradicts = face_loop_sense(topo, face)? == LoopSense::Contradicts;
        let turned = topo.face(face)?.is_reversed() != contradicts;
        for used in topo.face_oriented_edges(face)? {
            let along = used.is_forward() != turned;
            uses.entry(used.edge()).or_default().undecided[usize::from(along)] += 1;
        }
    }
    for &face in faces {
        for used in topo.face_oriented_edges(face)? {
            if let Some(uses) = uses.get_mut(&used.edge()) {
                uses.all += 1;
            }
        }
    }
    let is_shared = uses
        .values()
        .all(|uses| uses.all <= 2 && uses.undecided.iter().all(|&count| count < 2));
    let is_joined = joined.iter().all(|pair| {
        let [a, b] = pair.edges.map(|edge| uses.get(&edge));
        match (a, b) {
            (Some(a), Some(b)) => (a.undecided == b.undecided) != pair.same_way,
            _ => true,
        }
    });
    Ok(is_shared && is_joined)
}

/// How often a body uses each edge, and how often forward; and what it would
/// cost to audit ([`MAX_AUDIT_WORK`]).
type EdgeUses = (HashMap<EdgeId, (usize, usize)>, usize);

fn edge_uses(topo: &Topology, faces: &[FaceId]) -> Result<EdgeUses, IoError> {
    let mut uses: HashMap<EdgeId, (usize, usize)> = HashMap::new();
    let mut work = 0usize;
    for &face_id in faces {
        let face = topo.face(face_id)?;
        let per_use = if let FaceSurface::Nurbs(surface) = face.surface() {
            work = work.saturating_add(surface.control_points().iter().map(Vec::len).sum());
            evaluating(surface)
        } else {
            1
        };
        for &loop_id in face.boundary_loops() {
            for &coedge_id in topo.face_loop(loop_id)?.coedges() {
                let coedge = topo.coedge(coedge_id)?;
                let edge = coedge.edge();
                let (count, forward) = uses.entry(edge).or_default();
                *count += 1;
                *forward += usize::from(coedge.is_forward() != face.is_reversed());
                work = work.saturating_add(per_use);
                if let EdgeCurve::NurbsCurve(curve) = topo.edge(edge)?.curve() {
                    // A point costs the square of the degree, which the
                    // control points of ordinary curves outweigh.
                    let order = curve.degree().saturating_add(1);
                    work = work
                        .saturating_add(curve.control_points().len())
                        .saturating_add(order.saturating_mul(order) / 16);
                }
            }
        }
    }
    Ok((uses, work))
}

/// The edges of `faces` that leave the surface of one they bound by more than
/// `allowed` millimetres, each face having its own, and more than files
/// routinely do. Too large a body is not looked at.
pub(in crate::step) fn edges_off_faces(
    topo: &Topology,
    faces: &[FaceId],
    allowed: impl Fn(FaceId) -> f64,
) -> Result<OffFaces, IoError> {
    if edge_uses(topo, faces)?.1 > MAX_AUDIT_WORK {
        return Ok(OffFaces::default());
    }
    let gaps = gaps(topo, faces, |face, _| allowed(face).max(REPORTED_GAP_MM))?;
    Ok(OffFaces::of(&gaps))
}

/// Every edge use whose edge leaves the surface of its face by more than
/// `limit`.
fn gaps(
    topo: &Topology,
    faces: &[FaceId],
    limit: impl Fn(FaceId, &Edge) -> f64,
) -> Result<Vec<Gap>, IoError> {
    let mut gaps = Vec::new();
    let mut searches = 0;
    for &face_id in faces {
        let face = topo.face(face_id)?;
        for &loop_id in face.boundary_loops() {
            for &coedge_id in topo.face_loop(loop_id)?.coedges() {
                let edge_id = topo.coedge(coedge_id)?.edge();
                let edge = topo.edge(edge_id)?;
                let start = topo.vertex(edge.start())?.point();
                let end = topo.vertex(edge.end())?.point();
                let (first, last) = stored_range(edge)?;
                let limit = limit(face_id, edge);
                let mut worst: Option<(Vec3, Point3)> = None;
                for fraction in GAP_FRACTIONS {
                    let point = edge.curve().evaluate_with_endpoints(
                        (last - first).mul_add(fraction, first),
                        start,
                        end,
                    );
                    if let Some(offset) = carrier_offset(face.surface(), point)
                        && apart(offset, point) > limit
                        && worst.is_none_or(|(most, _)| offset.length() > most.length())
                    {
                        worst = Some((offset, point));
                    }
                }
                let Some((mut offset, point)) = worst else {
                    continue;
                };
                if let FaceSurface::Nurbs(surface) = face.surface() {
                    let cost = evaluating(surface);
                    if cost > MAX_CONFIRMED_GAPS - searches {
                        continue;
                    }
                    searches += cost;
                    offset = searched_offset(surface, point, offset);
                    if apart(offset, point) <= limit {
                        continue;
                    }
                }
                gaps.push(Gap {
                    face: face_id,
                    edge: edge_id,
                    distance: offset.length(),
                });
            }
        }
    }
    Ok(gaps)
}

/// The widest gap between an edge and a face it bounds.
#[derive(Debug, Clone, Copy)]
struct Gap {
    face: FaceId,
    edge: EdgeId,
    distance: f64,
}

/// The way to `point` from the nearest point of the whole carrier of a face;
/// `None` where it cannot be measured. On a B-spline surface it comes from
/// what one projection found, so it is never shorter than the true distance.
fn carrier_offset(surface: &FaceSurface, point: Point3) -> Option<Vec3> {
    let shorter = |a: Vec3, b: Vec3| if b.length() < a.length() { b } else { a };
    // Along `arm` to a sphere or circle of this radius about its foot, and
    // some way out where the arm is at the middle.
    let to_round = |arm: Vec3, radius: f64, out: Vec3| {
        let length = arm.length();
        if length > 0.0 {
            arm * (1.0 - radius / length)
        } else {
            out * -radius
        }
    };
    let offset = match surface {
        FaceSurface::Plane { normal, d } => {
            let height = (point - Point3::new(0.0, 0.0, 0.0)).dot(*normal) - d;
            *normal * (height / normal.dot(*normal))
        }
        // The radius alone counts: what rounding does along the axis, which
        // may be far from the origin, is no gap.
        FaceSurface::Cylinder(cylinder) => {
            let arm = point - cylinder.origin();
            let out = arm - cylinder.axis() * arm.dot(cylinder.axis());
            to_round(out, cylinder.radius(), cylinder.x_axis())
        }
        FaceSurface::Sphere(sphere) => {
            to_round(point - sphere.center(), sphere.radius(), sphere.x_axis())
        }
        FaceSurface::Cone(cone) => {
            // To the two generators in the point's own meridian plane: the
            // foot by axial height is not the nearest point of a cone, and
            // the lower nappe lies half a turn round from its azimuth.
            // The generators are read as directions: a point a unit from an
            // apex far from the origin is rounded away.
            let (sin_u, cos_u) = cone.project_point(point).0.sin_cos();
            let (sin_a, cos_a) = cone.half_angle().sin_cos();
            let arm = point - cone.apex();
            let radial = cone.x_axis() * cos_u + cone.y_axis() * sin_u;
            let to_generator = |out: f64| {
                let generator = radial * (out * cos_a) + cone.axis() * sin_a;
                arm - generator * arm.dot(generator)
            };
            shorter(to_generator(1.0), to_generator(-1.0))
        }
        FaceSurface::Torus(torus) => {
            // To both circles the tube cuts from the point's own meridian
            // plane: where the tube reaches past the axis, its inner sheet is
            // the far circle's.
            let arm = point - torus.center();
            let out = arm - torus.z_axis() * arm.dot(torus.z_axis());
            let out = out.normalize().unwrap_or_else(|_| torus.x_axis());
            let to_circle = |major: f64| to_round(arm - out * major, torus.minor_radius(), out);
            shorter(
                to_circle(torus.major_radius()),
                to_circle(-torus.major_radius()),
            )
        }
        FaceSurface::Nurbs(surface) => {
            point
                - project_point_to_surface(surface, point, Tolerance::new().linear)
                    .ok()?
                    .point
        }
    };
    offset.length().is_finite().then_some(offset)
}

/// How far apart two points `way` from each other lie, `at` one of them, at
/// the least that the rounding of their coordinates leaves open: each may be
/// a few of its spacings off. That of one far out takes nothing off what lies
/// between them along the others.
pub(super) fn apart(way: Vec3, at: Point3) -> f64 {
    let length = way.length();
    if !length.is_finite() {
        return length;
    }
    let left = |k: usize| (way.0[k].abs() - 2.0 * f64::EPSILON * at.0[k].abs()).max(0.0);
    Vec3::new(left(0), left(1), left(2)).length()
}

/// What a point on a surface costs, against one on a bicubic patch.
fn evaluating(surface: &NurbsSurface) -> usize {
    let [u, v] = [surface.degree_u(), surface.degree_v()].map(|degree| degree.saturating_add(1));
    let products = u
        .saturating_mul(u)
        .saturating_add(v.saturating_mul(v))
        .saturating_add(u.saturating_mul(v));
    (products / 48).max(1)
}

/// [`carrier_offset`] of a B-spline surface by projection from the nearest
/// nodes of a dense grid, no longer than `found`.
fn searched_offset(surface: &NurbsSurface, point: Point3, found: Vec3) -> Vec3 {
    const NODES: u32 = 48;
    const STARTS: usize = 12;
    let ((u0, u1), (v0, v1)) = (surface.domain_u(), surface.domain_v());
    let mut nodes = Vec::new();
    for i in 0..=NODES {
        for j in 0..=NODES {
            let u = (u1 - u0).mul_add(f64::from(i) / f64::from(NODES), u0);
            let v = (v1 - v0).mul_add(f64::from(j) / f64::from(NODES), v0);
            nodes.push((point - surface.evaluate(u, v), (u, v)));
        }
    }
    nodes.sort_by(|a, b| a.0.length().total_cmp(&b.0.length()));
    let mut best = found;
    let mut keep = |offset: Vec3| {
        if offset.length() < best.length() {
            best = offset;
        }
    };
    for &(offset, seed) in nodes.iter().take(STARTS) {
        keep(offset);
        let foot = project_point_to_surface_seeded(surface, point, Tolerance::new().linear, seed);
        if let Ok(foot) = foot {
            keep(point - foot.point);
        }
    }
    best
}

impl StepBuilder<'_> {
    /// Report edges off their faces' surfaces, an open shell or inward face
    /// normals of the solid just built from `brep_id`.
    pub(super) fn audit_solid(&mut self, brep_id: u64, solid_id: SolidId) -> Result<(), IoError> {
        let finding = self.audit_shells(brep_id, solid_id)?;
        self.findings.insert(brep_id, finding);
        Ok(())
    }

    fn audit_shells(&mut self, brep_id: u64, solid_id: SolidId) -> Result<SolidFinding, IoError> {
        let mut off_faces = OffFaces::default();
        let found = |closure, off_faces| SolidFinding {
            closure,
            inward: Vec::new(),
            undecided: Vec::new(),
            folds_back: false,
            parts: HashMap::new(),
            off_faces,
        };
        let faces = solid_faces(self.topo, solid_id)?;
        let (uses, work) = edge_uses(self.topo, &faces)?;
        let hanging = uses.values().any(|&(count, _)| count > 1 && count % 2 == 1);
        if work > MAX_AUDIT_WORK {
            let closure = if hanging {
                Closure::Open
            } else if uses.values().all(|&used| used == (2, 1)) {
                Closure::Closed
            } else {
                Closure::Undecided
            };
            return Ok(SolidFinding {
                parts: self.parts(&faces, &[])?,
                undecided: faces,
                ..found(closure, off_faces)
            });
        }
        let gaps = self.off_faces(&faces)?;
        if let Some(worst) = gaps.iter().max_by(|a, b| a.distance.total_cmp(&b.distance)) {
            off_faces = OffFaces::of(&gaps);
            self.diagnostics.push(StepImportDiagnostic::EdgesOffFaces {
                solid_entity: brep_id,
                face_entity: self
                    .built_faces
                    .iter()
                    .find(|(_, face)| *face == worst.face)
                    .map_or(0, |&(entity, _)| entity),
                edge_curve_entity: self.lowest_edge_curve(&[worst.edge]),
                gap_mm: worst.distance,
                edge_count: gaps.len(),
            });
        }
        let mut boundaries: Vec<Boundary> = Vec::new();
        for &face_id in &faces {
            for (hole, &loop_id) in self.topo.face(face_id)?.boundary_loops().iter().enumerate() {
                let mut boundary = Boundary::new();
                for &coedge_id in self.topo.face_loop(loop_id)?.coedges() {
                    let coedge = self.topo.coedge(coedge_id)?;
                    boundary.push(Used {
                        edge: coedge.edge(),
                        forward: coedge.is_forward(),
                        shared: uses
                            .get(&coedge.edge())
                            .is_none_or(|&(count, _)| count != 1),
                        // The outer one comes first.
                        in_hole: hole > 0,
                    });
                }
                if boundary.iter().any(|used| !used.shared) {
                    boundaries.push(boundary);
                }
            }
        }
        let Some(FreeEdges { open, joined }) =
            match_free_edges(self.topo, &boundaries, self.audit_tolerance)?
        else {
            let closure = if hanging {
                Closure::Open
            } else {
                Closure::Undecided
            };
            return Ok(found(closure, off_faces));
        };
        if !open.is_empty() {
            self.diagnostics.push(StepImportDiagnostic::ShellNotClosed {
                solid_entity: brep_id,
                edge_curve_entity: self.lowest_edge_curve(&open),
                open_edge_count: open.len(),
            });
            // Rays leave an open body through the gap, so their parity says
            // nothing about its normals.
            return Ok(found(Closure::Open, off_faces));
        }
        let found = inward_faces_joined(self.topo, solid_id, &joined)?;
        let closure = if hanging {
            Closure::Open
        } else if fits_a_solid(self.topo, &faces, &joined, &found)? {
            Closure::Closed
        } else {
            Closure::Undecided
        };
        let inward: HashSet<FaceId> = found.inward.iter().copied().collect();
        if let Some(&(face_entity, face)) = self
            .built_faces
            .iter()
            .filter(|(_, face)| inward.contains(face))
            .min_by_key(|(entity, _)| *entity)
        {
            self.diagnostics
                .push(StepImportDiagnostic::FaceNormalsInward {
                    solid_entity: brep_id,
                    face_entity,
                    edge_curve_entity: self.lowest_edge_curve(&self.face_edges(face)?),
                    inward_face_count: found.inward.len(),
                    face_count: faces.len(),
                });
        }
        Ok(SolidFinding {
            closure,
            inward: found.inward,
            undecided: found.undecided,
            folds_back: self.judges_bodies
                && !faces_folding_back(self.topo, solid_id, &joined)?.is_empty(),
            parts: self.parts(&faces, &joined)?,
            off_faces,
        })
    }

    /// The separate part each face belongs to, where the body is judged.
    fn parts(
        &self,
        faces: &[FaceId],
        joined: &[JoinedEdges],
    ) -> Result<HashMap<FaceId, usize>, IoError> {
        if !self.judges_bodies {
            return Ok(HashMap::new());
        }
        let parts = separate_parts(self.topo, faces, joined)?;
        Ok(faces.iter().copied().zip(parts).collect())
    }

    /// Every edge use whose edge leaves its face's surface by more than the
    /// file declares of the body, and [`REPORTED_GAP_MM`].
    ///
    /// A body that is judged is held to no more than [`StepBuilder::most_gap`]
    /// either, and not to what its edges were given when they were built.
    fn off_faces(&self, faces: &[FaceId]) -> Result<Vec<Gap>, IoError> {
        let allowed = self.audit_tolerance.min(self.most_gap).max(REPORTED_GAP_MM);
        gaps(self.topo, faces, |_, edge| {
            if self.judges_bodies {
                allowed
            } else {
                allowed.max(edge.effective_tolerance(0.0))
            }
        })
    }

    /// The lowest `EDGE_CURVE` entity among `edges`; `0` when the reader
    /// synthesized them all.
    fn lowest_edge_curve(&self, edges: &[EdgeId]) -> u64 {
        let edges: HashSet<EdgeId> = edges.iter().copied().collect();
        self.edge_cache
            .iter()
            .filter(|(_, edge)| edges.contains(edge))
            .map(|(&entity, _)| entity)
            .min()
            .unwrap_or(0)
    }

    /// Every edge that bounds `face`.
    fn face_edges(&self, face: FaceId) -> Result<Vec<EdgeId>, IoError> {
        let mut edges = Vec::new();
        for &loop_id in self.topo.face(face)?.boundary_loops() {
            for &coedge in self.topo.face_loop(loop_id)?.coedges() {
                edges.push(self.topo.coedge(coedge)?.edge());
            }
        }
        Ok(edges)
    }
}

/// The parameter range `edge` was built with. The reader stores one on every
/// edge it builds, so there is none to reconstruct here.
pub(super) fn stored_range(edge: &Edge) -> Result<(f64, f64), IoError> {
    edge.strict_domain().map_err(|error| IoError::ParseError {
        reason: format!("edge without a parameter range: {error}"),
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use remus_math::surfaces::{ConicalSurface, ToroidalSurface};

    use super::*;

    /// The generators of a cone are directions, whatever the place of its
    /// apex; both of the point's meridian plane count, on either nappe.
    #[test]
    fn a_cone_is_measured_alike_wherever_its_apex_lies() {
        let axis = Vec3::new(0.0, 0.6, 0.8);
        // A whole number of units out, so that the points are exact there.
        for x in [0.0, 1e6, 1e12] {
            let apex = Point3::new(x, 0.0, 0.0);
            let cone = ConicalSurface::new(apex, axis, 1.1).unwrap();
            let surface = FaceSurface::Cone(cone.clone());
            for (u, v) in [(0.0, 300.0), (2.0, 250.0), (4.0, -200.0)] {
                let on = cone.evaluate(u, v);
                let off = on + cone.normal(u, v) * 0.5;
                let slack = 1e-10_f64.max(8.0 * f64::EPSILON * x);
                let distance = carrier_offset(&surface, on).unwrap().length();
                assert!(distance <= slack, "{x} {u}: {distance}");
                let distance = carrier_offset(&surface, off).unwrap().length();
                assert!((distance - 0.5).abs() <= slack, "{x} {u}: {distance}");
            }
        }
    }

    /// A tube wider than its ring reaches past the axis, where the nearest
    /// circle of the point's meridian plane is the far one.
    #[test]
    fn a_torus_is_measured_on_both_sides_of_its_axis() {
        let center = Point3::new(1.0, -2.0, 3.0);
        for (major, minor) in [(3.0, 5.0), (10.0, 2.0), (4.0, 4.0)] {
            let torus = ToroidalSurface::new(center, major, minor).unwrap();
            let surface = FaceSurface::Torus(torus.clone());
            for step in 0..32 {
                let v = f64::from(step) * std::f64::consts::TAU / 32.0;
                let on = torus.evaluate(0.3, v);
                assert!(
                    carrier_offset(&surface, on).unwrap().length() < 1e-12,
                    "{v}"
                );
                let tube = torus.center()
                    + (torus.evaluate(0.3, 0.0) - torus.center()) * (major / (major + minor));
                let off = tube + (on - tube) * (1.0 + 1e-3);
                let distance = carrier_offset(&surface, off).unwrap().length();
                // Outside this circle's tube, unless the far one is nearer.
                assert!(distance <= minor * 1e-3 + 1e-12, "{v}: {distance}");
                if major > minor {
                    assert!((distance - minor * 1e-3).abs() < 1e-12, "{v}: {distance}");
                }
            }
        }
    }
}
