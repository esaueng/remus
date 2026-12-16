// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! `PCurve` — 2D parametric curves on surfaces, stored per edge **use**.
//!
//! A pcurve represents an edge's geometry projected into a face's surface
//! parameter space (u, v). `PCurves` are essential for exact boolean
//! operations, surface trimming, and proper I/O with STEP/IGES formats.
//!
//! # Per-use storage (RFC 0002, Stage 2 authority flip)
//!
//! The p-curve itself lives on [`Coedge`](crate::coedge::Coedge). This module
//! keeps only the compatibility index from `(edge, face, orientation)` to the
//! authoritative coedge. A periodic face's seam therefore retains two
//! independent branches without duplicating geometry in a registry.
//!
//! The registry itself is raw storage, internal to the crate. Public access
//! goes through [`Topology`](crate::Topology): the oriented methods
//! (`pcurve_oriented`, `set_pcurve_oriented`, …) address a use exactly, and
//! the `(edge, face)` convenience methods (`pcurve`, `set_pcurve`, …)
//! resolve the single use — failing closed with
//! [`TopologyError::SeamPcurveAmbiguous`](crate::TopologyError::SeamPcurveAmbiguous)
//! when both branches are present, instead of answering arbitrarily.

use remus_math::compact_sort::CompactSort;
use std::collections::HashSet;
use std::collections::hash_map::Entry;

use remus_math::curves2d::Curve2D;
use remus_math::det_hash::DetHashMap;

use crate::coedge::CoedgeId;
use crate::edge::EdgeId;
use crate::face::FaceId;

/// Key identifying one pcurve use: which edge, on which face, traversed in
/// which direction.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PCurveKey {
    /// The edge this pcurve belongs to.
    pub edge: EdgeId,
    /// The face whose surface parameter space the pcurve lives in.
    pub face: FaceId,
    /// The traversal orientation of this use relative to the edge's
    /// natural direction. Distinguishes the two branches of a seam edge.
    pub forward: bool,
}

/// Hashes the use as one packed word rather than three field writes.
///
/// Every face allocation indexes one key per boundary use, and the
/// byte-wise registry hasher costs one step per written byte, so packing
/// halves the hash work on the construction hot path. Equal keys pack to
/// equal words, which is all `Hash` must guarantee; distinct keys may share
/// a word (the map compares keys with `Eq`).
impl std::hash::Hash for PCurveKey {
    fn hash<H: std::hash::Hasher>(&self, state: &mut H) {
        let edge = self.edge.index() as u64;
        let face = self.face.index() as u64;
        state.write_u64(((edge << 1) | u64::from(self.forward)) ^ face.rotate_left(32));
    }
}

impl PCurveKey {
    /// Creates a new pcurve use key.
    #[must_use]
    pub const fn new(edge: EdgeId, face: FaceId, forward: bool) -> Self {
        Self {
            edge,
            face,
            forward,
        }
    }
}

/// A 2D parametric curve on a surface, with parameter bounds.
///
/// The curve is defined in the face's surface (u, v) parameter space.
/// The parameter range `[t_start, t_end]` maps to the edge's 3D start
/// and end vertices (respecting orientation).
#[derive(Debug, Clone)]
pub struct PCurve {
    /// The 2D curve in surface parameter space.
    curve: Curve2D,
    /// Start parameter on the 2D curve.
    t_start: f64,
    /// End parameter on the 2D curve.
    t_end: f64,
}

impl PCurve {
    /// Creates a new pcurve.
    #[must_use]
    pub const fn new(curve: Curve2D, t_start: f64, t_end: f64) -> Self {
        Self {
            curve,
            t_start,
            t_end,
        }
    }

    /// Returns a reference to the 2D curve.
    #[must_use]
    pub const fn curve(&self) -> &Curve2D {
        &self.curve
    }

    /// Returns the start parameter.
    #[must_use]
    pub const fn t_start(&self) -> f64 {
        self.t_start
    }

    /// Returns the end parameter.
    #[must_use]
    pub const fn t_end(&self) -> f64 {
        self.t_end
    }

    /// Evaluates the pcurve at parameter `t`.
    #[must_use]
    pub fn evaluate(&self, t: f64) -> remus_math::vec::Point2 {
        self.curve.evaluate(t)
    }
}

/// Compatibility index from the historical per-use key to the authoritative
/// coedge. Access goes through [`Topology`](crate::Topology)'s pcurve methods.
///
/// Every face allocation indexes one entry per boundary use, so the key hash
/// sits on the construction hot path. The fixed-seed FNV map hashes these
/// integer keys several times faster than the std SipHash map. No consumer
/// depends on iteration order (queries sort, removals go by key or `retain`,
/// and `Debug` renders sorted); the hasher is not DoS-resistant, which is fine for keys
/// that are arena handles minted by this topology, never external input.
#[derive(Default, Clone)]
pub struct PCurveRegistry {
    uses: DetHashMap<PCurveKey, CoedgeId>,
}

impl std::fmt::Debug for PCurveRegistry {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        // Rollback rebuilds this map; diagnostics must not depend on its hash seed.
        let Self { uses } = self;
        let mut uses: Vec<_> = uses.iter().collect();
        uses.compact_sort_by_key(|(key, _)| (key.edge.index(), key.face.index(), key.forward));
        f.debug_struct("PCurveRegistry")
            .field("uses", &uses)
            .finish()
    }
}

impl PCurveRegistry {
    /// Creates a new, empty pcurve registry.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Indexes one authoritative coedge use.
    pub(crate) fn index_use(
        &mut self,
        edge: EdgeId,
        face: FaceId,
        forward: bool,
        coedge: CoedgeId,
    ) {
        self.uses
            .insert(PCurveKey::new(edge, face, forward), coedge);
    }

    /// Indexes one use after `before` has seen its previous value, with a
    /// single key lookup; an `Err` from `before` writes nothing.
    ///
    /// `before` may only fail for an occupied key. `entry` grows the table
    /// for a vacant key before `before` runs (an occupied key never grows,
    /// so a refused overwrite leaves the registry untouched), and growth
    /// timing differs from `insert`'s for an occupied key on a full table.
    /// Neither is observable as long as every consumer of the map stays
    /// iteration-order independent (sorted, `retain`, or sorted `Debug`).
    pub(crate) fn upsert_use<E>(
        &mut self,
        key: PCurveKey,
        coedge: CoedgeId,
        before: impl FnOnce(Option<CoedgeId>) -> Result<(), E>,
    ) -> Result<(), E> {
        match self.uses.entry(key) {
            Entry::Occupied(mut entry) => {
                before(Some(*entry.get()))?;
                entry.insert(coedge);
            }
            Entry::Vacant(entry) => {
                before(None)?;
                entry.insert(coedge);
            }
        }
        Ok(())
    }

    /// Resolves one indexed use.
    pub(crate) fn get_use(&self, edge: EdgeId, face: FaceId, forward: bool) -> Option<CoedgeId> {
        self.uses.get(&PCurveKey::new(edge, face, forward)).copied()
    }

    /// The indexed uses of `edge` on `face`: `(forward, coedge)` per entry,
    /// forward branch first. At most two entries.
    pub(crate) fn uses_on_face(&self, edge: EdgeId, face: FaceId) -> Vec<(bool, CoedgeId)> {
        [true, false]
            .into_iter()
            .filter_map(|forward| {
                self.get_use(edge, face, forward)
                    .map(|use_id| (forward, use_id))
            })
            .collect()
    }

    /// Removes pcurves whose edge or face has been retired.
    pub(crate) fn remove_for_retired_entities(
        &mut self,
        retired_edges: &HashSet<EdgeId>,
        retired_faces: &HashSet<FaceId>,
    ) {
        self.uses.retain(|key, _| {
            !retired_edges.contains(&key.edge) && !retired_faces.contains(&key.face)
        });
    }

    /// Removes every index entry for one face with a pass over the whole
    /// registry: the oracle for removing a face's listed keys (tests).
    #[cfg(test)]
    pub(crate) fn remove_face(&mut self, face: FaceId) {
        self.uses.retain(|key, _| key.face != face);
    }

    /// Removes one indexed use. Absent keys are a silent no-op.
    pub(crate) fn remove_key(&mut self, key: PCurveKey) {
        self.uses.remove(&key);
    }

    /// Every indexed use, in unspecified order.
    pub(crate) fn raw_uses(&self) -> impl Iterator<Item = (PCurveKey, CoedgeId)> + '_ {
        self.uses.iter().map(|(key, coedge)| (*key, *coedge))
    }

    /// Returns the number of indexed coedge uses, including uses without a
    /// stored pcurve.
    #[must_use]
    pub fn len(&self) -> usize {
        self.uses.len()
    }

    /// Returns true if the compatibility use index is empty.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.uses.is_empty()
    }

    /// All stored uses for a given face.
    pub(crate) fn uses_for_face(&self, face: FaceId) -> Vec<(EdgeId, bool, CoedgeId)> {
        let mut out: Vec<_> = self
            .uses
            .iter()
            .filter(|(k, _)| k.face == face)
            .map(|(k, v)| (k.edge, k.forward, *v))
            .collect();
        out.compact_sort_by_key(|(e, forward, _)| (e.index(), !forward));
        out
    }

    /// All stored uses for a given edge.
    pub(crate) fn uses_for_edge(&self, edge: EdgeId) -> Vec<(FaceId, bool, CoedgeId)> {
        let mut out: Vec<_> = self
            .uses
            .iter()
            .filter(|(k, _)| k.edge == edge)
            .map(|(k, v)| (k.face, k.forward, *v))
            .collect();
        out.compact_sort_by_key(|(f, forward, _)| (f.index(), !forward));
        out
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod tests {
    use remus_math::curves2d::{Curve2D, Line2D, NurbsCurve2D};
    use remus_math::vec::{Point2, Point3, Vec2};

    use crate::edge::{Edge, EdgeCurve, EdgeId};
    use crate::face::{Face, FaceId, FaceSurface};
    use crate::topology::Topology;
    use crate::vertex::Vertex;
    use crate::wire::{OrientedEdge, Wire};

    use super::*;

    #[test]
    fn registry_debug_is_independent_of_map_rebuild_order() {
        let (topo, edge, face) = make_simple_topology();
        let coedge = topo.coedges_of_edge(edge)[0];
        let mut first = PCurveRegistry::new();
        first.index_use(edge, face, true, coedge);
        first.index_use(edge, face, false, coedge);
        let mut second = PCurveRegistry::new();
        second.index_use(edge, face, false, coedge);
        second.index_use(edge, face, true, coedge);
        assert_eq!(format!("{first:?}"), format!("{second:?}"));
        second.uses.remove(&PCurveKey::new(edge, face, true));
        assert_ne!(format!("{first:?}"), format!("{second:?}"));
    }

    fn make_simple_topology() -> (Topology, EdgeId, FaceId) {
        let mut topo = Topology::new();

        let v0 = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
        let v1 = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        let v2 = topo.add_vertex(Vertex::new(Point3::new(1.0, 1.0, 0.0), 1e-7));

        let e0 = topo.add_edge(Edge::new(v0, v1, EdgeCurve::Line));
        let e1 = topo.add_edge(Edge::new(v1, v2, EdgeCurve::Line));
        let e2 = topo.add_edge(Edge::new(v2, v0, EdgeCurve::Line));

        let wire = Wire::new(
            vec![
                OrientedEdge::new(e0, true),
                OrientedEdge::new(e1, true),
                OrientedEdge::new(e2, true),
            ],
            true,
        )
        .unwrap();
        let wire_id = topo.add_wire(wire);

        let face = Face::new(
            wire_id,
            vec![],
            FaceSurface::Plane {
                normal: remus_math::vec::Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        );
        let face_id = topo.add_face(face);

        (topo, e0, face_id)
    }

    fn line_pcurve(x0: f64, y0: f64, dx: f64, dy: f64) -> PCurve {
        PCurve::new(
            Curve2D::Line(Line2D::new(Point2::new(x0, y0), Vec2::new(dx, dy)).unwrap()),
            0.0,
            1.0,
        )
    }

    #[test]
    fn set_and_get_pcurve_resolves_the_single_use() {
        let (mut topo, edge_id, face_id) = make_simple_topology();

        topo.set_pcurve(edge_id, face_id, line_pcurve(0.0, 0.0, 1.0, 0.0))
            .unwrap();

        assert!(topo.has_pcurve(edge_id, face_id).unwrap());
        let pc = topo.pcurve(edge_id, face_id).unwrap().unwrap();
        assert!((pc.t_start() - 0.0).abs() < f64::EPSILON);
        assert!((pc.t_end() - 1.0).abs() < f64::EPSILON);
        // Stored under the wire's actual use orientation (forward here).
        assert!(topo.pcurve_oriented(edge_id, face_id, true).is_some());
        assert!(topo.pcurve_oriented(edge_id, face_id, false).is_none());
    }

    #[test]
    fn pcurve_evaluate() {
        let pcurve = line_pcurve(0.0, 0.0, 1.0, 0.0);
        let p = pcurve.evaluate(0.5);
        assert!((p.x() - 0.5).abs() < 1e-10);
        assert!((p.y() - 0.0).abs() < 1e-10);
    }

    #[test]
    fn remove_pcurve_round_trip() {
        let (mut topo, edge_id, face_id) = make_simple_topology();
        topo.set_pcurve(edge_id, face_id, line_pcurve(0.0, 0.0, 1.0, 0.0))
            .unwrap();
        assert!(topo.has_pcurve(edge_id, face_id).unwrap());
        assert!(topo.remove_pcurve(edge_id, face_id).unwrap().is_some());
        assert!(!topo.has_pcurve(edge_id, face_id).unwrap());
    }

    #[test]
    fn pcurves_for_face_reports_uses() {
        let (mut topo, edge_id, face_id) = make_simple_topology();
        topo.set_pcurve(edge_id, face_id, line_pcurve(0.0, 0.0, 1.0, 0.0))
            .unwrap();
        let uses = topo.pcurves_for_face(face_id);
        assert_eq!(uses.len(), 1);
        assert_eq!(uses[0].0, edge_id);
        assert!(uses[0].1, "stored under the forward use");
    }

    /// A second, independent planar triangle face in the same topology.
    fn extra_triangle_face(topo: &mut Topology) -> FaceId {
        let v0 = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 2.0), 1e-7));
        let v1 = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 2.0), 1e-7));
        let v2 = topo.add_vertex(Vertex::new(Point3::new(0.0, 1.0, 2.0), 1e-7));
        let e0 = topo.add_edge(Edge::new(v0, v1, EdgeCurve::Line));
        let e1 = topo.add_edge(Edge::new(v1, v2, EdgeCurve::Line));
        let e2 = topo.add_edge(Edge::new(v2, v0, EdgeCurve::Line));
        let wire = topo.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(e0, true),
                    OrientedEdge::new(e1, true),
                    OrientedEdge::new(e2, true),
                ],
                true,
            )
            .unwrap(),
        );
        topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Plane {
                normal: remus_math::vec::Vec3::new(0.0, 0.0, 1.0),
                d: 2.0,
            },
        ))
    }

    #[test]
    fn registry_len_and_is_empty_track_indexed_uses() {
        let (topo, edge, face) = make_simple_topology();
        let coedge = topo.coedges_of_edge(edge)[0];

        let mut registry = PCurveRegistry::new();
        assert!(registry.is_empty(), "a fresh registry indexes nothing");
        assert_eq!(registry.len(), 0);

        // Two entries: neither the `0` nor the `1` constant matches.
        registry.index_use(edge, face, true, coedge);
        registry.index_use(edge, face, false, coedge);
        assert!(!registry.is_empty(), "an indexed use makes it non-empty");
        assert_eq!(registry.len(), 2);
    }

    #[test]
    fn remove_face_drops_exactly_that_face_and_keeps_the_others() {
        let (mut topo, edge, face_a) = make_simple_topology();
        let face_b = extra_triangle_face(&mut topo);
        assert_ne!(face_a, face_b);
        let coedge = topo.coedges_of_edge(edge)[0];

        let mut registry = PCurveRegistry::new();
        registry.index_use(edge, face_a, true, coedge);
        registry.index_use(edge, face_b, true, coedge);
        assert_eq!(registry.len(), 2);

        registry.remove_face(face_a);
        assert_eq!(registry.len(), 1, "one entry removed, one retained");
        assert!(
            registry.get_use(edge, face_a, true).is_none(),
            "the removed face keeps no index entry"
        );
        assert_eq!(
            registry.get_use(edge, face_b, true),
            Some(coedge),
            "an unrelated face's entry survives"
        );
    }

    #[test]
    fn removing_a_faces_listed_keys_matches_the_whole_registry_removal() {
        let (mut topo, edge, face) = make_simple_topology();
        let mut faces = vec![face];
        for _ in 0..4 {
            faces.push(extra_triangle_face(&mut topo));
        }
        let edges: Vec<_> = topo.edges().iter().map(|(id, _)| id).collect();
        let coedge = topo.coedges_of_edge(edge)[0];
        let mut registry = PCurveRegistry::new();
        for (i, &face) in faces.iter().enumerate() {
            for (j, &edge) in edges.iter().enumerate() {
                // Sparse, with seam pairs (both branches) on some uses.
                if (i + j) % 3 != 0 {
                    registry.index_use(edge, face, true, coedge);
                }
                if (i * j) % 4 == 1 {
                    registry.index_use(edge, face, false, coedge);
                }
            }
        }
        for &face in &faces {
            let mut whole = registry.clone();
            whole.remove_face(face);
            let mut listed = registry.clone();
            for (edge, forward, _) in listed.uses_for_face(face) {
                listed.remove_key(PCurveKey::new(edge, face, forward));
            }
            assert_eq!(format!("{listed:?}"), format!("{whole:?}"));
            assert_eq!(listed.len(), whole.len());
            assert!(listed.uses_for_face(face).is_empty());
        }
    }

    #[test]
    fn remove_for_retired_entities_drops_an_entry_when_either_side_retires() {
        let (mut topo, edge, face_a) = make_simple_topology();
        let face_b = extra_triangle_face(&mut topo);
        let coedge = topo.coedges_of_edge(edge)[0];

        let no_edges: HashSet<EdgeId> = HashSet::new();
        let no_faces: HashSet<FaceId> = HashSet::new();
        let retired_edge: HashSet<EdgeId> = std::iter::once(edge).collect();
        let retired_face_a: HashSet<FaceId> = std::iter::once(face_a).collect();
        let retired_face_b: HashSet<FaceId> = std::iter::once(face_b).collect();

        // Only the edge retired — the live face must not rescue the entry.
        let mut registry = PCurveRegistry::new();
        registry.index_use(edge, face_a, true, coedge);
        registry.remove_for_retired_entities(&retired_edge, &no_faces);
        assert!(
            registry.is_empty(),
            "a retired edge drops the entry even though its face is live"
        );

        // Only the face retired — the live edge must not rescue the entry.
        let mut registry = PCurveRegistry::new();
        registry.index_use(edge, face_a, true, coedge);
        registry.remove_for_retired_entities(&no_edges, &retired_face_a);
        assert!(
            registry.is_empty(),
            "a retired face drops the entry even though its edge is live"
        );

        // Neither side retired — the entry survives.
        let mut registry = PCurveRegistry::new();
        registry.index_use(edge, face_a, true, coedge);
        registry.remove_for_retired_entities(&no_edges, &retired_face_b);
        assert_eq!(registry.len(), 1, "an unrelated retirement changes nothing");
    }

    #[test]
    fn nurbs_pcurve() {
        let curve = NurbsCurve2D::from_line(Point2::new(0.0, 0.0), Point2::new(1.0, 1.0)).unwrap();
        let pcurve = PCurve::new(Curve2D::Nurbs(curve), 0.0, 1.0);

        let p = pcurve.evaluate(0.5);
        assert!((p.x() - 0.5).abs() < 1e-10);
        assert!((p.y() - 0.5).abs() < 1e-10);
    }
}

/// The periodic-seam tests from RFC 0002 — **flipped** from characterizing
/// the defect (PR #10) to proving the fix, exactly as each test's comment
/// promised. One seam edge, one face, two independent parameter-space
/// branches.
#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod seam_characterization {
    use remus_math::curves::Circle3D;
    use remus_math::curves2d::{Curve2D, Line2D};
    use remus_math::surfaces::CylindricalSurface;
    use remus_math::vec::{Point2, Point3, Vec2, Vec3};

    use crate::TopologyError;
    use crate::edge::{Edge, EdgeCurve, EdgeId};
    use crate::face::{Face, FaceId, FaceSurface};
    use crate::pcurve::PCurve;
    use crate::topology::Topology;
    use crate::vertex::Vertex;
    use crate::wire::{OrientedEdge, Wire};

    /// A unit cylinder's side face whose boundary wire uses one vertical
    /// seam edge twice: forward on the u = 0 branch, reversed at u = 2π.
    fn make_cylinder_side_face_with_seam() -> (Topology, EdgeId, FaceId) {
        let mut topo = Topology::new();

        let v_bottom = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        let v_top = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 1.0), 1e-7));

        let seam = topo.add_edge(Edge::new(v_bottom, v_top, EdgeCurve::Line));
        let bottom = topo.add_edge(Edge::new(
            v_bottom,
            v_bottom,
            EdgeCurve::Circle(
                Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap(),
            ),
        ));
        let top = topo.add_edge(Edge::new(
            v_top,
            v_top,
            EdgeCurve::Circle(
                Circle3D::new(Point3::new(0.0, 0.0, 1.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap(),
            ),
        ));

        let wire_id = topo.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(seam, true),
                    OrientedEdge::new(top, true),
                    OrientedEdge::new(seam, false),
                    OrientedEdge::new(bottom, false),
                ],
                true,
            )
            .unwrap(),
        );

        let face_id = topo.add_face(Face::new(
            wire_id,
            vec![],
            FaceSurface::Cylinder(
                CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0)
                    .unwrap(),
            ),
        ));

        (topo, seam, face_id)
    }

    fn branch_pcurve(u: f64, upward: bool) -> PCurve {
        let (y0, dy) = if upward { (0.0, 1.0) } else { (1.0, -1.0) };
        PCurve::new(
            Curve2D::Line(Line2D::new(Point2::new(u, y0), Vec2::new(0.0, dy)).unwrap()),
            0.0,
            1.0,
        )
    }

    #[test]
    fn both_seam_branches_are_retained_independently() {
        // FLIPPED from "second_seam_pcurve_silently_replaces_the_first":
        // coedge-hosted storage retains both parameter-space branches.
        const TAU: f64 = std::f64::consts::TAU;
        let (mut topo, seam, face_id) = make_cylinder_side_face_with_seam();

        topo.set_pcurve_oriented(seam, face_id, true, branch_pcurve(0.0, true))
            .unwrap();
        topo.set_pcurve_oriented(seam, face_id, false, branch_pcurve(TAU, false))
            .unwrap();

        assert_eq!(topo.num_pcurves(), 2, "both branches stored");
        let at_zero = topo.pcurve_oriented(seam, face_id, true).unwrap();
        let at_tau = topo.pcurve_oriented(seam, face_id, false).unwrap();
        assert!((at_zero.evaluate(0.0).x() - 0.0).abs() < 1e-12);
        assert!((at_tau.evaluate(0.0).x() - TAU).abs() < 1e-12);
    }

    #[test]
    fn edge_face_access_on_a_seam_fails_closed() {
        // FLIPPED: the (edge, face) pair no longer answers arbitrarily on a
        // seam — every unoriented accessor returns the typed ambiguity.
        const TAU: f64 = std::f64::consts::TAU;
        let (mut topo, seam, face_id) = make_cylinder_side_face_with_seam();

        // set_pcurve refuses before any entry exists: the WIRE uses the
        // edge twice, so the pair cannot identify a use.
        assert!(matches!(
            topo.set_pcurve(seam, face_id, branch_pcurve(0.0, true)),
            Err(TopologyError::SeamPcurveAmbiguous { .. })
        ));

        topo.set_pcurve_oriented(seam, face_id, true, branch_pcurve(0.0, true))
            .unwrap();
        topo.set_pcurve_oriented(seam, face_id, false, branch_pcurve(TAU, false))
            .unwrap();

        assert!(matches!(
            topo.pcurve(seam, face_id),
            Err(TopologyError::SeamPcurveAmbiguous { .. })
        ));
        assert!(matches!(
            topo.has_pcurve(seam, face_id),
            Err(TopologyError::SeamPcurveAmbiguous { .. })
        ));
        assert!(matches!(
            topo.remove_pcurve(seam, face_id),
            Err(TopologyError::SeamPcurveAmbiguous { .. })
        ));
    }

    #[test]
    fn per_edge_query_reports_both_uses() {
        // FLIPPED from "pcurves_for_edge_reports_one_use_for_a_seam_edge":
        // consumers walking the edge's pcurves now see the whole seam.
        const TAU: f64 = std::f64::consts::TAU;
        let (mut topo, seam, face_id) = make_cylinder_side_face_with_seam();
        topo.set_pcurve_oriented(seam, face_id, true, branch_pcurve(0.0, true))
            .unwrap();
        topo.set_pcurve_oriented(seam, face_id, false, branch_pcurve(TAU, false))
            .unwrap();

        assert_eq!(topo.pcurves_for_edge(seam).len(), 2);
        assert_eq!(topo.pcurves_for_face(face_id).len(), 2);
    }

    #[test]
    fn coedges_resolve_their_own_branch() {
        // The authoritative use identity is also the pcurve storage identity;
        // tuple access below is only a compatibility adapter.
        const TAU: f64 = std::f64::consts::TAU;
        let (mut topo, seam, face_id) = make_cylinder_side_face_with_seam();
        let uses = topo.coedges_of_edge(seam);
        assert_eq!(uses.len(), 2);
        for &coedge_id in &uses {
            let forward = topo.coedge(coedge_id).unwrap().is_forward();
            let branch = if forward {
                branch_pcurve(0.0, true)
            } else {
                branch_pcurve(TAU, false)
            };
            assert!(topo.set_coedge_pcurve(coedge_id, branch).unwrap().is_none());
        }
        for coedge_id in uses {
            let forward = topo.coedge(coedge_id).unwrap().is_forward();
            let pc = topo.coedge_pcurve(coedge_id).unwrap().unwrap();
            let expected_u = if forward { 0.0 } else { TAU };
            assert!(
                (pc.evaluate(0.0).x() - expected_u).abs() < 1e-12,
                "each coedge use resolves its own parameter-space branch"
            );
            assert_eq!(
                topo.pcurve_oriented(seam, face_id, forward)
                    .unwrap()
                    .evaluate(0.0)
                    .x()
                    .to_bits(),
                expected_u.to_bits()
            );
        }
    }

    #[test]
    fn seam_ambiguity_diagnostic_is_pinned() {
        use remus_math::diagnostic::{FailureCategory, ToDiagnostic};
        let (topo, seam, face_id) = make_cylinder_side_face_with_seam();
        drop(topo);
        let d = TopologyError::SeamPcurveAmbiguous {
            edge: seam,
            face: face_id,
        }
        .diagnostic();
        assert_eq!(d.category(), FailureCategory::InvalidTopology);
        assert_eq!(d.code(), "seam_pcurve_ambiguous");
    }
}
