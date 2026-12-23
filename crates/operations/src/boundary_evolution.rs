//! Result-aware edge and vertex evolution induced from an exact face map
//! (bridge row B18).
//!
//! A face-only [`EvolutionMap`] claims nothing about the boundary: edge and
//! vertex references sever across such an operation even when every face
//! identity is construction-derived. This module closes that gap for
//! operations whose face map is exact and identity-carrying, without
//! re-running or changing the operation's geometry.
//!
//! # Induction by exact incidence
//!
//! Each result edge is characterised by the multiset of result faces that
//! use it (a seam counts its face twice), and each result vertex by the set
//! of result faces around it. Mapping those faces back through the exact
//! `modified` claims gives a source incidence key, which is compared with
//! the keys of the source solid's own edges and vertices, captured before
//! the operation ran:
//!
//! - exactly one source entity with that key: the result entity is a
//!   [`BoundaryEvent::Modified`] piece of it (several result entities naming
//!   one source is a split, and every piece is attributed);
//! - no source entity with that key: the faces meet where they did not
//!   before, so the entity is [`BoundaryEvent::Generated`] from them;
//! - several source entities with that key: picking one would guess, so the
//!   entity is [`BoundaryEvent::Unresolved`] with
//!   [`UnresolvedReason::AmbiguousIncidence`] and the candidates named;
//! - an incident face without exactly one `modified` source: the key does
//!   not exist, so the entity is unresolved with
//!   [`UnresolvedReason::UnmappedIncidentFace`].
//!
//! No coordinate, tolerance or geometric proximity is consulted: the claims
//! are combinatorial consequences of the operation's construction face
//! identities and the exact result topology. They carry the face map's
//! [`EvolutionOrigin`](crate::evolution::EvolutionOrigin).
//!
//! # Result-aware completeness
//!
//! [`EntityCompletenessReport`] compares every claim against the actual
//! result entity sets, per kind, so an omitted record (a result entity no
//! claim mentions) or a phantom one (a claim about an entity that is not in
//! the result) is reported instead of hidden by a count.

use remus_math::compact_sort::CollectBTreeSet;
use std::collections::{BTreeMap, BTreeSet};

use remus_math::det_hash::{DetLookupHashMap, DetLookupHashSet};
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::arena::Id;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::{edge_to_face_map, solid_edges, solid_faces, solid_vertices};
use remus_topology::journal::{EntityKey, EventDraft};
use remus_topology::solid::SolidId;

use crate::OperationsError;
use crate::evolution::{CompletenessReport, EvolutionMap};
use remus_math::compact_sort::CompactSort;

/// Why a result entity could not be attributed.
///
/// Every unresolved record carries one of these, so a consumer can tell a
/// genuinely ambiguous correspondence from a missing input record without
/// parsing a message.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum UnresolvedReason {
    /// Several source entities have the result entity's exact face
    /// incidence (for example a torus's two seams, or two half-cylinders
    /// joined along two lines); binding one would be a guess.
    AmbiguousIncidence,
    /// A face incident to the result entity has no single `modified`
    /// source, so the entity's source incidence cannot be formed.
    UnmappedIncidentFace,
    /// The operation's own face map recorded this result face as
    /// unresolved.
    UnresolvedFaceOrigin,
}

impl UnresolvedReason {
    /// Stable snake-case name, used in the JSON encodings.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::AmbiguousIncidence => "ambiguous_incidence",
            Self::UnmappedIncidentFace => "unmapped_incident_face",
            Self::UnresolvedFaceOrigin => "unresolved_face_origin",
        }
    }
}

/// One result edge's or vertex's claim.
///
/// Source indices name entities of the same kind as the subject, except
/// [`BoundaryEvent::Generated`], which names the source faces the new
/// entity was built between.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum BoundaryEvent {
    /// The result entity is a modified piece of one source entity. Several
    /// result entities naming one source record a split.
    Modified {
        /// Source entity index.
        from: usize,
    },
    /// The result entity is the merge of several source entities.
    Merged {
        /// Source entity indices, sorted.
        from: Vec<usize>,
    },
    /// The result entity is new, where the named source faces now meet.
    Generated {
        /// Source face indices, sorted and unique.
        faces: Vec<usize>,
    },
    /// The result entity's origin could not be established.
    Unresolved {
        /// Source entities that could not be told apart, sorted.
        candidates: Vec<usize>,
        /// Why the claim was refused.
        reason: UnresolvedReason,
    },
}

/// Edge and vertex claims for one operation, keyed by result entity index.
///
/// Keying by result entity makes every claim one record: a split source
/// appears under each of its pieces, and a merge is one record naming all
/// of its sources.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct BoundaryEvolution {
    /// Result edge index to its claim.
    pub edges: BTreeMap<usize, BoundaryEvent>,
    /// Result vertex index to its claim.
    pub vertices: BTreeMap<usize, BoundaryEvent>,
}

impl BoundaryEvolution {
    /// Every unresolved record, as `(kind, result index, candidates,
    /// reason)`, edges before vertices, each in index order.
    #[must_use]
    pub fn unresolved(
        &self,
    ) -> Vec<(
        remus_topology::journal::EntityKind,
        usize,
        &[usize],
        UnresolvedReason,
    )> {
        use remus_topology::journal::EntityKind;
        let mut out = Vec::new();
        for (kind, claims) in [
            (EntityKind::Edge, &self.edges),
            (EntityKind::Vertex, &self.vertices),
        ] {
            for (&index, event) in claims {
                if let BoundaryEvent::Unresolved { candidates, reason } = event {
                    out.push((kind, index, candidates.as_slice(), *reason));
                }
            }
        }
        out
    }

    /// The `(source, result)` pairs of every [`BoundaryEvent::Modified`] and
    /// [`BoundaryEvent::Merged`] claim, over arena keys: the identity
    /// correspondence a direct edit's boundary history carries. Generated
    /// and unresolved entities name no source and are left out.
    #[must_use]
    pub(crate) fn identity_pairs(&self) -> Vec<(EntityKey, EntityKey)> {
        let mut pairs = Vec::new();
        for (claims, key) in [
            (&self.edges, EntityKey::edge as fn(usize) -> EntityKey),
            (&self.vertices, EntityKey::vertex as fn(usize) -> EntityKey),
        ] {
            for (&subject, event) in claims {
                match event {
                    BoundaryEvent::Modified { from } => pairs.push((key(*from), key(subject))),
                    BoundaryEvent::Merged { from } => {
                        pairs.extend(from.iter().map(|&from| (key(from), key(subject))));
                    }
                    BoundaryEvent::Generated { .. } | BoundaryEvent::Unresolved { .. } => {}
                }
            }
        }
        pairs
    }

    /// The journal events of every claim [`Self::identity_pairs`] leaves
    /// out: generated and unresolved entities, so that a recorder taking
    /// both claims every result edge and vertex once.
    #[must_use]
    pub(crate) fn non_identity_events(&self) -> Vec<(EntityKey, EventDraft)> {
        self.journal_events()
            .into_iter()
            .filter(|(_, event)| {
                matches!(
                    event,
                    EventDraft::Generated { .. } | EventDraft::Unresolved { .. }
                )
            })
            .collect()
    }

    /// Settle [`UnresolvedReason::AmbiguousIncidence`] claims of entities
    /// the operation left untouched, by bit-exact identity: a result vertex
    /// binds to the one candidate at the same position bit for bit, a
    /// result edge to the one candidate with the same stored carrier, end
    /// positions and trim bit for bit, as stored or (both trims explicit)
    /// exactly reversed (see [`same_edge`]). A non-finite coordinate,
    /// parameter or trim bound never matches. No tolerance enters: an
    /// entity carried through a private copy untouched comes back with the
    /// same bits, and a nearby one, however close, is not proven to be the
    /// same. A claim with no
    /// such candidate, or with more than one, stays unresolved with its
    /// candidates, and so does every claim that binds a source another
    /// claim binds too: nothing is ever guessed. Only a source bound this
    /// way, proven to survive whole as one result entity, is struck from
    /// the candidates of the claims left unresolved, so a shortened or
    /// split piece keeps its source; a reference to it then resolves
    /// through the operation instead of failing closed on a neighbour that
    /// might have absorbed it.
    ///
    /// `topo` must hold both the result and the untouched source the
    /// candidates name.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] if a claim names a dead handle.
    pub(crate) fn bind_unchanged_by_geometry(
        &mut self,
        topo: &Topology,
    ) -> Result<(), OperationsError> {
        let edges = bind_by_geometry(&self.edges, |subject, candidate| {
            same_edge(topo, subject, candidate)
        })?;
        let vertices = bind_by_geometry(&self.vertices, |subject, candidate| {
            let at = |index| -> Result<_, OperationsError> {
                let id = topo
                    .vertex_id_from_index(index)
                    .ok_or_else(|| dead("vertex", index))?;
                Ok(point_bits(topo.vertex(id)?.point()))
            };
            Ok(same_xyz(at(subject)?, at(candidate)?))
        })?;
        settle(&mut self.edges, &edges);
        settle(&mut self.vertices, &vertices);
        Ok(())
    }

    /// The journal events for these claims, over arena keys.
    #[must_use]
    pub fn journal_events(&self) -> Vec<(EntityKey, EventDraft)> {
        let mut events = Vec::with_capacity(self.edges.len() + self.vertices.len());
        for (claims, key) in [
            (&self.edges, EntityKey::edge as fn(usize) -> EntityKey),
            (&self.vertices, EntityKey::vertex as fn(usize) -> EntityKey),
        ] {
            for (&subject, event) in claims {
                let draft = match event {
                    BoundaryEvent::Modified { from } => EventDraft::Modified { from: key(*from) },
                    BoundaryEvent::Merged { from } => EventDraft::Merged {
                        from: from.iter().copied().map(key).collect(),
                    },
                    BoundaryEvent::Generated { faces } => EventDraft::Generated {
                        sources: faces.iter().copied().map(EntityKey::face).collect(),
                    },
                    BoundaryEvent::Unresolved { candidates, .. } => EventDraft::Unresolved {
                        candidates: candidates.iter().copied().map(key).collect(),
                    },
                };
                events.push((key(subject), draft));
            }
        }
        events
    }
}

fn dead(kind: &str, index: usize) -> OperationsError {
    OperationsError::InvalidInput {
        reason: format!("{kind} index {index} is not live"),
    }
}

/// The source each ambiguous-incidence claim of `claims` binds to under
/// `matches`: only claims with exactly one matching candidate, and only
/// sources no second claim binds.
fn bind_by_geometry(
    claims: &BTreeMap<usize, BoundaryEvent>,
    mut matches: impl FnMut(usize, usize) -> Result<bool, OperationsError>,
) -> Result<Vec<(usize, usize)>, OperationsError> {
    let mut bound: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (&subject, event) in claims {
        let BoundaryEvent::Unresolved {
            candidates,
            reason: UnresolvedReason::AmbiguousIncidence,
        } = event
        else {
            continue;
        };
        let mut found = None;
        let mut unique = true;
        for &candidate in candidates {
            if matches(subject, candidate)? {
                unique &= found.is_none();
                found = Some(candidate);
            }
        }
        if let (Some(source), true) = (found, unique) {
            bound.entry(source).or_default().push(subject);
        }
    }
    Ok(bound
        .into_iter()
        .filter_map(|(source, subjects)| match subjects.as_slice() {
            [subject] => Some((*subject, source)),
            _ => None,
        })
        .collect())
}

/// Record each `(subject, source)` binding of `bound` as `modified`, and
/// strike its source from every claim still unresolved: a source that
/// survives whole as one result entity is absorbed by no other.
fn settle(claims: &mut BTreeMap<usize, BoundaryEvent>, bound: &[(usize, usize)]) {
    let sources: BTreeSet<usize> = bound.iter().map(|&(_, source)| source).collect_btree_set();
    for event in claims.values_mut() {
        if let BoundaryEvent::Unresolved { candidates, .. } = event {
            candidates.retain(|candidate| !sources.contains(candidate));
        }
    }
    for &(subject, from) in bound {
        claims.insert(subject, BoundaryEvent::Modified { from });
    }
}

/// `a` and `b` finite and the same bits. A non-finite value is never
/// identical to anything, itself included: two NaNs with one payload, or
/// two infinities, prove nothing about the geometry that produced them.
fn same_bits(a: f64, b: f64) -> bool {
    a.is_finite() && b.is_finite() && a.to_bits() == b.to_bits()
}

/// Points or vectors with the same bits in every coordinate.
fn same_xyz(a: [f64; 3], b: [f64; 3]) -> bool {
    a.iter().zip(&b).all(|(&p, &q)| same_bits(p, q))
}

fn point_bits(p: Point3) -> [f64; 3] {
    [p.x(), p.y(), p.z()]
}

fn vector_bits(v: Vec3) -> [f64; 3] {
    [v.x(), v.y(), v.z()]
}

fn same_slice(a: &[f64], b: &[f64]) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(&p, &q)| same_bits(p, q))
}

/// Whether two edge carriers are one stored curve, bit for bit: the same
/// kind with the same parameters (lines carry none; circles and ellipses
/// their centre, frame and radii; NURBS their degree, knots, weights and
/// control points). Hyperbolic and parabolic arcs are never compared.
fn same_carrier(a: &EdgeCurve, b: &EdgeCurve) -> bool {
    match (a, b) {
        (EdgeCurve::Line, EdgeCurve::Line) => true,
        (EdgeCurve::Circle(p), EdgeCurve::Circle(q)) => {
            same_xyz(point_bits(p.center()), point_bits(q.center()))
                && same_xyz(vector_bits(p.normal()), vector_bits(q.normal()))
                && same_xyz(vector_bits(p.u_axis()), vector_bits(q.u_axis()))
                && same_xyz(vector_bits(p.v_axis()), vector_bits(q.v_axis()))
                && same_bits(p.radius(), q.radius())
        }
        (EdgeCurve::Ellipse(p), EdgeCurve::Ellipse(q)) => {
            same_xyz(point_bits(p.center()), point_bits(q.center()))
                && same_xyz(vector_bits(p.normal()), vector_bits(q.normal()))
                && same_xyz(vector_bits(p.u_axis()), vector_bits(q.u_axis()))
                && same_xyz(vector_bits(p.v_axis()), vector_bits(q.v_axis()))
                && same_bits(p.semi_major(), q.semi_major())
                && same_bits(p.semi_minor(), q.semi_minor())
        }
        (EdgeCurve::NurbsCurve(p), EdgeCurve::NurbsCurve(q)) => {
            p.degree() == q.degree()
                && same_slice(p.knots(), q.knots())
                && same_slice(p.weights(), q.weights())
                && p.control_points().len() == q.control_points().len()
                && p.control_points()
                    .iter()
                    .zip(q.control_points())
                    .all(|(&c, &d)| same_xyz(point_bits(c), point_bits(d)))
        }
        // Different kinds, and the hyperbolic and parabolic arcs this
        // matcher declines; spelled out so a new kind has to be decided.
        (
            EdgeCurve::Line
            | EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_),
            _,
        ) => false,
    }
}

/// Whether edges `a` and `b` are one stored edge, bit for bit: the same
/// carrier ([`same_carrier`]) with the same end positions and the same
/// stored trim, either as stored or exactly reversed (ends swapped and
/// trim bounds swapped). A reversal is accepted only when both edges carry
/// an explicit trim: an untrimmed edge's arc is read from its ends in the
/// carrier's direction, so the same ends the other way round are the
/// complementary arc of a circle, not the same one. No tolerance enters:
/// an edge an operation leaves untouched comes back with the same bits,
/// and anything else, however close, is not proven to be the same edge.
fn same_edge(topo: &Topology, a: usize, b: usize) -> Result<bool, OperationsError> {
    let read = |index| -> Result<_, OperationsError> {
        let id = topo
            .edge_id_from_index(index)
            .ok_or_else(|| dead("edge", index))?;
        let edge = topo.edge(id)?;
        let start = point_bits(topo.vertex(edge.start())?.point());
        let end = point_bits(topo.vertex(edge.end())?.point());
        Ok((edge, start, end))
    };
    let (edge_a, start_a, end_a) = read(a)?;
    let (edge_b, start_b, end_b) = read(b)?;
    if !same_carrier(edge_a.curve(), edge_b.curve()) {
        return Ok(false);
    }
    let (forward_trim, backward_trim) = match (edge_a.trim(), edge_b.trim()) {
        (None, None) => (true, false),
        (Some((a0, a1)), Some((b0, b1))) => (
            same_bits(a0, b0) && same_bits(a1, b1),
            same_bits(a0, b1) && same_bits(a1, b0),
        ),
        (None, Some(_)) | (Some(_), None) => (false, false),
    };
    let forward = forward_trim && same_xyz(start_a, start_b) && same_xyz(end_a, end_b);
    let backward = backward_trim && same_xyz(start_a, end_b) && same_xyz(end_a, start_b);
    Ok(forward || backward)
}

/// Result-aware completeness of a face map plus its boundary claims.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct EntityCompletenessReport {
    /// Face claims against the result faces.
    pub faces: CompletenessReport,
    /// Edge claims against the result edges.
    pub edges: CompletenessReport,
    /// Vertex claims against the result vertices.
    pub vertices: CompletenessReport,
}

impl EntityCompletenessReport {
    /// Every result face, edge and vertex has a claim (explicit unresolved
    /// records count), and no claim names an entity outside the result.
    #[must_use]
    pub fn is_accounted(&self) -> bool {
        self.faces.is_accounted() && self.edges.is_accounted() && self.vertices.is_accounted()
    }

    /// Accounted, and no result entity is unresolved.
    #[must_use]
    pub fn is_resolved(&self) -> bool {
        self.faces.is_resolved() && self.edges.is_resolved() && self.vertices.is_resolved()
    }
}

fn claims_completeness(
    claims: &BTreeMap<usize, BoundaryEvent>,
    result: impl IntoIterator<Item = usize>,
) -> CompletenessReport {
    let result: BTreeSet<usize> = result.into_iter().collect_btree_set();
    let attributed: BTreeSet<usize> = claims.keys().copied().collect_btree_set();
    CompletenessReport {
        omitted: result.difference(&attributed).copied().collect(),
        phantom: attributed.difference(&result).copied().collect(),
        unresolved_outputs: claims
            .iter()
            .filter(|(index, event)| {
                result.contains(index) && matches!(event, BoundaryEvent::Unresolved { .. })
            })
            .map(|(&index, _)| index)
            .collect(),
    }
}

/// Compare a face map and its boundary claims against explicit result
/// entity sets.
#[must_use]
pub fn completeness_for_result_entities(
    faces: &EvolutionMap,
    boundary: &BoundaryEvolution,
    result_faces: impl IntoIterator<Item = usize>,
    result_edges: impl IntoIterator<Item = usize>,
    result_vertices: impl IntoIterator<Item = usize>,
) -> EntityCompletenessReport {
    EntityCompletenessReport {
        faces: faces.completeness_for_result(result_faces),
        edges: claims_completeness(&boundary.edges, result_edges),
        vertices: claims_completeness(&boundary.vertices, result_vertices),
    }
}

/// Compare a face map and its boundary claims against every face, edge and
/// vertex of the result solids (outer and cavity shells alike).
///
/// # Errors
///
/// Returns [`OperationsError`] if a result solid contains an invalid handle.
pub fn completeness_for_result_solids(
    topo: &Topology,
    faces: &EvolutionMap,
    boundary: &BoundaryEvolution,
    result_solids: &[SolidId],
) -> Result<EntityCompletenessReport, OperationsError> {
    let mut result_faces = BTreeSet::new();
    let mut result_edges = BTreeSet::new();
    let mut result_vertices = BTreeSet::new();
    for &solid in result_solids {
        result_faces.extend(solid_faces(topo, solid)?.into_iter().map(Id::index));
        result_edges.extend(solid_edges(topo, solid)?.into_iter().map(Id::index));
        result_vertices.extend(solid_vertices(topo, solid)?.into_iter().map(Id::index));
    }
    Ok(completeness_for_result_entities(
        faces,
        boundary,
        result_faces,
        result_edges,
        result_vertices,
    ))
}

/// Exact face incidence of one solid's edges and vertices.
///
/// Capture it from the source solid **before** the operation runs; the
/// operation may retire or re-use the source's entities afterwards.
#[derive(Debug, Clone, Default)]
pub struct SourceIncidence {
    /// Sorted face-use multiset (a seam lists its face twice) to the
    /// source edges with exactly that incidence.
    edges: BTreeMap<Vec<usize>, Vec<usize>>,
    /// Sorted face set to the source vertices with exactly that incidence.
    vertices: BTreeMap<Vec<usize>, Vec<usize>>,
}

impl SourceIncidence {
    /// Capture the face incidence of every edge and vertex of `solid`.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] if the solid contains an invalid handle.
    pub fn capture(topo: &Topology, solid: SolidId) -> Result<Self, OperationsError> {
        let (edges, vertices) = incidence(topo, solid)?;
        let mut by_edge_key: BTreeMap<Vec<usize>, Vec<usize>> = BTreeMap::new();
        for (edge, faces) in edges {
            by_edge_key.entry(faces).or_default().push(edge);
        }
        let mut by_vertex_key: BTreeMap<Vec<usize>, Vec<usize>> = BTreeMap::new();
        for (vertex, faces) in vertices {
            by_vertex_key.entry(faces).or_default().push(vertex);
        }
        for list in by_edge_key.values_mut().chain(by_vertex_key.values_mut()) {
            list.compact_sort_unstable();
        }
        Ok(Self {
            edges: by_edge_key,
            vertices: by_vertex_key,
        })
    }
}

// Both source maps already yield unique indices in ascending order. Their
// consumers only iterate, so do not reinsert those rows into another tree.
type IncidenceRows = Vec<(usize, Vec<usize>)>;

/// Build cold construction-history maps without compiling the standard
/// library's bulk stable sort for every iterator in the browser. These keys
/// are indices, typed handles or entity keys: ordering equality means the
/// same identity. Extend preserves sorted iteration and last-value wins.
pub(crate) trait CollectEntityMap<K: Ord, V>: Iterator<Item = (K, V)> + Sized {
    fn collect_entity_map(self) -> BTreeMap<K, V> {
        #[cfg(any(test, target_arch = "wasm32"))]
        {
            let mut map = BTreeMap::new();
            map.extend(self);
            map
        }
        #[cfg(not(any(test, target_arch = "wasm32")))]
        self.collect()
    }
}

impl<K: Ord, V, I: Iterator<Item = (K, V)>> CollectEntityMap<K, V> for I {}

/// Build sets of history keys without instantiating another bulk sort in
/// the browser. Equal keys have the same entity kind and slot.
pub(crate) trait CollectEntityKeys: Iterator<Item = EntityKey> + Sized {
    fn collect_entity_keys(self) -> BTreeSet<EntityKey> {
        #[cfg(any(test, target_arch = "wasm32"))]
        {
            let mut keys = BTreeSet::new();
            keys.extend(self);
            keys
        }
        #[cfg(not(any(test, target_arch = "wasm32")))]
        self.collect()
    }
}

impl<I: Iterator<Item = EntityKey>> CollectEntityKeys for I {}

/// Resolve the single live successor required for each modified face by
/// the boundary history of a draft or a blend resize. The callers check
/// completeness separately. Stop at the first ambiguous or stale entry.
pub(crate) fn modified_face_map(
    topo: &Topology,
    map: &EvolutionMap,
) -> Option<BTreeMap<usize, remus_topology::FaceId>> {
    // Filled by insertion, as `CollectEntityMap` fills its maps: collecting
    // would compile the standard library's bulk stable sort for this pair
    // type. The source keys are unique, so the map is the same.
    let mut faces = BTreeMap::new();
    for (&source, outputs) in &map.modified {
        let [output] = outputs.as_slice() else {
            return None;
        };
        faces.insert(source, topo.face_id_from_index(*output)?);
    }
    Some(faces)
}

/// Edge index to its sorted face-use multiset, and vertex index to its
/// sorted face set, over every shell of `solid`.
fn incidence(
    topo: &Topology,
    solid: SolidId,
) -> Result<(IncidenceRows, IncidenceRows), OperationsError> {
    let mut edges: IncidenceRows = edge_to_face_map(topo, solid)?
        .into_iter()
        .map(|(edge, faces)| (edge, faces.iter().map(|face| face.index()).collect()))
        .collect();
    let mut vertices: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for &(edge, ref faces) in &edges {
        let Some(edge_id) = topo.edge_id_from_index(edge) else {
            return Err(OperationsError::InvalidInput {
                reason: format!("edge index {edge} is not live"),
            });
        };
        let data = topo.edge(edge_id)?;
        for vertex in [data.start(), data.end()] {
            vertices
                .entry(vertex.index())
                .or_default()
                .extend_from_slice(faces);
        }
    }
    for (_, faces) in &mut edges {
        faces.compact_sort_unstable();
    }
    Ok((
        edges,
        vertices
            .into_iter()
            .map(|(vertex, mut faces)| {
                faces.compact_sort_unstable();
                faces.dedup();
                (vertex, faces)
            })
            .collect(),
    ))
}

/// Result face to its single `modified` source, for every result face the
/// map carries forward from exactly one input; everything else is absent.
fn identity_sources(map: &EvolutionMap) -> DetLookupHashMap<usize, usize> {
    // Only unique, unambiguous identities are ever looked up. Exclude an
    // output permanently on the second claim, independent of input order.
    let mut excluded: DetLookupHashSet<usize> = map
        .generated
        .values()
        .flatten()
        .copied()
        .chain(map.unresolved.keys().copied())
        .collect();
    let mut identity = DetLookupHashMap::default();
    for (&input, outputs) in &map.modified {
        for &output in outputs {
            if !excluded.contains(&output) && identity.insert(output, input).is_some() {
                identity.remove(&output);
                excluded.insert(output);
            }
        }
    }
    identity
}

fn induced_event(
    result_faces: &[usize],
    identity: &DetLookupHashMap<usize, usize>,
    source: &BTreeMap<Vec<usize>, Vec<usize>>,
    dedup: bool,
) -> BoundaryEvent {
    let mut key = Vec::with_capacity(result_faces.len());
    for face in result_faces {
        let Some(&source_face) = identity.get(face) else {
            return BoundaryEvent::Unresolved {
                candidates: Vec::new(),
                reason: UnresolvedReason::UnmappedIncidentFace,
            };
        };
        key.push(source_face);
    }
    key.compact_sort_unstable();
    if dedup {
        key.dedup();
    }
    match source.get(&key).map(Vec::as_slice) {
        Some([single]) => BoundaryEvent::Modified { from: *single },
        Some(candidates) if candidates.len() > 1 => BoundaryEvent::Unresolved {
            candidates: candidates.to_vec(),
            reason: UnresolvedReason::AmbiguousIncidence,
        },
        _ => {
            key.dedup();
            BoundaryEvent::Generated { faces: key }
        }
    }
}

/// Induce every result edge's and vertex's claim from an exact face map.
///
/// `source` must be captured from the operation's input solid before the
/// operation ran; `faces` is the operation's face map onto `result`. See
/// the [module docs](self) for the induction rules. The returned claims
/// cover every edge and vertex of `result` by construction.
///
/// # Errors
///
/// Returns [`OperationsError`] if `result` contains an invalid handle.
pub fn induce_boundary_evolution(
    topo: &Topology,
    source: &SourceIncidence,
    faces: &EvolutionMap,
    result: SolidId,
) -> Result<BoundaryEvolution, OperationsError> {
    let identity = identity_sources(faces);
    let (result_edges, result_vertices) = incidence(topo, result)?;
    let events = |rows: &IncidenceRows, candidates: &BTreeMap<Vec<usize>, Vec<usize>>, dedup| {
        rows.iter()
            .map(|&(index, ref incident)| {
                (index, induced_event(incident, &identity, candidates, dedup))
            })
            .collect_entity_map()
    };
    let edges = events(&result_edges, &source.edges, false);
    let vertices = events(&result_vertices, &source.vertices, true);
    Ok(BoundaryEvolution { edges, vertices })
}

/// Refuse a claim set that does not account for every result entity.
///
/// # Errors
///
/// Returns [`OperationsError::InvalidInput`] naming the first omitted or
/// phantom entities of each kind when `report` is not accounted.
pub fn require_accounted(
    operation: &str,
    report: &EntityCompletenessReport,
) -> Result<(), OperationsError> {
    if report.is_accounted() {
        return Ok(());
    }
    Err(OperationsError::InvalidInput {
        reason: format!(
            "{operation} history does not account for its result: \
             faces omitted {:?} phantom {:?}; edges omitted {:?} phantom {:?}; \
             vertices omitted {:?} phantom {:?}",
            report.faces.omitted,
            report.faces.phantom,
            report.edges.omitted,
            report.edges.phantom,
            report.vertices.omitted,
            report.vertices.phantom,
        ),
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use super::*;
    use remus_math::curves::{Circle3D, Ellipse3D};
    use remus_math::nurbs::curve::NurbsCurve;

    fn claims(pairs: &[(usize, BoundaryEvent)]) -> BTreeMap<usize, BoundaryEvent> {
        pairs.iter().cloned().collect()
    }

    #[test]
    fn browser_entity_map_keeps_sorted_keys_and_last_values() {
        for count in [0, 1, 17, 256, 2048] {
            let rows = (0..count).map(|i| ((i * 79) % 131, i));
            let expected: BTreeMap<_, _> = rows.clone().collect();
            assert_eq!(rows.collect_entity_map(), expected);
        }
    }

    #[test]
    fn browser_entity_map_keeps_distinct_kinds_and_last_history() {
        let edge = EntityKey::edge(7);
        let vertex = EntityKey::vertex(7);
        let rows = [
            (vertex, Some(vec![vertex])),
            (edge, Some(vec![edge])),
            (vertex, None),
            (edge, Some(vec![EntityKey::edge(12), EntityKey::edge(13)])),
        ];
        let expected: BTreeMap<_, _> = rows.iter().cloned().collect();
        let actual = rows.into_iter().collect_entity_map();
        assert_eq!(actual.len(), 2);
        assert_eq!(actual, expected);
    }

    #[test]
    fn browser_history_set_keeps_entity_kinds_and_iteration_order() {
        let keys = (0..512).rev().flat_map(|i| {
            let slot = i % 37;
            [
                EntityKey::edge(slot),
                EntityKey::vertex(slot),
                EntityKey::face(slot),
            ]
        });
        let expected: BTreeSet<_> = keys.clone().collect();
        let actual = keys.collect_entity_keys();
        assert_eq!(actual.len(), 3 * 37);
        assert!(actual.iter().eq(expected.iter()));
    }

    #[test]
    fn modified_faces_must_each_name_one_live_output() {
        let mut topo = Topology::new();
        let body = crate::primitives::make_box(&mut topo, 1.0, 2.0, 3.0).unwrap();
        let faces = solid_faces(&topo, body).unwrap();
        let mut map = EvolutionMap::exact();
        assert_eq!(modified_face_map(&topo, &map), Some(BTreeMap::new()));
        map.add_modified(12, faces[0].index());
        map.add_modified(4, faces[1].index());
        assert_eq!(
            modified_face_map(&topo, &map),
            Some(BTreeMap::from([(4, faces[1]), (12, faces[0])]))
        );

        for invalid in [
            vec![],
            vec![faces[0].index(), faces[1].index()],
            vec![usize::MAX],
        ] {
            map.modified.insert(4, invalid);
            assert_eq!(modified_face_map(&topo, &map), None);
        }
        topo.delete_solid(body).unwrap();
        map.modified.insert(4, vec![faces[1].index()]);
        assert_eq!(modified_face_map(&topo, &map), None);
    }

    #[test]
    fn ordered_incidence_rows_keep_each_identity_once() {
        use remus_topology::{shell::Shell, solid::Solid};

        let mut topo = Topology::new();
        let mut faces = Vec::new();
        let mut identity = EvolutionMap::exact();
        for _ in 0..32 {
            let body = crate::primitives::make_box(&mut topo, 1.0, 2.0, 3.0).unwrap();
            faces.extend(solid_faces(&topo, body).unwrap());
        }
        faces.reverse();
        for face in &faces {
            identity.add_modified(face.index(), face.index());
        }
        let shell = topo.add_shell(Shell::new(faces).unwrap());
        let body = topo.add_solid(Solid::new(shell, vec![]));
        let (edges, vertices) = incidence(&topo, body).unwrap();
        for rows in [&edges, &vertices] {
            assert!(rows.windows(2).all(|pair| pair[0].0 < pair[1].0));
        }
        let source = SourceIncidence::capture(&topo, body).unwrap();
        let events = induce_boundary_evolution(&topo, &source, &identity, body).unwrap();
        assert_eq!(events.edges.len(), 32 * 12);
        assert_eq!(events.vertices.len(), 32 * 8);
        for (&index, event) in events.edges.iter().chain(&events.vertices) {
            assert_eq!(*event, BoundaryEvent::Modified { from: index });
        }
    }

    #[test]
    fn induced_events_follow_the_incidence_rules() {
        let identity: DetLookupHashMap<usize, usize> =
            [(10, 0), (11, 1), (12, 2)].into_iter().collect();
        let source: BTreeMap<Vec<usize>, Vec<usize>> = [
            (vec![0, 1], vec![5]),
            (vec![1, 1], vec![6, 7]),
            (vec![0, 1, 2], vec![8]),
        ]
        .into_iter()
        .collect();

        assert_eq!(
            induced_event(&[11, 10], &identity, &source, false),
            BoundaryEvent::Modified { from: 5 }
        );
        assert_eq!(
            induced_event(&[11, 11], &identity, &source, false),
            BoundaryEvent::Unresolved {
                candidates: vec![6, 7],
                reason: UnresolvedReason::AmbiguousIncidence,
            }
        );
        assert_eq!(
            induced_event(&[12, 10], &identity, &source, false),
            BoundaryEvent::Generated { faces: vec![0, 2] }
        );
        assert_eq!(
            induced_event(&[10, 99], &identity, &source, false),
            BoundaryEvent::Unresolved {
                candidates: Vec::new(),
                reason: UnresolvedReason::UnmappedIncidentFace,
            }
        );
        // Vertex keys are sets: a repeated face does not change the key.
        assert_eq!(
            induced_event(&[12, 11, 10, 10], &identity, &source, true),
            BoundaryEvent::Modified { from: 8 }
        );
    }

    #[test]
    fn identity_excludes_merged_generated_and_unresolved_faces() {
        let mut map = EvolutionMap::exact();
        map.add_modified(0, 10);
        map.add_modified(1, 11);
        map.add_modified(2, 11); // merge: no single identity
        map.add_generated(3, 12);
        map.add_modified(3, 12); // contradictory: generated wins, no identity
        map.add_unresolved(13, vec![4]);
        map.add_modified(5, 14);
        map.add_modified(6, 14);
        map.add_modified(7, 14); // the third claim cannot restore an identity
        let identity = identity_sources(&map);
        assert_eq!(identity, std::iter::once((10, 0)).collect());
    }

    #[test]
    fn claim_completeness_reports_omitted_phantom_and_unresolved() {
        let set = claims(&[
            (1, BoundaryEvent::Modified { from: 9 }),
            (
                2,
                BoundaryEvent::Unresolved {
                    candidates: vec![7, 8],
                    reason: UnresolvedReason::AmbiguousIncidence,
                },
            ),
            (40, BoundaryEvent::Generated { faces: vec![0, 1] }),
        ]);
        let report = claims_completeness(&set, [1, 2, 3]);
        assert_eq!(report.omitted, vec![3]);
        assert_eq!(report.phantom, vec![40]);
        assert_eq!(report.unresolved_outputs, vec![2]);
        assert!(!report.is_accounted());
    }

    #[test]
    fn geometry_binds_only_unique_unshared_matches_and_strikes_them() {
        let ambiguous = |candidates: &[usize]| BoundaryEvent::Unresolved {
            candidates: candidates.to_vec(),
            reason: UnresolvedReason::AmbiguousIncidence,
        };
        let mut edges = claims(&[
            // One match: bound.
            (1, ambiguous(&[10, 11, 12])),
            // A changed neighbour: no match, keeps the unbound candidates.
            (2, ambiguous(&[10, 11, 12])),
            // Two matches: stays unresolved.
            (3, ambiguous(&[20, 21])),
            // Both bind source 30: neither is bound.
            (4, ambiguous(&[30, 31])),
            (5, ambiguous(&[30, 31])),
            // Not an incidence ambiguity: never rebound.
            (
                6,
                BoundaryEvent::Unresolved {
                    candidates: vec![10],
                    reason: UnresolvedReason::UnmappedIncidentFace,
                },
            ),
            (7, BoundaryEvent::Modified { from: 40 }),
        ]);
        let same = |subject: usize, candidate: usize| {
            Ok(matches!(
                (subject, candidate),
                (1 | 6, 10) | (3, 20 | 21) | (4 | 5, 30) | (7, 41)
            ))
        };
        let bound = bind_by_geometry(&edges, same).unwrap();
        assert_eq!(bound, vec![(1, 10)]);
        settle(&mut edges, &bound);
        assert_eq!(edges[&1], BoundaryEvent::Modified { from: 10 });
        assert_eq!(edges[&2], ambiguous(&[11, 12]));
        assert_eq!(edges[&3], ambiguous(&[20, 21]));
        assert_eq!(edges[&4], ambiguous(&[30, 31]));
        assert_eq!(edges[&5], ambiguous(&[30, 31]));
        assert_eq!(
            edges[&6],
            BoundaryEvent::Unresolved {
                candidates: Vec::new(),
                reason: UnresolvedReason::UnmappedIncidentFace,
            }
        );
        assert_eq!(edges[&7], BoundaryEvent::Modified { from: 40 });
    }

    /// The edge index of a new edge from `start` to `end` on `curve`,
    /// trimmed to `trim`.
    fn edge(
        topo: &mut Topology,
        start: Point3,
        end: Point3,
        curve: EdgeCurve,
        trim: Option<(f64, f64)>,
    ) -> usize {
        use remus_topology::edge::Edge;
        use remus_topology::vertex::Vertex;
        let v0 = topo.add_vertex(Vertex::new(start, 1e-7));
        let v1 = topo.add_vertex(Vertex::new(end, 1e-7));
        let mut edge = Edge::new(v0, v1, curve);
        edge.set_trim(trim);
        topo.add_edge(edge).index()
    }

    /// The review's counterexample to sampled matching: a degree-5 Bézier
    /// edge `A`, and a rebuilt `B'` on the same knots that agrees with `A`
    /// at its ends and its quarter, half and three-quarter points but lies
    /// 3.28 off it at one eighth. `B'` is not `A`, and the shortened piece
    /// of `A` keeps `A` among its candidates.
    #[test]
    #[allow(clippy::cast_precision_loss, clippy::similar_names)]
    fn a_curve_matching_only_at_samples_never_binds_or_strikes_its_source() {
        const TOL: f64 = 1e-7;
        let knots = vec![0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0];
        let a_points: Vec<Point3> = (0..6)
            .map(|i| Point3::new(2.0 * i as f64, 0.5 * (i as f64).sin(), 0.0))
            .collect();
        // p(t) = c t (t − 1/4)(t − 1/2)(t − 3/4)(t − 1), in power form,
        // then as Bernstein coefficients: b_i = Σ_{k ≤ i} C(i,k)/C(5,k) a_k.
        let mut power = vec![1.0];
        for root in [0.0, 0.25, 0.5, 0.75, 1.0] {
            let mut next = vec![0.0; power.len() + 1];
            for (k, &a) in power.iter().enumerate() {
                next[k + 1] += a;
                next[k] -= root * a;
            }
            power = next;
        }
        let eighth = power.iter().rev().fold(0.0, |acc, &a| acc * 0.125 + a);
        let scale = 3.28 / eighth;
        let choose =
            |n: usize, k: usize| (0..k).fold(1.0, |acc, j| acc * (n - j) as f64 / (j + 1) as f64);
        let bernstein: Vec<f64> = (0..6)
            .map(|i| {
                (0..=i)
                    .map(|k| choose(i, k) / choose(5, k) * power[k] * scale)
                    .sum()
            })
            .collect();
        let b_points: Vec<Point3> = a_points
            .iter()
            .zip(&bernstein)
            .map(|(&p, &b)| p + Vec3::new(0.0, 0.0, b))
            .collect();
        let curve_a = NurbsCurve::new(5, knots.clone(), a_points, vec![1.0; 6]).unwrap();
        let curve_b = NurbsCurve::new(5, knots, b_points, vec![1.0; 6]).unwrap();
        // The probe: the five samples a sampled match read agree, the
        // curves do not.
        for s in [0.0, 0.25, 0.5, 0.75, 1.0] {
            assert!((curve_a.evaluate(s) - curve_b.evaluate(s)).length() <= TOL);
        }
        let gap = (curve_a.evaluate(0.125) - curve_b.evaluate(0.125)).length();
        assert!((gap - 3.28).abs() < 1e-9, "gap {gap}");

        let mut topo = Topology::new();
        let (start, end) = (curve_a.evaluate(0.0), curve_a.evaluate(1.0));
        let a = edge(
            &mut topo,
            start,
            end,
            EdgeCurve::NurbsCurve(curve_a.clone()),
            Some((0.0, 1.0)),
        );
        let b = edge(
            &mut topo,
            end,
            end + Vec3::new(0.0, 5.0, 0.0),
            EdgeCurve::Line,
            None,
        );
        let piece = edge(
            &mut topo,
            start,
            curve_a.evaluate(0.6),
            EdgeCurve::NurbsCurve(curve_a.clone()),
            Some((0.0, 0.6)),
        );
        let rebuilt = edge(
            &mut topo,
            start,
            end,
            EdgeCurve::NurbsCurve(curve_b),
            Some((0.0, 1.0)),
        );
        assert!(!same_edge(&topo, rebuilt, a).unwrap());
        assert!(!same_edge(&topo, piece, a).unwrap());

        let ambiguous = |candidates: &[usize]| BoundaryEvent::Unresolved {
            candidates: candidates.to_vec(),
            reason: UnresolvedReason::AmbiguousIncidence,
        };
        let mut evolution = BoundaryEvolution {
            edges: claims(&[(piece, ambiguous(&[a, b])), (rebuilt, ambiguous(&[a, b]))]),
            vertices: BTreeMap::new(),
        };
        evolution.bind_unchanged_by_geometry(&topo).unwrap();
        assert_eq!(evolution.edges[&piece], ambiguous(&[a, b]));
        assert_eq!(evolution.edges[&rebuilt], ambiguous(&[a, b]));

        // The same stored curve and trim, written the other way round (ends
        // and trim bounds swapped), is `A` bit for bit: bound, and only then
        // struck from the piece's candidates.
        let copy = edge(
            &mut topo,
            end,
            start,
            EdgeCurve::NurbsCurve(curve_a),
            Some((1.0, 0.0)),
        );
        let mut evolution = BoundaryEvolution {
            edges: claims(&[(piece, ambiguous(&[a, b])), (copy, ambiguous(&[a, b]))]),
            vertices: BTreeMap::new(),
        };
        evolution.bind_unchanged_by_geometry(&topo).unwrap();
        assert_eq!(evolution.edges[&copy], BoundaryEvent::Modified { from: a });
        assert_eq!(evolution.edges[&piece], ambiguous(&[b]));
    }

    /// Claims for `subject` and for `piece` (a shortened piece of `source`),
    /// each between `source` and an unrelated line: after binding by
    /// geometry, `subject` is not bound to `source` and `piece` keeps
    /// `source` among its candidates.
    fn assert_neither_bound_nor_pruned(
        topo: &mut Topology,
        subject: usize,
        source: usize,
        piece: usize,
    ) {
        let far = Point3::new(1e3, 1e3, 1e3);
        let other = edge(
            topo,
            far,
            far + Vec3::new(1.0, 0.0, 0.0),
            EdgeCurve::Line,
            None,
        );
        let ambiguous = |candidates: &[usize]| {
            let mut candidates = candidates.to_vec();
            candidates.compact_sort_unstable();
            BoundaryEvent::Unresolved {
                candidates,
                reason: UnresolvedReason::AmbiguousIncidence,
            }
        };
        assert!(!same_edge(topo, subject, source).unwrap());
        let mut evolution = BoundaryEvolution {
            edges: claims(&[
                (subject, ambiguous(&[source, other])),
                (piece, ambiguous(&[source, other])),
            ]),
            vertices: BTreeMap::new(),
        };
        evolution.bind_unchanged_by_geometry(topo).unwrap();
        assert_eq!(evolution.edges[&subject], ambiguous(&[source, other]));
        assert_eq!(evolution.edges[&piece], ambiguous(&[source, other]));
    }

    /// Re-check 2, finding 1: a trim that skips a sliver of parameter
    /// holding a one-unit excursion, with ends 5e-8 apart.
    #[test]
    fn a_nurbs_trim_skipping_an_excursion_never_binds() {
        let curve = NurbsCurve::new(
            1,
            vec![0.0, 0.0, 2e-10, 4e-10, 1.0, 1.0],
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
                Point3::new(5e-8, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
            ],
            vec![1.0; 4],
        )
        .unwrap();
        let mut topo = Topology::new();
        let end = curve.evaluate(1.0);
        let source = edge(
            &mut topo,
            curve.evaluate(0.0),
            end,
            EdgeCurve::NurbsCurve(curve.clone()),
            Some((0.0, 1.0)),
        );
        let subject = edge(
            &mut topo,
            curve.evaluate(4e-10),
            end,
            EdgeCurve::NurbsCurve(curve.clone()),
            Some((4e-10, 1.0)),
        );
        assert!((curve.evaluate(0.0) - curve.evaluate(4e-10)).length() <= 1e-7);
        assert!((curve.evaluate(2e-10) - curve.evaluate(0.0)).length() > 0.9);
        let piece = edge(
            &mut topo,
            curve.evaluate(0.5),
            end,
            EdgeCurve::NurbsCurve(curve),
            Some((0.5, 1.0)),
        );
        assert_neither_bound_nor_pruned(&mut topo, subject, source, piece);
    }

    /// Re-check 2, finding 2: on the thin ellipse `(cos t, 1e-6 sin t, 0)`,
    /// the source runs over `[-0.01, π + 0.01]`, through both tips at
    /// `(±1, 0, 0)`, and the subject over `[0.01, π - 0.01]`, leaving both
    /// tips out by 5e-5. Their ends lie 2e-8 apart and their parameter
    /// midpoints map to the same point, the semi-minor axis exceeds twice
    /// the tolerance and both arcs are under one turn: the ends-plus-midpoint
    /// check of `edd0cb4` accepted this pair (the test asserts each of its
    /// conditions). The bit-exact rule does not: the trims differ.
    #[test]
    fn a_thin_ellipse_arc_leaving_out_the_tips_never_binds() {
        use std::f64::consts::{FRAC_PI_2, PI};
        let tolerance = 1e-7;
        let ellipse = Ellipse3D::with_axes(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            1e-6,
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        let (s0, s1) = (-0.01, PI + 0.01);
        let (t0, t1) = (0.01, PI - 0.01);
        let mut topo = Topology::new();
        let source = edge(
            &mut topo,
            ellipse.evaluate(s0),
            ellipse.evaluate(s1),
            EdgeCurve::Ellipse(ellipse.clone()),
            Some((s0, s1)),
        );
        let subject = edge(
            &mut topo,
            ellipse.evaluate(t0),
            ellipse.evaluate(t1),
            EdgeCurve::Ellipse(ellipse.clone()),
            Some((t0, t1)),
        );
        // Every condition the `edd0cb4` matcher checked holds.
        let near = |p: Point3, q: Point3| (p - q).length() <= tolerance;
        assert!(near(ellipse.evaluate(s0), ellipse.evaluate(t0)));
        assert!(near(ellipse.evaluate(s1), ellipse.evaluate(t1)));
        assert!(near(
            ellipse.evaluate(0.5 * (s0 + s1)),
            ellipse.evaluate(0.5 * (t0 + t1))
        ));
        assert!(ellipse.semi_minor() > 2.0 * tolerance);
        assert!(s1 - s0 <= std::f64::consts::TAU && t1 - t0 <= std::f64::consts::TAU);
        // Yet the subject misses the source's tips.
        let tip_gap = (ellipse.evaluate(t0) - Point3::new(1.0, 0.0, 0.0)).length();
        assert!(tip_gap > 100.0 * tolerance);
        let piece = edge(
            &mut topo,
            ellipse.evaluate(0.0),
            ellipse.evaluate(FRAC_PI_2),
            EdgeCurve::Ellipse(ellipse),
            Some((0.0, FRAC_PI_2)),
        );
        assert_neither_bound_nor_pruned(&mut topo, subject, source, piece);
    }

    /// Re-check 4, finding 2: on the unit circle in XY, the source runs
    /// untrimmed from `(1, 0, 0)` to `(0, 1, 0)` (the quarter read in the
    /// carrier's direction) and the subject, also untrimmed, the other way
    /// round (the three quarters back). A reversal binds only between
    /// explicit trims, so the subject stays unresolved and its source stays
    /// a candidate of the piece. An untrimmed copy in the source's own
    /// orientation still binds.
    #[test]
    fn a_reversed_untrimmed_circle_never_binds_its_complement() {
        let circle = Circle3D::with_axes(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        let (east, north) = (Point3::new(1.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0));
        let mut topo = Topology::new();
        let source = edge(
            &mut topo,
            east,
            north,
            EdgeCurve::Circle(circle.clone()),
            None,
        );
        let subject = edge(
            &mut topo,
            north,
            east,
            EdgeCurve::Circle(circle.clone()),
            None,
        );
        let piece = edge(
            &mut topo,
            circle.evaluate(0.25),
            north,
            EdgeCurve::Circle(circle.clone()),
            None,
        );
        assert_neither_bound_nor_pruned(&mut topo, subject, source, piece);

        let copy = edge(&mut topo, east, north, EdgeCurve::Circle(circle), None);
        assert!(same_edge(&topo, copy, source).unwrap());
        let other = edge(
            &mut topo,
            north,
            north + Vec3::new(0.0, 4.0, 0.0),
            EdgeCurve::Line,
            None,
        );
        let ambiguous = |candidates: &[usize]| BoundaryEvent::Unresolved {
            candidates: candidates.to_vec(),
            reason: UnresolvedReason::AmbiguousIncidence,
        };
        let mut evolution = BoundaryEvolution {
            edges: claims(&[
                (copy, ambiguous(&[source, other])),
                (piece, ambiguous(&[source, other])),
            ]),
            vertices: BTreeMap::new(),
        };
        evolution.bind_unchanged_by_geometry(&topo).unwrap();
        assert_eq!(
            evolution.edges[&copy],
            BoundaryEvent::Modified { from: source }
        );
        assert_eq!(evolution.edges[&piece], ambiguous(&[other]));
    }

    /// Re-check 4, finding 1: a source vertex and a result vertex both at
    /// `(NaN, 2, 3)` with one NaN payload never bind, and the source is not
    /// struck from another claim; nor does a circle edge whose centre holds
    /// that NaN bind its bit-identical twin.
    #[test]
    fn non_finite_geometry_never_binds_or_strikes_its_source() {
        use remus_topology::vertex::Vertex;
        let nan = f64::from_bits(0x7ff8_0000_0000_0001);
        let at = Point3::new(nan, 2.0, 3.0);
        let mut topo = Topology::new();
        let source = topo.add_vertex(Vertex::new(at, 1e-7)).index();
        let other = topo
            .add_vertex(Vertex::new(Point3::new(9.0, 9.0, 9.0), 1e-7))
            .index();
        let subject = topo.add_vertex(Vertex::new(at, 1e-7)).index();
        let piece = topo
            .add_vertex(Vertex::new(Point3::new(4.0, 5.0, 6.0), 1e-7))
            .index();
        let ambiguous = |candidates: &[usize]| BoundaryEvent::Unresolved {
            candidates: candidates.to_vec(),
            reason: UnresolvedReason::AmbiguousIncidence,
        };
        let mut evolution = BoundaryEvolution {
            edges: BTreeMap::new(),
            vertices: claims(&[
                (subject, ambiguous(&[source, other])),
                (piece, ambiguous(&[source, other])),
            ]),
        };
        evolution.bind_unchanged_by_geometry(&topo).unwrap();
        assert_eq!(evolution.vertices[&subject], ambiguous(&[source, other]));
        assert_eq!(evolution.vertices[&piece], ambiguous(&[source, other]));

        let circle = Circle3D::with_axes(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        let poisoned = Circle3D::with_axes(
            at,
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        let (east, north) = (Point3::new(1.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0));
        let source = edge(
            &mut topo,
            east,
            north,
            EdgeCurve::Circle(poisoned.clone()),
            Some((0.0, std::f64::consts::FRAC_PI_2)),
        );
        let subject = edge(
            &mut topo,
            east,
            north,
            EdgeCurve::Circle(poisoned),
            Some((0.0, std::f64::consts::FRAC_PI_2)),
        );
        let piece = edge(
            &mut topo,
            east,
            circle.evaluate(0.25),
            EdgeCurve::Circle(circle),
            Some((0.0, 0.25)),
        );
        assert_neither_bound_nor_pruned(&mut topo, subject, source, piece);
    }

    /// Re-check 2, finding 3: circle trims `[-π/2, π/2]` and 5e-8 inside
    /// it at both ends on a radius-3 circle, both edges on the same
    /// vertices halfway between: every vertex is within tolerance of both
    /// trims' ends, the trims' ends are 1.5e-7 apart.
    #[test]
    fn circle_trims_apart_by_more_than_the_tolerance_never_bind() {
        use std::f64::consts::FRAC_PI_2;
        let circle = Circle3D::with_axes(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            3.0,
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        let (start, end) = (
            circle.evaluate(-FRAC_PI_2 + 2.5e-8),
            circle.evaluate(FRAC_PI_2 - 2.5e-8),
        );
        let mut topo = Topology::new();
        let source = edge(
            &mut topo,
            start,
            end,
            EdgeCurve::Circle(circle.clone()),
            Some((-FRAC_PI_2, FRAC_PI_2)),
        );
        let subject = edge(
            &mut topo,
            start,
            end,
            EdgeCurve::Circle(circle.clone()),
            Some((-FRAC_PI_2 + 5e-8, FRAC_PI_2 - 5e-8)),
        );
        let piece = edge(
            &mut topo,
            circle.evaluate(0.0),
            end,
            EdgeCurve::Circle(circle),
            Some((0.0, FRAC_PI_2)),
        );
        assert_neither_bound_nor_pruned(&mut topo, subject, source, piece);
    }

    /// Circle arcs bind only as one stored edge: the same carrier and trim
    /// bit for bit, as stored or exactly reversed. The same quarter written
    /// in another frame (re-check 2, finding 4), the complementary three
    /// quarters and a quarter of another circle through the same ends stay
    /// unresolved, and keep the source among their candidates.
    #[test]
    fn circle_arcs_bind_only_bit_for_bit() {
        use std::f64::consts::{FRAC_PI_2, TAU};
        let mut topo = Topology::new();
        let (east, north) = (Point3::new(3.0, 0.0, 0.0), Point3::new(0.0, 3.0, 0.0));
        let circle = Circle3D::with_axes(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            3.0,
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        let source = edge(
            &mut topo,
            east,
            north,
            EdgeCurve::Circle(circle.clone()),
            Some((0.0, FRAC_PI_2)),
        );
        let other = edge(
            &mut topo,
            north,
            north + Vec3::new(0.0, 4.0, 0.0),
            EdgeCurve::Line,
            None,
        );
        let copy = edge(
            &mut topo,
            north,
            east,
            EdgeCurve::Circle(circle.clone()),
            Some((FRAC_PI_2, 0.0)),
        );
        // The same quarter, written from north to east about −z.
        let flipped = Circle3D::with_axes(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, -1.0),
            3.0,
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let reframed = edge(
            &mut topo,
            north,
            east,
            EdgeCurve::Circle(flipped),
            Some((0.0, FRAC_PI_2)),
        );
        // The other three quarters between the same ends.
        let rest = edge(
            &mut topo,
            north,
            east,
            EdgeCurve::Circle(circle),
            Some((FRAC_PI_2, TAU)),
        );
        // A quarter of another circle of the same radius between the same
        // ends (the corner round across the chord).
        let across = Circle3D::with_axes(
            Point3::new(3.0, 3.0, 0.0),
            Vec3::new(0.0, 0.0, -1.0),
            3.0,
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::new(-1.0, 0.0, 0.0),
        )
        .unwrap();
        let off = edge(
            &mut topo,
            east,
            north,
            EdgeCurve::Circle(across),
            Some((0.0, FRAC_PI_2)),
        );
        assert!(same_edge(&topo, copy, source).unwrap());
        for subject in [reframed, rest, off] {
            assert!(!same_edge(&topo, subject, source).unwrap());
        }

        let ambiguous = |candidates: &[usize]| BoundaryEvent::Unresolved {
            candidates: candidates.to_vec(),
            reason: UnresolvedReason::AmbiguousIncidence,
        };
        let mut evolution = BoundaryEvolution {
            edges: claims(&[
                (reframed, ambiguous(&[source, other])),
                (rest, ambiguous(&[source, other])),
            ]),
            vertices: BTreeMap::new(),
        };
        evolution.bind_unchanged_by_geometry(&topo).unwrap();
        assert_eq!(evolution.edges[&reframed], ambiguous(&[source, other]));
        assert_eq!(evolution.edges[&rest], ambiguous(&[source, other]));

        let mut evolution = BoundaryEvolution {
            edges: claims(&[
                (copy, ambiguous(&[source, other])),
                (rest, ambiguous(&[source, other])),
            ]),
            vertices: BTreeMap::new(),
        };
        evolution.bind_unchanged_by_geometry(&topo).unwrap();
        assert_eq!(
            evolution.edges[&copy],
            BoundaryEvent::Modified { from: source }
        );
        assert_eq!(evolution.edges[&rest], ambiguous(&[other]));
    }

    /// Vertices bind only on the same position bit for bit: one 1e-12 off
    /// (well within the linear tolerance) stays unresolved with its source.
    #[test]
    fn vertices_bind_only_bit_for_bit() {
        use remus_topology::vertex::Vertex;
        let mut topo = Topology::new();
        let at = Point3::new(1.0, 2.0, 3.0);
        let source = topo.add_vertex(Vertex::new(at, 1e-7)).index();
        let other = topo
            .add_vertex(Vertex::new(Point3::new(9.0, 9.0, 9.0), 1e-7))
            .index();
        let same = topo.add_vertex(Vertex::new(at, 1e-7)).index();
        let near = topo
            .add_vertex(Vertex::new(at + Vec3::new(1e-12, 0.0, 0.0), 1e-7))
            .index();
        let ambiguous = |candidates: &[usize]| BoundaryEvent::Unresolved {
            candidates: candidates.to_vec(),
            reason: UnresolvedReason::AmbiguousIncidence,
        };
        let mut evolution = BoundaryEvolution {
            edges: BTreeMap::new(),
            vertices: claims(&[(near, ambiguous(&[source, other]))]),
        };
        evolution.bind_unchanged_by_geometry(&topo).unwrap();
        assert_eq!(evolution.vertices[&near], ambiguous(&[source, other]));
        let mut evolution = BoundaryEvolution {
            edges: BTreeMap::new(),
            vertices: claims(&[
                (same, ambiguous(&[source, other])),
                (near, ambiguous(&[source, other])),
            ]),
        };
        evolution.bind_unchanged_by_geometry(&topo).unwrap();
        assert_eq!(
            evolution.vertices[&same],
            BoundaryEvent::Modified { from: source }
        );
        assert_eq!(evolution.vertices[&near], ambiguous(&[other]));
    }

    #[test]
    fn journal_events_keep_kinds_and_drop_only_the_reason() {
        let boundary = BoundaryEvolution {
            edges: claims(&[
                (20, BoundaryEvent::Modified { from: 2 }),
                (21, BoundaryEvent::Merged { from: vec![3, 4] }),
            ]),
            vertices: claims(&[
                (30, BoundaryEvent::Generated { faces: vec![0, 1] }),
                (
                    31,
                    BoundaryEvent::Unresolved {
                        candidates: vec![5, 6],
                        reason: UnresolvedReason::AmbiguousIncidence,
                    },
                ),
            ]),
        };
        let events = boundary.journal_events();
        assert_eq!(
            events,
            vec![
                (
                    EntityKey::edge(20),
                    EventDraft::Modified {
                        from: EntityKey::edge(2)
                    }
                ),
                (
                    EntityKey::edge(21),
                    EventDraft::Merged {
                        from: vec![EntityKey::edge(3), EntityKey::edge(4)]
                    }
                ),
                (
                    EntityKey::vertex(30),
                    EventDraft::Generated {
                        sources: vec![EntityKey::face(0), EntityKey::face(1)]
                    }
                ),
                (
                    EntityKey::vertex(31),
                    EventDraft::Unresolved {
                        candidates: vec![EntityKey::vertex(5), EntityKey::vertex(6)]
                    }
                ),
            ]
        );
        assert_eq!(boundary.unresolved().len(), 1);
    }
}
