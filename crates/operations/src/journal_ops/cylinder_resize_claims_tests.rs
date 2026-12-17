//! Explicit construction events of a local cylindrical resize reach its
//! journal entry beside the identity pairs and the inferred cap
//! subdivisions ([`super::record_cylinder_resize`]).
//!
//! The before and after bodies are controlled: a box (`tangent`), the same
//! box with two of its corners (the two junctions) each split into two
//! vertices joined by a short connector edge shared by the two surviving
//! faces at it (`split`), and the box again (`merged`). The forward edit
//! records the split (each junction vertex `Modified` into both pieces, each
//! connector `Generated` from the faces it lies on), the reverse edit the
//! merge (both pieces `Merged`, each connector `Deleted`). Persistent
//! references to every face, edge and vertex are resolved across both, and
//! conflicting claims are refused with topology and journal unchanged.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::{BTreeMap, BTreeSet};

use remus_math::vec::Point3;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces, solid_vertices};
use remus_topology::journal::{EntityKey, EntityKind, EventDraft, EvolutionDraft, OpId};
use remus_topology::naming::{PersistentRef, Provenance, Resolution, resolve};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire};
use remus_topology::{FaceId, Topology};

use super::{begin_scoped, record_cylinder_resize, solid_entity_keys};
use crate::evolution::EvolutionMap;
use crate::push_pull::{BoundaryClaims, MoveFacesResult};
use remus_topology::solid::{Solid, SolidId};

/// One junction of the split body: the tangent corner's image `vertex`
/// (keeping two of its edges), the new `piece` (taking the third edge), the
/// `connector` between them and the two faces it lies on.
#[derive(Clone, Copy)]
struct Junction {
    tangent: VertexId,
    vertex: VertexId,
    piece: VertexId,
    connector: EdgeId,
    faces: [FaceId; 2],
}

struct Fixture {
    topo: Topology,
    tangent: SolidId,
    split: SolidId,
    merged: SolidId,
    /// Tangent key -> split key, for every tangent entity.
    to_split: BTreeMap<EntityKey, EntityKey>,
    /// Tangent key -> merged key, for every tangent entity.
    to_merged: BTreeMap<EntityKey, EntityKey>,
    junctions: [Junction; 2],
}

fn key_maps(copied: &crate::copy::CopiedSolidEntities) -> BTreeMap<EntityKey, EntityKey> {
    copied
        .face_map
        .iter()
        .map(|(&s, t)| (EntityKey::face(s), EntityKey::face(t.index())))
        .chain(
            copied
                .edge_map
                .iter()
                .map(|(&s, t)| (EntityKey::edge(s), EntityKey::edge(t.index()))),
        )
        .chain(
            copied
                .vertex_map
                .iter()
                .map(|(&s, t)| (EntityKey::vertex(s), EntityKey::vertex(t.index()))),
        )
        .collect()
}

fn vertex_at(topo: &Topology, solid: SolidId, point: Point3) -> VertexId {
    solid_vertices(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&v| (topo.vertex(v).unwrap().point() - point).length() < 1e-9)
        .unwrap()
}

/// Splits `vertex` of `solid`: its lowest-index edge moves to a new vertex
/// 1e-3 along it, joined back by a connector inserted into the two faces
/// using that edge.
fn split_corner(
    topo: &mut Topology,
    solid: SolidId,
    vertex: VertexId,
) -> (VertexId, EdgeId, [FaceId; 2]) {
    let moved = solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&e| {
            let edge = topo.edge(e).unwrap();
            edge.start() == vertex || edge.end() == vertex
        })
        .min_by_key(|e| e.index())
        .unwrap();
    let (start, end) = {
        let edge = topo.edge(moved).unwrap();
        (edge.start(), edge.end())
    };
    let far = if start == vertex { end } else { start };
    let at = topo.vertex(vertex).unwrap().point();
    let toward = topo.vertex(far).unwrap().point() - at;
    let piece = topo.add_vertex(Vertex::new(at + toward * (1e-3 / toward.length()), 1e-7));
    let connector = topo.add_edge(Edge::new(vertex, piece, EdgeCurve::Line));
    let faces: Vec<_> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&f| {
            let wire = topo.face(f).unwrap().outer_wire();
            topo.wire(wire)
                .unwrap()
                .edges()
                .iter()
                .any(|o| o.edge() == moved)
        })
        .collect();
    assert_eq!(faces.len(), 2);
    let edge = topo.edge_mut(moved).unwrap();
    if start == vertex {
        edge.set_start(piece);
    } else {
        edge.set_end(piece);
    }
    for &face in &faces {
        let wire = topo.face(face).unwrap().outer_wire();
        let mut edges = topo.wire(wire).unwrap().edges().to_vec();
        let at = edges.iter().position(|o| o.edge() == moved).unwrap();
        let ends_at_junction = if edges[at].is_forward() {
            end == vertex
        } else {
            start == vertex
        };
        if ends_at_junction {
            // ... moved (now ending at the piece), piece -> vertex, ...
            edges.insert(at + 1, OrientedEdge::new(connector, false));
        } else {
            // ..., vertex -> piece, moved (now starting at the piece) ...
            edges.insert(at, OrientedEdge::new(connector, true));
        }
        let rebuilt = topo.add_wire(Wire::new(edges, true).unwrap());
        let inner = topo.face(face).unwrap().inner_wires().to_vec();
        topo.set_face_boundary_wires(face, rebuilt, inner).unwrap();
    }
    (piece, connector, [faces[0], faces[1]])
}

fn fixture() -> Fixture {
    let mut topo = Topology::new();
    let tangent = crate::primitives::make_box(&mut topo, 2.0, 3.0, 4.0).unwrap();
    let split_copy = crate::copy::copy_solid_with_entity_map(&mut topo, tangent).unwrap();
    let merged_copy = crate::copy::copy_solid_with_entity_map(&mut topo, tangent).unwrap();
    let to_split = key_maps(&split_copy);
    let to_merged = key_maps(&merged_copy);
    let split = split_copy.solid;
    let junctions = [Point3::new(0.0, 0.0, 0.0), Point3::new(2.0, 3.0, 4.0)].map(|corner| {
        let tangent_vertex = vertex_at(&topo, tangent, corner);
        let vertex = vertex_at(&topo, split, corner);
        let (piece, connector, faces) = split_corner(&mut topo, split, vertex);
        Junction {
            tangent: tangent_vertex,
            vertex,
            piece,
            connector,
            faces,
        }
    });
    Fixture {
        topo,
        tangent,
        split,
        merged: merged_copy.solid,
        to_split,
        to_merged,
        junctions,
    }
}

fn face_history(map: &BTreeMap<EntityKey, EntityKey>) -> EvolutionMap {
    let mut history = EvolutionMap::exact();
    for (&source, &target) in map {
        if source.kind == EntityKind::Face {
            history.add_modified(source.index, target.index);
        }
    }
    history
}

impl Fixture {
    fn tangent_key(&self, split: EntityKey) -> EntityKey {
        *self
            .to_split
            .iter()
            .find(|&(_, &s)| s == split)
            .map(|(t, _)| t)
            .unwrap()
    }

    /// The split: every tangent entity continues as its image, except
    /// each junction vertex, which splits into its image and the new piece;
    /// each connector is generated from the two faces it lies on.
    fn forward(&self) -> (MoveFacesResult, BoundaryClaims) {
        let junction_vertices: BTreeSet<_> = self
            .junctions
            .iter()
            .map(|j| EntityKey::vertex(j.tangent.index()))
            .collect();
        let pairs = self
            .to_split
            .iter()
            .filter(|(source, _)| {
                source.kind != EntityKind::Face && !junction_vertices.contains(source)
            })
            .map(|(&s, &t)| (s, t))
            .collect();
        let mut events = Vec::new();
        for j in &self.junctions {
            let from = EntityKey::vertex(j.tangent.index());
            for piece in [j.vertex, j.piece] {
                events.push((
                    EntityKey::vertex(piece.index()),
                    EventDraft::Modified { from },
                ));
            }
            events.push((
                EntityKey::edge(j.connector.index()),
                EventDraft::Generated {
                    sources: j
                        .faces
                        .iter()
                        .map(|f| self.tangent_key(EntityKey::face(f.index())))
                        .collect(),
                },
            ));
        }
        (
            MoveFacesResult {
                solid: self.split,
                evolution: face_history(&self.to_split),
            },
            BoundaryClaims { pairs, events },
        )
    }

    /// The merge back: every split entity continues as the merged image of
    /// its tangent preimage, except each junction's two vertices, which
    /// merge into one, and each connector, which is deleted.
    fn reverse(&self) -> (MoveFacesResult, BoundaryClaims) {
        self.reverse_onto(self.merged, &self.to_merged)
    }

    /// [`Self::reverse`] onto any copy of the tangent body: `to_merged`
    /// takes each tangent key to its image in `merged`.
    fn reverse_onto(
        &self,
        merged: SolidId,
        to_merged: &BTreeMap<EntityKey, EntityKey>,
    ) -> (MoveFacesResult, BoundaryClaims) {
        let mut pairs = Vec::new();
        let mut events = Vec::new();
        for (&tangent, &split) in &self.to_split {
            if tangent.kind == EntityKind::Face
                || self
                    .junctions
                    .iter()
                    .any(|j| tangent == EntityKey::vertex(j.tangent.index()))
            {
                continue;
            }
            pairs.push((split, to_merged[&tangent]));
        }
        for j in &self.junctions {
            events.push((
                to_merged[&EntityKey::vertex(j.tangent.index())],
                EventDraft::Merged {
                    from: vec![
                        EntityKey::vertex(j.vertex.index()),
                        EntityKey::vertex(j.piece.index()),
                    ],
                },
            ));
            events.push((EntityKey::edge(j.connector.index()), EventDraft::Deleted));
        }
        let mut evolution = EvolutionMap::exact();
        for (&tangent, &split) in &self.to_split {
            if tangent.kind == EntityKind::Face {
                evolution.add_modified(split.index, to_merged[&tangent].index);
            }
        }
        (
            MoveFacesResult {
                solid: merged,
                evolution,
            },
            BoundaryClaims { pairs, events },
        )
    }

    /// An anchor entry generating every entity of `solid`, so each has an
    /// operation-output reference; returns them by key.
    fn anchor(&mut self, solid: SolidId) -> BTreeMap<EntityKey, PersistentRef> {
        let pending = begin_scoped(&mut self.topo, "anchor", &[solid]).unwrap();
        let mut draft = EvolutionDraft::construction();
        for key in solid_entity_keys(&self.topo, solid).unwrap() {
            draft.push(
                key,
                EventDraft::Generated {
                    sources: Vec::new(),
                },
            );
        }
        let op = self.topo.journal_record_evolution(pending, draft).unwrap();
        outputs(&self.topo, op)
    }

    fn record(
        &mut self,
        source: SolidId,
        edit: (MoveFacesResult, BoundaryClaims),
    ) -> Result<OpId, crate::OperationsError> {
        remus_topology::transaction::run_transacted(&mut self.topo, |topo| {
            let pending = begin_scoped(topo, "resize_cylindrical_face", &[source])?;
            record_cylinder_resize(topo, pending, source, edit).map(|op| op.op)
        })
    }
}

/// Every output of `op`, by the key it binds when resolved right after it.
fn outputs(topo: &Topology, op: OpId) -> BTreeMap<EntityKey, PersistentRef> {
    let mut found = BTreeMap::new();
    for kind in [EntityKind::Face, EntityKind::Edge, EntityKind::Vertex] {
        for index in 0.. {
            let reference = PersistentRef::operation_output(op, kind, index);
            match resolve(topo, &reference) {
                Resolution::Bound { entity, .. } => {
                    assert!(found.insert(entity, reference).is_none());
                }
                Resolution::NoMatch { .. } => break,
                other => panic!("output {index} of {kind:?} resolved {other:?}"),
            }
        }
    }
    found
}

fn bound(topo: &Topology, reference: &PersistentRef) -> EntityKey {
    match resolve(topo, reference) {
        Resolution::Bound {
            entity,
            provenance: Provenance::Construction,
        } => entity,
        other => panic!("expected one construction binding, got {other:?}"),
    }
}

fn keys(topo: &Topology, solid: SolidId) -> BTreeSet<EntityKey> {
    solid_entity_keys(topo, solid)
        .unwrap()
        .into_iter()
        .collect()
}

#[test]
fn split_and_merge_at_two_junctions_carry_every_reference() {
    let mut fx = fixture();
    let tangent_refs = fx.anchor(fx.tangent);
    let tangent_keys = keys(&fx.topo, fx.tangent);
    let split_keys = keys(&fx.topo, fx.split);
    assert_eq!(tangent_refs.len(), tangent_keys.len());

    // Forward: the split.
    let forward = fx.record(fx.tangent, fx.forward()).unwrap();
    let junction_vertices: BTreeMap<_, _> = fx
        .junctions
        .iter()
        .map(|j| {
            let mut pieces = vec![
                EntityKey::vertex(j.vertex.index()),
                EntityKey::vertex(j.piece.index()),
            ];
            pieces.sort();
            (EntityKey::vertex(j.tangent.index()), pieces)
        })
        .collect();
    for (key, reference) in &tangent_refs {
        if let Some(pieces) = junction_vertices.get(key) {
            assert_eq!(
                resolve(&fx.topo, reference),
                Resolution::BoundMany {
                    entities: pieces.clone(),
                    provenance: Provenance::Construction,
                },
                "a split junction binds both pieces"
            );
            continue;
        }
        // Faces, rims and the edges that changed an endpoint (still the same
        // edge) bind their image, never the stale source key.
        let entity = bound(&fx.topo, reference);
        assert_eq!(entity, fx.to_split[key]);
        assert!(!tangent_keys.contains(&entity));
    }
    // Every split entity is an output of the forward entry: the connectors
    // and pieces are named, none is severed.
    let forward_outputs = outputs(&fx.topo, forward);
    assert_eq!(
        forward_outputs.keys().copied().collect::<BTreeSet<_>>(),
        split_keys
    );
    let entry = fx.topo.journal().entries().last().unwrap().clone();
    let remus_topology::journal::EntryPayload::Evolution { origin, .. } = entry.payload() else {
        panic!("the resize records an evolution");
    };
    assert_eq!(
        *origin,
        remus_topology::journal::RecordedOrigin::Construction
    );

    // Reverse: the merge back.
    let merged_keys = keys(&fx.topo, fx.merged);
    let reverse = fx.record(fx.split, fx.reverse()).unwrap();
    for (key, reference) in &tangent_refs {
        // Both pieces of a junction merged into one vertex: the original
        // reference binds it again; everything else binds its image.
        let entity = bound(&fx.topo, reference);
        assert_eq!(entity, fx.to_merged[key]);
        assert!(merged_keys.contains(&entity));
    }
    for j in &fx.junctions {
        let connector = &forward_outputs[&EntityKey::edge(j.connector.index())];
        assert_eq!(
            resolve(&fx.topo, connector),
            Resolution::Dangling {
                deleted_at: reverse
            },
            "a deleted connector dangles, never rebinds by position"
        );
        let piece = &forward_outputs[&EntityKey::vertex(j.piece.index())];
        assert_eq!(
            bound(&fx.topo, piece),
            fx.to_merged[&EntityKey::vertex(j.tangent.index())]
        );
    }
}

#[test]
fn reverse_alone_merges_pieces_and_dangles_connectors() {
    let mut fx = fixture();
    let split_refs = fx.anchor(fx.split);
    let reverse = fx.record(fx.split, fx.reverse()).unwrap();
    let pieces: BTreeMap<_, _> = fx
        .junctions
        .iter()
        .flat_map(|j| {
            let merged = fx.to_merged[&EntityKey::vertex(j.tangent.index())];
            [
                (EntityKey::vertex(j.vertex.index()), merged),
                (EntityKey::vertex(j.piece.index()), merged),
            ]
        })
        .collect();
    let connectors: BTreeSet<_> = fx
        .junctions
        .iter()
        .map(|j| EntityKey::edge(j.connector.index()))
        .collect();
    for (key, reference) in &split_refs {
        if connectors.contains(key) {
            assert_eq!(
                resolve(&fx.topo, reference),
                Resolution::Dangling {
                    deleted_at: reverse
                }
            );
        } else if let Some(&merged) = pieces.get(key) {
            assert_eq!(bound(&fx.topo, reference), merged);
        } else {
            let tangent = fx.tangent_key(*key);
            assert_eq!(bound(&fx.topo, reference), fx.to_merged[&tangent]);
        }
    }
}

/// Each malformed claim set, applied to the forward or reverse edit.
fn conflicts(fx: &Fixture) -> Vec<(&'static str, SolidId, (MoveFacesResult, BoundaryClaims))> {
    let j = fx.junctions[0];
    let connector = EntityKey::edge(j.connector.index());
    let piece = EntityKey::vertex(j.piece.index());
    let mut cases = Vec::new();
    let mut edit = fx.forward();
    edit.1.events.push((
        connector,
        EventDraft::Generated {
            sources: Vec::new(),
        },
    ));
    cases.push(("twice", fx.tangent, edit));
    let mut edit = fx.forward();
    let target = edit.1.pairs[0].1;
    edit.1.events.push((
        target,
        EventDraft::Generated {
            sources: Vec::new(),
        },
    ));
    cases.push(("pair target", fx.tangent, edit));
    let mut edit = fx.reverse();
    let continuing = edit.1.pairs[0].0;
    edit.1.events.push((continuing, EventDraft::Deleted));
    cases.push(("deletes and continues", fx.split, edit));
    let mut edit = fx.reverse();
    edit.1
        .events
        .push((EntityKey::vertex(j.vertex.index()), EventDraft::Deleted));
    cases.push(("deletes and continues", fx.split, edit));
    // A stale or foreign key: a merged-body edge named as a source of the
    // forward edit, and a source vertex that does not exist.
    let mut edit = fx.forward();
    let foreign = *fx
        .to_merged
        .values()
        .find(|k| k.kind == EntityKind::Edge)
        .unwrap();
    edit.1.events.retain(|(subject, _)| *subject != connector);
    edit.1.events.push((
        connector,
        EventDraft::Generated {
            sources: vec![foreign],
        },
    ));
    cases.push(("outside the source", fx.tangent, edit));
    let mut edit = fx.forward();
    edit.1.events.retain(|(subject, _)| *subject != piece);
    edit.1.events.push((
        piece,
        EventDraft::Modified {
            from: EntityKey::vertex(usize::MAX - 1),
        },
    ));
    cases.push(("outside the source", fx.tangent, edit));
    let mut edit = fx.reverse();
    edit.1
        .events
        .push((EntityKey::edge(usize::MAX - 1), EventDraft::Deleted));
    cases.push(("outside the source", fx.split, edit));
    let mut edit = fx.forward();
    edit.1.events.retain(|(subject, _)| *subject != piece);
    let source_edge = *fx
        .to_split
        .keys()
        .find(|k| k.kind == EntityKind::Edge)
        .unwrap();
    edit.1
        .events
        .push((piece, EventDraft::Modified { from: source_edge }));
    cases.push(("across kinds", fx.tangent, edit));
    let mut edit = fx.forward();
    let face = *fx
        .to_split
        .values()
        .find(|k| k.kind == EntityKind::Face)
        .unwrap();
    edit.1.events.push((
        face,
        EventDraft::Generated {
            sources: Vec::new(),
        },
    ));
    cases.push(("claims a face", fx.tangent, edit));
    let mut edit = fx.forward();
    let stale = fx.to_merged[&EntityKey::vertex(j.tangent.index())];
    edit.1.events.push((
        stale,
        EventDraft::Generated {
            sources: Vec::new(),
        },
    ));
    cases.push(("claims outside the result", fx.tangent, edit));
    // Identity pairs beside explicit events are held to the events' contract,
    // each read as a `Modified` event on its target.
    let source_face = *fx
        .to_split
        .keys()
        .find(|k| k.kind == EntityKind::Face)
        .unwrap();
    let mut edit = fx.forward();
    edit.1.pairs.push((source_face, fx.to_split[&source_face]));
    cases.push(("claims a face", fx.tangent, edit));
    let mut edit = fx.forward();
    let at = edit
        .1
        .pairs
        .iter()
        .position(|(s, _)| s.kind == EntityKind::Edge)
        .unwrap();
    let vertex_target = *fx
        .to_split
        .values()
        .find(|k| k.kind == EntityKind::Vertex)
        .unwrap();
    edit.1.pairs[at].1 = vertex_target;
    cases.push(("states an identity across kinds", fx.tangent, edit));
    // A foreign pair source (a merged-body edge) and a stale pair target (a
    // merged-body edge where the split body is the result).
    let mut edit = fx.forward();
    let split_edge = edit.1.pairs[at].1;
    edit.1.pairs[at].0 = foreign;
    cases.push(("derives from outside the source", fx.tangent, edit));
    let mut edit = fx.forward();
    edit.1.pairs[at].1 = foreign;
    cases.push(("claims outside the result", fx.tangent, edit));
    // A source key named as a pair target: the pair is taken from the
    // result side back into the source.
    let mut edit = fx.forward();
    let source_edge_at = edit.1.pairs[at].0;
    edit.1.pairs.push((source_edge_at, source_edge_at));
    cases.push(("claims outside the result", fx.tangent, edit));
    // A pair from the result solid, as if its sides were swapped.
    let mut edit = fx.forward();
    edit.1.pairs.push((split_edge, split_edge));
    cases.push(("derives from outside the source", fx.tangent, edit));
    cases
}

/// Everything live in `topo`: the journal's entries, the entity counts and
/// the entity keys of `solids` (each, or its error once rolled back).
fn live_state(topo: &Topology, solids: &[SolidId]) -> String {
    format!(
        "{:?}",
        (
            topo.journal().entries(),
            [
                topo.num_vertices(),
                topo.num_edges(),
                topo.num_wires(),
                topo.num_faces(),
                topo.num_shells(),
                topo.num_solids(),
            ],
            solids
                .iter()
                .map(|&solid| solid_entity_keys(topo, solid).map_err(|err| format!("{err:?}")))
                .collect::<Vec<_>>(),
        )
    )
}

#[test]
fn conflicting_claims_refuse_with_topology_and_journal_unchanged() {
    let mut fx = fixture();
    fx.anchor(fx.tangent);
    let solids = [fx.tangent, fx.split, fx.merged];
    for (reason, source, edit) in conflicts(&fx) {
        let entries = fx.topo.journal().entries().len();
        let before = format!("{:?}", fx.topo.to_image());
        let live = live_state(&fx.topo, &solids);
        match fx.record(source, edit) {
            Err(crate::OperationsError::EditRefused {
                kind: crate::RefusalKind::Unproven,
                reason: message,
            }) => assert!(
                message.starts_with("cylindrical resize history") && message.contains(reason),
                "{reason}: {message}"
            ),
            // A subject claimed twice is refused by the journal itself.
            Err(crate::OperationsError::Topology(
                remus_topology::TopologyError::JournalDuplicateEvent { .. },
            )) if reason == "twice" => {}
            other => panic!("{reason}: expected a refusal, got {:?}", other.map(|_| ())),
        }
        assert_eq!(fx.topo.journal().entries().len(), entries, "{reason}");
        assert_eq!(live_state(&fx.topo, &solids), live, "{reason}: live state");
        // The history check refuses before anything is written; the journal's
        // own duplicate refusal has interned the entry's keys, so only its
        // ordinal high-water mark moves.
        if reason != "twice" {
            assert_eq!(
                format!("{:?}", fx.topo.to_image()),
                before,
                "{reason}: arena and journal"
            );
        }
    }
    // The well-formed edits still record afterwards.
    let forward = fx.forward();
    fx.record(fx.tangent, forward).unwrap();
}

/// With no explicit events, the entry is exactly the legacy one: the face
/// history, the identity pairs and the inferred cap subdivisions, in that
/// order, on real resizes (a full turn, a bore, a boss, an oblique wall).
#[test]
fn routes_without_events_record_the_legacy_entry() {
    use remus_math::mat::Mat4;
    type Body = fn(&mut Topology) -> (SolidId, f64);
    let bodies: [Body; 4] = [
        |topo| {
            (
                crate::primitives::make_cylinder(topo, 2.0, 5.0).unwrap(),
                2.5,
            )
        },
        |topo| {
            let block = crate::primitives::make_box(topo, 10.0, 10.0, 4.0).unwrap();
            let drill = crate::primitives::make_cylinder(topo, 2.0, 6.0).unwrap();
            crate::transform::transform_solid(topo, drill, &Mat4::translation(5.0, 5.0, -1.0))
                .unwrap();
            let body = crate::boolean::boolean(topo, crate::boolean::BooleanOp::Cut, block, drill)
                .unwrap();
            (body, 2.5)
        },
        |topo| {
            let block = crate::primitives::make_box(topo, 10.0, 10.0, 4.0).unwrap();
            let boss = crate::primitives::make_cylinder(topo, 2.0, 3.0).unwrap();
            crate::transform::transform_solid(topo, boss, &Mat4::translation(5.0, 5.0, 4.0))
                .unwrap();
            let body = crate::boolean::boolean(topo, crate::boolean::BooleanOp::Fuse, block, boss)
                .unwrap();
            crate::heal::unify_faces(topo, body).unwrap();
            (body, 1.5)
        },
        |topo| {
            let rod = crate::primitives::make_cylinder(topo, 1.0, 6.0).unwrap();
            crate::transform::transform_solid(
                topo,
                rod,
                &(Mat4::translation(1.0, 2.0, 3.0) * Mat4::rotation_x(0.7)),
            )
            .unwrap();
            (rod, 1.25)
        },
    ];
    for (index, body) in bodies.into_iter().enumerate() {
        let mut topo = Topology::new();
        let (solid, radius) = body(&mut topo);
        let wall = solid_faces(&topo, solid)
            .unwrap()
            .into_iter()
            .find(|&f| {
                matches!(
                    topo.face(f).unwrap().surface(),
                    remus_topology::face::FaceSurface::Cylinder(_)
                )
            })
            .unwrap();
        let mut legacy = topo.clone();
        let journaled = super::resize_cylindrical_face_journaled(&mut topo, solid, wall, radius)
            .unwrap_or_else(|error| panic!("body {index}: {error}"));
        let recorded = remus_topology::transaction::run_transacted(&mut legacy, |topo| {
            let pending = begin_scoped(topo, "resize_cylindrical_face", &[solid])?;
            let (result, claims) = crate::push_pull::resize_cylindrical_face_with_entity_evolution(
                topo, solid, wall, radius,
            )?;
            assert!(
                claims.events.is_empty(),
                "body {index} emits no events today"
            );
            let inferred = crate::push_pull::radius_subdivision_outputs(
                topo,
                solid,
                result.solid,
                &result.evolution,
                &claims,
            )?;
            super::record_entity_evolution_with_outputs(
                topo,
                pending,
                &result.evolution,
                &[result.solid],
                &claims.pairs,
                &inferred,
            )
        })
        .unwrap();
        assert_eq!(journaled.op, recorded, "body {index}");
        assert_eq!(
            topo.journal().entries().last().unwrap().payload(),
            legacy.journal().entries().last().unwrap().payload(),
            "body {index}"
        );
    }
}

/// Explicit events on the oblique route are restated over the source the
/// route copied, like its pairs.
#[test]
fn copied_route_restates_explicit_event_sources() {
    let fx = fixture();
    let (_, claims) = fx.forward();
    // Treat the tangent body as a private copy of itself: restating through
    // the identity maps leaves every claim as it was.
    // The maps' type is the route's own, inferred from the call.
    let boundary = fx
        .to_split
        .keys()
        .filter(|k| k.kind != EntityKind::Face)
        .map(|&k| (k, k))
        .collect();
    let faces = fx
        .to_split
        .keys()
        .filter(|k| k.kind == EntityKind::Face)
        .map(|k| (k.index, k.index))
        .collect();
    let expected = claims.events.clone();
    let restated =
        crate::push_pull::remap_boundary_claim_sources(claims, &boundary, &faces).unwrap();
    assert_eq!(restated.events, expected);
    // A source outside the copy is refused, never dropped.
    let (_, claims) = fx.forward();
    let mut partial = boundary;
    partial.remove(&EntityKey::vertex(fx.junctions[0].tangent.index()));
    assert!(crate::push_pull::remap_boundary_claim_sources(claims, &partial, &faces).is_err());
}

/// `claims` with every identity pair stated as an explicit event instead:
/// one source per target as `Modified`, several as `Merged`.
fn as_events(claims: BoundaryClaims) -> BoundaryClaims {
    let mut by_target = BTreeMap::<EntityKey, Vec<EntityKey>>::new();
    for (source, target) in claims.pairs {
        by_target.entry(target).or_default().push(source);
    }
    let mut events = claims.events;
    for (target, mut sources) in by_target {
        sources.sort();
        sources.dedup();
        let event = if let [from] = sources.as_slice() {
            EventDraft::Modified { from: *from }
        } else {
            EventDraft::Merged { from: sources }
        };
        events.push((target, event));
    }
    BoundaryClaims {
        pairs: Vec::new(),
        events,
    }
}

/// Every key `event` names as an input, taken through `map`.
fn map_inputs(event: &EventDraft, map: impl Fn(EntityKey) -> EntityKey) -> EventDraft {
    match event {
        EventDraft::Deleted => EventDraft::Deleted,
        EventDraft::Preserved { from } => EventDraft::Preserved { from: map(*from) },
        EventDraft::Modified { from } => EventDraft::Modified { from: map(*from) },
        EventDraft::Merged { from } => EventDraft::Merged {
            from: from.iter().copied().map(&map).collect(),
        },
        EventDraft::Generated { sources } => EventDraft::Generated {
            sources: sources.iter().copied().map(&map).collect(),
        },
        EventDraft::Unresolved { candidates } => EventDraft::Unresolved {
            candidates: candidates.iter().copied().map(&map).collect(),
        },
    }
}

/// How every reference in `refs` resolves.
fn resolutions(
    topo: &Topology,
    refs: &BTreeMap<EntityKey, PersistentRef>,
) -> BTreeMap<EntityKey, Resolution> {
    refs.iter()
        .map(|(&key, reference)| (key, resolve(topo, reference)))
        .collect()
}

/// A `Deleted` event names a source entity that is gone: one the result
/// still holds is refused, even with no identity pair continuing it, and
/// the same entity stated as kept records.
#[test]
fn a_deleted_subject_must_leave_the_result() {
    let mut fx = fixture();
    // A result that keeps the source's own shell, so every source entity is
    // also a result entity. Built before the anchor, so no barrier stands
    // between the anchor and the edit.
    let shell = fx.topo.solid(fx.tangent).unwrap().outer_shell();
    let kept = fx.topo.add_solid(Solid::new(shell, Vec::new()));
    let refs = fx.anchor(fx.tangent);
    let source_keys = keys(&fx.topo, fx.tangent);
    assert_eq!(keys(&fx.topo, kept), source_keys);
    let edge = *source_keys
        .iter()
        .find(|k| k.kind == EntityKind::Edge)
        .unwrap();
    let edit = |claim: EventDraft| {
        let mut evolution = EvolutionMap::exact();
        for key in &source_keys {
            if key.kind == EntityKind::Face {
                evolution.add_modified(key.index, key.index);
            }
        }
        let pairs = source_keys
            .iter()
            .filter(|&&k| k.kind != EntityKind::Face && k != edge)
            .map(|&k| (k, k))
            .collect();
        (
            MoveFacesResult {
                solid: kept,
                evolution,
            },
            BoundaryClaims {
                pairs,
                events: vec![(edge, claim)],
            },
        )
    };
    let before = format!("{:?}", fx.topo.to_image());
    match fx.record(fx.tangent, edit(EventDraft::Deleted)) {
        Err(crate::OperationsError::EditRefused {
            kind: crate::RefusalKind::Unproven,
            reason,
        }) => assert!(reason.contains("still in the result"), "{reason}"),
        other => panic!("expected a refusal, got {:?}", other.map(|_| ())),
    }
    assert_eq!(format!("{:?}", fx.topo.to_image()), before);
    let op = fx
        .record(fx.tangent, edit(EventDraft::Preserved { from: edge }))
        .unwrap();
    assert!(outputs(&fx.topo, op).contains_key(&edge));
    assert_eq!(bound(&fx.topo, &refs[&edge]), edge);
}

/// The journaled route builds its candidate body inside the transaction
/// before recording; a refused record takes that body back with the
/// journal entry, leaving the arena as it was. The same build with
/// well-formed claims keeps both.
#[test]
fn a_refusal_rolls_back_the_candidate_built_in_its_transaction() {
    let mut fx = fixture();
    fx.anchor(fx.split);
    for conflicting in [true, false] {
        // A rollback keeps the arena's and journal's high-water marks (the
        // candidate's slots stay allocated, retired); everything live is as
        // it was.
        let live = |topo: &Topology| live_state(topo, &[fx.tangent, fx.split, fx.merged]);
        let before = live(&fx.topo);
        let entries = fx.topo.journal().entries().len();
        let solids = fx.topo.num_solids();
        let faces = fx.topo.num_faces();
        let mut built = None;
        let plan = fixture_parts(&fx);
        let outcome = remus_topology::transaction::run_transacted(&mut fx.topo, |topo| {
            let pending = begin_scoped(topo, "resize_cylindrical_face", &[plan.split])?;
            // The candidate: a fresh body allocated as the resize builds one.
            let copy = crate::copy::copy_solid_with_entity_map(topo, plan.tangent)?;
            assert_eq!(topo.num_solids(), solids + 1);
            assert_eq!(topo.num_faces(), faces + 6);
            built = Some(copy.solid);
            let (result, mut claims) = plan.reverse_onto(copy.solid, &key_maps(&copy));
            if conflicting {
                let continuing = claims.pairs[0].0;
                claims.events.push((continuing, EventDraft::Deleted));
            }
            record_cylinder_resize(topo, pending, plan.split, (result, claims)).map(|op| op.op)
        });
        let candidate = built.unwrap();
        if conflicting {
            assert!(matches!(
                outcome,
                Err(crate::OperationsError::EditRefused { .. })
            ));
            assert_eq!(fx.topo.journal().entries().len(), entries);
            assert_eq!(fx.topo.num_solids(), solids);
            assert!(solid_entity_keys(&fx.topo, candidate).is_err());
            assert_eq!(live(&fx.topo), before);
        } else {
            let op = outcome.unwrap();
            assert_eq!(fx.topo.journal().entries().len(), entries + 1);
            assert_eq!(fx.topo.num_solids(), solids + 1);
            assert_eq!(
                outputs(&fx.topo, op)
                    .keys()
                    .copied()
                    .collect::<BTreeSet<_>>(),
                keys(&fx.topo, candidate)
            );
        }
    }
}

/// The oblique route makes its claims on a private copy of the source,
/// numbered apart from it, and restates every source key (pair sources,
/// identity inputs, generating sources, deleted subjects, unresolved
/// candidates) over the source while keeping every result key; the
/// restated claims record. Both directions: the split (pairs, `Modified`,
/// `Generated`, `Unresolved`) and the merge (pairs, `Merged`, `Deleted`).
#[test]
fn copied_route_restates_claims_made_on_a_differently_numbered_copy() {
    let mut fx = fixture();
    for forward in [true, false] {
        let (source, (result, mut claims)) = if forward {
            (fx.tangent, fx.forward())
        } else {
            (fx.split, fx.reverse())
        };
        if forward {
            // One piece stated as unresolved between its junction vertex and
            // a vertex the copy does not hold (dropped, as the face history
            // drops it).
            let j = fx.junctions[1];
            let piece = EntityKey::vertex(j.piece.index());
            for (subject, event) in &mut claims.events {
                if *subject == piece {
                    *event = EventDraft::Unresolved {
                        candidates: vec![EntityKey::vertex(j.tangent.index())],
                    };
                }
            }
        }
        // The route's private copy of the source.
        let copy = crate::copy::copy_solid_with_entity_map(&mut fx.topo, source).unwrap();
        let to_copy = key_maps(&copy);
        assert_eq!(
            to_copy.keys().copied().collect::<BTreeSet<_>>(),
            keys(&fx.topo, source)
        );
        assert!(to_copy.iter().all(|(s, c)| s.index != c.index));
        let outside = EntityKey::vertex(usize::MAX - 1);
        let local = |key: EntityKey| to_copy[&key];
        let on_copy = BoundaryClaims {
            pairs: claims.pairs.iter().map(|&(s, t)| (local(s), t)).collect(),
            events: claims
                .events
                .iter()
                .map(|(subject, event)| match event {
                    EventDraft::Deleted => (local(*subject), EventDraft::Deleted),
                    EventDraft::Unresolved { candidates } => (
                        *subject,
                        EventDraft::Unresolved {
                            candidates: candidates
                                .iter()
                                .map(|&k| local(k))
                                .chain([outside])
                                .collect(),
                        },
                    ),
                    other => (*subject, map_inputs(other, local)),
                })
                .collect(),
        };
        assert!(
            on_copy
                .events
                .iter()
                .any(|(_, e)| *e == EventDraft::Deleted)
                != forward
        );
        let boundary = to_copy
            .iter()
            .filter(|(k, _)| k.kind != EntityKind::Face)
            .map(|(&s, &c)| (c, s))
            .collect();
        let faces = to_copy
            .iter()
            .filter(|(k, _)| k.kind == EntityKind::Face)
            .map(|(s, c)| (c.index, s.index))
            .collect();
        let restated =
            crate::push_pull::remap_boundary_claim_sources(on_copy, &boundary, &faces).unwrap();
        assert_eq!(restated.pairs, claims.pairs);
        assert_eq!(restated.events, claims.events);
        let result_keys = keys(&fx.topo, result.solid);
        assert!(
            restated
                .events
                .iter()
                .filter(|(_, e)| *e != EventDraft::Deleted)
                .all(|(subject, _)| result_keys.contains(subject))
        );
        fx.record(source, (result, restated))
            .unwrap_or_else(|error| panic!("forward {forward}: {error}"));
    }
}

/// Identities stated only as explicit events complete inference exactly as
/// the same identities stated as pairs: every reference resolves the same
/// and every result entity is an output.
#[test]
fn event_only_identities_record_as_pairs_do() {
    for forward in [true, false] {
        let mut fx = fixture();
        let source = if forward { fx.tangent } else { fx.split };
        let refs = fx.anchor(source);
        let mut events_only = Fixture {
            topo: fx.topo.clone(),
            ..fixture_parts(&fx)
        };
        let edit = if forward { fx.forward() } else { fx.reverse() };
        let (result, claims) = if forward { fx.forward() } else { fx.reverse() };
        let by_pairs = fx.record(source, edit).unwrap();
        let by_events = events_only
            .record(source, (result, as_events(claims)))
            .unwrap();
        assert_eq!(by_pairs, by_events);
        assert_eq!(
            resolutions(&fx.topo, &refs),
            resolutions(&events_only.topo, &refs),
            "forward {forward}"
        );
        assert_eq!(
            outputs(&fx.topo, by_pairs).keys().collect::<Vec<_>>(),
            outputs(&events_only.topo, by_events)
                .keys()
                .collect::<Vec<_>>(),
            "forward {forward}"
        );
    }
}

fn fixture_parts(fx: &Fixture) -> Fixture {
    Fixture {
        topo: Topology::new(),
        tangent: fx.tangent,
        split: fx.split,
        merged: fx.merged,
        to_split: fx.to_split.clone(),
        to_merged: fx.to_merged.clone(),
        junctions: fx.junctions,
    }
}

/// A cap subdivision: a box (`plain`) and its copy (`split`) whose top face
/// is cut along a diagonal into two coplanar faces, `top` (the top's image)
/// and `other`, sharing the `diagonal` edge between two existing corners.
struct DiagonalCap {
    topo: Topology,
    plain: SolidId,
    split: SolidId,
    /// Plain key -> split key, for every plain entity.
    to_split: BTreeMap<EntityKey, EntityKey>,
    plain_top: EntityKey,
    other: EntityKey,
    diagonal: EntityKey,
}

fn diagonal_cap() -> DiagonalCap {
    use remus_topology::face::Face;
    use remus_topology::shell::Shell;
    let mut topo = Topology::new();
    let plain = crate::primitives::make_box(&mut topo, 2.0, 3.0, 4.0).unwrap();
    let copy = crate::copy::copy_solid_with_entity_map(&mut topo, plain).unwrap();
    let to_split = key_maps(&copy);
    let top = solid_faces(&topo, copy.solid)
        .unwrap()
        .into_iter()
        .find(|&f| {
            let wire = topo.face(f).unwrap().outer_wire();
            topo.wire(wire).unwrap().edges().iter().all(|o| {
                let edge = topo.edge(o.edge()).unwrap();
                [edge.start(), edge.end()]
                    .iter()
                    .all(|&v| (topo.vertex(v).unwrap().point().z() - 4.0).abs() < 1e-9)
            })
        })
        .unwrap();
    let wire = topo.face(top).unwrap().outer_wire();
    let edges = topo.wire(wire).unwrap().edges().to_vec();
    assert_eq!(edges.len(), 4);
    let start = |o: &OrientedEdge| {
        let edge = topo.edge(o.edge()).unwrap();
        if o.is_forward() {
            edge.start()
        } else {
            edge.end()
        }
    };
    let (s0, s2) = (start(&edges[0]), start(&edges[2]));
    let diagonal = topo.add_edge(Edge::new(s0, s2, EdgeCurve::Line));
    let first = topo.add_wire(
        Wire::new(
            vec![edges[0], edges[1], OrientedEdge::new(diagonal, false)],
            true,
        )
        .unwrap(),
    );
    let second = topo.add_wire(
        Wire::new(
            vec![edges[2], edges[3], OrientedEdge::new(diagonal, true)],
            true,
        )
        .unwrap(),
    );
    topo.set_face_boundary_wires(top, first, Vec::new())
        .unwrap();
    let (surface, reversed) = {
        let face = topo.face(top).unwrap();
        (face.surface().clone(), face.is_reversed())
    };
    let other = topo.add_face(if reversed {
        Face::new_reversed(second, Vec::new(), surface)
    } else {
        Face::new(second, Vec::new(), surface)
    });
    let mut faces = solid_faces(&topo, copy.solid).unwrap();
    faces.push(other);
    let shell = topo.add_shell(Shell::new(faces).unwrap());
    let split = topo.add_solid(Solid::new(shell, Vec::new()));
    let plain_top = *to_split
        .iter()
        .find(|&(_, &s)| s == EntityKey::face(top.index()))
        .unwrap()
        .0;
    DiagonalCap {
        topo,
        plain,
        split,
        to_split,
        plain_top,
        other: EntityKey::face(other.index()),
        diagonal: EntityKey::edge(diagonal.index()),
    }
}

impl DiagonalCap {
    /// The subdivision removed (`split` -> `plain`: `other` deleted into
    /// `top`, the diagonal retired) when `removal`, else introduced (`plain`
    /// -> `split`: the top modified into both, the diagonal generated). Every
    /// other boundary entity continues, stated as identity pairs.
    fn edit(&self, removal: bool) -> (SolidId, (MoveFacesResult, BoundaryClaims)) {
        let mut evolution = EvolutionMap::exact();
        let mut pairs = Vec::new();
        for (&plain, &split) in &self.to_split {
            let (from, to) = if removal {
                (split, plain)
            } else {
                (plain, split)
            };
            if plain.kind == EntityKind::Face {
                evolution.add_modified(from.index, to.index);
            } else {
                pairs.push((from, to));
            }
        }
        if removal {
            evolution.add_deleted(self.other.index);
        } else {
            evolution.add_modified(self.plain_top.index, self.other.index);
        }
        let (source, result) = if removal {
            (self.split, self.plain)
        } else {
            (self.plain, self.split)
        };
        (
            source,
            (
                MoveFacesResult {
                    solid: result,
                    evolution,
                },
                BoundaryClaims {
                    pairs,
                    events: Vec::new(),
                },
            ),
        )
    }

    fn inferred(
        &self,
        source: SolidId,
        result: &MoveFacesResult,
        claims: &BoundaryClaims,
    ) -> Vec<(EntityKey, EventDraft)> {
        crate::push_pull::radius_subdivision_outputs(
            &self.topo,
            source,
            result.solid,
            &result.evolution,
            claims,
        )
        .unwrap()
    }
}

/// Identities stated only as explicit events complete the cap subdivision
/// inference as identity pairs do: removing the subdivision retires its
/// diagonal, introducing it generates the diagonal from the top it splits.
/// Claims that leave one identity out, or state none, infer nothing; and
/// the event-only edit records as the pair edit does.
#[test]
fn event_only_identities_complete_cap_subdivision_inference() {
    for removal in [true, false] {
        let cap = diagonal_cap();
        let (source, (result, claims)) = cap.edit(removal);
        let expected = if removal {
            (cap.diagonal, EventDraft::Deleted)
        } else {
            (
                cap.diagonal,
                EventDraft::Generated {
                    sources: vec![cap.plain_top],
                },
            )
        };
        assert_eq!(
            cap.inferred(source, &result, &claims),
            vec![expected.clone()]
        );
        let events_only = as_events(BoundaryClaims {
            pairs: claims.pairs.clone(),
            events: Vec::new(),
        });
        assert!(events_only.pairs.is_empty());
        assert_eq!(
            cap.inferred(source, &result, &events_only),
            vec![expected],
            "removal {removal}"
        );
        // Incomplete: one boundary identity left unstated. Nothing is
        // inferred around it, by position or otherwise.
        let mut incomplete = as_events(BoundaryClaims {
            pairs: claims.pairs.clone(),
            events: Vec::new(),
        });
        let dropped = incomplete
            .events
            .iter()
            .position(|(subject, _)| subject.kind == EntityKind::Edge)
            .unwrap();
        incomplete.events.remove(dropped);
        assert!(cap.inferred(source, &result, &incomplete).is_empty());
        // No identity at all: only construction events state nothing to
        // complete.
        let no_identity = BoundaryClaims {
            pairs: Vec::new(),
            events: vec![(
                cap.diagonal,
                if removal {
                    EventDraft::Deleted
                } else {
                    EventDraft::Generated {
                        sources: Vec::new(),
                    }
                },
            )],
        };
        assert!(cap.inferred(source, &result, &no_identity).is_empty());

        // Recorded: the event-only edit binds every reference as the pair
        // edit does, and the diagonal dangles (removal) or is an output.
        let mut by_pairs = cap.topo.clone();
        let mut by_events = cap.topo.clone();
        let refs = {
            let pending = begin_scoped(&mut by_pairs, "anchor", &[source]).unwrap();
            let mut draft = EvolutionDraft::construction();
            for key in solid_entity_keys(&by_pairs, source).unwrap() {
                draft.push(
                    key,
                    EventDraft::Generated {
                        sources: Vec::new(),
                    },
                );
            }
            let op = by_pairs
                .journal_record_evolution(pending, draft.clone())
                .unwrap();
            let pending = begin_scoped(&mut by_events, "anchor", &[source]).unwrap();
            assert_eq!(
                by_events.journal_record_evolution(pending, draft).unwrap(),
                op
            );
            outputs(&by_pairs, op)
        };
        let record = |topo: &mut Topology, edit: (MoveFacesResult, BoundaryClaims)| {
            remus_topology::transaction::run_transacted(topo, |topo| {
                let pending = begin_scoped(topo, "resize_cylindrical_face", &[source])?;
                record_cylinder_resize(topo, pending, source, edit).map(|op| op.op)
            })
            .unwrap()
        };
        let pair_op = record(&mut by_pairs, cap.edit(removal).1);
        let (_, (result, claims)) = cap.edit(removal);
        let event_op = record(&mut by_events, (result, as_events(claims)));
        assert_eq!(pair_op, event_op);
        assert_eq!(
            resolutions(&by_pairs, &refs),
            resolutions(&by_events, &refs),
            "removal {removal}"
        );
        let event_outputs = outputs(&by_events, event_op);
        assert_eq!(
            outputs(&by_pairs, pair_op).keys().collect::<Vec<_>>(),
            event_outputs.keys().collect::<Vec<_>>()
        );
        if removal {
            assert_eq!(
                resolve(&by_events, &refs[&cap.diagonal]),
                Resolution::Dangling {
                    deleted_at: event_op
                }
            );
        } else {
            assert!(event_outputs.contains_key(&cap.diagonal));
            assert_eq!(
                event_outputs.keys().copied().collect::<BTreeSet<_>>(),
                keys(&by_events, cap.split)
            );
        }
    }
}

/// Rebuild both cap triangles from one source face, keeping the diagonal
/// handle without asserting its identity. Its explicit result event must
/// be the only event for that key, even though its old face was deleted.
#[test]
fn reused_cap_diagonal_keeps_its_unresolved_event() {
    use remus_topology::journal::EntityEvent;
    use remus_topology::shell::Shell;

    let mut cap = diagonal_cap();
    let mut evolution = EvolutionMap::exact();
    let top = cap.to_split[&cap.plain_top];
    let mut faces = solid_faces(&cap.topo, cap.split).unwrap();
    for face in &mut faces {
        let source = EntityKey::face(face.index());
        if source == top || source == cap.other {
            *face = cap.topo.add_face(cap.topo.face(*face).unwrap().clone());
            evolution.add_modified(top.index, face.index());
        } else {
            evolution.add_modified(source.index, face.index());
        }
    }
    evolution.add_deleted(cap.other.index);
    let shell = cap.topo.add_shell(Shell::new(faces).unwrap());
    let solid = cap.topo.add_solid(Solid::new(shell, Vec::new()));
    let mut claims = BoundaryClaims::default();
    for key in keys(&cap.topo, cap.split) {
        if key.kind == EntityKind::Face {
            continue;
        }
        let event = if key == cap.diagonal {
            EventDraft::Unresolved {
                candidates: vec![key],
            }
        } else {
            EventDraft::Preserved { from: key }
        };
        claims.events.push((key, event));
    }

    let pending = begin_scoped(&mut cap.topo, "resize_cylindrical_face", &[cap.split]).unwrap();
    let edit = (MoveFacesResult { solid, evolution }, claims);
    let op = record_cylinder_resize(&mut cap.topo, pending, cap.split, edit)
        .unwrap()
        .op;
    let journal = cap.topo.journal();
    let diagonal = journal.ordinal_of(cap.diagonal).unwrap();
    let expected = EntityEvent::Unresolved {
        candidates: vec![diagonal],
    };
    assert_eq!(journal.events_for(diagonal), vec![(op, &expected)]);
}
