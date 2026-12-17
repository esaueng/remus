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

use std::collections::{BTreeMap, BTreeSet, HashMap};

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
use remus_topology::solid::SolidId;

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
            pairs.push((split, self.to_merged[&tangent]));
        }
        for j in &self.junctions {
            events.push((
                self.to_merged[&EntityKey::vertex(j.tangent.index())],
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
                evolution.add_modified(split.index, self.to_merged[&tangent].index);
            }
        }
        (
            MoveFacesResult {
                solid: self.merged,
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
    let pieces: HashMap<_, _> = fx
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
    cases.push(("identity target", fx.tangent, edit));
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
    cases.push(("not in the source", fx.tangent, edit));
    let mut edit = fx.forward();
    edit.1.events.retain(|(subject, _)| *subject != piece);
    edit.1.events.push((
        piece,
        EventDraft::Modified {
            from: EntityKey::vertex(usize::MAX - 1),
        },
    ));
    cases.push(("not in the source", fx.tangent, edit));
    let mut edit = fx.reverse();
    edit.1
        .events
        .push((EntityKey::edge(usize::MAX - 1), EventDraft::Deleted));
    cases.push(("not in the source", fx.split, edit));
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
    cases.push(("as an identity of", fx.tangent, edit));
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
    cases.push(("as a boundary entity", fx.tangent, edit));
    let mut edit = fx.forward();
    let stale = fx.to_merged[&EntityKey::vertex(j.tangent.index())];
    edit.1.events.push((
        stale,
        EventDraft::Generated {
            sources: Vec::new(),
        },
    ));
    cases.push(("not in the result", fx.tangent, edit));
    cases
}

#[test]
fn conflicting_claims_refuse_with_topology_and_journal_unchanged() {
    let mut fx = fixture();
    fx.anchor(fx.tangent);
    for (reason, source, edit) in conflicts(&fx) {
        let entries = fx.topo.journal().entries().len();
        let before = fx.topo.clone();
        match fx.record(source, edit) {
            Err(crate::OperationsError::EditRefused {
                kind: crate::RefusalKind::Unproven,
                reason: message,
            }) => assert!(
                message.starts_with("cylindrical resize history") && message.contains(reason),
                "{reason}: {message}"
            ),
            other => panic!("{reason}: expected a refusal, got {:?}", other.map(|_| ())),
        }
        assert_eq!(fx.topo.journal().entries().len(), entries, "{reason}");
        assert_eq!(
            solid_entity_keys(&fx.topo, fx.split).unwrap(),
            solid_entity_keys(&before, fx.split).unwrap(),
            "{reason}"
        );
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
    let boundary: HashMap<_, _> = fx
        .to_split
        .keys()
        .filter(|k| k.kind != EntityKind::Face)
        .map(|&k| (k, k))
        .collect();
    let faces: HashMap<_, _> = fx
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
