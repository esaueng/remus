// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Split faces using `FaceInfo` data from the PaveFiller.
//!
//! For each face that has section pave blocks, converts them to
//! [`SectionEdge`] entries and calls [`split_face_2d`] to produce
//! geometric sub-faces. Faces without intersection data pass through
//! unchanged.
//!
//! # Diagnostic probes
//!
//! The `log::debug!` lines in this file come in two families. The
//! `fill_images_faces:` lines are unconditional per-face progress records:
//! a `log` subscriber at Debug level always receives one per processed
//! face, so a run that shows zero of them while other `remus_algo` records
//! arrive means the face loop never ran (or the subscriber filters them
//! out) — not that logging is broken. The `SECS` / `SPLITW` / `WALLBAND` /
//! `PAVES` / `ARC` / `CLIP` lines are opt-in probes behind `BK_*` env vars
//! (see each call site); those only emit when their env var is set, so a
//! zero count there while the `fill_images_faces:` lines flow is expected,
//! and a zero count of the `fill_images_faces:` lines themselves while the
//! env-gated probes are awaited is a subscriber/env misconfiguration, not a
//! logging defect. The replay harness's content filter (which passes only
//! recognized diagnostic families) must name a probe family to observe it:
//! an unlisted prefix reads as a false zero.

use remus_math::compact_sort::CompactSort;
use std::collections::BTreeMap;

/// Quantized 3D position pair for CommonBlock edge matching.
type CbEdgeKey = ((i64, i64, i64), (i64, i64, i64));

/// Scale for vertex deduplication in the face splitter.
///
/// Uses 1e10 to match vertices from the same computation path that
/// may differ by floating-point noise (~1e-14). This is coarser than
/// bit-identical (1e12) but much tighter than modeling tolerance (1e7).
/// Vertices from the same plane-plane intersection that land on
/// different face splits will share VertexIds, reducing the Euler
/// vertex count. Geometrically distinct vertices (>1e-10 apart)
/// remain separate.
const VERTEX_DEDUP_SCALE: f64 = 1e10;

use remus_math::aabb::Aabb3;
use remus_math::context::OperationContext;
use remus_math::det_hash::{DetHashMap, DetHashSet};
use remus_math::tolerance::Tolerance;
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

use crate::ds::{GfaArena, PaveBlockId, Rank};
use crate::error::AlgoError;

use super::SubFace;
use super::face_class::FaceClass;
use super::face_splitter::split_face_2d;
use super::split_types::{SectionEdge, SurfaceInfo};

/// Build sub-faces for all faces that have intersection data.
///
/// For faces with section edges (from FF intersection), calls the full
/// face splitter to produce geometrically split sub-faces. Faces
/// without intersection data pass through as single sub-faces.
///
/// # Errors
///
/// Returns [`AlgoError::FaceSplitFailed`] when a generated non-Line boundary
/// lacks valid parameter authority or its carried range misses its endpoints.
#[allow(clippy::too_many_lines, clippy::type_complexity)]
pub fn fill_images_faces(
    topo: &mut Topology,
    arena: &GfaArena,
    edge_images: &DetHashMap<EdgeId, Vec<EdgeId>>,
    face_ranks: &DetHashMap<FaceId, Rank>,
    tol: Tolerance,
    context: &OperationContext,
    lineage: &mut super::split_types::EdgeLineageLog,
) -> Result<Vec<SubFace>, AlgoError> {
    crate::gfa::begin_partition();
    let mut sub_faces = Vec::new();

    // Shared edge cache: (face_id, source_edge_idx) → EdgeId. Ensures section
    // edges (which appear in both forward and reverse in adjacent loops from
    // the SAME face's split) reference the SAME topology edge entity.
    let mut shared_edge_cache: DetHashMap<(usize, usize), remus_topology::edge::EdgeId> =
        DetHashMap::default();

    // CommonBlock position-pair → shared EdgeId. When building sub-face edges,
    // if the edge endpoints match a CB's split_edge endpoints (by quantized
    // position), reuse the CB's edge entity. This ensures faces from different
    // input solids share the same EdgeId at their common boundaries.
    let cb_qpair_edges: DetHashMap<CbEdgeKey, remus_topology::edge::EdgeId> = {
        let scale = VERTEX_DEDUP_SCALE;
        let qpt = |p: remus_math::vec::Point3| -> (i64, i64, i64) {
            (
                (p.x() * scale).round() as i64,
                (p.y() * scale).round() as i64,
                (p.z() * scale).round() as i64,
            )
        };
        let mut map = DetHashMap::default();
        for (_, cb) in arena.common_blocks.iter() {
            if let Some(edge_id) = cb.split_edge
                && let Ok(edge) = topo.edge(edge_id)
                && let (Ok(sv), Ok(ev)) = (topo.vertex(edge.start()), topo.vertex(edge.end()))
            {
                let qs = qpt(sv.point());
                let qe = qpt(ev.point());
                let key = if qs <= qe { (qs, qe) } else { (qe, qs) };
                map.insert(key, edge_id);
            }
        }
        map
    };

    // Build vertex seed from VV-phase merged vertices.
    //
    // `same_domain_vertices` is a BTreeMap (deterministic iteration), but
    // the previous implementation collected its values into a HashSet for
    // dedup before iterating. HashSet iteration uses a randomized hasher,
    // so the order of `seed.entry(key).or_insert(vid)` calls varied per
    // run — when two distinct VertexIds quantized to the same key, the
    // "winning" vid was nondeterministic. That nondeterminism propagated
    // into face ordering in the result solid and ultimately drove
    // 100-500× variance in `bench_boolean_64_holes`.
    //
    // Fix: dedup the BTreeMap values via a sorted Vec. The canonical
    // policy is now explicit — lowest VertexId wins per quantized key,
    // independent of how `same_domain_vertices` was populated. Different
    // from the BTreeMap's natural value order (which is the order keys
    // were inserted), but that order wasn't load-bearing here, and an
    // explicit "lowest id wins" policy is easier to reason about than
    // "whatever the BTreeMap's value iteration happened to be."
    let vv_vertex_seed: BTreeMap<(i64, i64, i64), remus_topology::vertex::VertexId> = {
        let scale = VERTEX_DEDUP_SCALE;
        let mut seed = BTreeMap::new();
        let mut canonical_vids: Vec<remus_topology::vertex::VertexId> =
            arena.same_domain_vertices.values().copied().collect();
        canonical_vids.compact_sort_unstable();
        canonical_vids.dedup();
        for vid in canonical_vids {
            if let Ok(v) = topo.vertex(vid) {
                let pt = v.point();
                let key = (
                    (pt.x() * scale).round() as i64,
                    (pt.y() * scale).round() as i64,
                    (pt.z() * scale).round() as i64,
                );
                seed.entry(key).or_insert(vid);
            }
        }
        seed
    };

    // Shared quantization helper for vertex position dedup.
    let qpos = |p: Point3| -> (i64, i64, i64) {
        (
            (p.x() * VERTEX_DEDUP_SCALE).round() as i64,
            (p.y() * VERTEX_DEDUP_SCALE).round() as i64,
            (p.z() * VERTEX_DEDUP_SCALE).round() as i64,
        )
    };

    // PB vertex registry: cross-face pool of FRESH vertices at CB positions.
    let mut pb_vertex_registry: BTreeMap<(i64, i64, i64), remus_topology::vertex::VertexId> =
        BTreeMap::new();

    // ── CommonBlock vertex pre-pass ─────────────────────────────────
    // Create FRESH vertices at CommonBlock split edge positions.
    {
        let cb_positions: Vec<Point3> = arena
            .common_blocks
            .iter()
            .filter_map(|(_, cb)| {
                let eid = cb.split_edge?;
                let e = topo.edge(eid).ok()?;
                let mut pts = Vec::new();
                if let Ok(v) = topo.vertex(e.start()) {
                    pts.push(v.point());
                }
                if let Ok(v) = topo.vertex(e.end()) {
                    pts.push(v.point());
                }
                Some(pts)
            })
            .flatten()
            .collect();
        for pt in cb_positions {
            pb_vertex_registry
                .entry(qpos(pt))
                .or_insert_with(|| topo.add_vertex(Vertex::new(pt, tol.linear)));
        }
    }

    // ── Cross-rank fresh-vertex pool ──────────────────────────────
    // Create FRESH vertices at positions of face vertices shared by
    // 2+ unique faces (any rank). This covers box corners (3 faces)
    // and shared edge endpoints (2 faces). Using a single cross-rank
    // pool ensures that faces from different solids sharing a vertex
    // position get the SAME fresh VertexId, eliminating the Euler
    // vertex excess from per-rank duplication. Fresh vertices don't
    // connect to input solid topology (no contamination).
    let shared_vertex_pool: BTreeMap<(i64, i64, i64), remus_topology::vertex::VertexId> = {
        // Count UNIQUE faces per resolved vertex position (any rank).
        let mut vid_faces: DetHashMap<usize, (Point3, DetHashSet<usize>)> = DetHashMap::default();
        for (&face_id, &_rank) in face_ranks {
            if let Ok(face) = topo.face(face_id)
                && let Ok(wire) = topo.wire(face.outer_wire())
            {
                for oe in wire.edges() {
                    if let Ok(edge) = topo.edge(oe.edge()) {
                        for &vid in &[edge.start(), edge.end()] {
                            let rv = arena.resolve_vertex(vid);
                            if let Ok(v) = topo.vertex(rv) {
                                let entry = vid_faces
                                    .entry(rv.index())
                                    .or_insert_with(|| (v.point(), DetHashSet::default()));
                                entry.1.insert(face_id.index());
                            }
                        }
                    }
                }
            }
        }
        // Create fresh vertices for positions with 2+ unique faces.
        // Reuse CB pre-pass vertex if available at this position.
        //
        // Sort by the resolved VertexId index so that `topo.add_vertex` is
        // called in a deterministic order. Iterating `vid_faces` directly
        // picks up HashMap iteration order, which uses a random per-process
        // seed — different orderings assign different fresh VertexIds to
        // the same quantized positions, producing nondeterministic topology
        // downstream and intermittent compound-boolean failures.
        let mut pool = BTreeMap::new();
        let mut sorted_entries: Vec<(usize, &(Point3, DetHashSet<usize>))> =
            vid_faces.iter().map(|(&k, v)| (k, v)).collect();
        // hot: n up to 1,152, ~265k n*log2(n) work in one criterion --test + native perf pass.
        #[allow(clippy::disallowed_methods)]
        sorted_entries.sort_by_key(|(k, _)| *k);
        for (_, (pt, faces)) in sorted_entries {
            if faces.len() >= 2 {
                let key = qpos(*pt);
                pool.entry(key).or_insert_with(|| {
                    pb_vertex_registry
                        .get(&key)
                        .copied()
                        .unwrap_or_else(|| topo.add_vertex(Vertex::new(*pt, tol.linear)))
                });
            }
        }
        pool
    };

    let section_map = build_section_map(topo, arena)?;

    // ── Periodic seam anchor pre-pass ───────────────────────────────
    // Closed circle intersection curves on a u-periodic face (cylinder /
    // cone lateral) are re-anchored so the circle's start/end vertex sits
    // on the face's seam. The band splitter connects consecutive circles
    // with seam segments; without re-anchoring, those segments would join
    // arbitrary section angles and cut through the surface interior.
    // Pre-registering the anchor vertices makes the periodic face's band
    // wires and the opposing plane faces' hole wires resolve to the same
    // VertexId, so merge_duplicate_edges can share the circle edge.
    let seam_anchors = compute_seam_anchors(topo, arena);
    for &anchor in seam_anchors.values() {
        pb_vertex_registry
            .entry(qpos(anchor))
            .or_insert_with(|| topo.add_vertex(Vertex::new(anchor, tol.linear)));
    }

    // ── Winding-loop opening pre-pass ───────────────────────────────
    // A closed NURBS intersection loop that WINDS a periodic face's u is a
    // band separator there, not a hole, and the band wires need a vertex on
    // that face's seam. A NURBS cannot be re-anchored the way the circles
    // above are, so it is opened into arcs instead. Computed once for the
    // whole result and applied to every face, so both sides of a shared curve
    // carry identical arcs and merge_duplicate_edges can pair their edges.
    let winding_loop_cuts = compute_winding_loop_cuts(topo, arena, tol);
    for &cut in &winding_loop_cuts {
        pb_vertex_registry
            .entry(qpos(cut))
            .or_insert_with(|| topo.add_vertex(Vertex::new(cut, tol.linear)));
    }

    // No boundary edge cache — each face creates its own edges with its own
    // vertices. Cross-face edge sharing is handled by merge_duplicate_edges
    // in builder_solid. Sharing edges across parent faces via a position-pair
    // cache caused VertexId mismatches at wire junctions (different parent
    // faces have different vertex caches producing different IDs at the same
    // position).

    // Sort faces by ID index for deterministic processing order.
    // HashMap iteration order varies between compilations (different hash
    // seeds), which causes non-deterministic edge sharing in the
    // shared_edge_cache — an edge created by the first face processed
    // gets shared with later faces. Sorting ensures consistent results.
    let mut sorted_faces: Vec<(FaceId, Rank)> =
        face_ranks.iter().map(|(&fid, &r)| (fid, r)).collect();
    // Plane faces first: their arrangements register section split points
    // (keyed by pave block) that curved faces sharing the same section curves
    // consume, so both sides of a shared curve split at identical 3D points.
    // hot: n up to 864, ~132k n*log2(n) work in one criterion --test + native perf pass.
    #[allow(clippy::disallowed_methods)]
    sorted_faces.sort_by_key(|(fid, _)| {
        let curved = topo
            .face(*fid)
            .map(|f| !matches!(f.surface(), remus_topology::face::FaceSurface::Plane { .. }))
            .unwrap_or(true);
        (curved, fid.index())
    });
    let mut section_split_registry: remus_math::det_hash::DetHashMap<
        usize,
        Vec<remus_math::vec::Point3>,
    > = remus_math::det_hash::DetHashMap::default();

    for (face_id, rank) in sorted_faces {
        let fi = arena.face_info(face_id);
        let has_sections =
            fi.is_some_and(|fi| !fi.pave_blocks_sc.is_empty() || !fi.pave_blocks_in.is_empty());

        // Unconditional per-face progress record (see the module docs'
        // "Diagnostic probes" section): always emitted at Debug level, so a
        // subscriber that receives other `remus_algo` records but none of
        // these means the face loop never reached this face.
        log::debug!("fill_images_faces: face {face_id:?} has_sections={has_sections}");

        if !has_sections {
            // TODO: Use fresh-vertex face to achieve V=16.
            // Currently disabled — the fresh faces have correct topology
            // but incorrect geometry (volume 2/3 of expected, one face
            // normal flipped). Root cause under investigation.
            let _fresh = rebuild_face_with_fresh_vertices(
                topo,
                face_id,
                Some(&shared_vertex_pool),
                &mut pb_vertex_registry,
                &qpos,
                tol,
            );
            let expanded =
                rebuild_face_with_edge_images(topo, face_id, edge_images).unwrap_or(face_id);
            let rebuilt =
                rebuild_face_with_cb_edges(topo, expanded, &cb_qpair_edges, &vv_vertex_seed, tol);
            sub_faces.push(SubFace {
                face_id: rebuilt.unwrap_or(expanded),
                source_face: face_id,
                classification: FaceClass::Unknown,
                rank,
                interior_point: None,
            });
            continue;
        }

        let sections = build_section_edges(
            topo,
            arena,
            face_id,
            &section_map,
            &seam_anchors,
            tol.linear,
        )?;

        log::debug!(
            "fill_images_faces: face {:?} has_sections={} sections={}",
            face_id,
            has_sections,
            sections.len()
        );
        if sections.is_empty() {
            let expanded =
                rebuild_face_with_edge_images(topo, face_id, edge_images).unwrap_or(face_id);
            sub_faces.push(SubFace {
                face_id: expanded,
                source_face: face_id,
                classification: FaceClass::Unknown,
                rank,
                interior_point: None,
            });
            continue;
        }

        // Build SurfaceInfo for periodicity
        let info = build_surface_info(topo, face_id);

        // Curved faces: pre-split sections at the registry's points for the
        // same pave block (the plane-side arrangement split the shared curve
        // there; the endpoint-T machinery cascades the knock-on splits).
        let is_plane_face = topo
            .face(face_id)
            .map(|f| matches!(f.surface(), remus_topology::face::FaceSurface::Plane { .. }))
            .unwrap_or(false);
        // A curved face's own boundary vertices are split points too: a
        // section that passes THROUGH an existing wire vertex (the deepened
        // notch's cone chord runs from the new wall bottom, through the old
        // floor-bite corner, and on over the old wall arc for a 0.01 sliver)
        // leaves that vertex mid-edge in the arrangement and the face never
        // splits. The planar neighbours used to register that point by
        // accident, because their over-long wall sections crossed the chord
        // there; a section clipped to the opposing face's true extent ends
        // ON the chord instead and registers nothing.
        let sections = if is_plane_face {
            split_plane_curved_sections_at_boundary_junctions(
                topo,
                face_id,
                sections,
                edge_images,
                tol.linear,
            )
        } else {
            let boundary_vertices = face_wire_vertex_positions(topo, face_id);
            if section_split_registry.is_empty() && boundary_vertices.is_empty() {
                sections
            } else {
                presplit_sections_at_registry(
                    &sections,
                    &section_split_registry,
                    &boundary_vertices,
                    tol.linear,
                )
            }
        };
        let sections = if winding_loop_cuts.is_empty() {
            sections
        } else {
            let surface = topo.face(face_id).map(|f| f.surface().clone());
            let pts: Vec<Point3> = topo
                .face(face_id)
                .ok()
                .and_then(|f| topo.wire(f.outer_wire()).ok())
                .map(|w| {
                    w.edges()
                        .iter()
                        .filter_map(|oe| {
                            topo.edge(oe.edge())
                                .ok()
                                .and_then(|e| topo.vertex(e.start()).ok())
                                .map(remus_topology::vertex::Vertex::point)
                        })
                        .collect()
                })
                .unwrap_or_default();
            match surface {
                Ok(surface) => presplit_closed_winding_loops(
                    &sections,
                    &winding_loop_cuts,
                    &surface,
                    rank,
                    &pts,
                    tol.linear,
                )?,
                Err(_) => sections,
            }
        };

        // Opt-in probe: only emits with BK_SECS set (see module docs).
        if std::env::var("BK_SECS").is_ok() {
            for (si, sec) in sections.iter().enumerate() {
                let (a, b) = (sec.start, sec.end);
                let touches = |q: remus_math::vec::Point3| {
                    (37.9..38.11).contains(&q.x())
                        && (-41.8..-40.0).contains(&q.y())
                        && (31.4..34.9).contains(&q.z())
                };
                if touches(a) || touches(b) {
                    log::debug!(
                        "SECS face={face_id:?} sec[{si}] ({:.3},{:.3},{:.3})->({:.3},{:.3},{:.3})",
                        a.x(),
                        a.y(),
                        a.z(),
                        b.x(),
                        b.y(),
                        b.z()
                    );
                }
            }
        }
        let split_results = split_face_2d(
            topo,
            face_id,
            &sections,
            rank,
            &tol,
            None, // PlaneFrame built internally by face_splitter
            info.as_ref(),
            edge_images,
            context,
            Some(&mut section_split_registry),
        )?;

        // Opt-in probe: only emits with BK_SPLITW=<face index> (see module docs).
        if std::env::var("BK_SPLITW").is_ok_and(|v| v == format!("{}", face_id.index())) {
            if let Ok(face) = topo.face(face_id)
                && let remus_topology::face::FaceSurface::Plane { normal, .. } = face.surface()
            {
                for (ri, r) in split_results.iter().enumerate() {
                    if r.outer_wire.len() < 3 {
                        continue;
                    }
                    let uvs: Vec<remus_math::vec::Point2> =
                        r.outer_wire.iter().map(|e| e.start_uv).collect();
                    let mut uv_area = 0.0;
                    for k in 0..uvs.len() {
                        let a = uvs[k];
                        let b = uvs[(k + 1) % uvs.len()];
                        uv_area += a.x() * b.y() - b.x() * a.y();
                    }
                    let pts: Vec<remus_math::vec::Point3> =
                        r.outer_wire.iter().map(|e| e.start_3d).collect();
                    let mut acc = remus_math::vec::Vec3::new(0.0, 0.0, 0.0);
                    for k in 1..pts.len().saturating_sub(1) {
                        let u = pts[k] - pts[0];
                        let v = pts[k + 1] - pts[0];
                        acc += u.cross(v);
                    }
                    log::debug!(
                        "SPLITW piece[{ri}] rev={} uv_area={:.4} n_area={:.4}",
                        r.reversed,
                        uv_area * 0.5,
                        acc.dot(*normal) * 0.5
                    );
                }
            }
            for (si, sec) in sections.iter().enumerate() {
                log::debug!(
                    "SPLITW sec[{si}] {} ({:.4},{:.4},{:.4})->({:.4},{:.4},{:.4})",
                    sec.curve_3d.type_tag(),
                    sec.start.x(),
                    sec.start.y(),
                    sec.start.z(),
                    sec.end.x(),
                    sec.end.y(),
                    sec.end.z()
                );
            }
            for (ri, r) in split_results.iter().enumerate() {
                for (ei, e) in r.outer_wire.iter().enumerate() {
                    log::debug!(
                        "SPLITW piece[{ri}] e[{ei}] {} ({:.3},{:.3},{:.3})->({:.3},{:.3},{:.3})",
                        e.curve_3d.type_tag(),
                        e.start_3d.x(),
                        e.start_3d.y(),
                        e.start_3d.z(),
                        e.end_3d.x(),
                        e.end_3d.y(),
                        e.end_3d.z()
                    );
                }
                for (wi, w) in r.inner_wires.iter().enumerate() {
                    for (ei, e) in w.iter().enumerate() {
                        log::debug!(
                            "SPLITW piece[{ri}] inner[{wi}] e[{ei}] {} ({:.3},{:.3},{:.3})->({:.3},{:.3},{:.3})",
                            e.curve_3d.type_tag(),
                            e.start_3d.x(),
                            e.start_3d.y(),
                            e.start_3d.z(),
                            e.end_3d.x(),
                            e.end_3d.y(),
                            e.end_3d.z()
                        );
                    }
                }
            }
        }
        log::debug!(
            "fill_images_faces: face {face_id:?} split into {} sub-faces",
            split_results.len()
        );

        if split_results.is_empty() {
            log::warn!("fill_images_faces: split_face_2d returned empty for face {face_id:?}");
            // A complete torus has no boundary of its own, so a section
            // running across it must cut it: kept whole, the face is
            // classified by one interior point and either survives or is
            // dropped entirely, and the result reads as the untouched other
            // operand (a box cut by a tilted half-embedded torus came back
            // unchanged). That holds for a closed section loop and equally
            // for open arcs that close up only together (two planes through
            // a torus cavity met it in eight half circles, the face was
            // dropped and the cavity came back filled, #2304). Refuse
            // instead of assembling it.
            if closed_torus_face(topo, face_id)? {
                let shape = if sections
                    .iter()
                    .any(|section| closed_section_loop(section, tol.linear))
                {
                    "a closed section loop"
                } else {
                    "section arcs"
                };
                return Err(AlgoError::FaceSplitFailed(format!(
                    "closed torus face {face_id:?} is crossed by {shape} \
                     the band splitter cannot cut"
                )));
            }
            // Opt-in probe: only emits with BK_WALLBAND set (see module docs).
            if std::env::var("BK_WALLBAND").is_ok() {
                for (si, sec) in sections.iter().enumerate() {
                    log::debug!(
                        "WALLBAND empty sec[{si}] {} trim={:?} ({:.4},{:.4},{:.4})->({:.4},{:.4},{:.4})",
                        sec.curve_3d.type_tag(),
                        sec.trim,
                        sec.start.x(),
                        sec.start.y(),
                        sec.start.z(),
                        sec.end.x(),
                        sec.end.y(),
                        sec.end.z()
                    );
                }
            }
            let expanded =
                rebuild_face_with_edge_images(topo, face_id, edge_images).unwrap_or(face_id);
            sub_faces.push(SubFace {
                face_id: expanded,
                source_face: face_id,
                classification: FaceClass::Unknown,
                rank,
                interior_point: None,
            });
            continue;
        }

        // Build the parent face's PlaneFrame for consistent UV→3D conversion.
        // interior_point_3d needs the SAME frame that the face splitter used
        // for UV projection; creating a new frame from sub-face wire points
        // uses a different origin and produces wrong 3D coordinates.
        let parent_frame = {
            let face = topo.face(face_id).ok();
            let is_plane = face
                .as_ref()
                .is_some_and(|f| matches!(f.surface(), FaceSurface::Plane { .. }));
            if is_plane {
                let normal = face
                    .as_ref()
                    .and_then(|f| match f.surface() {
                        FaceSurface::Plane { normal, .. } => Some(*normal),
                        FaceSurface::Nurbs(_)
                        | FaceSurface::Cylinder(_)
                        | FaceSurface::Cone(_)
                        | FaceSurface::Sphere(_)
                        | FaceSurface::Torus(_) => None,
                    })
                    .unwrap_or(remus_math::vec::Vec3::new(0.0, 0.0, 1.0));
                let wire_pts: Vec<_> = face
                    .as_ref()
                    .and_then(|f| topo.wire(f.outer_wire()).ok())
                    .map(|w| {
                        w.edges()
                            .iter()
                            .filter_map(|oe| {
                                topo.edge(oe.edge())
                                    .ok()
                                    .and_then(|e| topo.vertex(e.start()).ok())
                                    .map(remus_topology::vertex::Vertex::point)
                            })
                            .collect()
                    })
                    .unwrap_or_default();
                Some(super::plane_frame::PlaneFrame::from_plane_face(
                    normal, &wire_pts,
                ))
            } else {
                None
            }
        };

        // Each SplitSubFace represents a geometric sub-region.
        // Build real topology entities (Vertex → Edge → Wire → Face) for each,
        // and compute a distinct interior point for classification.
        for split in &split_results {
            let rank_pool = Some(&shared_vertex_pool);
            let new_face_id = build_topology_face(
                lineage,
                topo,
                split,
                tol,
                context.max_entity_tolerance,
                face_id,
                &mut shared_edge_cache,
                &cb_qpair_edges,
                &vv_vertex_seed,
                rank_pool,
                &mut pb_vertex_registry,
                arena,
            )?;
            let resolved_face_id = new_face_id.unwrap_or(face_id);
            // For a curved-lens-hole wall (cylinder/cone with closed
            // Circle/Ellipse/NURBS holes) the generic `interior_point_3d` is
            // unsafe — it can sample inside the removed lens. The dedicated
            // search ran in the splitter; if it found a contained point it is in
            // `precomputed_interior`. When it is unset for such a face, leave the
            // interior unset so the classifier aborts the analytic split (→ mesh
            // fallback) instead of classifying the wall from inside the lens.
            let interior_point = match split.precomputed_interior {
                Some(pt) => Some(pt),
                None if super::face_splitter::face_has_curved_lens_holes(
                    topo,
                    resolved_face_id,
                ) =>
                {
                    // Not every split path that can leave a closed curved hole
                    // on a cylinder/cone wall runs the dedicated remainder
                    // search (e.g. a wall keeping a pre-existing lens hole
                    // through the generic split). Run it here as a last resort;
                    // only when even the dense grid finds nothing does the
                    // classifier abort to mesh.
                    super::face_splitter::cylinder_cone_remainder_interior(split)
                }
                None => Some(super::face_splitter::interior_point_3d(
                    split,
                    parent_frame.as_ref(),
                )),
            };

            sub_faces.push(SubFace {
                face_id: resolved_face_id,
                source_face: face_id,
                classification: FaceClass::Unknown,
                rank,
                interior_point,
            });
        }
    }

    // ── Post-processing: merge duplicate vertices via wire rebuild ──
    // The per-face vertex cache creates separate vertices at the same
    // position. Instead of mutating shared edges in-place (which creates
    // crossed polygons), rebuild each face's wire with NEW edges using
    // canonical vertices. Each face gets its own edges — no sharing.
    let all_planar = sub_faces.iter().all(|sf| {
        topo.face(sf.face_id)
            .is_ok_and(|f| matches!(f.surface(), FaceSurface::Plane { .. }))
    });
    let ranks: DetHashSet<_> = sub_faces.iter().map(|sf| sf.rank).collect();
    let no_inner_wires = sub_faces.iter().all(|sf| {
        topo.face(sf.face_id)
            .is_ok_and(|f| f.inner_wires().is_empty())
    });
    if all_planar && ranks.len() == 2 && no_inner_wires {
        let q12 = |p: Point3| -> (i64, i64, i64) {
            (
                (p.x() * 1e12).round() as i64,
                (p.y() * 1e12).round() as i64,
                (p.z() * 1e12).round() as i64,
            )
        };

        // Build per-rank merge maps.
        let mut rank_merge_maps: DetHashMap<
            Rank,
            DetHashMap<usize, remus_topology::vertex::VertexId>,
        > = DetHashMap::default();
        {
            let mut rank_edges: DetHashMap<Rank, Vec<EdgeId>> = DetHashMap::default();
            for sf in &sub_faces {
                let edges = rank_edges.entry(sf.rank).or_default();
                if let Ok(face) = topo.face(sf.face_id) {
                    let mut seen = DetHashSet::default();
                    if let Ok(wire) = topo.wire(face.outer_wire()) {
                        for oe in wire.edges() {
                            if seen.insert(oe.edge().index()) {
                                edges.push(oe.edge());
                            }
                        }
                    }
                }
            }
            for (&rank, edges) in &rank_edges {
                let mut canonical: BTreeMap<(i64, i64, i64), remus_topology::vertex::VertexId> =
                    BTreeMap::new();
                let mut merge_map: DetHashMap<usize, remus_topology::vertex::VertexId> =
                    DetHashMap::default();
                for &eid in edges {
                    if let Ok(edge) = topo.edge(eid) {
                        for &vid in &[edge.start(), edge.end()] {
                            if let Ok(v) = topo.vertex(vid) {
                                let key = q12(v.point());
                                let canon = *canonical.entry(key).or_insert(vid);
                                if canon != vid {
                                    merge_map.insert(vid.index(), canon);
                                }
                            }
                        }
                    }
                }
                if !merge_map.is_empty() {
                    rank_merge_maps.insert(rank, merge_map);
                }
            }
        }

        // Rebuild each SubFace's wire with NEW edges using merged vertices.
        for sf in &sub_faces {
            let merge_map = match rank_merge_maps.get(&sf.rank) {
                Some(m) => m,
                None => continue,
            };
            let (outer_oes, surface, is_reversed) = {
                let Ok(face) = topo.face(sf.face_id) else {
                    continue;
                };
                let Ok(wire) = topo.wire(face.outer_wire()) else {
                    continue;
                };
                (
                    wire.edges().to_vec(),
                    face.surface().clone(),
                    face.is_reversed(),
                )
            };
            let mut any_changed = false;
            let mut new_oes = Vec::with_capacity(outer_oes.len());
            for oe in &outer_oes {
                let Ok(edge) = topo.edge(oe.edge()) else {
                    new_oes.push(*oe);
                    continue;
                };
                // Get the TRAVERSAL-ORDER vertices (what the wire sees).
                let (trav_start, trav_end) = if oe.is_forward() {
                    (edge.start(), edge.end())
                } else {
                    (edge.end(), edge.start())
                };
                let ns = merge_map
                    .get(&trav_start.index())
                    .copied()
                    .unwrap_or(trav_start);
                let ne = merge_map
                    .get(&trav_end.index())
                    .copied()
                    .unwrap_or(trav_end);
                if ns == ne {
                    // Degenerate after merge — skip
                    continue;
                }
                if ns != trav_start || ne != trav_end {
                    // Create NEW edge in traversal order (start→end = forward).
                    // The curve is shared, so the trim survives; a reversed
                    // use flips vertex order, so the span flips with it to
                    // keep the start→end domain convention.
                    let mut rebuilt = Edge::new(ns, ne, edge.curve().clone());
                    rebuilt.set_trim(
                        edge.trim().map(
                            |(t0, t1)| {
                                if oe.is_forward() { (t0, t1) } else { (t1, t0) }
                            },
                        ),
                    );
                    let new_eid = topo.add_edge(rebuilt);
                    // Construction lineage: the rebuilt edge IS the source
                    // edge with merged vertices substituted (Issue 12
                    // assembly-rebuild records).
                    lineage.rewrites.insert(new_eid.index(), oe.edge().index());
                    new_oes.push(OrientedEdge::new(new_eid, true));
                    any_changed = true;
                } else {
                    new_oes.push(*oe);
                }
            }
            if any_changed
                && new_oes.len() >= 3
                && let Ok(new_wire) = Wire::new(new_oes, true)
            {
                let wid = topo.add_wire(new_wire);
                let new_face = if is_reversed {
                    Face::new_reversed(wid, vec![], surface)
                } else {
                    Face::new(wid, vec![], surface)
                };
                if let Ok(face) = topo.face_mut(sf.face_id) {
                    *face = new_face;
                }
            }
        }
    }

    Ok(sub_faces)
}

/// Create a NEW face from an unsplit face using fresh pool vertices.
#[allow(dead_code)]
fn rebuild_face_with_fresh_vertices(
    topo: &mut Topology,
    face_id: FaceId,
    rank_pool: Option<&BTreeMap<(i64, i64, i64), remus_topology::vertex::VertexId>>,
    pb_registry: &mut BTreeMap<(i64, i64, i64), remus_topology::vertex::VertexId>,
    qpos: &dyn Fn(Point3) -> (i64, i64, i64),
    tol: Tolerance,
) -> Option<FaceId> {
    let face = topo.face(face_id).ok()?;
    let surface = face.surface().clone();
    let is_reversed = face.is_reversed();
    let outer_wid = face.outer_wire();
    let inner_wids: Vec<_> = face.inner_wires().to_vec();

    let wire = topo.wire(outer_wid).ok()?;
    let orig_edges: Vec<_> = wire
        .edges()
        .iter()
        .map(|oe| {
            let edge = topo.edge(oe.edge()).ok()?;
            let sv = topo.vertex(edge.start()).ok()?;
            let ev = topo.vertex(edge.end()).ok()?;
            Some((
                oe.is_forward(),
                edge.curve().clone(),
                edge.trim(),
                sv.point(),
                ev.point(),
            ))
        })
        .collect::<Option<Vec<_>>>()?;

    let mut new_edges: Vec<(bool, remus_topology::edge::EdgeId)> = Vec::new();
    for (is_fwd, curve, trim, sp, ep) in &orig_edges {
        let start_vid = {
            let key = qpos(*sp);
            rank_pool
                .and_then(|p| p.get(&key).copied())
                .unwrap_or_else(|| {
                    *pb_registry
                        .entry(key)
                        .or_insert_with(|| topo.add_vertex(Vertex::new(*sp, tol.linear)))
                })
        };
        let end_vid = {
            let key = qpos(*ep);
            rank_pool
                .and_then(|p| p.get(&key).copied())
                .unwrap_or_else(|| {
                    *pb_registry
                        .entry(key)
                        .or_insert_with(|| topo.add_vertex(Vertex::new(*ep, tol.linear)))
                })
        };
        let mut edge = Edge::new(start_vid, end_vid, curve.clone());
        edge.set_trim(*trim);
        let eid = topo.add_edge(edge);
        new_edges.push((*is_fwd, eid));
    }

    let oes: Vec<_> = new_edges
        .iter()
        .map(|(is_fwd, eid)| OrientedEdge::new(*eid, *is_fwd))
        .collect();
    let new_wire = topo.add_wire(Wire::new(oes, true).ok()?);

    let new_face = if is_reversed {
        Face::new_reversed(new_wire, inner_wids, surface)
    } else {
        Face::new(new_wire, inner_wids, surface)
    };
    Some(topo.add_face(new_face))
}

/// Map from face ID to section pave block IDs (from FF intersection curves).
/// Rebuild a face expanding boundary edges that have been split into
/// multiple children. Only expands edges with 2+ split images; single-edge
/// replacements (1:1 CB mappings) are left for `merge_duplicate_edges`.
#[allow(clippy::too_many_lines)]
fn rebuild_face_with_edge_images(
    topo: &mut Topology,
    face_id: FaceId,
    edge_images: &DetHashMap<EdgeId, Vec<EdgeId>>,
) -> Option<FaceId> {
    let (surface, is_reversed, outer_edges, inner_edges_list) = {
        let face = topo.face(face_id).ok()?;
        let surface = face.surface().clone();
        let is_reversed = face.is_reversed();
        let outer_wire = topo.wire(face.outer_wire()).ok()?;
        let outer_edges: Vec<(EdgeId, bool)> = outer_wire
            .edges()
            .iter()
            .map(|oe| (oe.edge(), oe.is_forward()))
            .collect();
        let inner_wids = face.inner_wires().to_vec();
        let mut inner_edges_list = Vec::new();
        for &iw in &inner_wids {
            if let Ok(w) = topo.wire(iw) {
                inner_edges_list.push(
                    w.edges()
                        .iter()
                        .map(|oe| (oe.edge(), oe.is_forward()))
                        .collect::<Vec<_>>(),
                );
            }
        }
        (surface, is_reversed, outer_edges, inner_edges_list)
    };

    // Only expand edges `expand_edge` can order: lines and open curves.
    let has_multi_split = outer_edges
        .iter()
        .chain(inner_edges_list.iter().flatten())
        .any(|(eid, _)| {
            non_degenerate_image_count(topo, *eid, edge_images) > 1 && expandable(topo, *eid)
        });

    if !has_multi_split {
        return None;
    }

    let new_outer_oes: Vec<OrientedEdge> = outer_edges
        .iter()
        .flat_map(|&(eid, fwd)| expand_edge(topo, eid, fwd, edge_images))
        .collect();
    let new_outer = Wire::new(new_outer_oes, true).ok()?;
    let new_outer_id = topo.add_wire(new_outer);

    let mut new_inner_ids = Vec::new();
    for inner_edges in &inner_edges_list {
        let oes: Vec<OrientedEdge> = inner_edges
            .iter()
            .flat_map(|&(eid, fwd)| expand_edge(topo, eid, fwd, edge_images))
            .collect();
        if let Ok(w) = Wire::new(oes, true) {
            new_inner_ids.push(topo.add_wire(w));
        } else {
            // Inner wire reconstruction failed — fall back to the
            // original face to avoid silently dropping holes.
            log::warn!(
                "rebuild_face_with_edge_images: inner wire failed for \
                 face {face_id:?}, keeping original"
            );
            return None;
        }
    }

    let mut new_face = Face::new(new_outer_id, new_inner_ids, surface);
    if is_reversed {
        new_face.set_reversed(true);
    }
    let new_fid = topo.add_face(new_face);
    log::debug!("rebuild_face_with_edge_images: face {face_id:?} → {new_fid:?}");
    Some(new_fid)
}

/// True when an image edge collapses to a point (shared start/end vertex).
///
/// Phase EF intersects each edge against the INFINITE plane of every face,
/// so a split point landing on an edge's own endpoint yields a zero-length
/// stub image. Propagating that stub into a rebuilt wire corrupts the face
/// and produces free edges, so such images must be discarded.
fn is_degenerate_image(topo: &Topology, img: EdgeId) -> bool {
    topo.edge(img).is_ok_and(|e| e.start() == e.end())
}

/// Count of an edge's split images that are not zero-length stubs.
fn non_degenerate_image_count(
    topo: &Topology,
    eid: EdgeId,
    edge_images: &DetHashMap<EdgeId, Vec<EdgeId>>,
) -> usize {
    edge_images.get(&eid).map_or(0, |imgs| {
        imgs.iter()
            .filter(|&&img| !is_degenerate_image(topo, img))
            .count()
    })
}

/// Whether `expand_edge` may replace an edge by its images: a line, or an
/// open curve. A closed curve's images start at its seam, which a wire using
/// it from another vertex cannot follow.
fn expandable(topo: &Topology, eid: EdgeId) -> bool {
    topo.edge(eid).is_ok_and(|e| {
        matches!(e.curve(), remus_topology::edge::EdgeCurve::Line) || e.start() != e.end()
    })
}

/// Expand a single edge into its multi-split image edges.
/// Only expands lines and open curves with 2+ non-degenerate children; keeps
/// everything else (including edges whose only extra images are
/// zero-length stubs) as-is.
fn expand_edge(
    topo: &Topology,
    eid: EdgeId,
    fwd: bool,
    edge_images: &DetHashMap<EdgeId, Vec<EdgeId>>,
) -> Vec<OrientedEdge> {
    if !expandable(topo, eid) {
        return vec![OrientedEdge::new(eid, fwd)];
    }
    let real_imgs: Vec<EdgeId> = match edge_images.get(&eid) {
        Some(imgs) => imgs
            .iter()
            .copied()
            .filter(|&img| !is_degenerate_image(topo, img))
            .collect(),
        None => return vec![OrientedEdge::new(eid, fwd)],
    };
    if real_imgs.len() < 2 {
        return vec![OrientedEdge::new(eid, fwd)];
    }
    // The images run in parameter order from the parent's start; a curved
    // parent whose children do not chain that way keeps its original edge.
    let chained = real_imgs
        .windows(2)
        .all(|pair| match (topo.edge(pair[0]), topo.edge(pair[1])) {
            (Ok(a), Ok(b)) => a.end() == b.start(),
            _ => false,
        });
    if !chained {
        return vec![OrientedEdge::new(eid, fwd)];
    }
    if fwd {
        real_imgs
            .iter()
            .map(|&img| OrientedEdge::new(img, true))
            .collect()
    } else {
        real_imgs
            .iter()
            .rev()
            .map(|&img| OrientedEdge::new(img, false))
            .collect()
    }
}

// Equal endpoints do not identify a curved branch: complementary half-circle
// rims have the same endpoints. Never replace one by the other's CommonBlock.
fn cb_edge_matches_branch(topo: &Topology, a: EdgeId, b: EdgeId, tolerance: f64) -> bool {
    let sample = |id| {
        let edge = topo.edge(id).ok()?;
        let (lo, hi) = edge.strict_domain().ok()?;
        let start = topo.vertex(edge.start()).ok()?.point();
        let end = topo.vertex(edge.end()).ok()?.point();
        Some(
            edge.curve()
                .evaluate_with_endpoints(f64::midpoint(lo, hi), start, end),
        )
    };
    match (sample(a), sample(b)) {
        (Some(a), Some(b)) => (a - b).length() <= tolerance,
        _ => false,
    }
}

/// Compare intrinsic traversal at the shared seam of two closed CB edges.
/// Endpoints cannot distinguish direction on a closed rim. The derivative
/// must also follow the signed trim: a descending range reverses traversal
/// even when both copies use the same curve carrier.
fn closed_cb_edges_same_direction(topo: &Topology, a: EdgeId, b: EdgeId) -> Option<bool> {
    let directed_tangent = |id| {
        let edge = topo.edge(id).ok()?;
        let (lo, hi) = edge.strict_domain().ok()?;
        let tangent = match edge.curve() {
            EdgeCurve::Circle(c) => c.tangent(lo),
            EdgeCurve::Ellipse(e) => e.tangent(lo),
            EdgeCurve::NurbsCurve(n) => n.tangent(lo).ok()?,
            EdgeCurve::Line | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => return None,
        };
        Some(tangent.normalize().ok()? * (hi - lo).signum())
    };
    let dot = directed_tangent(a)?.dot(directed_tangent(b)?);
    // An unresolved direction must not authorize a replacement.
    (dot.is_finite() && dot != 0.0).then_some(dot > 0.0)
}

/// Rebuild an unsplit face replacing boundary edges with CommonBlock shared edges.
///
/// For each boundary edge of the face, checks if its PaveBlock belongs to a
/// CommonBlock. If so, replaces the edge with the CB's `split_edge`. This
/// ensures that unsplit faces from different solids share edge entities at
/// their common boundaries.
///
/// Returns `Some(new_face_id)` if any edges were replaced, `None` if unchanged.
/// Falls back to `None` (keeping the original face) if any wire rebuild fails.
#[allow(clippy::too_many_lines)]
fn rebuild_face_with_cb_edges(
    topo: &mut Topology,
    face_id: FaceId,
    cb_qpair_edges: &DetHashMap<CbEdgeKey, remus_topology::edge::EdgeId>,
    vv_vertex_seed: &std::collections::BTreeMap<(i64, i64, i64), remus_topology::vertex::VertexId>,
    tol: Tolerance,
) -> Option<FaceId> {
    if cb_qpair_edges.is_empty() && vv_vertex_seed.is_empty() {
        return None;
    }

    let face = topo.face(face_id).ok()?;
    let surface = face.surface().clone();
    let is_reversed = face.is_reversed();
    let outer_wid = face.outer_wire();
    let inner_wids: Vec<_> = face.inner_wires().to_vec();

    // Use VERTEX_DEDUP_SCALE consistently for all position lookups —
    // both VV vertex seed and CB edge matching.
    let scale = VERTEX_DEDUP_SCALE;
    let qpt = |p: remus_math::vec::Point3| -> (i64, i64, i64) {
        (
            (p.x() * scale).round() as i64,
            (p.y() * scale).round() as i64,
            (p.z() * scale).round() as i64,
        )
    };

    // Check if any edge needs replacement (CB edge or vertex canonicalization).
    // Uses a block scope so the immutable borrow of `topo` is released before
    // the mutable `remap_wire` closure below.
    let any_replaced = {
        let check_wire = |wid: remus_topology::wire::WireId| -> bool {
            let Ok(wire) = topo.wire(wid) else {
                return false;
            };
            for oe in wire.edges() {
                let Ok(edge) = topo.edge(oe.edge()) else {
                    continue;
                };
                let Ok(sv) = topo.vertex(edge.start()) else {
                    continue;
                };
                let Ok(ev) = topo.vertex(edge.end()) else {
                    continue;
                };
                let qs = qpt(sv.point());
                let qe = qpt(ev.point());
                let key = if qs <= qe { (qs, qe) } else { (qe, qs) };
                if let Some(&cb_edge) = cb_qpair_edges.get(&key)
                    && cb_edge != oe.edge()
                    && cb_edge_matches_branch(topo, oe.edge(), cb_edge, tol.linear)
                {
                    return true;
                }
                if vv_vertex_seed
                    .get(&qs)
                    .is_some_and(|&vid| vid != edge.start())
                {
                    return true;
                }
                if vv_vertex_seed
                    .get(&qe)
                    .is_some_and(|&vid| vid != edge.end())
                {
                    return true;
                }
            }
            false
        };
        let mut found = check_wire(outer_wid);
        if !found {
            for &iw in &inner_wids {
                if check_wire(iw) {
                    found = true;
                    break;
                }
            }
        }
        found
    };

    if !any_replaced {
        return None;
    }

    // Rebuild wires with CB edge replacements + vertex canonicalization.
    // For each edge: (1) if it matches a CB, use the CB's shared edge.
    // (2) Otherwise, if its start or end vertex has a canonical VV vertex
    //     at the same position, create a new edge with the canonical vertex.
    // This ensures ALL boundary edges share canonical vertices, not just
    // CB-matched edges.
    let remap_wire = |topo: &mut Topology,
                      wid: remus_topology::wire::WireId|
     -> Option<remus_topology::wire::WireId> {
        // Snapshot wire data (snapshot-then-allocate pattern)
        let wire = topo.wire(wid).ok()?;
        let snap: Vec<_> = wire
            .edges()
            .iter()
            .map(|oe| {
                let edge = topo.edge(oe.edge()).ok();
                let (start_vid, end_vid, start_q, end_q, curve, trim) = if let Some(e) = edge {
                    let sv = topo
                        .vertex(e.start())
                        .ok()
                        .map(remus_topology::vertex::Vertex::point);
                    let ev = topo
                        .vertex(e.end())
                        .ok()
                        .map(remus_topology::vertex::Vertex::point);
                    let qs = sv.map(&qpt);
                    let qe = ev.map(&qpt);
                    (
                        Some(e.start()),
                        Some(e.end()),
                        qs,
                        qe,
                        Some(e.curve().clone()),
                        e.trim(),
                    )
                } else {
                    (None, None, None, None, None, None)
                };
                (
                    oe.edge(),
                    oe.is_forward(),
                    start_vid,
                    end_vid,
                    start_q,
                    end_q,
                    curve,
                    trim,
                )
            })
            .collect();

        // Pre-lookup CB edge start positions (needed for orientation)
        let cb_start_qs: DetHashMap<remus_topology::edge::EdgeId, (i64, i64, i64)> = {
            let mut m = DetHashMap::default();
            for &eid in cb_qpair_edges.values() {
                if let Ok(e) = topo.edge(eid)
                    && let Ok(v) = topo.vertex(e.start())
                {
                    m.insert(eid, qpt(v.point()));
                }
            }
            m
        };

        // Allocate new edges where needed
        let mut oes = Vec::with_capacity(snap.len());
        for (eid, fwd, start_vid, end_vid, start_q, end_q, curve, trim) in snap {
            let (Some(sv), Some(ev), Some(qs), Some(qe)) = (start_vid, end_vid, start_q, end_q)
            else {
                oes.push(OrientedEdge::new(eid, fwd));
                continue;
            };

            // (1) CB edge replacement
            let key = if qs <= qe { (qs, qe) } else { (qe, qs) };
            if let Some(&cb_edge) = cb_qpair_edges.get(&key)
                && cb_edge != eid
                && cb_edge_matches_branch(topo, eid, cb_edge, tol.linear)
            {
                let new_fwd = if qs == qe {
                    closed_cb_edges_same_direction(topo, eid, cb_edge)
                        .map(|same| if same { fwd } else { !fwd })
                } else {
                    let oriented_start_q = if fwd { qs } else { qe };
                    Some(
                        cb_start_qs
                            .get(&cb_edge)
                            .map_or(fwd, |&cs| cs == oriented_start_q),
                    )
                };
                if let Some(new_fwd) = new_fwd {
                    oes.push(OrientedEdge::new(cb_edge, new_fwd));
                    continue;
                }
            }

            // (2) Vertex canonicalization via VV seed
            let canon_start = vv_vertex_seed.get(&qs).copied().filter(|&vid| vid != sv);
            let canon_end = vv_vertex_seed.get(&qe).copied().filter(|&vid| vid != ev);
            if let (true, Some(curve)) = (canon_start.is_some() || canon_end.is_some(), curve) {
                let new_s = canon_start.unwrap_or(sv);
                let new_e = canon_end.unwrap_or(ev);
                // Canonicalization substitutes coincident vertices in the
                // same order on the same curve: the stored trim stays valid.
                let mut new_edge = Edge::new(new_s, new_e, curve);
                new_edge.set_trim(trim);
                let new_eid = topo.add_edge(new_edge);
                oes.push(OrientedEdge::new(new_eid, fwd));
                continue;
            }

            oes.push(OrientedEdge::new(eid, fwd));
        }
        let new_wire = Wire::new(oes, true).ok()?;
        Some(topo.add_wire(new_wire))
    };

    let new_outer = remap_wire(topo, outer_wid)?;
    let mut new_inner_ids = Vec::new();
    for &iw in &inner_wids {
        // If remapping fails, keep the original inner wire rather than
        // silently dropping it (which would remove a hole from the face).
        new_inner_ids.push(remap_wire(topo, iw).unwrap_or(iw));
    }

    let mut new_face = Face::new(new_outer, new_inner_ids, surface);
    if is_reversed {
        new_face.set_reversed(true);
    }
    let new_fid = topo.add_face(new_face);
    log::debug!(
        "rebuild_face_with_cb_edges: face {face_id:?} → {new_fid:?} (replaced CB boundary edges)"
    );
    Some(new_fid)
}

/// Source of a section edge — either a complete intersection curve or
/// an individual PaveBlock (for IN edges that don't belong to a curve).
enum SectionSource {
    /// Complete intersection curve — use the curve's geometry, not individual PBs.
    Curve(usize),
    /// Individual PaveBlock. The optional face is the OPPOSING FF face that the
    /// same intersection line bounds; a Line section is clipped to it as well as
    /// to this face, so a wide face (e.g. a box cap) does not extend the section
    /// past where the narrow opposing face (e.g. a notch tool's front) actually
    /// is. `None` for IN edges from EF, which have no single opposing face.
    PaveBlock(PaveBlockId, Option<FaceId>),
}

/// When a plane cuts a partial cylinder at a rim corner, the ellipse
/// and cap chord must meet at the same two vertices. Resolve the chord
/// on both faces before splitting the rim. Clipping them independently
/// can pick up an extension of the straight side as an extra crossing,
/// or discard the chord altogether as a boundary retrace.
fn welded_rim_chord(
    topo: &Topology,
    arena: &GfaArena,
    map: &DetHashMap<FaceId, Vec<SectionSource>>,
    faces: [FaceId; 2],
    line: (Point3, Point3),
    tol: f64,
) -> Option<(Point3, Point3)> {
    // The cap has just the line, the cutting plane the line and ellipse.
    let [cap, plane] = if map.get(&faces[0])?.len() == 2 {
        [faces[1], faces[0]]
    } else {
        faces
    };
    let [SectionSource::PaveBlock(id, Some(other))] = map.get(&cap)?.as_slice() else {
        return None;
    };
    if *other != plane {
        return None;
    }
    let i = match map.get(&plane)?.as_slice() {
        [SectionSource::Curve(i), SectionSource::PaveBlock(j, _)]
        | [SectionSource::PaveBlock(j, _), SectionSource::Curve(i)]
            if id == j =>
        {
            *i
        }
        _ => return None,
    };
    let curve = arena.curves.get(i)?;
    let [pb] = curve.pave_blocks.as_slice() else {
        return None;
    };
    let wall = if curve.face_a == plane {
        curve.face_b
    } else {
        curve.face_a
    };
    let wall = topo.face(wall).ok()?;
    let cap_id = cap;
    let cap = topo.face(cap).ok()?;
    if !matches!(curve.curve, EdgeCurve::Ellipse(_))
        || !matches!(wall.surface(), FaceSurface::Cylinder(_))
    {
        return None;
    }
    let FaceSurface::Plane {
        normal: cap_normal,
        d: cap_d,
    } = cap.surface()
    else {
        return None;
    };
    let FaceSurface::Plane { normal, d } = topo.face(plane).ok()?.surface() else {
        return None;
    };
    let pb = arena.pave_blocks.get(*pb)?;
    let a = topo
        .vertex(arena.resolve_vertex(pb.start.vertex))
        .ok()?
        .point();
    let b = topo
        .vertex(arena.resolve_vertex(pb.end.vertex))
        .ok()?
        .point();
    let weld = crate::section_tolerance::SPLIT_WELD_FACTOR * tol;
    if !cap.inner_wires().is_empty()
        || !topo.face(plane).ok()?.inner_wires().is_empty()
        || (b - a).length() <= 2. * weld
    {
        return None;
    }
    // Account for every crossing. A plane through the extension of
    // the rim can cut a straight side instead. In that case the cap
    // needs its actual side split, even very close to the corner.
    let mut rim = None;
    let mut side_exit = None;
    let signed = |p: Point3| normal.dot(p - Point3::new(0., 0., 0.)) - d;
    for oe in topo.wire(cap.outer_wire()).ok()?.edges() {
        let edge = topo.edge(oe.edge()).ok()?;
        match edge.curve() {
            EdgeCurve::Circle(c)
                if rim.is_none()
                    && edge.start() != edge.end()
                    && topo
                        .wire(wall.outer_wire())
                        .ok()?
                        .edges()
                        .iter()
                        .any(|e| e.edge() == oe.edge()) =>
            {
                rim = Some((edge, c));
            }
            EdgeCurve::Line => {
                let p = topo.vertex(edge.start()).ok()?.point();
                let q = topo.vertex(edge.end()).ok()?.point();
                let (dp, dq) = (signed(p), signed(q));
                if dp == 0. && dq == 0. {
                    return None;
                }
                if dp.is_sign_positive() != dq.is_sign_positive() {
                    if side_exit.is_some() {
                        return None;
                    }
                    side_exit = Some(([p, q], p + (q - p) * (dp / (dp - dq))));
                }
            }
            EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return None,
        }
    }
    let (edge, c) = rim?;
    let ends = [
        topo.vertex(edge.start()).ok()?.point(),
        topo.vertex(edge.end()).ok()?.point(),
    ];
    let both_near = ends
        .iter()
        .all(|&end| (a - end).length().min((b - end).length()) <= weld);
    if !both_near && !ends.contains(&a) && !ends.contains(&b) {
        return None;
    }
    // Intersect the finite line first, before the cap clip can insert
    // a second, almost coincident crossing at an extended straight side.
    let spans = clip_line_to_face_boundary(topo, plane, line.0, line.1, tol)?;
    let &[(start, end)] = spans.as_slice() else {
        return None;
    };
    let (lo, hi) = edge.strict_domain().ok()?;
    let hits = c.intersect_segment(start, end, tol);
    let &[(p, t), (q, u)] = hits.as_slice() else {
        return None;
    };
    // The same corner can be reported by both incident edges. Coalesce
    // only an exact match, as in the planar anchor pass.
    let corner = |x: Point3| ends.iter().any(|&end| (x - end).length() <= 1e-12);
    if let Some((_, exit)) = side_exit {
        if corner(exit) {
            side_exit = None;
        } else if faces[0] == cap_id {
            return None;
        }
    }
    let on_arc = |root: Point3, angle: f64| {
        corner(root) || (angle - lo.min(hi)).rem_euclid(std::f64::consts::TAU) <= (hi - lo).abs()
    };
    if usize::from(on_arc(p, t)) + usize::from(on_arc(q, u)) + usize::from(side_exit.is_some()) != 2
    {
        return None;
    }
    let (v, w) = if (a - p).length() < (b - p).length() {
        (a, b)
    } else {
        (b, a)
    };
    // Only an already welded corner may differ by more than linear
    // tolerance along the rim. Both vertices must lie on both planes.
    for (x, root, angle) in [(v, p, t), (w, q, u)] {
        let crossing = if on_arc(root, angle) {
            root
        } else {
            // Only the cutting plane reaches this branch. Its internal
            // line and ellipse already weld in the planar splitter. Give
            // the partition the same junction, leaving the cap untouched.
            let (side, exit) = side_exit?;
            if !side.contains(&x) || !ends.contains(&x) {
                return None;
            }
            exit
        };
        let bound = if ends.contains(&x) { weld } else { tol };
        // Signed distance is affine on a line, so these endpoint bounds
        // certify the entire chord on each incident plane.
        if (cap_normal.dot(x - Point3::new(0., 0., 0.)) - cap_d).abs() > tol
            || signed(x).abs() > tol
            || (c.evaluate(c.project(x)) - x).length() > tol
            || (x - crossing).length() > bound
        {
            return None;
        }
    }
    // Preserve a single already consistent interval within tolerance.
    // The two-corner case can still vanish as a supposed retrace on
    // the cap, even when the opposing clip sees the full chord.
    if !both_near
        && side_exit.is_none()
        && (v - p).length() <= tol
        && (w - q).length() <= tol
        && let Some(parts) = clip_line_to_face_extent(topo, cap_id, start, end, tol, false)
        && let [(left, right)] = parts.as_slice()
        && (*left - v).length() <= tol
        && (*right - w).length() <= tol
    {
        return None;
    }
    Some((v, w))
}

/// Tolerance on `|t_range| - 2π` for treating a circle edge as a full circle.
/// Angular (radian) comparison on a parameter span.
const FULL_CIRCLE_T_TOL: f64 = 1e-9;

/// Minimum 3D length for a seam Line edge to count as non-degenerate.
const SEAM_DEGENERATE_TOL: f64 = 1e-10;

/// Radial/planar tolerance for accepting the seam point as lying on the
/// circle. Looser than the linear default (1e-7) because the anchor is built
/// from two `project_point` + `evaluate` round-trips whose float error
/// accumulates; tightening it would spuriously reject valid anchors.
const SEAM_ON_CIRCLE_TOL: f64 = 1e-6;

/// Compute seam-anchored start points for closed circle intersection curves.
///
/// For each full-circle FF curve whose face pair includes a u-periodic
/// surface (cylinder/cone) with a seam Line edge, returns the point on the
/// circle at the seam's u parameter. Keyed by the curve's arena index.
fn compute_seam_anchors(topo: &Topology, arena: &GfaArena) -> BTreeMap<usize, Point3> {
    use std::f64::consts::TAU;

    let mut anchors = BTreeMap::new();
    for (idx, curve_ds) in arena.curves.iter().enumerate() {
        // A curve the section-pave pass split or dropped is fed as its leaf
        // pieces, never as the whole circle an anchor re-seams.
        if curve_ds.paved {
            continue;
        }
        let EdgeCurve::Circle(circle) = &curve_ds.curve else {
            continue;
        };
        let (t0, t1) = curve_ds.t_range;
        if ((t1 - t0).abs() - TAU).abs() > FULL_CIRCLE_T_TOL {
            continue;
        }
        for fid in [curve_ds.face_a, curve_ds.face_b] {
            let Ok(face) = topo.face(fid) else { continue };
            let surface = face.surface();
            // Cylinder and cone laterals seam on a Line edge. A full torus is
            // periodic in BOTH directions and has no boundary at all: its two
            // seams collapse to a single degenerate vertex, which is still the
            // seam evidence `seam_anchor_on_circle` needs.
            //
            // A recognized converted-cylinder wall carried as NURBS seams on
            // its chart-u boundary (coincident first/last control rows), not
            // on a Line edge — but the seam evidence is the same shape: the
            // wall's rim start vertex sits on the seam meridian. Anchor the
            // exact circle there so the wall side's ring edge and the slab
            // side's disc edge share endpoint identity (the seam-anchor
            // pre-pass exists exactly for this pairing).
            if let FaceSurface::Nurbs(nurbs) = surface
                && let Some(wall) = crate::pave_filler::helpers::rational_cylinder_wall(
                    nurbs,
                    remus_math::tolerance::Tolerance::new(),
                )
                && let Some(anchor) = seam_anchor_on_wall_circle(topo, face, circle, &wall)
            {
                anchors.insert(idx, anchor);
                break;
            }
            if !matches!(
                surface,
                FaceSurface::Cylinder(_) | FaceSurface::Cone(_) | FaceSurface::Torus(_)
            ) {
                continue;
            }
            let Some(anchor) = seam_anchor_on_circle(topo, face, circle) else {
                continue;
            };
            anchors.insert(idx, anchor);
            break;
        }
    }
    anchors
}

/// Find the point on `circle` at the seam meridian of a recognized converted
/// wall face: the wall's rim start vertex (a converted-circle NURBS edge
/// start) sits on the chart-u seam, and the circle point at the same height
/// on that meridian is the anchor. Returns `None` when the rim start cannot
/// be read or the seam-meridian point at the circle's height misses the
/// circle (not a transverse constant-height ring).
fn seam_anchor_on_wall_circle(
    topo: &Topology,
    face: &Face,
    circle: &remus_math::curves::Circle3D,
    wall: &remus_math::surfaces::CylindricalSurface,
) -> Option<Point3> {
    let wire = topo.wire(face.outer_wire()).ok()?;
    let rim_start = wire.edges().iter().find_map(|oe| {
        let edge = topo.edge(oe.edge()).ok()?;
        if !matches!(edge.curve(), EdgeCurve::NurbsCurve(_)) {
            return None;
        }
        let p = topo.vertex(edge.start()).ok()?.point();
        Some(p)
    })?;
    let (seam_ang, _) = wall.project_point(rim_start);
    let (_, v_circle) = wall.project_point(circle.evaluate(0.0));
    let anchor = wall.evaluate(seam_ang, v_circle);
    let radial = anchor - circle.center();
    let on_circle = (radial.length() - circle.radius()).abs() < SEAM_ON_CIRCLE_TOL
        && radial.dot(circle.normal()).abs() < SEAM_ON_CIRCLE_TOL;
    on_circle.then_some(anchor)
}

/// Find the point on `circle` at the seam u of `face`'s periodic surface.
///
/// Returns `None` if the face has no non-degenerate seam Line edge, the
/// projections fail, or the seam point at the circle's v does not actually
/// lie on the circle (e.g. the circle is not a constant-v iso-curve).
fn seam_anchor_on_circle(
    topo: &Topology,
    face: &Face,
    circle: &remus_math::curves::Circle3D,
) -> Option<Point3> {
    let surface = face.surface();
    let wire = topo.wire(face.outer_wire()).ok()?;
    let mut seam_pt = None;
    // A doubly-periodic face (a full torus) has no boundary: both seams
    // collapse onto ONE vertex, so every seam Line is zero-length and the
    // extended-seam search below finds nothing. That vertex still carries the
    // seam's u, and is the only seam evidence such a face has, so it serves as
    // the fallback. Cylinder and cone laterals always have an extended seam
    // Line and therefore never reach it — their behaviour is unchanged.
    let mut degenerate_seam_pt = None;
    for oe in wire.edges() {
        let Ok(edge) = topo.edge(oe.edge()) else {
            continue;
        };
        if matches!(edge.curve(), EdgeCurve::Line) {
            let sp = topo.vertex(edge.start()).ok()?.point();
            let ep = topo.vertex(edge.end()).ok()?.point();
            if (sp - ep).length() > SEAM_DEGENERATE_TOL {
                seam_pt = Some(sp);
                break;
            }
            degenerate_seam_pt.get_or_insert(sp);
        }
    }
    let (seam_u, _) = surface.project_point(seam_pt.or(degenerate_seam_pt)?)?;
    let (_, v_circle) = surface.project_point(circle.evaluate(0.0))?;
    let anchor = surface.evaluate(seam_u, v_circle)?;
    let radial = anchor - circle.center();
    let on_circle = (radial.length() - circle.radius()).abs() < SEAM_ON_CIRCLE_TOL
        && radial.dot(circle.normal()).abs() < SEAM_ON_CIRCLE_TOL;
    on_circle.then_some(anchor)
}

/// How much of a turn a closed loop must cover before it counts as winding
/// the face's period. A genuine separator covers a full turn; the slack
/// absorbs projection noise, and nothing legitimate sits near half a turn.
const WINDING_LOOP_MIN_TURN: f64 = 1.5 * std::f64::consts::PI;

/// Points that OPEN the closed, period-winding intersection loops of a face
/// so it can band-split on them.
///
/// A closed curve that winds a cylinder/cone lateral's `u` bounds no disc
/// there — it separates the lateral into bands, and the band wires join
/// consecutive separators with segments along the face's SEAM. So the loop
/// needs a vertex on that seam. A closed circle gets one by re-anchoring
/// ([`compute_seam_anchors`]); a NURBS has no equivalent, since it carries its
/// own start parameter and `domain_with_endpoints` traces a closed edge from
/// there whatever vertices the edge claims. So the loop is opened instead, at
/// the seam meridian and at the antipodal one.
///
/// TWO cuts, not one. A single cut leaves `start == end`, which every
/// `domain_with_endpoints` reads as "closed" and traces from the curve's own
/// natural start again — the very thing being fixed.
///
/// The points are returned for the whole result rather than per face: both
/// faces sharing an FF curve must split it at identical 3D points, or
/// `merge_duplicate_edges` cannot pair their edges and the shell opens.
///
/// The decision is per FACE, and only made when that face's whole section set
/// is closed winding NURBS loops that are STRICTLY ordered in `v`, or a lone
/// loop strictly between a complete lateral's two rims — i.e. when the band
/// reading is the one that will actually be taken. Opening a loop is
/// not free: it makes `sections_form_winding_chain` see the winding it was
/// blind to, which vetoes the internal-loops path. A face whose loops merely
/// wind, without bounding bands between them, must keep that path.
///
/// The equal-radius cross-drill is exactly that face. Its two rims are the
/// quadratic's ±√ envelopes, which wind the SHAFT (each sweeps the shaft's
/// full turn) but meet where the envelopes cross, so no band lies between
/// them; the disc-per-loop reading is right there and measures correctly.
/// Restricted to NURBS curves for the same reason: a closed CIRCLE on a
/// lateral also winds `u` — that is the ordinary constant-`v` band cut — and
/// it already has the re-anchoring path.
fn compute_winding_loop_cuts(topo: &Topology, arena: &GfaArena, tol: Tolerance) -> Vec<Point3> {
    use remus_math::traits::ParametricCurve;
    use std::f64::consts::{PI, TAU};

    const SAMPLES: usize = 256;
    let wrap = wrap_pi_exact;

    let mut by_face: BTreeMap<FaceId, Vec<usize>> = BTreeMap::new();
    for (idx, curve_ds) in arena.curves.iter().enumerate() {
        // A curve the section-pave pass dropped whole is no section at all.
        if curve_ds.paved && curve_ds.pave_blocks.is_empty() {
            continue;
        }
        for fid in [curve_ds.face_a, curve_ds.face_b] {
            by_face.entry(fid).or_default().push(idx);
        }
    }

    let mut cuts = Vec::new();
    for (fid, curve_idxs) in by_face {
        let Ok(face) = topo.face(fid) else { continue };
        let surface = face.surface();
        if !matches!(surface, FaceSurface::Cylinder(_) | FaceSurface::Cone(_)) {
            continue;
        }
        let Some(seam_u) = face_seam_u(topo, face) else {
            continue;
        };

        // Every section on this face must be a closed winding NURBS loop:
        // anything else and the band assembly would have sections it cannot
        // place, so it will decline and the opening would be pure damage.
        let mut loops: Vec<(usize, Vec<(f64, f64)>)> = Vec::new();
        for idx in curve_idxs {
            let Some(curve_ds) = arena.curves.get(idx) else {
                loops.clear();
                break;
            };
            let EdgeCurve::NurbsCurve(nurbs) = &curve_ds.curve else {
                loops.clear();
                break;
            };
            if curve_ds.paved {
                // Split into open pieces by the section-pave pass: it has
                // real endpoints already, like any open curve below.
                loops.clear();
                break;
            }
            if equal_radius_cylinder_pair(topo, curve_ds.face_a, curve_ds.face_b) {
                // EQUAL-radius cylinders are the degenerate case: their
                // intersection is not a quartic space curve but a pair of
                // PLANAR conics, and `algebraic_cylinder_cylinder` does not
                // return those. Its +/-sqrt branches survive the whole sweep
                // there, so what comes back is the pair's upper and lower
                // ENVELOPES — each half of one conic joined to half of the
                // other, with a tangent break where the branches swap.
                //
                // Envelopes wind, so they look like separators, but they meet
                // at the swap points and bound no band between them. The
                // disc-per-loop reading is the right one for that case and
                // measures it exactly (a Steinmetz cross-drill reads 704.263
                // against a closed form of 704.230); opening the loops would
                // take that reading away. Nothing distinguishes the two
                // configurations locally — at bore r=2.999 the loops sit
                // 0.155 apart and at r=3 they sit 0.114 apart, on faces of the
                // same scale — so the exact degeneracy is the test.
                loops.clear();
                break;
            }
            let (d0, d1) = ParametricCurve::domain(nurbs);
            if (ParametricCurve::evaluate(nurbs, d0) - ParametricCurve::evaluate(nurbs, d1))
                .length()
                > SEAM_ON_CIRCLE_TOL
            {
                loops.clear();
                break; // open curve: it has real endpoints already
            }
            // Winding, from samples ALONG the curve. Endpoint-to-endpoint is
            // zero on any closed loop, which is why the winding of these rims
            // went unnoticed in the first place.
            let mut uv = Vec::with_capacity(SAMPLES + 1);
            for k in 0..=SAMPLES {
                #[allow(clippy::cast_precision_loss)]
                let t = d0 + (d1 - d0) * (k as f64 / SAMPLES as f64);
                let Some(p) = surface.project_point(ParametricCurve::evaluate(nurbs, t)) else {
                    break;
                };
                uv.push(p);
            }
            if uv.len() != SAMPLES + 1 {
                loops.clear();
                break;
            }
            let winding: f64 = uv.windows(2).map(|w| wrap(w[1].0 - w[0].0)).sum();
            if winding.abs() < WINDING_LOOP_MIN_TURN {
                loops.clear();
                break;
            }
            loops.push((idx, uv));
        }
        if loops.is_empty() {
            continue;
        }
        if loops.len() == 1 {
            // The chain-band emitter seam-splits its own copy of a lone
            // closed curve. Its mate (a sphere cap, for example) would retain
            // one closed edge, which the later open-NURBS refinement cannot
            // pair with those pieces. Prepare the cuts for BOTH faces, but
            // only for the complete finite lateral the band emitter accepts.
            let Some((bottom, top)) = complete_lateral_rim_levels(topo, face, seam_u, tol) else {
                continue;
            };
            let gap = tol.linear * 100.0;
            if !loops[0]
                .1
                .iter()
                .all(|&(_, v)| v > bottom + gap && v < top - gap)
            {
                continue;
            }
        }

        // Strictly ordered in v at every u, or there is no band between them.
        loops.compact_sort_by(|a, b| {
            mean_v(&a.1)
                .partial_cmp(&mean_v(&b.1))
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        let gap = tol.linear * 100.0;
        if loops
            .windows(2)
            .any(|w| !loops_strictly_ordered(&w[0].1, &w[1].1, gap))
        {
            continue;
        }

        for (idx, uv) in &loops {
            let Some(EdgeCurve::NurbsCurve(nurbs)) = arena.curves.get(*idx).map(|c| &c.curve)
            else {
                continue;
            };
            let (d0, d1) = ParametricCurve::domain(nurbs);
            // One crossing of each target meridian per turn. Bisect the
            // bracketing sample interval on the signed offset from it.
            let mut found = Vec::new();
            for target in [seam_u, seam_u + TAU / 3.0, seam_u + 2.0 * TAU / 3.0] {
                let f = |t: f64| -> Option<f64> {
                    surface
                        .project_point(ParametricCurve::evaluate(nurbs, t))
                        .map(|(u, _)| wrap(u - target))
                };
                #[allow(clippy::cast_precision_loss)]
                let at = |k: usize| d0 + (d1 - d0) * (k as f64 / SAMPLES as f64);
                // `f(at(k))` without evaluating again: `uv[k]` is the
                // projection of this curve at the same `at(k)`.
                let fk = |k: usize| uv.get(k).map(|&(u, _)| wrap(u - target));
                // Preserve the established cut whenever consecutive samples
                // strictly bracket the meridian without crossing wrap's
                // branch cut at +/-pi.
                let bracket = (0..SAMPLES).find(|&k| {
                    let (Some(a), Some(b)) = (fk(k), fk(k + 1)) else {
                        return false;
                    };
                    a.abs() > 0.0 && b.abs() > 0.0 && (a > 0.0) != (b > 0.0) && (a - b).abs() < PI
                });
                let crossing = if let Some(k) = bracket {
                    let (mut lo, mut hi) = (at(k), at(k + 1));
                    let Some(f_lo) = fk(k) else { continue };
                    for _ in 0..60 {
                        let tm = f64::midpoint(lo, hi);
                        let Some(fm) = f(tm) else { break };
                        if (fm > 0.0) == (f_lo > 0.0) {
                            lo = tm;
                        } else {
                            hi = tm;
                        }
                    }
                    f64::midpoint(lo, hi)
                } else {
                    // A sample exactly on the meridian has same-sign
                    // neighbours and therefore no strict bracket. Accept that
                    // sample only after the established search fails. This is
                    // a numerical-zero test at the splitter's existing 1e-10
                    // seam precision, not a wider nearest-sample snap or a
                    // modelling-tolerance change.
                    let Some(t) = (0..=SAMPLES).find_map(|k| {
                        let t = at(k);
                        f(t).is_some_and(|offset| offset.abs() <= SEAM_DEGENERATE_TOL)
                            .then_some(t)
                    }) else {
                        continue;
                    };
                    t
                };
                found.push(ParametricCurve::evaluate(nurbs, crossing));
            }
            // All three or none: a partial set leaves an arc spanning half a
            // turn or more, and every winding sum in the splitter is taken
            // from arc endpoints, where `wrap_pi` cannot tell +pi from -pi.
            // A single pi-wide arc folds the wrong way and cancels the rest of
            // the loop to exactly zero.
            if found.len() == 3 {
                cuts.append(&mut found);
            }
        }
    }
    cuts
}

/// The two full-turn rims of a hole-free, seam-cut cylindrical/conical band.
/// Partial rims, additional trims, and unresolved boundary authority decline.
fn complete_lateral_rim_levels(
    topo: &Topology,
    face: &Face,
    seam_u: f64,
    tol: Tolerance,
) -> Option<(f64, f64)> {
    if !face.inner_wires().is_empty() {
        return None;
    }
    let close_tol = tol.linear * 100.0;
    let mut rims = Vec::new();
    let mut seams = Vec::new();
    let wire = topo.wire(face.outer_wire()).ok()?;
    if !wire.is_closed() {
        return None;
    }
    for oe in wire.edges() {
        let edge = topo.edge(oe.edge()).ok()?;
        let start = topo.vertex(edge.start()).ok()?.point();
        let end = topo.vertex(edge.end()).ok()?.point();
        let closed = (start - end).length() < close_tol;
        match (edge.curve(), closed) {
            (EdgeCurve::Circle(_), true) => {}
            (EdgeCurve::Ellipse(ellipse), true)
                if (ellipse.semi_major() - ellipse.semi_minor()).abs() < tol.linear => {}
            (EdgeCurve::Line, false) => {
                seams.push((oe.edge(), oe.is_forward()));
                continue;
            }
            (
                EdgeCurve::Circle(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Line
                | EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_),
                _,
            ) => return None,
        }
        let (a, b) = edge.strict_domain().ok()?;
        if ((b - a).abs() - std::f64::consts::TAU).abs() > tol.angular {
            return None;
        }
        let (_, v) = face.surface().project_point(start)?;
        if (face.surface().evaluate(seam_u, v)? - start).length() >= close_tol {
            return None;
        }
        rims.push(v);
    }
    if rims.len() != 2 || seams.len() != 2 || seams[0].0 != seams[1].0 || seams[0].1 == seams[1].1 {
        return None;
    }
    let bottom = rims[0].min(rims[1]);
    let top = rims[0].max(rims[1]);
    (top - bottom > close_tol).then_some((bottom, top))
}

/// Whether both faces of an intersection curve are cylinders of the SAME
/// radius — the degenerate pair whose intersection collapses to two conics.
fn equal_radius_cylinder_pair(topo: &Topology, a: FaceId, b: FaceId) -> bool {
    let radius = |f: FaceId| match topo.face(f).map(Face::surface) {
        Ok(FaceSurface::Cylinder(c)) => Some(c.radius()),
        Ok(
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_),
        ) => None,
        Err(_) => None,
    };
    match (radius(a), radius(b)) {
        (Some(ra), Some(rb)) => (ra - rb).abs() <= SEAM_ON_CIRCLE_TOL * ra.abs().max(1.0),
        _ => false,
    }
}

/// Mean `v` of a loop's `(u, v)` samples — the ordering key for stacking
/// separators, which is well defined because they never cross.
fn mean_v(samples: &[(f64, f64)]) -> f64 {
    if samples.is_empty() {
        return 0.0;
    }
    #[allow(clippy::cast_precision_loss)]
    let n = samples.len() as f64;
    samples.iter().map(|&(_, v)| v).sum::<f64>() / n
}

/// Whether `lo` stays below `hi` by more than `gap` at every `u` either one
/// visits — compared against the neighbour's `v` at its nearest sampled `u`,
/// so it holds all the way round the period and not just where they happen to
/// share a sample.
fn loops_strictly_ordered(lo: &[(f64, f64)], hi: &[(f64, f64)], gap: f64) -> bool {
    lo.iter()
        .all(|&(u, v)| nearest_v(hi, u).is_some_and(|h| h - v > gap))
        && hi
            .iter()
            .all(|&(u, v)| nearest_v(lo, u).is_some_and(|l| v - l > gap))
}

/// The `v` of the sample whose `u` is nearest `u` round the period; the FIRST
/// such sample on a tie, and `None` for no samples.
///
/// Exactly what `min_by` on the wrapped distance picked (it keeps the earlier
/// element unless the later one compares `Greater`, and a NaN compares
/// `Equal`), with each sample's key computed once instead of once per
/// comparison. The scan is quadratic over two 257-sample loops, so the key is
/// the hot spot of the whole winding-loop pass.
fn nearest_v(s: &[(f64, f64)], u: f64) -> Option<f64> {
    let (first, rest) = s.split_first()?;
    let mut best_key = wrap_pi_exact(first.0 - u).abs();
    let mut best_v = first.1;
    for &(su, sv) in rest {
        let key = wrap_pi_exact(su - u).abs();
        if best_key > key {
            best_key = key;
            best_v = sv;
        }
    }
    Some(best_v)
}

/// `(d + PI).rem_euclid(TAU) - PI`, bit for bit: an angle difference wrapped
/// to `[-PI, PI]`.
///
/// `f64` `%` is a libm `fmod` call (software on `wasm32`), so the ranges
/// angle differences actually produce go through [`rem_tau_fast`] instead.
/// Anything else, including NaN and the `seam_u + k·TAU/3` offsets that reach
/// below `-TAU`, takes `rem_euclid` itself.
fn wrap_pi_exact(d: f64) -> f64 {
    use std::f64::consts::{PI, TAU};
    let x = d + PI;
    rem_tau_fast(x).unwrap_or_else(|| x.rem_euclid(TAU)) - PI
}

/// `x.rem_euclid(TAU)` without `fmod` where that is exact, `None` elsewhere.
///
/// - `(-TAU, 0)`: `x % TAU` is `x`, so `rem_euclid` returns the same rounded
///   `x + TAU`.
/// - `[0, TAU)`, with `-0.0`: `x % TAU` is `x`, and so is the result.
/// - `[TAU, 2·TAU)`: `x % TAU` is `x - TAU` exactly, and so is the float
///   subtraction (Sterbenz).
///
/// `-TAU` itself is left out: `rem_euclid` gives `-0.0` there, not `+0.0`.
/// NaN fails every comparison.
fn rem_tau_fast(x: f64) -> Option<f64> {
    use std::f64::consts::TAU;
    if x > -TAU && x < 0.0 {
        Some(x + TAU)
    } else if (0.0..TAU).contains(&x) {
        Some(x)
    } else if (TAU..2.0 * TAU).contains(&x) {
        Some(x - TAU)
    } else {
        None
    }
}

/// The `u` of `face`'s seam meridian — the generator a periodic face was cut
/// open along — from its first non-degenerate boundary `Line`.
fn face_seam_u(topo: &Topology, face: &Face) -> Option<f64> {
    let wire = topo.wire(face.outer_wire()).ok()?;
    for oe in wire.edges() {
        let Ok(edge) = topo.edge(oe.edge()) else {
            continue;
        };
        if !matches!(edge.curve(), EdgeCurve::Line) {
            continue;
        }
        let sp = topo.vertex(edge.start()).ok()?.point();
        let ep = topo.vertex(edge.end()).ok()?.point();
        if (sp - ep).length() > SEAM_DEGENERATE_TOL {
            return face.surface().project_point(sp).map(|(u, _)| u);
        }
    }
    None
}

/// Open every closed section loop that [`compute_winding_loop_cuts`] found a
/// cut set for, into arcs between consecutive cuts.
///
/// Each arc gets its OWN sub-curve, carved out with
/// [`remus_math::nurbs::knot_ops::curve_split`] (exact — knot insertion, no
/// re-fitting), rather than a start/end pair on the shared closed one. That is
/// not tidiness: on a closed curve the seam parameter is AMBIGUOUS, since the
/// point at `d₀` is the point at `d₁`. The arc that ends at the seam and the
/// arc that starts there project to the same pair, so
/// `domain_with_endpoints` cannot tell which of the two complementary arcs an
/// edge means — it falls back to the FULL domain, and the edge silently
/// becomes the whole loop again. Downstream that let
/// `split_arc_edges_at_collinear_vertices` re-cut the piece at every OTHER
/// arc's endpoints (a 4-arc hole wire came back with 12 edges and repeats,
/// and `normalize_face_wires` dropped it).
///
/// Sub-curves keep the parent's parameter range, so the pieces stay ordered by
/// parameter — which is what orders points on a closed curve at all; the chord
/// projection [`presplit_sections_at_registry`] uses degenerates there.
///
/// The rank's pcurve is recomputed per piece so the 2D and 3D agree. The other
/// rank's is left alone: each face reads only its own, and each face runs this
/// itself.
///
/// Applied to EVERY face's sections, not just the periodic one that needed the
/// cuts, so both sides of a shared curve carry the same arcs.
fn presplit_closed_winding_loops(
    sections: &[crate::builder::split_types::SectionEdge],
    cuts: &[Point3],
    surface: &FaceSurface,
    rank: Rank,
    wire_pts: &[Point3],
    tol: f64,
) -> Result<Vec<crate::builder::split_types::SectionEdge>, AlgoError> {
    use remus_math::traits::ParametricCurve;

    let weld = tol * 100.0;
    let mut out = Vec::with_capacity(sections.len() + cuts.len());
    for s in sections {
        let EdgeCurve::NurbsCurve(nurbs) = &s.curve_3d else {
            out.push(s.clone());
            continue;
        };
        if (s.start - s.end).length() > weld {
            out.push(s.clone());
            continue;
        }
        let (d0, d1) = ParametricCurve::domain(nurbs);
        let margin = (d1 - d0) * 1e-6;
        // Every face carries every loop's cuts; most belong to other loops.
        let reach = weld_reach_box(nurbs, weld);
        let mut ts: Vec<f64> = cuts
            .iter()
            .filter_map(|p| {
                if reach.is_some_and(|b| !b.contains_point(*p)) {
                    return None;
                }
                crate::perf::bump_winding_cut_projection();
                let hit =
                    remus_math::nurbs::projection::project_point_to_curve(nurbs, *p, 1e-9).ok()?;
                (hit.distance <= weld && hit.parameter > d0 + margin && hit.parameter < d1 - margin)
                    .then_some(hit.parameter)
            })
            .collect();
        ts.compact_sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        ts.dedup_by(|a, b| (*a - *b).abs() < margin);
        if ts.len() < 2 {
            out.push(s.clone());
            continue;
        }
        let bounds: Vec<f64> = std::iter::once(d0).chain(ts).chain([d1]).collect();
        let Some(pieces) = split_nurbs_at(nurbs, &bounds) else {
            out.push(s.clone());
            continue;
        };
        for sub in pieces {
            let (a0, a1) = ParametricCurve::domain(&sub);
            let (start, end) = (
                ParametricCurve::evaluate(&sub, a0),
                ParametricCurve::evaluate(&sub, a1),
            );
            let curve_3d = EdgeCurve::NurbsCurve(sub);
            let pcurve = super::pcurve_compute::compute_pcurve_on_surface_in_domain(
                &curve_3d,
                start,
                end,
                (a0, a1),
                surface,
                wire_pts,
                None,
            )?;
            let mut piece = s.clone();
            piece.curve_3d = curve_3d;
            piece.trim = Some((a0, a1));
            piece.start = start;
            piece.end = end;
            match rank {
                Rank::A => piece.pcurve_a = pcurve,
                Rank::B => piece.pcurve_b = pcurve,
            }
            piece.start_uv_a = None;
            piece.end_uv_a = None;
            piece.start_uv_b = None;
            piece.end_uv_b = None;
            piece.pave_block_id = None;
            out.push(piece);
        }
    }
    Ok(out)
}

/// A box outside which no cut can come within `weld` of `nurbs`, so such a
/// cut need not be projected; `None` when that is not certified.
///
/// Every point `project_point_to_curve` measures from is an `evaluate` or
/// `derivatives(u, _)[0]` point: positive weights times non-negative basis
/// values, a convex blend of `p + 1` control points. Rounding moves it off
/// their box by about `(2p + 7)·ε·max|coord|`, far inside the slack below. So
/// a cut outside the box grown by `2·weld` plus that slack measures more than
/// `weld` from anything the projection can return, and the caller's
/// `distance <= weld` filter drops it either way.
///
/// `derivatives` divides by the GLOBAL largest weight, so a weight ratio past
/// 1e100 could underflow its sums off the hull: such a curve, a NaN weight,
/// or a non-finite box is not certified.
fn weld_reach_box(nurbs: &remus_math::nurbs::curve::NurbsCurve, weld: f64) -> Option<Aabb3> {
    let w_max = nurbs.max_weight();
    if !nurbs.weights().iter().all(|&w| w >= w_max * 1e-100) {
        return None;
    }
    let bb = Aabb3::try_from_points(nurbs.control_points().iter().copied())?;
    let corners = [
        bb.min.x(),
        bb.min.y(),
        bb.min.z(),
        bb.max.x(),
        bb.max.y(),
        bb.max.z(),
    ];
    if !corners.iter().all(|c| c.is_finite()) {
        return None;
    }
    let scale = corners.iter().fold(0.0_f64, |m, c| m.max(c.abs()));
    #[allow(clippy::cast_precision_loss)]
    let blend = (nurbs.degree() + 1) as f64;
    Some(bb.expanded(2.0 * weld + 1e-9 * (1.0 + scale) * blend))
}

/// Carve `curve` into the sub-curves between consecutive `bounds` (which must
/// start at the curve's `d₀` and end at its `d₁`). `None` if any split fails,
/// so the caller can leave the section whole rather than lose part of it.
fn split_nurbs_at(
    curve: &remus_math::nurbs::curve::NurbsCurve,
    bounds: &[f64],
) -> Option<Vec<remus_math::nurbs::curve::NurbsCurve>> {
    use remus_math::nurbs::knot_ops::curve_split;

    let mut rest = curve.clone();
    let mut pieces = Vec::with_capacity(bounds.len() - 1);
    // Interior bounds only: the ends already bound the first and last piece.
    for &t in &bounds[1..bounds.len() - 1] {
        let (left, right) = curve_split(&rest, t).ok()?;
        pieces.push(left);
        rest = right;
    }
    pieces.push(rest);
    Some(pieces)
}

fn build_section_map(
    topo: &Topology,
    arena: &GfaArena,
) -> Result<DetHashMap<FaceId, Vec<SectionSource>>, AlgoError> {
    // Opt-in probe: only emits with BK_PAVES set (see module docs).
    if std::env::var("BK_PAVES").is_ok() {
        for (ci, curve) in arena.curves.iter().enumerate() {
            for &pb_id in &curve.pave_blocks {
                let Some(pb) = arena.pave_blocks.get(pb_id) else {
                    continue;
                };
                let sv = arena.resolve_vertex(pb.start.vertex);
                let ev = arena.resolve_vertex(pb.end.vertex);
                if let (Ok(s), Ok(e)) = (topo.vertex(sv), topo.vertex(ev)) {
                    let (sp, ep) = (s.point(), e.point());
                    log::debug!(
                        "PAVES curve#{ci} {} pb={pb_id:?} ({:.4},{:.4},{:.4})->({:.4},{:.4},{:.4}) extra={}",
                        curve.curve.type_tag(),
                        sp.x(),
                        sp.y(),
                        sp.z(),
                        ep.x(),
                        ep.y(),
                        ep.z(),
                        pb.extra_paves.len()
                    );
                }
            }
        }
    }
    let mut map: DetHashMap<FaceId, Vec<SectionSource>> = DetHashMap::default();
    // Section edges from FF intersection curves.
    // For non-Line curves (Circle, Ellipse, NURBS): use one Curve entry per curve
    // so the face splitter gets the complete geometric loop instead of fragments.
    // For Line curves: use individual PaveBlocks (the old approach) since
    // line segments work correctly with the face splitter.
    // Faces carrying a curved (non-Line) FF curve: their IN blocks are
    // redundant (see below). Read from the curves rather than from the
    // sources, so a curve the section-pave pass split or dropped still counts.
    let mut faces_with_curved_ff: DetHashSet<usize> = DetHashSet::default();
    for (idx, curve) in arena.curves.iter().enumerate() {
        let is_line = matches!(&curve.curve, remus_topology::edge::EdgeCurve::Line);
        if !is_line && (curve.paved || !curve.pave_blocks.is_empty()) {
            faces_with_curved_ff.insert(curve.face_a.index());
            faces_with_curved_ff.insert(curve.face_b.index());
        }
        if curve.pave_blocks.is_empty() {
            continue;
        }
        if is_line {
            // Feed individual PaveBlocks — works correctly for Lines.
            for &pb_id in &curve.pave_blocks {
                map.entry(curve.face_a)
                    .or_default()
                    .push(SectionSource::PaveBlock(pb_id, Some(curve.face_b)));
                map.entry(curve.face_b)
                    .or_default()
                    .push(SectionSource::PaveBlock(pb_id, Some(curve.face_a)));
            }
        } else if curve.paved {
            // The section-pave pass split this curve at the paves on it and
            // dropped the pieces off the faces: feed one section per
            // surviving leaf block, each carrying its pave-block id, so both
            // faces receive the identical pieces.
            for &pb_id in &curve.pave_blocks {
                map.entry(curve.face_a)
                    .or_default()
                    .push(SectionSource::PaveBlock(pb_id, Some(curve.face_b)));
                map.entry(curve.face_b)
                    .or_default()
                    .push(SectionSource::PaveBlock(pb_id, Some(curve.face_a)));
            }
        } else {
            // Feed the complete curve — critical for closed curves (circles).
            map.entry(curve.face_a)
                .or_default()
                .push(SectionSource::Curve(idx));
            map.entry(curve.face_b)
                .or_default()
                .push(SectionSource::Curve(idx));
        }
    }
    // IN edges from EF interferences — individual PaveBlocks.
    // For faces that already have a curved (non-Line) FF curve, skip ALL
    // IN PBs — the complete FF curve already captures the same geometry.
    // This prevents 28 arc fragments from being added alongside the single
    // complete circle intersection curve.
    for (&face_id, fi) in &arena.face_info {
        if faces_with_curved_ff.contains(&face_id.index()) {
            continue; // Face has curved FF curve — IN PBs are redundant.
        }
        // A plane cap disc (outer boundary is a single closed circle, e.g.
        // the cutting tool's own cap lying flush on a wall) needs no interior
        // splitting: its boundary already trims it. IN edges projected onto
        // such a cap from the wall's rectangle and other holes are spurious
        // arcs that fragment the clean disc into a many-sided polygon, which
        // then fails edge-set same-domain pairing with the wall's matching
        // cap disc and survives the cut as a stray face. Keep only IN edges
        // strictly inside the disc; drop those on or outside its boundary.
        let cap_disc = cap_disc_circle(topo, face_id);
        for &pb_id in &fi.pave_blocks_in {
            if let Some(circle) = &cap_disc
                && !pb_strictly_inside_circle(topo, arena, pb_id, circle)?
            {
                continue;
            }
            map.entry(face_id)
                .or_default()
                .push(SectionSource::PaveBlock(pb_id, None));
        }
    }
    Ok(map)
}

/// If `face_id` is a plane whose outer wire is a single closed circular edge
/// (a cap disc), return that circle; otherwise `None`.
fn cap_disc_circle(topo: &Topology, face_id: FaceId) -> Option<remus_math::curves::Circle3D> {
    let face = topo.face(face_id).ok()?;
    if !matches!(face.surface(), FaceSurface::Plane { .. }) {
        return None;
    }
    let wire = topo.wire(face.outer_wire()).ok()?;
    if wire.edges().len() != 1 {
        return None;
    }
    let edge = topo.edge(wire.edges()[0].edge()).ok()?;
    match edge.curve() {
        EdgeCurve::Circle(c) => Some(c.clone()),
        EdgeCurve::Line
        | EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Ellipse(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => None,
    }
}

/// Whether the pave block's edge midpoint lies strictly inside (not on) the
/// disc bounded by `circle` — its in-plane distance from the centre is below
/// the radius by more than tolerance.
fn pb_strictly_inside_circle(
    topo: &Topology,
    arena: &GfaArena,
    pb_id: crate::ds::PaveBlockId,
    circle: &remus_math::curves::Circle3D,
) -> Result<bool, AlgoError> {
    let Some(pb) = arena.pave_blocks.get(pb_id) else {
        return Ok(false);
    };
    let Ok(edge) = topo.edge(pb.original_edge) else {
        return Ok(false);
    };
    let (Ok(sv), Ok(ev)) = (topo.vertex(edge.start()), topo.vertex(edge.end())) else {
        return Ok(false);
    };
    let (sp, ep) = (sv.point(), ev.point());
    let (t0, t1) = edge.strict_domain().map_err(|error| {
        AlgoError::FaceSplitFailed(format!(
            "pave block {pb_id:?} source edge {:?} lacks authoritative parameter range: {error}",
            pb.original_edge
        ))
    })?;
    let mid = edge
        .curve()
        .evaluate_with_endpoints(0.5 * (t0 + t1), sp, ep);
    let radial = mid - circle.center();
    let in_plane = radial - circle.normal() * radial.dot(circle.normal());
    Ok(in_plane.length() < circle.radius() - SEAM_ON_CIRCLE_TOL)
}

/// Parametric span below which a chord-collapsed arc section is treated as
/// degenerate: ~2 orders above the observed remnant span (~5e-8) and ~6 below a
/// quarter-arc (π/2), so it rejects a coincident-fuse arc remnant while
/// preserving a genuine full circle (span ~2π).
const DEGENERATE_ARC_SPAN: f64 = 1e-6;

/// Convert section sources to `SectionEdge` entries.
///
/// For intersection curves, uses the complete curve geometry (not individual
/// PaveBlock fragments). For IN edges, uses the individual PaveBlock edge.
#[allow(clippy::too_many_lines)]
fn build_section_edges(
    topo: &Topology,
    arena: &GfaArena,
    face_id: FaceId,
    section_map: &DetHashMap<FaceId, Vec<SectionSource>>,
    seam_anchors: &BTreeMap<usize, Point3>,
    tol: f64,
) -> Result<Vec<SectionEdge>, AlgoError> {
    use remus_math::vec::Point3;

    let sources = match section_map.get(&face_id) {
        Some(s) => s,
        None => return Ok(Vec::new()),
    };

    let face = match topo.face(face_id) {
        Ok(f) => f,
        Err(_) => return Ok(Vec::new()),
    };
    let plane_material = PlaneMaterial::new(topo, face, tol);

    // Pre-compute wire points for PCurve (needed for plane frame).
    let wire_pts: Vec<Point3> = topo
        .wire(face.outer_wire())
        .ok()
        .map(|w| {
            w.edges()
                .iter()
                .filter_map(|oe| {
                    topo.edge(oe.edge())
                        .ok()
                        .and_then(|e| topo.vertex(e.start()).ok())
                        .map(remus_topology::vertex::Vertex::point)
                })
                .collect()
        })
        .unwrap_or_default();

    // A polygon inscribed in a disc has no material beyond the
    // circle. The rim touches only at vertices, even when a seam
    // divides the arc over a short chord. Threading either half in
    // can replace the chord and falsely pair the exterior segment.
    let inscribed = |circle: &remus_math::curves::Circle3D| {
        let FaceSurface::Plane { normal, d } = face.surface() else {
            return false;
        };
        let offset = normal.dot(circle.center() - Point3::new(0., 0., 0.)) - d;
        let tilt = normal
            .dot(circle.u_axis())
            .hypot(normal.dot(circle.v_axis()));
        offset.abs() + circle.radius() * tilt <= tol
            && topo.wire(face.outer_wire()).is_ok_and(|wire| {
                wire.edges().iter().all(|oe| {
                    topo.edge(oe.edge()).is_ok_and(|edge| {
                        matches!(edge.curve(), EdgeCurve::Line)
                            && [edge.start(), edge.end()].into_iter().all(|id| {
                                topo.vertex(id).is_ok_and(|v| {
                                    ((v.point() - circle.center()).length() - circle.radius()).abs()
                                        <= tol
                                })
                            })
                    })
                })
            })
    };

    let mut sections = Vec::new();
    // Closed curved sections already threaded into this face.
    let mut emitted_closed: Vec<EdgeCurve> = Vec::new();

    for source in sources {
        match source {
            SectionSource::Curve(curve_idx) => {
                use remus_math::vec::Point2;
                // Use the COMPLETE intersection curve, not individual PBs.
                // The face splitter needs whole curves to form proper loops.
                let curve_ds = match arena.curves.get(*curve_idx) {
                    Some(c) => c,
                    None => continue,
                };

                // A closed section curve that coincides with one of this
                // face's own closed boundary edges does not split the face —
                // it lies entirely on the boundary. Feeding it to the face
                // splitter would corrupt the wire (the boundary circle gets
                // re-split against its own geometry).
                //
                // This only holds when the circle is genuinely redundant: it
                // bounds a region that lies fully on the partner FF face (a
                // flush coplanar cap sitting inside a wall). When the circle
                // is a real section larger than the partner — e.g. a cylinder
                // rim where another, narrower cylinder's cap plane slices the
                // lateral — keeping the lateral whole drops the split the
                // cut/fuse needs and yields invalid topology. Require the
                // partner face to host the full circle within its extent
                // before treating the coincidence as a pure self-boundary.
                let partner = if curve_ds.face_a == face_id {
                    curve_ds.face_b
                } else {
                    curve_ds.face_a
                };
                if closed_curve_coincides_with_boundary(topo, face_id, &curve_ds.curve, tol)
                    && circle_inside_face(topo, partner, &curve_ds.curve, tol)?
                {
                    continue;
                }

                // A spline section whose every piece phase FF linked to one of
                // this face's own boundary edges (a common block holding both)
                // re-traces that boundary: a plane through a torus's axis
                // meets a half ring in the meridians that already bound it,
                // fitted as splines. On this face it bounds nothing; the
                // partner face still receives the section. Read only for a
                // section of a torus face: elsewhere a spline section sharing
                // a common block with a boundary edge (a gear flank glued
                // onto a bore's teeth) can still be the cut that splits the
                // face, and dropping it lost material.
                let of_torus = [curve_ds.face_a, curve_ds.face_b].into_iter().any(|f| {
                    topo.face(f)
                        .is_ok_and(|f| matches!(f.surface(), FaceSurface::Torus(_)))
                });
                if of_torus
                    && matches!(curve_ds.curve, EdgeCurve::NurbsCurve(_))
                    && spline_section_retraces_own_boundary(topo, arena, face_id, curve_ds)
                {
                    continue;
                }

                // A circle that leaves a plane face and never enters its
                // material bounds no region of it: a collar's rim against a
                // tooth outline that only touches it at the tips, or runs
                // along it over flush tip lands. Threaded in, it weaves a
                // phantom region from the outline out to the circle.
                if let EdgeCurve::Circle(circle) = &curve_ds.curve
                    && (inscribed(circle)
                        || plane_material.as_ref().is_some_and(|material| {
                            curved_section_misses_material(
                                material,
                                &sample_curve_interior(curve_ds),
                            )
                        }))
                {
                    continue;
                }

                // Find start/end 3D points by evaluating the curve at its
                // parametric endpoints. For closed curves (circles), start ≈ end.
                let (start, end) = curve_endpoints(topo, arena, curve_ds);
                let (start, end) = match (start, end) {
                    (Some(s), Some(e)) => (s, e),
                    _ => continue,
                };

                // An OPEN section that re-traces PART of one of this face's
                // EXISTING boundary edges (outer or inner wire) adds no interior
                // split — that partition is already in the arrangement.
                // Threading it makes the planar arrangement weave a degenerate
                // region: a zero-area annulus over a hole ring (the 2×1/1×2
                // stacking-lip fuse failure, where the lip's bottom annulus sits
                // flush on the body's top and the FF intersection re-traces the
                // annulus's own opening ring), or a multiply-traversed snake
                // wire over the outer corner arcs (the tilted-divider lip fuse,
                // where the body's corner cylinders meet the lip's bottom plane
                // exactly at its flush outer rim). Sample the section by its own
                // parametric range (precise arc direction) and drop it when
                // every interior sample lies on a boundary edge — EXCEPT when it
                // duplicates a single existing edge exactly (see the exemption
                // in `section_on_existing_boundary`).
                if section_on_existing_boundary(
                    topo,
                    face_id,
                    &sample_curve_interior(curve_ds),
                    Some((start, end)),
                    tol,
                ) {
                    // Salvage the parts of a straight section that extend past
                    // the collinear boundary edge it rides — see the PaveBlock
                    // arm below for the full rationale (label-tab corner
                    // crescents).
                    if matches!(curve_ds.curve, EdgeCurve::Line) {
                        for (es, ee) in
                            line_section_boundary_extensions(topo, face_id, start, end, tol)
                        {
                            push_plain_line_section(&mut sections, face, &wire_pts, es, ee)?;
                        }
                    }
                    continue;
                }

                // Skip a degenerate curved intersection curve: a non-Line curve
                // whose 3D chord has collapsed to a point AND whose parametric
                // span is near-zero (the `!Line` filter matches the PaveBlock
                // sibling below so a degenerate NurbsCurve section is covered too;
                // the chord test is the universal degeneracy signal and a genuine
                // section always has a non-tiny chord). The FF intersection of two coaxial corner
                // cylinders at a shared rim can emit such a remnant on one of two
                // mismatched-segmentation corner patches (gridfinity 3×3
                // stacking-lip fuse: one body eighth received a clean π/4 split
                // arc, its twin received that arc PLUS this zero-span remnant at
                // the lip-corner vertex). Threading it wove an out-and-back spur
                // and a degenerate self-loop into that face's wire, so the patch
                // never split into its lower/upper bands and the shell stayed
                // open. This mirrors the PaveBlock-branch guard below; the span
                // test (`curve_ds.t_range`) preserves a genuine full circle
                // (~2π span) and a genuine partial arc (~π/4 span).
                if !matches!(curve_ds.curve, EdgeCurve::Line)
                    && (end - start).length() < tol * 100.0
                {
                    let (ct0, ct1) = curve_ds.t_range;
                    if (ct1 - ct0).abs() < DEGENERATE_ARC_SPAN {
                        continue;
                    }
                }

                // A closed section this face already received from another
                // partner adds no split: the partner's surface is split
                // along that very curve into faces that each meet this face
                // in all of it (a plane through a sphere's equator, the seam
                // of its two hemispheres, meets both). Threaded twice, the
                // splitter makes the same hole twice and the face bounds it
                // with two copies of one loop.
                let closed = (end - start).length() < tol * 100.0;
                if closed
                    && emitted_closed
                        .iter()
                        .any(|seen| closed_curves_coincide(seen, &curve_ds.curve, tol))
                {
                    continue;
                }
                if closed {
                    emitted_closed.push(curve_ds.curve.clone());
                }

                // Seam-anchored closed circles: re-parameterize so the
                // circle starts at the periodic face's seam point. Both
                // faces of the pair receive the same anchored geometry.
                let (curve_3d, start, end, trim) = match seam_anchors.get(curve_idx) {
                    Some(&anchor) => {
                        let reanchored = if let EdgeCurve::Circle(c) = &curve_ds.curve {
                            remus_math::curves::Circle3D::new_with_ref(
                                c.center(),
                                c.normal(),
                                c.radius(),
                                anchor - c.center(),
                            )
                            .ok()
                            .map(EdgeCurve::Circle)
                        } else {
                            None
                        };
                        match reanchored {
                            Some(c) => (c, anchor, anchor, Some((0.0, std::f64::consts::TAU))),
                            None => (
                                curve_ds.curve.clone(),
                                start,
                                end,
                                (!matches!(curve_ds.curve, EdgeCurve::Line))
                                    .then_some(curve_ds.t_range),
                            ),
                        }
                    }
                    None => (
                        curve_ds.curve.clone(),
                        start,
                        end,
                        (!matches!(curve_ds.curve, EdgeCurve::Line)).then_some(curve_ds.t_range),
                    ),
                };
                let domain = trim.unwrap_or((0.0, 1.0));
                let pcurve = super::pcurve_compute::compute_pcurve_on_surface_in_domain(
                    &curve_3d,
                    start,
                    end,
                    domain,
                    face.surface(),
                    &wire_pts,
                    None,
                )?;

                // For closed curves on periodic surfaces (e.g. circle on cylinder),
                // the pcurve wraps around and evaluate(0) ≈ evaluate(1). We need
                // UV endpoints that span the full period so the face splitter
                // sees the section edge as a full-width cut.
                let is_closed = (start - end).length() < tol * 100.0;
                let (u_per, _v_per) = super::pcurve_compute::surface_periods(face.surface());
                let (start_uv_pt, end_uv_pt) = if is_closed && u_per.is_some() {
                    let period = u_per.unwrap_or(std::f64::consts::TAU);
                    // Project the start 3D point to UV.
                    let start_uv = face.surface().project_point(start);
                    if let Some((su, sv)) = start_uv {
                        // Sample the curve at t=0.25 to determine winding direction.
                        let (t0, t1) = trim.ok_or_else(|| {
                            AlgoError::FaceSplitFailed(format!(
                                "face {face_id:?} closed section curve {curve_idx} lacks carried parameter authority"
                            ))
                        })?;
                        let mid_3d =
                            curve_3d.evaluate_with_endpoints(t0 + (t1 - t0) * 0.25, start, end);
                        let mid_uv = face.surface().project_point(mid_3d);
                        if let Some((mu, _mv)) = mid_uv {
                            // Determine winding: does the curve go in +u or -u
                            // direction from start?
                            let du = mu - su;
                            // Normalize du to [-period/2, period/2].
                            let du_norm = du - (du / period).round() * period;
                            let end_u = if du_norm < 0.0 {
                                su - period
                            } else {
                                su + period
                            };
                            (Some(Point2::new(su, sv)), Some(Point2::new(end_u, sv)))
                        } else {
                            let s = pcurve.evaluate(0.0);
                            (Some(s), Some(Point2::new(s.x() - period, s.y())))
                        }
                    } else {
                        // Plane surface — project via pcurve.
                        (Some(pcurve.evaluate(0.0)), Some(pcurve.evaluate(1.0)))
                    }
                } else if matches!(pcurve, remus_math::curves2d::Curve2D::Line(_)) {
                    // Line2D pcurves use arc-length parameterization, so
                    // `evaluate(1.0)` is one UV unit along the line, not the
                    // endpoint (e.g. a horizontal circle on a cylinder maps
                    // to a Line2D spanning the angular extent). Leave the
                    // endpoints unset; downstream consumers fall back to
                    // `uv_endpoints_from_pcurve`, which measures the true
                    // 2D length.
                    (None, None)
                } else {
                    (Some(pcurve.evaluate(0.0)), Some(pcurve.evaluate(1.0)))
                };

                sections.push(SectionEdge {
                    curve_3d,
                    trim,
                    pcurve_a: pcurve.clone(),
                    pcurve_b: pcurve,
                    start,
                    end,
                    start_uv_a: start_uv_pt,
                    end_uv_a: end_uv_pt,
                    start_uv_b: start_uv_pt,
                    end_uv_b: end_uv_pt,
                    target_face: None,
                    pave_block_id: None,
                });
            }
            SectionSource::PaveBlock(pb_id, opposing_face) => {
                // Individual PaveBlock edge. Preserve its curved carrier and
                // stored domain when constructing the face-space curve.
                let pb = match arena.pave_blocks.get(*pb_id) {
                    Some(pb) => pb,
                    None => continue,
                };
                let edge_id = match pb.split_edge {
                    Some(eid) => eid,
                    None => continue,
                };
                let edge = match topo.edge(edge_id) {
                    Ok(e) => e,
                    Err(_) => continue,
                };
                let raw_start = match topo.vertex(edge.start()) {
                    Ok(v) => v.point(),
                    Err(_) => continue,
                };
                let raw_end = match topo.vertex(edge.end()) {
                    Ok(v) => v.point(),
                    Err(_) => continue,
                };
                // Skip a degenerate curved section: a Circle/Ellipse PaveBlock
                // fragment whose arc has collapsed to a point (3D chord below
                // tolerance AND a near-zero parametric span). A coincident-edge
                // fuse can split a rounded corner's arc so that one fragment
                // carries the whole quarter-arc and its twin is a ~1e-7-long
                // remnant; the remnant has no boundary to contribute, but
                // threading it into the face wire makes the builder weave an
                // out-and-back spur (the over-shared depth-wall edge of the
                // 2×1/1×2 stacking-lip fuse). The Line path already rejects
                // zero-length sections inside `clip_line_to_face_boundary`; this
                // guards the curved path, which uses the raw endpoints unclipped.
                // The span test preserves a genuine full circle (coincident
                // endpoints but a ~2π span); the chord test uses the
                // weld-scale band (100·tol) because the remnant's endpoints are
                // the same near-coincident vertices the assembler later welds.
                // Checked against `trim()` before `strict_domain()` so a
                // trimless remnant is skipped rather than failing the
                // authority requirement.
                if !matches!(edge.curve(), EdgeCurve::Line)
                    && (raw_end - raw_start).length() < tol * 100.0
                    && edge
                        .trim()
                        .is_some_and(|(t0, t1)| (t1 - t0).abs() < DEGENERATE_ARC_SPAN)
                {
                    continue;
                }
                let edge_domain = edge.strict_domain().map_err(|error| {
                    AlgoError::FaceSplitFailed(format!(
                        "face {face_id:?} section edge {edge_id:?} lacks authoritative parameter range: {error}"
                    ))
                })?;

                // IN PaveBlocks can come from nearby curved rims. Projection
                // supplies UV coordinates, not evidence that the arc lies on
                // this plane; admitting an off-plane rim corrupts the wall.
                if let (FaceSurface::Plane { normal, d }, EdgeCurve::Circle(circle)) =
                    (face.surface(), edge.curve())
                {
                    let (start, end) = edge_domain;
                    let (lo, hi) = (start.min(end), start.max(end));
                    let cosine = normal.dot(circle.evaluate(0.0) - circle.center());
                    let sine =
                        normal.dot(circle.evaluate(std::f64::consts::FRAC_PI_2) - circle.center());
                    let extremum = sine.atan2(cosine);
                    let mut parameters = vec![lo, hi];
                    for phase in [extremum, extremum + std::f64::consts::PI] {
                        let parameter = lo + (phase - lo).rem_euclid(std::f64::consts::TAU);
                        if parameter <= hi {
                            parameters.push(parameter);
                        }
                    }
                    let off_plane = parameters.into_iter().any(|parameter| {
                        let point = circle.evaluate(parameter);
                        (normal.dot(point - Point3::new(0.0, 0.0, 0.0)) - d).abs() > tol
                    });
                    if off_plane || inscribed(circle) {
                        continue;
                    }
                }

                let intervals: Vec<(Point3, Point3)> = if matches!(edge.curve(), EdgeCurve::Line)
                    && let Some(other) = *opposing_face
                    && let Some(chord) = welded_rim_chord(
                        topo,
                        arena,
                        section_map,
                        [face_id, other],
                        (raw_start, raw_end),
                        tol,
                    ) {
                    vec![chord]
                } else if matches!(edge.curve(), EdgeCurve::Line) {
                    let Some(clipped_list) =
                        clip_line_to_face_boundary(topo, face_id, raw_start, raw_end, tol)
                    else {
                        continue;
                    };
                    // Also clip each piece to the OPPOSING FF face so a wide
                    // face does not extend the section past the narrower
                    // face's boundary. Adopt an opposing-clip endpoint ONLY
                    // where it genuinely tightens (moves by > tol): a
                    // flush/coincident opposing face re-derives the SAME
                    // endpoint with sub-tolerance float noise, and snapping
                    // to that noisy value shifts the section off the shared
                    // corner vertex this face's clip landed on exactly (the
                    // stacking-lip fuse regression). Interior split points
                    // from a multi-window opposing clip are genuine and kept
                    // as-is.
                    let mut finals = Vec::new();
                    for (cs, ce) in clipped_list {
                        match opposing_face
                            .and_then(|of| clip_line_to_face_extent(topo, of, cs, ce, tol, false))
                        {
                            Some(subs) => {
                                let n = subs.len();
                                for (i, (ss, ee)) in subs.into_iter().enumerate() {
                                    let s = if i == 0 && (ss - cs).length() <= tol {
                                        cs
                                    } else {
                                        ss
                                    };
                                    let e = if i + 1 == n && (ee - ce).length() <= tol {
                                        ce
                                    } else {
                                        ee
                                    };
                                    finals.push((s, e));
                                }
                            }
                            None => finals.push((cs, ce)),
                        }
                    }
                    finals
                } else {
                    vec![(raw_start, raw_end)]
                };
                let mut work: Vec<(Point3, Point3)> = intervals;
                let mut work_i = 0;
                while work_i < work.len() {
                    let (start, end) = work[work_i];
                    work_i += 1;
                    // Same boundary-re-trace rejection as the Curve arm above: a
                    // PaveBlock section whose interior lies entirely on one of this
                    // face's existing boundary edges contributes no interior split.
                    // Keeping such sections made the arrangement of the lip bottom
                    // ring weave a degenerate region wherever the body's inner-wall
                    // planes intersect the lip plane exactly along its flush inner
                    // rim, and the whole fuse fell back to the mesh boolean (the
                    // top-row-merged compartment bin).
                    let interior_samples: Vec<Point3> = {
                        const SAMPLES: usize = 9;
                        let (t0, t1) = edge_domain;
                        (1..SAMPLES)
                            .map(|k| {
                                #[allow(clippy::cast_precision_loss)]
                                let frac = k as f64 / SAMPLES as f64;
                                edge.curve().evaluate_with_endpoints(
                                    (t1 - t0).mul_add(frac, t0),
                                    start,
                                    end,
                                )
                            })
                            .collect()
                    };
                    if section_on_existing_boundary(
                        topo,
                        face_id,
                        &interior_samples,
                        Some((start, end)),
                        tol,
                    ) {
                        // A straight section can ride a collinear boundary edge
                        // for most of its span yet extend past it at one or both
                        // ends (the label-tab corner: the tab's back-plane chord
                        // rides the cavity's back line but juts 2.55mm into each
                        // rounded-corner crescent). The interior samples all land
                        // on the covered middle, so the whole section reads as a
                        // re-trace and the crescent is never split off. Salvage
                        // the uncovered extensions — they carry the genuine
                        // interior split. Exact interval math, not sampling: the
                        // extension fraction can be arbitrarily small.
                        if matches!(edge.curve(), remus_topology::edge::EdgeCurve::Line) {
                            for ext in
                                line_section_boundary_extensions(topo, face_id, start, end, tol)
                            {
                                work.push(ext);
                            }
                        }
                        continue;
                    }

                    let pcurve = super::pcurve_compute::compute_pcurve_on_surface_in_domain(
                        edge.curve(),
                        start,
                        end,
                        if matches!(edge.curve(), EdgeCurve::Line) {
                            (0.0, 1.0)
                        } else {
                            edge_domain
                        },
                        face.surface(),
                        &wire_pts,
                        None,
                    )?;
                    let start_uv = super::pcurve_compute::project_point_on_surface(
                        start,
                        face.surface(),
                        &wire_pts,
                        None,
                    )?;
                    let end_uv = super::pcurve_compute::project_point_on_surface(
                        end,
                        face.surface(),
                        &wire_pts,
                        None,
                    )?;

                    sections.push(SectionEdge {
                        curve_3d: edge.curve().clone(),
                        trim: edge.trim(),
                        pcurve_a: pcurve.clone(),
                        pcurve_b: pcurve,
                        start,
                        end,
                        start_uv_a: Some(start_uv),
                        end_uv_a: Some(end_uv),
                        start_uv_b: Some(start_uv),
                        end_uv_b: Some(end_uv),
                        target_face: None,
                        pave_block_id: Some(pb_id.index()),
                    });
                }
            }
        }
    }

    // Deduplicate: remove section edges that are subsets of longer
    // collinear edges. This happens when both the FF phase and the
    // coplanar phase create section edges on the same line — the FF
    // edge spans the full face, the coplanar edge spans the inner
    // region only. Keeping both creates degenerate face splits.
    dedup_collinear_sections(&mut sections, tol);

    Ok(sections)
}

/// Whether the closed `curve` (a circle/ellipse) is contained within
/// `face`'s 3D extent (its outer-wire bounding box, expanded by tolerance).
///
/// Distinguishes a flush coplanar cap whose rim sits inside a wall (the
/// circle fits the wall → redundant, skip-safe) from a rim that extends
/// beyond a smaller partner face (e.g. a cylinder rim slicing a narrower
/// cylinder's cap → a real section that must split the partner, never skip).
fn circle_inside_face(
    topo: &Topology,
    face_id: FaceId,
    curve: &remus_topology::edge::EdgeCurve,
    tol: f64,
) -> Result<bool, AlgoError> {
    let Ok(face) = topo.face(face_id) else {
        return Ok(false);
    };
    let Ok(wire) = topo.wire(face.outer_wire()) else {
        return Ok(false);
    };
    let mut min = Point3::new(f64::MAX, f64::MAX, f64::MAX);
    let mut max = Point3::new(f64::MIN, f64::MIN, f64::MIN);
    let mut have = false;
    for oe in wire.edges() {
        let Ok(edge) = topo.edge(oe.edge()) else {
            return Ok(false);
        };
        let (Ok(sv), Ok(ev)) = (topo.vertex(edge.start()), topo.vertex(edge.end())) else {
            return Ok(false);
        };
        let (sp, ep) = (sv.point(), ev.point());
        let (t0, t1) = edge.strict_domain().map_err(|error| {
            AlgoError::FaceSplitFailed(format!(
                "face {face_id:?} boundary edge {:?} lacks authoritative parameter range: {error}",
                oe.edge()
            ))
        })?;
        for k in 0..=8 {
            #[allow(clippy::cast_precision_loss)]
            let frac = k as f64 / 8.0;
            let p = edge
                .curve()
                .evaluate_with_endpoints((t1 - t0).mul_add(frac, t0), sp, ep);
            min = Point3::new(min.x().min(p.x()), min.y().min(p.y()), min.z().min(p.z()));
            max = Point3::new(max.x().max(p.x()), max.y().max(p.y()), max.z().max(p.z()));
            have = true;
        }
    }
    if !have {
        return Ok(false);
    }

    // Closed Circle/Ellipse: evaluate_with_endpoints ignores the reference
    // points and dispatches to the parametric domain directly.
    let origin = Point3::new(0.0, 0.0, 0.0);
    let (t0, t1) = match curve {
        EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_) => (0.0, std::f64::consts::TAU),
        EdgeCurve::Line
        | EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => return Ok(false),
    };
    for k in 0..16 {
        #[allow(clippy::cast_precision_loss)]
        let frac = k as f64 / 16.0;
        let p = curve.evaluate_with_endpoints((t1 - t0).mul_add(frac, t0), origin, origin);
        if p.x() < min.x() - tol
            || p.x() > max.x() + tol
            || p.y() < min.y() - tol
            || p.y() > max.y() + tol
            || p.z() < min.z() - tol
            || p.z() > max.z() + tol
        {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether every leaf pave block of `curve_ds` shares a common block with a
/// pave block of one of `face_id`'s own boundary edges: the section is that
/// boundary, linked edge for edge by `link_existing`.
fn spline_section_retraces_own_boundary(
    topo: &Topology,
    arena: &GfaArena,
    face_id: FaceId,
    curve_ds: &crate::ds::IntersectionCurveDS,
) -> bool {
    let Ok(face) = topo.face(face_id) else {
        return false;
    };
    let mut own: Vec<EdgeId> = Vec::new();
    for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        let Ok(wire) = topo.wire(wid) else {
            return false;
        };
        own.extend(wire.edges().iter().map(OrientedEdge::edge));
    }
    let leaves = arena.collect_leaf_pave_blocks(&curve_ds.pave_blocks);
    !leaves.is_empty()
        && leaves.iter().all(|leaf| {
            arena
                .pb_to_cb
                .get(leaf)
                .and_then(|cb| arena.common_blocks.get(*cb))
                .is_some_and(|cb| {
                    cb.pave_blocks.iter().any(|pb| {
                        *pb != *leaf
                            && arena
                                .pave_blocks
                                .get(*pb)
                                .is_some_and(|pb| own.contains(&pb.original_edge))
                    })
                })
        })
}

/// Whether two closed Circle or Ellipse curves trace the same point set:
/// same centre, size and plane (either normal sense), and for a true ellipse
/// the same major axis (either sense). Any other pairing is `false`.
fn closed_curves_coincide(
    a: &remus_topology::edge::EdgeCurve,
    b: &remus_topology::edge::EdgeCurve,
    tol: f64,
) -> bool {
    use remus_topology::edge::EdgeCurve;

    let circles_match = |a: &remus_math::curves::Circle3D, b: &remus_math::curves::Circle3D| {
        (a.center() - b.center()).length() < tol
            && (a.radius() - b.radius()).abs() < tol
            && a.normal().dot(b.normal()).abs() > 1.0 - 1e-9
    };
    let ellipses_match = |a: &remus_math::curves::Ellipse3D, b: &remus_math::curves::Ellipse3D| {
        let geometry_matches = (a.center() - b.center()).length() < tol
            && (a.semi_major() - b.semi_major()).abs() < tol
            && (a.semi_minor() - b.semi_minor()).abs() < tol
            && a.normal().dot(b.normal()).abs() > 1.0 - 1e-9;
        if !geometry_matches {
            return false;
        }
        // When the semi-axes are equal the ellipse is a circle and the
        // major-axis direction is undefined, so only its length matters.
        if (a.semi_major() - a.semi_minor()).abs() < tol {
            return true;
        }
        // The major axis and its negation describe the same ellipse, so
        // compare directions up to sign.
        a.u_axis().dot(b.u_axis()).abs() > 1.0 - 1e-9
    };

    match (a, b) {
        (EdgeCurve::Circle(a), EdgeCurve::Circle(b)) => circles_match(a, b),
        (EdgeCurve::Ellipse(a), EdgeCurve::Ellipse(b)) => ellipses_match(a, b),
        (
            EdgeCurve::Line
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_),
            _,
        ) => false,
    }
}

/// Check whether a closed section curve (Circle/Ellipse) coincides with
/// one of the face's own closed boundary edges.
fn closed_curve_coincides_with_boundary(
    topo: &Topology,
    face_id: FaceId,
    curve: &remus_topology::edge::EdgeCurve,
    tol: f64,
) -> bool {
    use remus_topology::edge::EdgeCurve;

    if !matches!(curve, EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_)) {
        return false;
    }

    let Ok(face) = topo.face(face_id) else {
        return false;
    };
    let wires: Vec<_> = std::iter::once(face.outer_wire())
        .chain(face.inner_wires().iter().copied())
        .collect();
    for wid in wires {
        let Ok(wire) = topo.wire(wid) else {
            continue;
        };
        for oe in wire.edges() {
            let Ok(edge) = topo.edge(oe.edge()) else {
                continue;
            };
            if edge.start() != edge.end() {
                continue;
            }
            if closed_curves_coincide(curve, edge.curve(), tol) {
                return true;
            }
        }
    }
    false
}

/// Whether a section sampled as `section_pts` (3D points along its interior)
/// lies entirely on one of `face`'s own boundary edges — i.e. it is a redundant
/// self-hole intersection that does not partition the face interior.
///
/// A section that rides one of the face's existing INNER-wire (hole) edges is
/// redundant: the hole boundary is already present, so re-tracing it adds no new
/// region. Threading it makes the planar arrangement weave a zero-area annulus
/// (a sub-face whose outer wire equals its inner wire), which over-shares every
/// ring edge and inverts the assembled shell — the 2×1/1×2 stacking-lip fuse
/// failure, where the lip's bottom annulus sits flush on the body's top and the
/// FF intersection re-traces the annulus's own opening ring.
///
/// Both wire kinds are tested. An inner-wire (hole) re-trace weaves a zero-area
/// annulus (the case above). An OUTER-wire re-trace is just as destructive: the
/// body's corner cylinders meet the lip's bottom plane exactly at its flush
/// outer rim, so the FF intersection arcs re-trace the lip ring's own outer
/// corner arcs; threading them makes the wire builder weave a snake wire that
/// multiply-traverses the rim, which saturates the shell flood-fill's edge
/// counts and orphans every face across the junction (the tilted-divider lip
/// fuse collapsed to the 14-face body exterior). Sections that only PARTLY ride
/// a boundary edge keep their pave — the all-interior-samples rule keeps any
/// section that enters face material, so a genuinely needed seam section (one
/// that crosses INTO the face) is never dropped.
fn section_on_existing_boundary(
    topo: &Topology,
    face_id: FaceId,
    section_pts: &[Point3],
    sec_endpoints: Option<(Point3, Point3)>,
    tol: f64,
) -> bool {
    if section_pts.is_empty() {
        return false;
    }
    let Ok(face) = topo.face(face_id) else {
        return false;
    };
    'sample: for p in section_pts {
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let Ok(wire) = topo.wire(wid) else { continue };
            for oe in wire.edges() {
                let Ok(edge) = topo.edge(oe.edge()) else {
                    continue;
                };
                let (Ok(sv), Ok(ev)) = (topo.vertex(edge.start()), topo.vertex(edge.end())) else {
                    continue;
                };
                let (bs, be) = (sv.point(), ev.point());
                if point_on_edge(edge.curve(), bs, be, *p, tol) {
                    continue 'sample;
                }
            }
        }
        // This sample is off every boundary edge → the section is not a pure
        // boundary re-trace → keep it (it may split the interior or seam a
        // neighbour).
        return false;
    }

    // Exemption: an OPEN section that duplicates a single existing OUTER-wire
    // edge EXACTLY (endpoint pair matches within the weld band) is safe to
    // thread — the wire builder welds identical duplicates — and load-bearing:
    // threading it is what routes the face through the split/rebuild path,
    // aligning its boundary partition with the other solid's coincident faces
    // (the shelled cup's rim/lip-base corner arcs; dropping them left the
    // lip-bottom ring unsplit and its inner rim unpaired against the cup
    // walls). Only SUB-SPAN re-traces (a 45°-split half of a whole corner-arc
    // edge, a straight run split at a divider crossing) corrupt the
    // arrangement, because the coincident pieces partition the same curve
    // differently.
    //
    // The exemption deliberately excludes INNER (hole) wires and
    // closed/degenerate sections (start ≈ end): a hole ring is a complete
    // closed boundary already, so re-threading ANY of its edges — whole or
    // partial — recreates the zero-area annulus this guard exists for (the
    // 2×1/1×2 stacking-lip fuse).
    if let Some((ss, se)) = sec_endpoints {
        let weld = tol * 100.0;
        // Endpoint matching uses a wider band than the closed-section test: a
        // grazing/tangential intersection can mislocate a section endpoint by
        // microns ALONG the boundary curve (positional error ~ sqrt of the
        // solver residual — measured 3.1 µm on the lip-corner arc) while the
        // section still rides the edge within `tol`. Genuine sub-span split
        // points (a 45° arc midpoint, a divider crossing) sit millimetres from
        // the edge endpoints, so 10 µm keeps a 100× separation margin.
        let endpoint_band = (tol * 1e5).max(weld);
        if (ss - se).length() >= weld
            && let Ok(wire) = topo.wire(face.outer_wire())
        {
            for oe in wire.edges() {
                let Ok(edge) = topo.edge(oe.edge()) else {
                    continue;
                };
                let (Ok(sv), Ok(ev)) = (topo.vertex(edge.start()), topo.vertex(edge.end())) else {
                    continue;
                };
                let (bs, be) = (sv.point(), ev.point());
                let fwd = (ss - bs).length() < endpoint_band && (se - be).length() < endpoint_band;
                let rev = (ss - be).length() < endpoint_band && (se - bs).length() < endpoint_band;
                if fwd || rev {
                    return false;
                }
            }
        }
    }

    true
}

/// Whether `p` lies on the edge's true geometry within `tol` (perpendicular
/// distance for a Line; in-plane + radial distance with an arc-span containment
/// test for a Circle/Ellipse). NURBS edges are not boundary candidates here.
pub fn point_on_edge(
    curve: &remus_topology::edge::EdgeCurve,
    start: Point3,
    end: Point3,
    p: Point3,
    tol: f64,
) -> bool {
    use remus_topology::edge::EdgeCurve;
    match curve {
        EdgeCurve::Line => point_to_segment_dist_3d(p, start, end) < tol,
        EdgeCurve::Circle(c) => {
            // True 3D distance from p to the circle is the hypotenuse of the
            // off-plane and radial errors; checking the two independently
            // (each < tol) would admit a point up to √2·tol off the curve and
            // could drop a non-redundant section.
            let radial = p - c.center();
            let off_plane = radial.dot(c.normal());
            let in_plane = radial - c.normal() * off_plane;
            let radial_err = in_plane.length() - c.radius();
            if off_plane.hypot(radial_err) > tol {
                return false;
            }
            // p is on the full circle; confirm its angle lies within the arc
            // span [t0, t1] derived from the edge's endpoints. `c.project`
            // returns the angle in the circle's frame; compare via the same
            // CCW-delta convention `domain_with_endpoints` uses.
            arc_param_contains(c.project(p), c.project(start), c.project(end), start, end)
        }
        EdgeCurve::Ellipse(e) => {
            let radial = p - e.center();
            let off_plane = radial.dot(e.normal());
            if off_plane.abs() > tol {
                return false;
            }
            // On-ellipse test: the evaluated point at p's projected angle must
            // match p (the ellipse radius varies with angle, so a fixed-radius
            // test does not apply).
            let ang = e.project(p);
            if (e.evaluate(ang) - p).length() > tol {
                return false;
            }
            arc_param_contains(ang, e.project(start), e.project(end), start, end)
        }
        // NURBS sections have no analytic on-curve test here. Hyperbola and
        // parabola edges are unreachable: `gfa::reject_unsupported_curves`
        // refuses them before the pipeline starts.
        EdgeCurve::NurbsCurve(_) | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => false,
    }
}

/// Whether angle `a` lies within the CCW arc span from `a0` to `a1`, matching
/// the convention `EdgeCurve::domain_with_endpoints` uses (a closed full circle
/// when the endpoints coincide). Angles are in radians in the curve's frame.
fn arc_param_contains(a: f64, a0: f64, a1: f64, start: Point3, end: Point3) -> bool {
    use std::f64::consts::TAU;
    if (start - end).length() < 1e-9 {
        return true; // full closed circle/ellipse
    }
    let span = (a1 - a0).rem_euclid(TAU);
    let span = if span < 1e-12 { TAU } else { span };
    let rel = (a - a0).rem_euclid(TAU);
    // `rel` is the CCW offset from the start, so the start (rel == 0) is
    // inherently inclusive; the `+ 1e-6` keeps the end inclusive against
    // round-off (a point just past the start wraps to rel ≈ TAU and stays out).
    rel <= span + 1e-6
}

/// Sample interior 3D points along an intersection curve using its OWN
/// parametric range (`curve_ds.t_range`). The endpoints are excluded — they
/// always coincide with the face boundary where the section meets it; only the
/// interior reveals whether the section enters the face material or rides a
/// boundary edge. Used by [`section_on_existing_boundary`].
fn sample_curve_interior(curve_ds: &crate::ds::IntersectionCurveDS) -> Vec<Point3> {
    use remus_math::vec::Point3;
    const SAMPLES: usize = 9;
    let (t0, t1) = curve_ds.t_range;
    let dummy = Point3::new(0.0, 0.0, 0.0);
    let mut pts = Vec::with_capacity(SAMPLES - 1);
    for k in 1..SAMPLES {
        #[allow(clippy::cast_precision_loss)]
        let frac = k as f64 / SAMPLES as f64;
        pts.push(
            curve_ds
                .curve
                .evaluate_with_endpoints((t1 - t0).mul_add(frac, t0), dummy, dummy),
        );
    }
    pts
}

/// Find the overall 3D start/end points of an intersection curve
/// by evaluating at the curve's parametric endpoints.
///
/// This function is only called for non-Line curves (Circle, Ellipse, NURBS).
/// For these types, `evaluate_with_endpoints` ignores the start/end reference
/// points entirely — they dispatch to `ParametricCurve::evaluate(t)`.
fn curve_endpoints(
    topo: &Topology,
    arena: &GfaArena,
    curve_ds: &crate::ds::IntersectionCurveDS,
) -> (Option<Point3>, Option<Point3>) {
    use remus_math::vec::Point3;

    let (t0, t1) = curve_ds.t_range;
    // Non-Line curves evaluate directly at their parametric endpoints.
    // The dummy reference points are unused by Circle/Ellipse/NURBS evaluation.
    let dummy = Point3::new(0.0, 0.0, 0.0);
    let start_3d = curve_ds.curve.evaluate_with_endpoints(t0, dummy, dummy);
    let end_3d = curve_ds.curve.evaluate_with_endpoints(t1, dummy, dummy);
    // A marched/fitted curve evaluates ~1e-6 off the exact junction its mint
    // snapped the pave vertices to (boundary-foot anchors); downstream boundary
    // splitters gate on the exact 1e-7 tolerance, so hand back the VERTEX
    // positions when they are the same endpoints (within the weld band) —
    // never a repositioning, only the exact-snap variant of the same point.
    if curve_ds.pave_blocks.len() == 1
        && !matches!(curve_ds.curve, remus_topology::edge::EdgeCurve::Line)
        && let Some(pb) = arena.pave_blocks.get(curve_ds.pave_blocks[0])
        && let (Ok(sv), Ok(ev)) = (topo.vertex(pb.start.vertex), topo.vertex(pb.end.vertex))
    {
        let weld = 1e-5;
        let (svp, evp) = (sv.point(), ev.point());
        if (svp - start_3d).length() <= weld && (evp - end_3d).length() <= weld {
            return (Some(svp), Some(evp));
        }
    }
    (Some(start_3d), Some(end_3d))
}

/// Sub-intervals of the straight section `start..end` NOT covered by any
/// collinear boundary Line edge of `face_id` (outer or inner wires).
///
/// A section flagged as a boundary re-trace can still extend past the edge it
/// rides at one or both ends; those extensions are genuine interior splitters
/// (the label-tab back-plane chord riding the cavity back line but jutting
/// into each rounded-corner crescent). Coverage is computed with exact
/// interval arithmetic so an arbitrarily small extension survives. Extensions
/// shorter than the weld band (100·tol) are noise and skipped.
fn line_section_boundary_extensions(
    topo: &Topology,
    face_id: FaceId,
    start: Point3,
    end: Point3,
    tol: f64,
) -> Vec<(Point3, Point3)> {
    let weld = tol * 100.0;
    let dir = end - start;
    let len = dir.length();
    if len <= weld {
        return Vec::new();
    }
    let u = dir * (1.0 / len);
    let Ok(face) = topo.face(face_id) else {
        return Vec::new();
    };
    let mut cover: Vec<(f64, f64)> = Vec::new();
    for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        let Ok(wire) = topo.wire(wid) else { continue };
        for oe in wire.edges() {
            let Ok(edge) = topo.edge(oe.edge()) else {
                continue;
            };
            if !matches!(edge.curve(), remus_topology::edge::EdgeCurve::Line) {
                continue;
            }
            let (Ok(sv), Ok(ev)) = (topo.vertex(edge.start()), topo.vertex(edge.end())) else {
                continue;
            };
            let (bs, be) = (sv.point(), ev.point());
            let off0 = ((bs - start) - u * (bs - start).dot(u)).length();
            let off1 = ((be - start) - u * (be - start).dot(u)).length();
            if off0 > weld || off1 > weld {
                continue;
            }
            let t0 = (bs - start).dot(u);
            let t1 = (be - start).dot(u);
            let (lo, hi) = (t0.min(t1).max(0.0), t0.max(t1).min(len));
            if hi - lo > tol {
                cover.push((lo, hi));
            }
        }
    }
    if cover.is_empty() {
        return Vec::new();
    }
    cover.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut exts = Vec::new();
    let mut cur = 0.0_f64;
    for &(lo, hi) in &cover {
        if lo > cur + weld {
            exts.push((cur, lo));
        }
        cur = cur.max(hi);
    }
    if len > cur + weld {
        exts.push((cur, len));
    }
    exts.into_iter()
        .map(|(a, b)| (start + u * a, start + u * b))
        .collect()
}

/// Push a plain straight section with a Line2D pcurve (the PaveBlock-arm
/// construction) — used for salvaged boundary-extension segments.
fn push_plain_line_section(
    sections: &mut Vec<SectionEdge>,
    face: &remus_topology::face::Face,
    wire_pts: &[Point3],
    start: Point3,
    end: Point3,
) -> Result<(), AlgoError> {
    let pcurve = super::pcurve_compute::compute_pcurve_on_surface_in_domain(
        &EdgeCurve::Line,
        start,
        end,
        (0.0, 1.0),
        face.surface(),
        wire_pts,
        None,
    )?;
    let start_uv =
        super::pcurve_compute::project_point_on_surface(start, face.surface(), wire_pts, None)?;
    let end_uv =
        super::pcurve_compute::project_point_on_surface(end, face.surface(), wire_pts, None)?;
    sections.push(SectionEdge {
        curve_3d: remus_topology::edge::EdgeCurve::Line,
        trim: None,
        pcurve_a: pcurve.clone(),
        pcurve_b: pcurve,
        start,
        end,
        start_uv_a: Some(start_uv),
        end_uv_a: Some(end_uv),
        start_uv_b: Some(start_uv),
        end_uv_b: Some(end_uv),
        target_face: None,
        pave_block_id: None,
    });
    Ok(())
}

/// Remove section edges that are subsets of longer collinear edges.
fn dedup_collinear_sections(sections: &mut Vec<SectionEdge>, tol: f64) {
    if sections.len() < 2 {
        return;
    }

    let n = sections.len();
    let mut to_remove = vec![false; n];

    for i in 0..n {
        if to_remove[i] {
            continue;
        }
        for j in (i + 1)..n {
            if to_remove[j] {
                continue;
            }

            let si = &sections[i];
            let sj = &sections[j];

            // The test below reads each section as its CHORD. A straight
            // section and a curved one whose chord happens to lie along it
            // are different curves: a marched arc from one end of a ruling
            // to the other is not a longer copy of the ruling's pieces, and
            // reading it as one deleted both pieces of a ruling the
            // section-pave pass had split (B7).
            let lines = matches!(si.curve_3d, EdgeCurve::Line);
            if lines != matches!(sj.curve_3d, EdgeCurve::Line) {
                continue;
            }

            // Check collinearity: direction vectors must be parallel
            let di = sj.end - sj.start;
            let dj = si.end - si.start;
            let cross = di.cross(dj);
            if cross.length() > tol * 10.0 {
                continue;
            }

            // Check if on the same line: distance from si.start to line(sj)
            let to_sj = si.start - sj.start;
            let dj_len = dj.length();
            if dj_len < tol {
                continue;
            }
            let dj_unit = dj * (1.0 / dj_len);
            let perp = to_sj - dj_unit * to_sj.dot(dj_unit);
            if perp.length() > tol * 10.0 {
                continue;
            }

            // Collinear and on the same infinite line, but possibly DISJOINT or
            // merely ADJACENT:
            //  - DISJOINT: two notches on opposite walls cut the same rim along
            //    the same x = ±cut_hw line, yet their cut segments sit at
            //    opposite ends of the face and must both survive.
            //  - ADJACENT: two PaveBlock fragments of one wall meeting end-to-end
            //    at a shared junction vertex (e.g. a wall split into two faces by
            //    a wall cutout). The junction carries sub-tolerance float noise,
            //    so the two intervals overlap by a tiny sliver (~1e-3, well above
            //    the 1e-7 linear tol) — but neither is a subset of the other and
            //    dropping the shorter one deletes a genuine boundary piece (the
            //    honeycomb-cut cap corner cell then never closes → open shell).
            // Only treat the shorter section as a redundant subset when it is
            // (nearly) FULLY CONTAINED in the longer one (a coplanar inner-region
            // edge nested in the full-face FF edge): the overlap must cover
            // essentially the whole shorter segment, not just a junction sliver.
            // Project both segments onto the shared line and compare intervals.
            let proj = |p: Point3, origin: Point3| (p - origin).dot(dj_unit);
            let (ia0, ia1) = (proj(si.start, sj.start), proj(si.end, sj.start));
            let (ib0, ib1) = (proj(sj.start, sj.start), proj(sj.end, sj.start));
            let (ia_lo, ia_hi) = (ia0.min(ia1), ia0.max(ia1));
            let (ib_lo, ib_hi) = (ib0.min(ib1), ib0.max(ib1));
            let overlap = ia_hi.min(ib_hi) - ia_lo.max(ib_lo);
            if overlap <= tol {
                continue;
            }

            let len_i = (si.end - si.start).length();
            let len_j = (sj.end - sj.start).length();
            let shorter_len = len_i.min(len_j);
            // Containment guard: the shorter segment is a redundant subset only
            // when the overlap spans (almost) its entire length. An adjacent pair
            // sharing a noisy junction overlaps by far less than the shorter
            // length, so it falls through and both survive.
            if overlap < shorter_len - tol * 10.0 {
                continue;
            }

            // Overlapping collinear sections, shorter fully contained — remove
            // it. For two curved sections the chord test above is only a
            // prefilter: concentric semicircles share a chord line with the
            // inner chord nested in the outer one, yet are different curves
            // (a notched hollow tube's two trimmed walls on one cutter). A
            // curved section is redundant only when it is certified to lie
            // on the longer one's own curve, within its span.
            let redundant = |inner: &SectionEdge, outer: &SectionEdge| {
                lines || curved_section_within(outer, inner, tol * 10.0)
            };
            if len_i < len_j - tol {
                to_remove[i] |= redundant(si, sj);
            } else if len_j < len_i - tol {
                to_remove[j] |= redundant(sj, si);
            }
            // If equal length, keep both (they might be distinct edges)
        }
    }

    let removed = to_remove.iter().filter(|&&r| r).count();
    if removed > 0 {
        let mut idx = 0;
        sections.retain(|_| {
            let keep = !to_remove[idx];
            idx += 1;
            keep
        });
        log::debug!("dedup_collinear_sections: removed {removed} subset edges");
    }
}

/// Whether `inner` is CERTIFIED to lie within `2 * band` of `outer`'s own
/// curve. Only straight NURBS spans qualify. `outer`'s span (exactly its
/// trim, cut out of its carrier) must be continuous, with no interior knot
/// of multiplicity above its degree, and its whole control polygon must lie
/// within `band` of the line through its EVALUATED ends (a span need not be
/// clamped, so its first and last control points need not be its ends).
/// Then the span lies along that line and, being continuous, passes within
/// `band` of every point of its end chord. `inner`'s span must have its
/// whole control polygon within `band` of that chord, so its convex hull,
/// and the curve with it, does too. Every other pair is kept: no sampling
/// proves containment (a bump narrower than the samples slips between
/// them), and the projection of a whole carrier can land outside a trimmed
/// span.
fn curved_section_within(outer: &SectionEdge, inner: &SectionEdge, band: f64) -> bool {
    let (EdgeCurve::NurbsCurve(o), EdgeCurve::NurbsCurve(i)) = (&outer.curve_3d, &inner.curve_3d)
    else {
        return false;
    };
    let (Some(o), Some(i)) = (
        crate::chart_trim::nurbs_span(o, outer.domain()),
        crate::chart_trim::nurbs_span(i, inner.domain()),
    ) else {
        return false;
    };
    let (t0, t1) = o.domain();
    let interior_breaks = o.knots().iter().filter(|&&k| k > t0 && k < t1);
    let mut multiplicity: std::collections::BTreeMap<u64, usize> =
        std::collections::BTreeMap::new();
    for &k in interior_breaks {
        // `-0.0` and `+0.0` are one knot to evaluation, so they must count
        // as one break here.
        let k = if k == 0.0 { 0.0 } else { k };
        *multiplicity.entry(k.to_bits()).or_default() += 1;
    }
    if multiplicity.values().any(|&m| m > o.degree()) {
        return false;
    }
    let (a, b) = (o.evaluate(t0), o.evaluate(t1));
    let d = b - a;
    let len_sq = d.length_squared();
    if len_sq.is_nan() || len_sq <= band * band {
        return false;
    }
    let off = |p: Point3, clamp: bool| {
        let s = (p - a).dot(d) / len_sq;
        let s = if clamp { s.clamp(0.0, 1.0) } else { s };
        (p - (a + d * s)).length()
    };
    o.control_points().iter().all(|&p| off(p, false) <= band)
        && i.control_points().iter().all(|&p| off(p, true) <= band)
}

/// Intersect a section line with a curved boundary edge's TRUE geometry,
/// keeping only crossings that fall on the actual arc span (between the edge's
/// start/end vertices, on the side through its midpoint) — not the full circle.
///
/// Returns the 3D crossing points (with the edge's angle, unused by callers).
#[allow(clippy::too_many_arguments)]
fn arc_segment_crossings(
    curve: &EdgeCurve,
    edge_start: Point3,
    edge_end: Point3,
    closed: bool,
    trim: Option<(f64, f64)>,
    line_start: Point3,
    line_end: Point3,
    tol: f64,
    plane_normal: Option<remus_math::vec::Vec3>,
) -> Vec<(Point3, f64)> {
    let circle = match curve {
        EdgeCurve::Circle(c) => c,
        // A NURBS boundary edge (e.g. a revolve's arc, which serializes as
        // NurbsCurve rather than Circle) is intersected with the section line
        // by sampled sign-change bisection in the face plane: the signed side
        // function s(t) = ((C(t) - S) x D) . n has a root at each crossing.
        // Bounded cost (33 evaluations plus ~48 bisection steps per root);
        // the bezier-clipping variant decomposed the same boundary edge once
        // per section and regressed the honeycomb fixture 150x. A non-planar
        // face keeps the chord fallback. Clipping such an edge by its CHORD
        // put a coaxial revolve cut's section endpoints 0.75 mm inside the
        // face, where the splitter could not anchor them and declined every
        // split.
        EdgeCurve::NurbsCurve(_) => {
            let Some(n) = plane_normal else {
                return Vec::new();
            };
            let Some((t0, t1)) = trim else {
                return Vec::new();
            };
            let _ = tol;
            let dir = line_end - line_start;
            let side = |p: Point3| (p - line_start).cross(dir).dot(n);
            let span = t1 - t0;
            let eval =
                |f: f64| curve.evaluate_with_endpoints(f.mul_add(span, t0), edge_start, edge_end);
            let mut hits = Vec::new();
            let mut prev_f = 0.0_f64;
            let mut prev_s = side(eval(0.0));
            for i in 1..=32 {
                let f = f64::from(i) / 32.0;
                let sv = side(eval(f));
                if prev_s == 0.0 || (prev_s < 0.0) != (sv < 0.0) {
                    let (mut lo, mut hi, mut slo) = (prev_f, f, prev_s);
                    for _ in 0..48 {
                        let mid = 0.5 * (lo + hi);
                        let sm = side(eval(mid));
                        if (slo < 0.0) == (sm < 0.0) {
                            lo = mid;
                            slo = sm;
                        } else {
                            hi = mid;
                        }
                    }
                    hits.push((eval(0.5 * (lo + hi)), 0.0));
                }
                prev_f = f;
                prev_s = sv;
            }
            // Opt-in probe: only emits with BK_ARC set (see module docs).
            if std::env::var("BK_ARC").is_ok() {
                log::debug!(
                    "ARC nurbs hits={} s0={:.4} sN={:.4} es=({:.3},{:.3},{:.3}) ee=({:.3},{:.3},{:.3})",
                    hits.len(),
                    side(eval(0.0)),
                    side(eval(1.0)),
                    edge_start.x(),
                    edge_start.y(),
                    edge_start.z(),
                    edge_end.x(),
                    edge_end.y(),
                    edge_end.z()
                );
            }
            return hits;
        }
        // Only circular arcs and NURBS are handled here. Ellipse arcs are not
        // produced on the corner-straddle path, and a Line has no true-arc
        // geometry — both fall back to the chord (handled by the line-line
        // crossing in the caller).
        // Hyperbola and parabola are additionally unreachable:
        // `gfa::reject_unsupported_curves` refuses them at the entry point.
        EdgeCurve::Ellipse(_)
        | EdgeCurve::Line
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => return Vec::new(),
    };
    let hits = circle.intersect_segment(line_start, line_end, tol);
    if hits.is_empty() {
        return hits;
    }
    let Some(domain) = trim else {
        return Vec::new();
    };
    // Angular interval of the arc edge: from start angle to end angle on the
    // side that passes through the edge's geometric midpoint.
    let a_start = circle.project(edge_start);
    let a_end = circle.project(edge_end);
    let mid = super::pcurve_compute::evaluate_edge_at_t(curve, edge_start, edge_end, domain, 0.5);
    let a_mid = circle.project(mid);
    // Normalize so the test is "is `a` between a_start and a_end the short/long
    // way that contains a_mid". Use unsigned angular distances on the circle.
    let ang_dist = |x: f64, y: f64| -> f64 {
        let d = (x - y).abs() % std::f64::consts::TAU;
        d.min(std::f64::consts::TAU - d)
    };
    let span = ang_dist(a_start, a_end);
    // A CLOSED rim edge (vertex identity, per the caller) covers the whole
    // circle: every hit is on the arc. Without this, the major-arc
    // complement filter below excludes a hit that lands exactly at the seam
    // angle (dsa + dae = 0), losing one of a cap disc's two chord crossings
    // and with it the cap's half-disc split.
    if closed {
        return hits;
    }
    // `a` is on the arc iff dist(start,a)+dist(a,end) ≈ the arc span that
    // contains the midpoint. Validate the midpoint satisfies this first so a
    // degenerate (near-full) circle doesn't admit everything.
    let on_arc = |a: f64| -> bool {
        let dsa = ang_dist(a_start, a);
        let dae = ang_dist(a, a_end);
        (dsa + dae - span).abs() < 1e-6 || (dsa + dae) <= span + 1e-6
    };
    if !on_arc(a_mid) {
        // Edge is the COMPLEMENT (major) arc; flip the test.
        let major = |a: f64| -> bool {
            let dsa = ang_dist(a_start, a);
            let dae = ang_dist(a, a_end);
            (dsa + dae) > span + 1e-9
        };
        return hits.into_iter().filter(|(_, t)| major(*t)).collect();
    }
    hits.into_iter().filter(|(_, t)| on_arc(*t)).collect()
}

/// A curved boundary edge of the face being clipped: its curve, oriented
/// start/end points, whether it is closed by vertex identity (a full rim),
/// its oriented trim, and whether the wire takes the edge forward.
type BoundaryArc = (EdgeCurve, Point3, Point3, bool, Option<(f64, f64)>, bool);

/// Whether a section segment lies in a curved face, judged by the boundary
/// arcs its EXTENSION meets.
///
/// A generator line on a cylinder or cone lateral that crosses no boundary
/// edge is not outside the face: the FF phase trims such a line to the two
/// faces' mutual band (a shorter parallel-axis boss on a shaft wall), which
/// leaves the segment between the wall's rims with nothing to cross — or,
/// when the boss stands flush on the shaft's base, starting ON one rim and
/// ending in the interior. The planar clip classifies that case by its
/// midpoint against the outline polygon; a curved face has no polygon, so
/// extend the segment far enough to reach every boundary arc and read the
/// rims it meets: an in-face segment sees the boundary on BOTH sides of
/// itself (an endpoint resting on a rim counts as that side), an exterior
/// one on at most one. Any true-arc crossing strictly INSIDE the segment
/// means the caller's crossing scan should have split it, so that is never
/// claimed as in-face.
///
/// `ruling` is the face's exact generator direction at the segment, when the
/// face has one (a cylinder's axis, a cone's apex ray). The reach can be
/// several times the segment's length, so extending the CHORD multiplies its
/// endpoints' sub-tolerance noise: a bore-wall generator from the bottom rim
/// to a vertex 3e-8 off the ruling, 1.05 long, passed 1.2e-7 beside the top
/// rim 4 high and read as outside, dropping the cap section that bounds the
/// cut (the coaxial half tunnel's open bore-wall chain). A chord that lies
/// along the ruling to within its endpoints' tolerance is therefore extended
/// along the ruling itself, through the chord's midpoint.
fn segment_between_boundary_arcs(
    boundary_arcs: &[Option<BoundaryArc>],
    line_start: Point3,
    line_end: Point3,
    tol: f64,
    ruling: Option<remus_math::vec::Vec3>,
) -> bool {
    let line_dir = line_end - line_start;
    let line_len2 = line_dir.length_squared();
    if line_len2 <= tol * tol {
        return false;
    }
    let line_len = line_len2.sqrt();
    // Reach past every boundary circle: from the segment start to the far
    // side of each circle, plus the segment itself.
    let reach = boundary_arcs
        .iter()
        .flatten()
        .filter_map(|(curve, _, _, _, _, _)| match curve {
            EdgeCurve::Circle(c) => Some((c.center() - line_start).length() + c.radius()),
            EdgeCurve::Line
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => None,
        })
        .fold(0.0_f64, f64::max)
        + line_len;
    if reach <= line_len {
        return false;
    }
    let unit = line_dir * (1.0 / line_len);
    // Both endpoints lie within `tol` of the true generator, so a chord along
    // it drifts by at most `2 · tol` across its own length.
    let along_ruling = ruling
        .and_then(|r| {
            let r_len = r.length();
            (r_len > 0.0).then(|| r * (1.0 / r_len))
        })
        .map(|r| if r.dot(unit) < 0.0 { r * -1.0 } else { r })
        .filter(|r| r.cross(unit).length() * line_len <= 2.0 * tol);
    let (ext_start, ext_end) = match along_ruling {
        Some(r) => {
            let mid = line_start + line_dir * 0.5;
            let half = 0.5f64.mul_add(line_len, reach);
            (mid - r * half, mid + r * half)
        }
        None => (line_start - unit * reach, line_end + unit * reach),
    };
    let t_eps = tol / line_len;
    let (mut before, mut after) = (false, false);
    for (curve, asp, aep, closed, trim, _) in boundary_arcs.iter().flatten() {
        for (p, _) in arc_segment_crossings(
            curve, *asp, *aep, *closed, *trim, ext_start, ext_end, tol, None,
        ) {
            let t = (p - line_start).dot(line_dir) / line_len2;
            if t <= t_eps {
                before = true;
            } else if t >= 1.0 - t_eps {
                after = true;
            } else {
                return false;
            }
        }
    }
    before && after
}

/// Clip a 3D line segment to a face's boundary polygon.
///
/// Collects the outer wire vertices as line segments, then finds where
/// the section line enters and exits the polygon. Returns the trimmed
/// Every in-face `(start, end)` interval of the line (a section can cross a
/// face in multiple material windows), or `None` when nothing lies inside.
#[allow(clippy::too_many_lines)]
fn clip_line_to_face_boundary(
    topo: &Topology,
    face_id: FaceId,
    line_start: Point3,
    line_end: Point3,
    tol: f64,
) -> Option<Vec<(Point3, Point3)>> {
    clip_line_to_face_extent(topo, face_id, line_start, line_end, tol, true)
}

/// A wire's edges as oriented chord segments, and the true geometry of each
/// curved one (`None` for a straight one).
type WireBoundary = (Vec<(Point3, Point3)>, Vec<Option<BoundaryArc>>);

/// A wire's edges as oriented chord segments, with the true geometry of each
/// curved edge (`None` for a straight one).
fn wire_boundary(topo: &Topology, wire_id: remus_topology::wire::WireId) -> Option<WireBoundary> {
    let wire = topo.wire(wire_id).ok()?;

    // Collect boundary edges as line segments (vertex positions in traversal
    // order); for curved edges keep the geometry so the section line can be
    // clipped to the TRUE arc rather than its chord.
    let edges = wire.edges();
    let mut boundary_segments: Vec<(Point3, Point3)> = Vec::with_capacity(edges.len());
    // (curve, oriented start/end points, closed-by-vertex-identity, trim,
    // taken forward)
    let mut boundary_arcs: Vec<Option<BoundaryArc>> = Vec::with_capacity(edges.len());
    for oe in edges {
        let edge = topo.edge(oe.edge()).ok()?;
        let sp = topo.vertex(oe.oriented_start(edge)).ok()?.point();
        let ep = topo.vertex(oe.oriented_end(edge)).ok()?.point();
        boundary_segments.push((sp, ep));
        match edge.curve() {
            EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_) => {
                let closed = oe.oriented_start(edge) == oe.oriented_end(edge);
                let trim = edge
                    .trim()
                    .map(|(t0, t1)| if oe.is_forward() { (t0, t1) } else { (t1, t0) });
                boundary_arcs.push(Some((
                    edge.curve().clone(),
                    sp,
                    ep,
                    closed,
                    trim,
                    oe.is_forward(),
                )));
            }
            EdgeCurve::NurbsCurve(_) => {
                let closed = oe.oriented_start(edge) == oe.oriented_end(edge);
                let trim = edge
                    .trim()
                    .map(|(t0, t1)| if oe.is_forward() { (t0, t1) } else { (t1, t0) });
                boundary_arcs.push(Some((
                    edge.curve().clone(),
                    sp,
                    ep,
                    closed,
                    trim,
                    oe.is_forward(),
                )));
            }
            // A straight edge already equals its chord and contributes no
            // beyond-the-chord crossing; the chord segment in
            // `boundary_segments` covers them.
            // Hyperbola and parabola are unreachable:
            // `gfa::reject_unsupported_curves` refuses them at the entry point.
            EdgeCurve::Line | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => {
                boundary_arcs.push(None);
            }
        }
    }

    Some((boundary_segments, boundary_arcs))
}

/// The arc-true polygon of a wire in a plane face's frame: each edge's start
/// vertex, then dense samples along each curved edge.
fn wire_arc_polygon(
    boundary_segments: &[(Point3, Point3)],
    boundary_arcs: &[Option<BoundaryArc>],
    frame: &crate::builder::plane_frame::PlaneFrame,
) -> Vec<remus_math::vec::Point2> {
    let mut poly = Vec::new();
    for (seg_idx, (sp, ep)) in boundary_segments.iter().enumerate() {
        poly.push(frame.project(*sp));
        if let Some((curve, asp, aep, closed, trim, _)) = &boundary_arcs[seg_idx] {
            // Dense sampling: at 12 samples an r=4 quarter-arc's chord
            // sagitta is ~0.14 — larger than the ~0.1 mm groove-mouth
            // slivers this polygon must classify. 96 samples keep the
            // polygon error well under the features decided by it.
            //
            // A CLOSED rim edge (a disc rim: the same seam vertex at both
            // ends) has a degenerate endpoint span — `evaluate_edge_at_t`
            // would collapse every sample to the seam and the polygon to
            // a point, so everything but the seam neighbourhood
            // classified outside (the lite pad top-disc's wall chords).
            // Sample its full period from the seam angle instead.
            // Closedness is vertex IDENTITY, so a genuine open arc with
            // near-coincident endpoints keeps the span sampling.
            if *closed && let EdgeCurve::Circle(c) = curve {
                let a_seam = c.project(*asp);
                for k in 1..96 {
                    let a = std::f64::consts::TAU.mul_add(f64::from(k) / 96.0, a_seam);
                    poly.push(frame.project(c.evaluate(a)));
                }
            } else if *closed && let EdgeCurve::Ellipse(el) = curve {
                let a_seam = el.project(*asp);
                for k in 1..96 {
                    let a = std::f64::consts::TAU.mul_add(f64::from(k) / 96.0, a_seam);
                    poly.push(frame.project(el.evaluate(a)));
                }
            } else {
                let Some(domain) = *trim else {
                    continue;
                };
                for k in 1..96 {
                    let f = f64::from(k) / 96.0;
                    let p3 =
                        super::pcurve_compute::evaluate_edge_at_t(curve, *asp, *aep, domain, f);
                    poly.push(frame.project(p3));
                }
            }
        }
        let _ = ep;
    }
    poly
}

/// Whether no sample lies strictly in the material while some sample lies
/// strictly outside it. A curve on the boundary has neither.
fn curved_section_misses_material(material: &PlaneMaterial, samples: &[Point3]) -> bool {
    !samples.iter().any(|&p| material.strictly_in_material(p))
        && samples
            .iter()
            .any(|&p| material.strictly_out_of_material(p))
}

/// A plane face's outer wire and holes as arc-true polygons in one frame.
struct PlaneMaterial {
    frame: crate::builder::plane_frame::PlaneFrame,
    outer: MaterialLoop,
    holes: Vec<MaterialLoop>,
    /// Whether `holes` holds every inner wire of the face: a wire whose
    /// boundary cannot be read is left out of it.
    every_hole_read: bool,
}

/// One wire of a plane face: its arc-true polygon and the polygon segments
/// that are straight edges, which the polygon reproduces exactly.
struct MaterialLoop {
    poly: Vec<remus_math::vec::Point2>,
    straight: Vec<bool>,
    /// Boundary band along straight edges: the linear tolerance.
    line_band: f64,
    /// The wire's own edges, when every one is a line or a circular arc in
    /// the face's plane: containment is then decided on the arcs themselves
    /// ([`MaterialLoop::exact_side`]).
    exact: Option<Vec<crate::builder::classify_2d::PlanarLoopEdge>>,
}

/// A wire's edges for the exact containment test
/// ([`crate::builder::classify_2d::point_in_planar_loop`]). `None` when an
/// edge is neither a line nor a circular arc in the frame's plane, when an
/// open arc stores no trim, or when an arc read from its trim does not run
/// between the wire's own vertices within `band`.
///
/// A closed circle is one turn in the direction the wire takes it: the test
/// sums a winding number, so a round hole written into an outline (taken
/// against the outline's turn, see `face_splitter::outline_touch`) must
/// count against it. Read in its circle's own sense whichever way the wire
/// ran, such a hole wound twice and read as material. The direction is the
/// oriented trim's where the edge stores a whole turn, and the circle's own
/// sense as the wire takes the edge (forward, or against it) where it stores
/// none: left to the chord polygon, a section inside such a hole but past
/// one of its chords read as material. A stored trim that is not a whole
/// turn within `band` names no direction: the circle is then read only when
/// it is the whole wire, where the direction decides nothing; otherwise
/// `None`.
fn exact_loop_edges(
    segments: &[(Point3, Point3)],
    arcs: &[Option<BoundaryArc>],
    frame: &crate::builder::plane_frame::PlaneFrame,
    band: f64,
) -> Option<Vec<crate::builder::classify_2d::PlanarLoopEdge>> {
    use crate::builder::classify_2d::PlanarLoopEdge;
    let angular = remus_math::tolerance::Tolerance::new().angular;
    segments
        .iter()
        .zip(arcs)
        .map(|(&(start, end), arc)| {
            let Some((curve, arc_start, arc_end, closed, trim, forward)) = arc else {
                return Some(PlanarLoopEdge::Segment(
                    frame.project(start),
                    frame.project(end),
                ));
            };
            let EdgeCurve::Circle(circle) = curve else {
                return None;
            };
            if *closed {
                use std::f64::consts::TAU;
                let whole_turn = trim
                    .filter(|&(t0, t1)| ((t1 - t0).abs() - TAU).abs() * circle.radius() <= band);
                let turn = match (whole_turn, trim) {
                    (Some((t0, t1)), _) => TAU.copysign(t1 - t0),
                    _ if segments.len() == 1 => TAU,
                    (None, None) => TAU.copysign(if *forward { 1.0 } else { -1.0 }),
                    (None, Some(_)) => return None,
                };
                let seam = circle.project(*arc_start);
                let at = |t: f64| circle.evaluate(turn.mul_add(t, seam));
                return PlanarLoopEdge::project(curve, at, true, frame, angular);
            }
            let domain = (*trim)?;
            let at = |t: f64| {
                super::pcurve_compute::evaluate_edge_at_t(curve, *arc_start, *arc_end, domain, t)
            };
            if (at(0.0) - start).length() > band || (at(1.0) - end).length() > band {
                return None;
            }
            PlanarLoopEdge::project(curve, at, false, frame, angular)
        })
        .collect()
}

/// The band of an arc, in linear tolerances, within which
/// [`MaterialLoop::exact_side`] leaves a point to the polygon: the weld
/// radius of the section tolerance model.
const EXACT_ARC_BAND_FACTOR: f64 = 10.0;

impl MaterialLoop {
    fn new(
        (segments, arcs): (&[(Point3, Point3)], &[Option<BoundaryArc>]),
        frame: &crate::builder::plane_frame::PlaneFrame,
        line_band: f64,
    ) -> Self {
        let poly = wire_arc_polygon(segments, arcs, frame);
        // Adding zero makes the two zeros one key, as `==` reads them.
        let key = |s: remus_math::vec::Point2, e: remus_math::vec::Point2| {
            [s.x(), s.y(), e.x(), e.y()].map(|c| (c + 0.0).to_bits())
        };
        let lines: DetHashSet<[u64; 4]> = segments
            .iter()
            .zip(arcs)
            .filter(|(_, arc)| arc.is_none())
            .map(|(&(s, e), _)| key(frame.project(s), frame.project(e)))
            .collect();
        let n = poly.len();
        let straight = (0..n)
            .map(|i| lines.contains(&key(poly[i], poly[(i + 1) % n])))
            .collect();
        Self {
            poly,
            straight,
            line_band,
            exact: exact_loop_edges(segments, arcs, frame, EXACT_ARC_BAND_FACTOR * line_band),
        }
    }

    /// Whether `p` lies inside the loop, decided on its lines and arcs
    /// themselves. `None` when the loop holds another curve, or `p` lies
    /// within the linear tolerance of a straight edge or
    /// [`EXACT_ARC_BAND_FACTOR`] times it of an arc, its circle or a vertex:
    /// the polygon and its bands then decide as before.
    ///
    /// The polygon is inscribed in a convex arc, so a point between a chord
    /// and its arc reads as outside it: 2.7e-3 of a radius-5 rim at 96
    /// chords. A section arc entering a disc cap by less than that (two
    /// parallel cylinders whose walls overlap by 1e-4, away from the rim's
    /// seam vertex) had every sample there and was dropped as missing the
    /// cap's material (B288).
    fn exact_side(&self, p: remus_math::vec::Point2) -> Option<bool> {
        self.exact_side_within(p, 0.0)
    }

    /// [`MaterialLoop::exact_side`] for a point the caller's arithmetic may
    /// have moved by up to `slack`: every band is widened by it, so a point
    /// that may lie across an edge is left undecided. `None` too for a
    /// `slack` that is not finite.
    fn exact_side_within(&self, p: remus_math::vec::Point2, slack: f64) -> Option<bool> {
        if !(slack.is_finite() && slack >= 0.0) {
            return None;
        }
        let arc_band = EXACT_ARC_BAND_FACTOR * self.line_band + slack;
        self.exact_side_clear_of(p, self.line_band + slack, arc_band)
    }

    /// [`MaterialLoop::exact_side`] for a point farther than `line_band` from
    /// every straight edge and `arc_band` from every arc and vertex.
    fn exact_side_clear_of(
        &self,
        p: remus_math::vec::Point2,
        line_band: f64,
        arc_band: f64,
    ) -> Option<bool> {
        self.side_among(self.exact.as_ref()?, p, line_band, arc_band)
    }

    /// [`MaterialLoop::exact_side_clear_of`] on `edges`, the loop's own.
    fn side_among(
        &self,
        edges: &[crate::builder::classify_2d::PlanarLoopEdge],
        p: remus_math::vec::Point2,
        line_band: f64,
        arc_band: f64,
    ) -> Option<bool> {
        use crate::builder::classify_2d::{distance_to_polygon_boundary, point_in_planar_loop};
        let n = self.poly.len();
        let clear_of_lines = (0..n).all(|i| {
            !self.straight[i]
                || distance_to_polygon_boundary(p, &[self.poly[i], self.poly[(i + 1) % n]])
                    > line_band
        });
        if !clear_of_lines {
            return None;
        }
        point_in_planar_loop(p, edges, arc_band)
    }

    /// Whether the window `a..b` of a section lies inside the loop from end
    /// to end, read on the loop's own lines and arcs: its midpoint is decided
    /// inside, neither end lies outside by more than the linear tolerance,
    /// and every crossing with an edge is computed at one of its ends. The
    /// midpoint alone does not speak for the window: a crossing the caller's
    /// search missed (one 2e-10 round from the end of a radius-1e6 arc) left
    /// a window that ran 22 units past the rim. `slack` is how far the
    /// caller's arithmetic may have moved the points. With it, a crossing is
    /// at an end within the linear tolerance (the caller takes a crossing
    /// within 1e-9 of the section's length from its end for that end, 1.5e-7
    /// past a radius-1e6 rim); where it passes the tolerance, nothing is held
    /// (2^35 out, a window ran 2.5e-6 past).
    ///
    /// Where the section meets an edge at a small angle, a crossing's place
    /// along it is known no better than `slack` over the sine of that angle,
    /// here and in the caller's search (3.7e-5 for one spacing at 1e6 and an
    /// angle of 3.2e-6). An end may lie that much farther from the crossing
    /// along the section, as long as the section leaves the edge by no more
    /// than the tolerance between the two (a chord 1e-4 inside a radius-600
    /// rim 1e6 out was lost for an end 1e-7 along it from its crossing) and
    /// the edge has no corner there, past which it does not bound the section
    /// (a window ran 4e-7 out beyond the end of an edge 1e-5 long).
    fn holds_window(
        &self,
        a: remus_math::vec::Point2,
        b: remus_math::vec::Point2,
        slack: f64,
    ) -> bool {
        use crate::builder::classify_2d::PlanarLoopEdge;
        let Some(stored) = self.exact.as_ref().filter(|_| slack <= self.line_band) else {
            return false;
        };
        let reach = self.line_band - slack;
        let band = EXACT_ARC_BAND_FACTOR * self.line_band + slack;
        // An arc is read from its centre and radius, whose rounding places it:
        // by 2e-6 for a side cut from a circle of radius 1e10. A window is not
        // held to one placed no better than a quarter of the tolerance, unless
        // it runs clear of that arc.
        let placed = |edge: &PlanarLoopEdge| match edge {
            PlanarLoopEdge::Segment(..) => 0.0,
            PlanarLoopEdge::Arc { center, radius, .. }
            | PlanarLoopEdge::Circle { center, radius, .. } => {
                4.0 * f64::EPSILON * (radius + center.x().abs().max(center.y().abs()))
            }
        };
        // A short arc's middle lies across its chord from its centre. One so
        // flat that rounding puts it on the centre's side would be read as the
        // rest of its circle: it is read as its chord. How far that is from
        // the arc comes with it, and whether the arc is so flat.
        let chord_of = |edge: &PlanarLoopEdge| match *edge {
            PlanarLoopEdge::Arc {
                center,
                radius,
                start,
                mid,
                end,
                ..
            } => {
                let chord = end - start;
                let beside = |p: remus_math::vec::Point2| {
                    let to = p - start;
                    (chord.x() * to.y() - chord.y() * to.x()) / chord.length()
                };
                let bulge = beside(mid);
                let off = bulge.abs() + chord.length_squared() / (8.0 * radius);
                let flat = bulge * beside(center) >= 0.0 && bulge.abs() < 0.5 * radius;
                Some((PlanarLoopEdge::Segment(start, end), off, flat))
            }
            _ => None,
        };
        let chords: Vec<_> = stored.iter().map(chord_of).collect();
        let flat: Vec<_> = chords
            .iter()
            .map(|chord| {
                chord
                    .filter(|&(.., flat)| flat)
                    .map(|(at, off, _)| (at, off))
            })
            .collect();
        let read_with = |chords: &[Option<(PlanarLoopEdge, f64)>]| -> Vec<PlanarLoopEdge> {
            let each = stored.iter().zip(chords);
            each.map(|(edge, chord)| chord.map_or(*edge, |(straight, _)| straight))
                .collect()
        };
        let edges = read_with(&flat);
        let in_doubt = |((edge, chord), read): ((&PlanarLoopEdge, &Option<_>), &_)| {
            let clear = 16.0f64.mul_add(placed(edge), band);
            // Beside the rest of an arc's circle its distance is not known. No
            // point of an arc is farther from its chord than its middle is.
            let beside = |&(straight, off, flat): &(PlanarLoopEdge, f64, bool)| {
                let runs = segment_to_loop_edge_distance(a, b, straight, clear) <= clear + off;
                runs && (placed(edge) > 0.25 * self.line_band || (flat && off > 0.5 * reach))
            };
            chord
                .as_ref()
                .map_or_else(|| placed(edge) > 0.25 * self.line_band, beside)
                && segment_to_loop_edge_distance(a, b, *read, clear) <= clear
        };
        if stored.iter().zip(&chords).zip(&edges).any(in_doubt) {
            return false;
        }
        let side_on =
            |read: &[PlanarLoopEdge], p: remus_math::vec::Point2, line_band: f64, arc_band: f64| {
                let clear = flat.iter().zip(&edges).all(|(chord, read)| {
                    chord.is_none() || point_to_loop_edge_distance(p, *read) > arc_band
                });
                clear
                    .then(|| self.side_among(read, p, line_band, arc_band))
                    .flatten()
            };
        // The rest of a short arc's circle bounds nothing, but a point on it
        // is not decided. One farther from the chord than the arc bows has the
        // chord and the arc on the same side, so the chord may stand for the
        // arc in counting the loop round the point, and nowhere else.
        let side_clear_of = |p: remus_math::vec::Point2, line_band: f64, arc_band: f64| {
            side_on(&edges, p, line_band, arc_band).or_else(|| {
                let far = stored
                    .iter()
                    .zip(&chords)
                    .zip(&flat)
                    .map(|((edge, chord), flat)| {
                        let (straight, off, _) = (*chord)?;
                        let clear = 2.0f64.mul_add(off, 16.0f64.mul_add(placed(edge), band));
                        flat.or_else(|| {
                            (point_to_loop_edge_distance(p, straight) > clear.max(arc_band))
                                .then_some((straight, off))
                        })
                    });
                let far = far.collect::<Vec<_>>();
                side_on(&read_with(&far), p, line_band, arc_band)
            })
        };
        // How long a stretch the edge's direction at a crossing is known over:
        // a circle's is read from half the chord it cuts off.
        let extent = |edge: PlanarLoopEdge, sine: f64| match edge {
            PlanarLoopEdge::Segment(p, q) => (q - p).length(),
            PlanarLoopEdge::Arc { radius, .. } | PlanarLoopEdge::Circle { radius, .. } => {
                radius * sine
            }
        };
        // How far from the window's end a crossing `along` from it may lie, at
        // the smallest angle the points' own places allow. Where they allow
        // none, the section may touch the edge: an arc's crossings then lie no
        // farther from its foot than half the longest chord it may cut off.
        let place_of_crossing = |edge, sine: f64, along: f64, length: f64| {
            let least = sine - 2.0 * slack * (1.0 / length + 1.0 / extent(edge, sine));
            if least > 0.0 {
                return 2.0_f64.mul_add(slack / least, along);
            }
            match edge {
                PlanarLoopEdge::Segment(..) => f64::INFINITY,
                PlanarLoopEdge::Arc { radius, .. } | PlanarLoopEdge::Circle { radius, .. } => {
                    let half = radius * sine;
                    let doubt = slack * (1.0 + 2.0 * half / length);
                    along + half + (half * half + 4.0 * radius * doubt).sqrt()
                }
            }
        };
        let at_an_end = |edge, (q, sine): (remus_math::vec::Point2, f64)| {
            let corners = match edge {
                PlanarLoopEdge::Segment(p, q) => [Some(p), Some(q)],
                PlanarLoopEdge::Arc { start, end, .. } => [Some(start), Some(end)],
                PlanarLoopEdge::Circle { .. } => [None, None],
            };
            [(a, b), (b, a)].into_iter().any(|(end, other)| {
                let along = (q - end).length();
                let grazes = (along - reach) * sine <= 2.0 * slack && along * sine <= reach;
                let inward = other - end;
                let farthest = place_of_crossing(edge, sine, along, inward.length());
                // A corner across the face from the section may stand level
                // with it: one twice as far away is farther from the crossing
                // than the crossing's place is in doubt.
                let on_the_way = |corner: remus_math::vec::Point2| {
                    let away = (corner - end).length();
                    let ahead = (corner - end).dot(inward) / inward.length();
                    ahead > 0.0 && ahead <= farthest && away > reach && away <= 2.0 * farthest
                };
                (along <= reach || grazes) && !corners.into_iter().flatten().any(on_the_way)
            })
        };
        side_clear_of(a + (b - a) * 0.5, self.line_band + slack, band) == Some(true)
            && [a, b].into_iter().all(|end| {
                side_clear_of(end, reach, reach).unwrap_or_else(|| {
                    stored
                        .iter()
                        .any(|&edge| point_to_loop_edge_distance(end, edge) <= reach)
                        || side_beside(&side_clear_of, end, reach, slack) == Some(true)
                })
            })
            && edges.iter().all(|&edge| {
                segment_loop_edge_crossings(a, b, edge, band, 2.0 * slack)
                    .into_iter()
                    .flatten()
                    .all(|crossing| at_an_end(edge, crossing))
            })
    }

    /// Whether the projected segment `a..b` keeps farther than the arc band
    /// from every edge of the loop, read on its own lines and arcs. `None`
    /// when the loop holds another curve.
    fn segment_clear_of(
        &self,
        a: remus_math::vec::Point2,
        b: remus_math::vec::Point2,
    ) -> Option<bool> {
        let band = EXACT_ARC_BAND_FACTOR * self.line_band;
        let edges = self.exact.as_ref()?;
        Some(
            edges
                .iter()
                .all(|&edge| segment_to_loop_edge_distance(a, b, edge, band) > band),
        )
    }

    /// The side of the loop at `q`, read on the one arc beside it where
    /// [`MaterialLoop::exact_side`] leaves `q` undecided within the arc
    /// band: the arc (or circle) is the only edge within sixteen bands of
    /// `q`, `q` lies within two bands of its interior (farther than
    /// thirty-two from its ends), so `q`'s foot on the circle lies on the
    /// arc and the loop there is the arc alone. The sides read at two probes
    /// four bands either side of the arc, on the ray from its centre through
    /// `q`, are opposite; `q` takes the side of the probe on its own side of
    /// the circle (a section dipping 5e-7 into a notch's circle runs in the
    /// notch, one touching it from outside runs in the material). `None`
    /// where any of that fails, or `q` lies on the circle within the
    /// rounding of its coordinates or within `rounding`, how far the
    /// caller's own arithmetic may have moved it (a midpoint formed in
    /// model coordinates far from the origin).
    fn side_beside_one_arc(&self, q: remus_math::vec::Point2, rounding: f64) -> Option<bool> {
        use crate::builder::classify_2d::PlanarLoopEdge;
        let band = EXACT_ARC_BAND_FACTOR * self.line_band;
        let edges = self.exact.as_ref()?;
        let mut near = edges
            .iter()
            .filter(|&&edge| segment_to_loop_edge_distance(q, q, edge, band) <= 16.0 * band);
        let (Some(&edge), None) = (near.next(), near.next()) else {
            return None;
        };
        if segment_to_loop_edge_distance(q, q, edge, band) > 2.0 * band {
            return None;
        }
        let (center, radius) = match edge {
            PlanarLoopEdge::Segment(..) => return None,
            PlanarLoopEdge::Circle { center, radius, .. } => (center, radius),
            PlanarLoopEdge::Arc {
                center,
                radius,
                start,
                end,
                ..
            } => {
                if (q - start).length() <= 32.0 * band || (q - end).length() <= 32.0 * band {
                    return None;
                }
                (center, radius)
            }
        };
        let offset = q - center;
        let length = offset.length();
        if radius <= 8.0 * band || length <= 8.0 * band {
            return None;
        }
        let ray = offset * (1.0 / length);
        let inner = self.exact_side(center + ray * (radius - 4.0 * band))?;
        let outer = self.exact_side(center + ray * (radius + 4.0 * band))?;
        if inner == outer {
            return None;
        }
        let magnitude = center.x().abs().max(center.y().abs()) + radius + length;
        let gap = length - radius;
        if !(rounding.is_finite() && gap.abs() > rounding + 64.0 * f64::EPSILON * magnitude) {
            return None;
        }
        Some(if gap < 0.0 { inner } else { outer })
    }

    /// Whether the line through `a` and `b` truly crosses the loop at `q`:
    /// `q` lies within the arc band of exactly one of the loop's edges, that
    /// edge is an arc or a circle, `q` is farther than the band from its
    /// ends, and the line passes inside its circle by more than the band, so
    /// it is no tangent. The line's two sides of `q` then lie on opposite
    /// sides of the loop there. `false` when the loop is not read exactly.
    fn crossed_on_one_arc(
        &self,
        q: remus_math::vec::Point2,
        a: remus_math::vec::Point2,
        b: remus_math::vec::Point2,
    ) -> bool {
        use crate::builder::classify_2d::{PlanarLoopEdge, distance_to_polygon_boundary};
        let band = EXACT_ARC_BAND_FACTOR * self.line_band;
        let Some(edges) = self.exact.as_ref() else {
            return false;
        };
        let cross =
            |u: remus_math::vec::Vec2, v: remus_math::vec::Vec2| u.x() * v.y() - u.y() * v.x();
        let mut near = edges.iter().filter(|edge| match **edge {
            PlanarLoopEdge::Segment(s, e) => distance_to_polygon_boundary(q, &[s, e]) <= band,
            PlanarLoopEdge::Circle { center, radius, .. } => {
                ((q - center).length() - radius).abs() <= band
            }
            PlanarLoopEdge::Arc {
                center,
                radius,
                start,
                mid,
                end,
            } => {
                let d = q - center;
                let length = d.length();
                if (length - radius).abs() > band {
                    return false;
                }
                if (q - start).length() <= band || (q - end).length() <= band {
                    return true;
                }
                // On the circle, the chord from start to end parts the arc
                // through `mid` from the rest of the circle.
                let on = center + d * (radius / length.max(f64::MIN_POSITIVE));
                let chord = end - start;
                cross(chord, on - start).signum() == cross(chord, mid - start).signum()
            }
        });
        let (Some(edge), None) = (near.next(), near.next()) else {
            return false;
        };
        let (center, radius) = match *edge {
            PlanarLoopEdge::Segment(..) => return false,
            PlanarLoopEdge::Circle { center, radius, .. } => (center, radius),
            PlanarLoopEdge::Arc {
                center,
                radius,
                start,
                end,
                ..
            } => {
                if (q - start).length() <= band || (q - end).length() <= band {
                    return false;
                }
                (center, radius)
            }
        };
        let dir = b - a;
        let span = dir.length();
        if span <= f64::MIN_POSITIVE {
            return false;
        }
        cross(dir, center - a).abs() / span < radius - band
    }

    /// [`MaterialLoop::strictly_in`], on the arcs themselves where
    /// [`MaterialLoop::exact_side`] decides.
    fn strictly_in_true(&self, p: remus_math::vec::Point2) -> bool {
        self.exact_side(p).unwrap_or_else(|| self.strictly_in(p))
    }

    /// [`MaterialLoop::strictly_out`], on the arcs themselves where
    /// [`MaterialLoop::exact_side`] decides.
    fn strictly_out_true(&self, p: remus_math::vec::Point2) -> bool {
        self.exact_side(p)
            .map_or_else(|| self.strictly_out(p), |inside| !inside)
    }

    /// Clear of the boundary band. Arcs enter the polygon as chords, so near
    /// them the band is scale-relative; a straight edge is exact, so near it
    /// the band is the linear tolerance. One scale-relative band let a lens
    /// bulging 3e-6 past a 60 mm block's side read as lying on that side.
    fn clear_of_boundary(&self, p: remus_math::vec::Point2) -> bool {
        use crate::builder::classify_2d::{boundary_eps, distance_to_polygon_boundary};
        let eps = boundary_eps(&self.poly);
        let n = self.poly.len();
        (0..n).all(|i| {
            let segment = [self.poly[i], self.poly[(i + 1) % n]];
            let band = if self.straight[i] {
                self.line_band
            } else {
                eps
            };
            distance_to_polygon_boundary(p, &segment) > band
        })
    }

    /// Inside the polygon and clear of its boundary band.
    fn strictly_in(&self, p: remus_math::vec::Point2) -> bool {
        crate::builder::classify_2d::point_in_polygon_2d(p, &self.poly) && self.clear_of_boundary(p)
    }

    /// Outside the polygon and clear of its boundary band.
    fn strictly_out(&self, p: remus_math::vec::Point2) -> bool {
        !crate::builder::classify_2d::point_in_polygon_2d(p, &self.poly)
            && self.clear_of_boundary(p)
    }
}

impl PlaneMaterial {
    fn new(topo: &Topology, face: &remus_topology::face::Face, tol: f64) -> Option<Self> {
        let FaceSurface::Plane { normal, .. } = face.surface() else {
            return None;
        };
        let outer = wire_boundary(topo, face.outer_wire())?;
        let starts: Vec<Point3> = outer.0.iter().map(|&(s, _)| s).collect();
        let frame = crate::builder::plane_frame::PlaneFrame::from_plane_face(*normal, &starts);
        let outer = MaterialLoop::new((&outer.0, &outer.1), &frame, tol);
        let holes: Vec<MaterialLoop> = face
            .inner_wires()
            .iter()
            .filter_map(|&wire| wire_boundary(topo, wire))
            .map(|(segments, arcs)| MaterialLoop::new((&segments, &arcs), &frame, tol))
            .collect();
        let every_hole_read = holes.len() == face.inner_wires().len();
        Some(Self {
            frame,
            outer,
            holes,
            every_hole_read,
        })
    }

    fn in_hole(&self, p: remus_math::vec::Point2) -> bool {
        self.holes
            .iter()
            .any(|hole| crate::builder::classify_2d::point_in_polygon_2d(p, &hole.poly))
    }

    /// Strictly inside the face's material, off every boundary. Decided on
    /// the wires' arcs themselves where they are lines and circular arcs.
    fn strictly_in_material(&self, p: Point3) -> bool {
        let p = self.frame.project(p);
        self.outer.strictly_in_true(p) && self.holes.iter().all(|hole| hole.strictly_out_true(p))
    }

    /// Strictly outside the face's material, off every boundary. Decided on
    /// the wires' arcs themselves where they are lines and circular arcs.
    fn strictly_out_of_material(&self, p: Point3) -> bool {
        let p = self.frame.project(p);
        self.outer.strictly_out_true(p) || self.holes.iter().any(|hole| hole.strictly_in_true(p))
    }

    /// Whether a segment that does not cross the outer wire lies in the
    /// material: strictly inside the outer wire, and with some point outside
    /// every hole. Holed faces take whole sections (their weave splits them
    /// against the holes), so a section is kept when any of its probes is in
    /// material.
    fn holds_uncrossed_segment(&self, start: Point3, end: Point3) -> bool {
        // No outer crossing: the midpoint decides for the whole segment.
        if !self
            .outer
            .strictly_in(self.frame.project(start + (end - start) * 0.5))
        {
            return false;
        }
        [0.25, 0.5, 0.75]
            .into_iter()
            .any(|t| !self.in_hole(self.frame.project(start + (end - start) * t)))
    }

    /// Whether a straight section lies in the face's material, decided on
    /// the wires' own lines and circular arcs for the whole section, not at
    /// samples. `None` unless every wire of the face is read exactly
    /// ([`MaterialLoop::exact`]) and the section keeps farther than the arc
    /// band ([`EXACT_ARC_BAND_FACTOR`] linear tolerances) from every edge of
    /// the outer wire, so that it crosses and touches none and lies wholly on
    /// one side of it, as its midpoint read on that wire says.
    ///
    /// Inside the outer wire, holes are read as
    /// [`PlaneMaterial::holds_uncrossed_segment`] reads them (a holed face's
    /// weave splits its whole sections against the holes): `Some(true)` when
    /// one of its probes is decided outside every hole; `Some(false)` when
    /// the section also keeps clear of every hole edge and its midpoint lies
    /// in a hole; `None` otherwise.
    ///
    /// Neither crossings found along the section's line nor the wires' chord
    /// polygons enter it: a line within the parallel test's angle of an edge
    /// crosses it unseen (slope 5e-8 over 2e5 crossed `y = 0` 2e4 from its
    /// start), and a point between a hole's chord and its arc reads as
    /// material (a section 2e-4 inside an r12 bore, #2488 review).
    fn certified_straight_section(&self, start: Point3, end: Point3) -> Option<bool> {
        if !self.every_hole_read {
            return None;
        }
        let (a, b) = (self.frame.project(start), self.frame.project(end));
        if !self.outer.segment_clear_of(a, b)? {
            return None;
        }
        let at = |t: f64| self.frame.project(start + (end - start) * t);
        if !self.outer.exact_side(at(0.5))? {
            return Some(false);
        }
        let in_material = |p| {
            self.holes
                .iter()
                .all(|hole| hole.exact_side(p) == Some(false))
        };
        if [0.25, 0.5, 0.75].into_iter().any(|t| in_material(at(t))) {
            return Some(true);
        }
        for hole in &self.holes {
            if !hole.segment_clear_of(a, b)? {
                return None;
            }
        }
        let mut in_hole = false;
        for hole in &self.holes {
            in_hole |= hole.exact_side(at(0.5))?;
        }
        // Clear of every edge, a section whose midpoint lies inside the
        // outer wire and outside every hole is in material, which the probe
        // at 0.5 has already kept.
        in_hole.then_some(false)
    }
}

/// The least distance from the segment `a..b` to one wire edge, or a lower
/// bound on it within rounding; `0` where they cross or touch. Crossings of
/// two segments are decided by exact orientation predicates.
fn segment_to_loop_edge_distance(
    a: remus_math::vec::Point2,
    b: remus_math::vec::Point2,
    edge: crate::builder::classify_2d::PlanarLoopEdge,
    band: f64,
) -> f64 {
    use crate::builder::classify_2d::{PlanarLoopEdge, distance_to_polygon_boundary};
    use remus_math::predicates::orient2d;
    let point_to_segment = |p, s, e| distance_to_polygon_boundary(p, &[s, e]);
    match edge {
        PlanarLoopEdge::Segment(p, q) => {
            let opposite = |x: f64, y: f64| (x > 0.0 && y < 0.0) || (x < 0.0 && y > 0.0);
            if opposite(orient2d(a, b, p), orient2d(a, b, q))
                && opposite(orient2d(p, q, a), orient2d(p, q, b))
            {
                return 0.0;
            }
            point_to_segment(a, p, q)
                .min(point_to_segment(b, p, q))
                .min(point_to_segment(p, a, b))
                .min(point_to_segment(q, a, b))
        }
        PlanarLoopEdge::Circle { center, radius, .. } => {
            let (g0, g1, closest) = radial_offsets(a, b, center, radius);
            if closest > 0.0 {
                closest
            } else if g0.max(g1) < 0.0 {
                -g0.max(g1)
            } else {
                0.0
            }
        }
        PlanarLoopEdge::Arc {
            center,
            radius,
            start,
            mid,
            end,
        } => {
            // The arc is the part of its circle on `mid`'s side of the chord.
            // Off the arc's angular range, the nearest arc point is an end,
            // so the ends' distances bound every point there; within it, the
            // distance is the radial offset `|q − c| − r`, least at the
            // section's ends, its closest approach to the centre, or where it
            // crosses the circle.
            let on_arc = |q| foot_is_on_arc(q, (center, radius), (start, mid, end), band);
            let d = b - a;
            let len2 = d.length_squared();
            let radial = |t: f64| ((a + d * t - center).length() - radius).abs();
            let mut candidates = vec![0.0, 1.0];
            if len2 > 0.0 {
                let foot = (center - a).dot(d) / len2;
                candidates.push(foot.clamp(0.0, 1.0));
                let h = (a + d * foot - center).length();
                if h <= radius {
                    let half = (radius * radius - h * h).max(0.0).sqrt() / len2.sqrt();
                    candidates.extend(
                        [foot - half, foot + half]
                            .into_iter()
                            .filter(|t| (0.0..=1.0).contains(t)),
                    );
                }
            }
            candidates
                .into_iter()
                .filter(|&t| on_arc(a + d * t))
                .map(radial)
                .fold(
                    point_to_segment(start, a, b).min(point_to_segment(end, a, b)),
                    f64::min,
                )
        }
    }
}

/// Whether the foot of `q` on the circle `(center, radius)` lies on its arc
/// from `start` through `mid` to `end`, or within `band` of the chord that
/// parts the arc from the rest of the circle.
fn foot_is_on_arc(
    q: remus_math::vec::Point2,
    (center, radius): (remus_math::vec::Point2, f64),
    (start, mid, end): (
        remus_math::vec::Point2,
        remus_math::vec::Point2,
        remus_math::vec::Point2,
    ),
    band: f64,
) -> bool {
    let cross = |u: remus_math::vec::Vec2, v: remus_math::vec::Vec2| u.x() * v.y() - u.y() * v.x();
    let chord = end - start;
    let w = q - center;
    let len = w.length();
    if len <= 0.0 {
        return true;
    }
    let foot = center + w * (radius / len);
    let side = cross(chord, foot - start);
    side * cross(chord, mid - start) > 0.0 || side.abs() <= band * chord.length()
}

/// The side of a loop at a point farther than `reach` from every edge, which
/// `side` leaves undecided beside the circle an arc is cut from, past the
/// arc's end, or beside its chord. No edge crosses the disc of that radius
/// about the point, so any point in it that is clear of those speaks for all
/// of it.
fn side_beside(
    side: &dyn Fn(remus_math::vec::Point2, f64, f64) -> Option<bool>,
    p: remus_math::vec::Point2,
    reach: f64,
    slack: f64,
) -> Option<bool> {
    let band = slack.max(0.125 * reach);
    [(1.0, 0.0), (0.0, 1.0), (0.7, 0.7), (0.7, -0.7)]
        .into_iter()
        .flat_map(|(x, y)| [(x, y), (-x, -y)])
        .find_map(|(x, y)| {
            let aside = remus_math::vec::Vec2::new(x, y) * (0.5 * reach);
            side(p + aside, band, band)
        })
}

/// How far `p` lies past the circle of `radius` about `center`, for the
/// numbers as they are stored: the difference of two lengths of 6e6 rounds
/// by 1e-9, and an end 1.01e-7 past such a rim read as within 1e-7 of it.
fn past_circle(p: remus_math::vec::Point2, center: remus_math::vec::Point2, radius: f64) -> f64 {
    use remus_math::fma::FusedMulAdd;
    // Each difference, sum and square with what it rounds away.
    let sum = |a: f64, b: f64| {
        let s = a + b;
        let part = s - a;
        (s, (a - (s - part)) + (b - part))
    };
    let square = |a: f64| (a * a, a.fma(a, -(a * a)));
    let ((x, over_x), (y, over_y)) = (sum(p.x(), -center.x()), sum(p.y(), -center.y()));
    let [(xx, over_xx), (yy, over_yy), (rr, over_rr)] = [x, y, radius].map(square);
    let (whole, over_whole) = sum(xx, yy);
    let (left, over_left) = sum(whole, -rr);
    let rest = 2.0 * (x * over_x + y * over_y) + over_xx + over_yy - over_rr;
    let past = (left + (over_whole + over_left + rest)) / (x.hypot(y) + radius);
    if past.is_finite() {
        past
    } else {
        (p - center).length() - radius
    }
}

/// The distance of `p` from one wire edge. An arc's foot is told from the
/// rest of its circle by how far it lies from the arc's middle, which holds
/// for an arc too short to bulge past the rounding of its coordinates.
fn point_to_loop_edge_distance(
    p: remus_math::vec::Point2,
    edge: crate::builder::classify_2d::PlanarLoopEdge,
) -> f64 {
    use crate::builder::classify_2d::{PlanarLoopEdge, distance_to_polygon_boundary};
    match edge {
        PlanarLoopEdge::Segment(start, end) => distance_to_polygon_boundary(p, &[start, end]),
        PlanarLoopEdge::Circle { center, radius, .. } => past_circle(p, center, radius).abs(),
        PlanarLoopEdge::Arc {
            center,
            radius,
            start,
            mid,
            end,
        } => {
            let from = p - center;
            let length = from.length();
            let half = (start - mid).length().max((end - mid).length());
            if length > 0.0 && (center + from * (radius / length) - mid).length() <= half {
                past_circle(p, center, radius).abs()
            } else {
                (start - p).length().min((end - p).length())
            }
        }
    }
}

/// Where the segment `a..b` meets one wire edge: at most two points, each
/// with the sine of the angle it meets the edge at, with the ends of both
/// counted in, and an arc's ends widened by `band`. The segment is taken to
/// run on past either end as far as moving it sideways by `aside` could move
/// the crossing along it. A segment along a straight edge meets it nowhere.
fn segment_loop_edge_crossings(
    a: remus_math::vec::Point2,
    b: remus_math::vec::Point2,
    edge: crate::builder::classify_2d::PlanarLoopEdge,
    band: f64,
    aside: f64,
) -> [Option<(remus_math::vec::Point2, f64)>; 2] {
    use crate::builder::classify_2d::PlanarLoopEdge;
    use remus_math::predicates::orient2d;
    let d = b - a;
    let length = d.length();
    if length <= 0.0 {
        return [None, None];
    }
    let in_reach = |t: f64, sine: f64| {
        let past = aside / (sine * length);
        t >= -past && t <= 1.0 + past
    };
    let (center, radius, arc) = match edge {
        PlanarLoopEdge::Segment(p, q) => {
            let (from, to) = (orient2d(a, b, p), orient2d(a, b, q));
            if (from > 0.0 && to > 0.0) || (from < 0.0 && to < 0.0) || from.abs() + to.abs() <= 0.0
            {
                return [None, None];
            }
            let e = q - p;
            let sine = (d.x() * e.y() - d.y() * e.x()).abs() / (length * e.length());
            let meet = p + e * (from / (from - to));
            let t = (meet - a).dot(d) / (length * length);
            let touches = [a, b].map(|end| orient2d(p, q, end));
            let crosses =
                !(touches[0] > 0.0 && touches[1] > 0.0 || touches[0] < 0.0 && touches[1] < 0.0);
            return [(crosses || in_reach(t, sine)).then_some((meet, sine)), None];
        }
        PlanarLoopEdge::Circle { center, radius, .. } => (center, radius, None),
        PlanarLoopEdge::Arc {
            center,
            radius,
            start,
            mid,
            end,
        } => (center, radius, Some((start, mid, end))),
    };
    let foot = (center - a).dot(d) / (length * length);
    let height = (a + d * foot - center).length();
    if height > radius {
        return [None, None];
    }
    let half = ((radius - height) * (radius + height)).sqrt();
    let sine = half / radius;
    [-half, half].map(|along| {
        let t = foot + along / length;
        let q = a + d * t;
        (in_reach(t, sine) && arc.is_none_or(|arc| foot_is_on_arc(q, (center, radius), arc, band)))
            .then_some((q, sine))
    })
}

/// The section's radial offsets from a circle, `|q − c| − r`, at its two
/// ends and at its closest approach to the centre.
fn radial_offsets(
    a: remus_math::vec::Point2,
    b: remus_math::vec::Point2,
    center: remus_math::vec::Point2,
    radius: f64,
) -> (f64, f64, f64) {
    let d = b - a;
    let len2 = d.length_squared();
    let t = if len2 > 0.0 {
        ((center - a).dot(d) / len2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let offset = |p: remus_math::vec::Point2| (p - center).length() - radius;
    (offset(a), offset(b), offset(a + d * t))
}

/// Whether a straight section of a plane face lies in its material, certain
/// for the whole section ([`PlaneMaterial::certified_straight_section`]).
fn certified_section_in_plane_face(
    topo: &Topology,
    face: &remus_topology::face::Face,
    start: Point3,
    end: Point3,
    tol: f64,
) -> Option<bool> {
    PlaneMaterial::new(topo, face, tol)?.certified_straight_section(start, end)
}

/// The window borders of a section clipped at `crossings` (and the
/// crossings past its ends, `crossings_ext`): every one clamped to the
/// section, its ends added, sorted and deduplicated.
fn window_borders(crossings: &[f64], crossings_ext: &[f64]) -> Vec<f64> {
    let mut borders: Vec<f64> = crossings
        .iter()
        .chain(crossings_ext.iter())
        .map(|t| t.clamp(0.0, 1.0))
        .chain([0.0, 1.0])
        .collect();
    // hot: 21,846+ calls in one criterion --test + native perf pass.
    remus_math::sort_by_partial_order(&mut borders);
    borders.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
    borders
}

/// How far rounding may have moved `mid`, a midpoint on the section
/// `line_start + t line_dir`, once it is projected into `frame`.
///
/// The midpoint is formed in model coordinates: its rounding there, and in
/// the projection (the offset from the frame's origin and its dot products),
/// can carry it across an edge, so every reading of it widens its bands by
/// that rounding (2³⁵ out, coordinates spaced 7.6e-6 apart round a midpoint
/// 2e-6 inside a rim to 1.8e-6 outside, past the arc band).
fn midpoint_rounding(
    frame: &crate::builder::plane_frame::PlaneFrame,
    line_start: Point3,
    line_dir: remus_math::vec::Vec3,
    mid: Point3,
) -> f64 {
    let norm = |x: f64, y: f64, z: f64| x.abs() + y.abs() + z.abs();
    let from_origin = mid - frame.origin();
    32.0 * f64::EPSILON
        * (norm(line_start.x(), line_start.y(), line_start.z())
            + norm(line_dir.x(), line_dir.y(), line_dir.z())
            + norm(mid.x(), mid.y(), mid.z())
            + norm(from_origin.x(), from_origin.y(), from_origin.z()))
}

/// The side of a plane face's outer wire each window between consecutive
/// `borders` of the section `line_start + t line_dir` lies on, read at its
/// midpoint on the wire's own lines and arcs (`None` for a window that
/// reading leaves undecided). `None` overall when the rounding of a
/// midpoint's model coordinates may be what leaves it undecided: the
/// midpoint would be decided at its computed place, or that rounding passes
/// a sixteenth of the line band, so the midpoint may lie across an edge from
/// the window it stands for (2³⁵ out, an exterior midpoint half a unit in
/// the last place past a straight rim rounds onto it).
fn exact_window_sides(
    m: &PlaneMaterial,
    line_start: Point3,
    line_dir: remus_math::vec::Vec3,
    borders: &[f64],
) -> Option<Vec<Option<bool>>> {
    borders
        .windows(2)
        .map(|w| {
            let mid = line_start + line_dir * f64::midpoint(w[0], w[1]);
            let rounding = midpoint_rounding(&m.frame, line_start, line_dir, mid);
            let mid = m.frame.project(mid);
            let side = m
                .outer
                .exact_side_within(mid, rounding)
                .or_else(|| m.outer.side_beside_one_arc(mid, rounding));
            let decided_unrounded = || {
                m.outer
                    .exact_side(mid)
                    .or_else(|| m.outer.side_beside_one_arc(mid, 0.0))
                    .is_some()
            };
            match side {
                None if 16.0 * rounding > m.outer.line_band || decided_unrounded() => None,
                side => Some(side),
            }
        })
        .collect()
}

fn clip_line_to_face_extent(
    topo: &Topology,
    face_id: FaceId,
    line_start: Point3,
    line_end: Point3,
    tol: f64,
    discard_boundary_retraces: bool,
) -> Option<Vec<(Point3, Point3)>> {
    let face = topo.face(face_id).ok()?;
    let (boundary_segments, boundary_arcs) = wire_boundary(topo, face.outer_wire())?;

    let line_dir = line_end - line_start;
    let line_len = line_dir.length();
    if line_len < tol {
        return None;
    }

    // Only a complete right extrusion has both profile chords at known,
    // constant levels perpendicular to a ruling. On other carriers even a
    // distant chord on the opposite side can have an interior nearest point
    // at an unrelated height (for example on an obliquely capped cylinder).
    #[cfg(not(target_arch = "wasm32"))]
    let level_ruling = matches!(face.surface(), FaceSurface::Nurbs(_))
        && crate::pave_filler::ruled_crossings::whole_right_wall(topo, face_id, tol)
            .is_some_and(|wall| line_dir.cross(wall.axis).length() <= tol.min(1e-12 * line_len));
    #[cfg(target_arch = "wasm32")]
    let level_ruling = false;

    // A section along a ruling of a cylinder or a cone meets a spline rim where
    // the rim crosses the plane through the ruling and the axis. Read by its
    // chord, a hole's rim on the wall of another hole ends the ruling short of
    // it by the chord's sagitta, on no vertex of either.
    let across_ruling = match face.surface() {
        FaceSurface::Cylinder(c) => Some((c.axis(), c.origin(), c.axis())),
        FaceSurface::Cone(c) => {
            let middle = line_start + line_dir * 0.5;
            Some((c.axis(), c.apex(), middle - c.apex()))
        }
        FaceSurface::Plane { .. }
        | FaceSurface::Nurbs(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => None,
    }
    .and_then(|(axis, on_axis, ruling)| {
        let along = line_dir.cross(ruling.normalize().ok()?).length() <= 100.0 * tol;
        let out = line_start + line_dir * 0.5 - on_axis;
        let radial = out - axis * out.dot(axis);
        (along && radial.length() > tol).then_some(radial)
    });

    // Find all intersection parameters (t) of the section line with boundary segments.
    // The section line is: P(t) = line_start + t * line_dir, t in [0, 1].
    let mut crossings: Vec<f64> = Vec::new();
    let mut crossings_ext: Vec<f64> = Vec::new();

    for (seg_idx, (seg_start, seg_end)) in boundary_segments.iter().enumerate() {
        // Set when this segment's TRUE arc geometry was hit within the
        // section's own range; the chord crossing is then a phantom border.
        let mut arc_hit_here = false;
        // For a curved boundary edge, also record the crossing with the TRUE
        // arc geometry. A convex rounded corner bulges OUTWARD past its chord,
        // so the arc crossing extends the section to where it actually exits
        // the face (e.g. a notch corner that straddles a wall's top edge clips
        // to x=±13.236, not the chord's x=±12). The crossings are merged below;
        // the outermost pair is taken, so adding the arc crossing never drops a
        // chord crossing the existing cases rely on — it only reaches farther
        // out when the arc genuinely does. Arcs the line misses contribute
        // nothing (the lip-cut sections that graze a corner chord keep working).
        if let Some((curve, asp, aep, closed, trim, _)) = &boundary_arcs[seg_idx] {
            // A cylinder ruling cuts a transverse ellipse's plane once.
            // When that point is on the ellipse, use only its trimmed arc.
            // Projecting the other arcs' chords can introduce extra heights,
            // even with the historical coordinate-plane projection.
            #[cfg(not(target_arch = "wasm32"))]
            if let (FaceSurface::Cylinder(cyl), EdgeCurve::Ellipse(el), Some((a, b))) =
                (face.surface(), curve, *trim)
                && line_dir.cross(cyl.axis()).length() <= tol.min(1e-12 * line_len)
                && line_dir.dot(el.normal()).abs() > 1e-12 * line_len
                && (el.evaluate(a) - *asp).length() <= tol
                && (el.evaluate(b) - *aep).length() <= tol
            {
                let t = (el.center() - line_start).dot(el.normal()) / line_dir.dot(el.normal());
                let p = line_start + line_dir * t;
                let angle = el.project(p);
                if (el.evaluate(angle) - p).length() <= tol {
                    let inside = (angle - a.min(b)).rem_euclid(std::f64::consts::TAU)
                        <= (a - b).abs()
                        || (p - *asp).length() <= tol
                        || (p - *aep).length() <= tol;
                    if inside && (-1.0..=2.0).contains(&t) {
                        crossings_ext.push(t);
                        if (-1e-9..=1.0 + 1e-9).contains(&t) {
                            crossings.push(t);
                        }
                    }
                    continue;
                }
            }
            // Intersect the arc with the EXTENDED line, not just the segment: a
            // section whose FF-clipped endpoint lies in the sliver between a
            // convex arc and its chord (the slot walls crossing a socket-edge
            // half-disc) has its true arc crossing slightly OUTSIDE the
            // segment; rejecting it leaves only the chord crossings, clipping
            // the section to the chord triangle 0.65 short of the corner. The
            // outermost-pair clamp to [0, 1] below bounds the result to the
            // original segment, so extension can never grow the section.
            let ext_start = line_start - line_dir;
            let ext_end = line_end + line_dir;
            let clip_plane_normal = match face.surface() {
                FaceSurface::Plane { normal, .. } => Some(*normal),
                FaceSurface::Cylinder(_) | FaceSurface::Cone(_) => across_ruling,
                FaceSurface::Nurbs(_) | FaceSurface::Sphere(_) | FaceSurface::Torus(_) => None,
            };
            let arc_hits = arc_segment_crossings(
                curve,
                *asp,
                *aep,
                *closed,
                *trim,
                ext_start,
                ext_end,
                tol,
                clip_plane_normal,
            );
            for (p, _) in arc_hits {
                let t = (p - line_start).dot(line_dir) / (line_len * line_len);
                // The plane through a ruling and the axis meets the wall on
                // its other side too.
                if across_ruling.is_some()
                    && matches!(curve, EdgeCurve::NurbsCurve(_))
                    && (p - (line_start + line_dir * t)).length() > 100.0 * tol
                {
                    continue;
                }
                crossings_ext.push(t);
                // The historical outermost path only ever saw crossings ON the
                // segment; keep its input unchanged.
                if (-1e-9..=1.0 + 1e-9).contains(&t) {
                    crossings.push(t);
                    arc_hit_here = true;
                }
            }
        }
        let seg_dir = *seg_end - *seg_start;
        let seg_len = seg_dir.length();

        // Scaled tolerance for parallel/determinant checks — proportional to
        // both vector magnitudes, consistent with the project tolerance framework.
        let parallel_tol = line_len * seg_len * tol;

        // For two coplanar 3D line segments, project to the dominant 2D plane.
        let normal = line_dir.cross(seg_dir);
        let ax = normal.x().abs();
        let ay = normal.y().abs();
        let az = normal.z().abs();

        // If lines are parallel (cross product near zero), skip
        if ax < parallel_tol && ay < parallel_tol && az < parallel_tol {
            continue;
        }

        let d = *seg_start - line_start;

        // A right wall's ruling can miss the profile chord by its sagitta.
        // Read that level at the common perpendicular, independent of the
        // coordinate projection. Keep the normal path for all other chords.
        let normal_len2 = normal.length_squared();
        let (t, s) = if level_ruling
            && boundary_arcs[seg_idx].is_some()
            && d.dot(normal).abs() > tol * normal_len2.sqrt()
        {
            (
                d.cross(seg_dir).dot(normal) / normal_len2,
                d.cross(line_dir).dot(normal) / normal_len2,
            )
        } else if az >= ax && az >= ay {
            let det = line_dir.x() * seg_dir.y() - line_dir.y() * seg_dir.x();
            if det.abs() < parallel_tol {
                continue;
            }
            let t = (d.x() * seg_dir.y() - d.y() * seg_dir.x()) / det;
            let s = (d.x() * line_dir.y() - d.y() * line_dir.x()) / det;
            (t, s)
        } else if ay >= ax {
            let det = line_dir.x() * seg_dir.z() - line_dir.z() * seg_dir.x();
            if det.abs() < parallel_tol {
                continue;
            }
            let t = (d.x() * seg_dir.z() - d.z() * seg_dir.x()) / det;
            let s = (d.x() * line_dir.z() - d.z() * line_dir.x()) / det;
            (t, s)
        } else {
            let det = line_dir.y() * seg_dir.z() - line_dir.z() * seg_dir.y();
            if det.abs() < parallel_tol {
                continue;
            }
            let t = (d.y() * seg_dir.z() - d.z() * seg_dir.y()) / det;
            let s = (d.y() * line_dir.z() - d.z() * line_dir.y()) / det;
            (t, s)
        };

        // Boundary segment parameter must be within [0, 1] (with tolerance).
        // When this segment's TRUE arc geometry was hit, its chord crossing is
        // a phantom border: the chord is not the boundary, and keeping it
        // splits the section at an interior point the splitter cannot anchor
        // (the coaxial wedge's section arrived pre-split at the old chord
        // crossing even after its endpoints reached the true arcs). The chord
        // stays only as the conservative fallback when the arc was missed.
        let s_tol = tol / seg_dir.length().max(tol);
        if s >= -s_tol && s <= 1.0 + s_tol && !arc_hit_here {
            crossings.push(t);
        }
    }

    // A single boundary crossing is legitimate when a section ENDPOINT lies
    // INSIDE the face: the material window runs from that crossing to the
    // interior endpoint, not between two crossings. A box corner biting a
    // cylinder cap disc is the canonical case — each of the two chords runs
    // from the interior corner vertex out to the rim, crossing the boundary
    // circle exactly once. The midpoint-classification path below admits the
    // section endpoints (t=0/t=1) as interval borders and keeps only the
    // truly-inside window, so one crossing suffices there. The non-plane /
    // holed fallback still selects an outermost crossing PAIR, so it keeps
    // requiring two.
    let t_eps = tol / line_len;
    // The section's LINE may cross the outer wire's chords far beyond the
    // section's own ends: a chord crossing is kept wherever along the line it
    // falls. When every crossing lies at or beyond ONE end, the crossings
    // bound nothing: a 1 × 1 square on an annular cap at 45°, whose sides'
    // lines cross the chords of the cap's four quarter arcs only behind the
    // square (#2452), clamped to an empty window and was dropped, and the cut
    // came back with the cap whole under a separate patch over its opening.
    // Nor do they show that the section crosses nothing (a crossing the
    // parallel test skips is missing from them), so such a section is kept
    // only where the face's own lines and arcs certify it whole.
    let one_sided =
        crossings.iter().all(|&t| t <= t_eps) || crossings.iter().all(|&t| t >= 1.0 - t_eps);
    // A holed plane face admits a single crossing too when it lies inside the
    // section: the window is then read against the outer wire alone (below),
    // so the section reaches the hole weave whole relative to the holes, as
    // an uncrossed section does (`PlaneMaterial::holds_uncrossed_segment`).
    // A box corner standing on an annular cap (a clamp ear fused flush with
    // a bored ring) runs its bottom edges from the corner out across the rim
    // once. A crossing at or beyond an end bounds nothing and keeps the
    // certified reading below.
    // On a holed face the windows are read on the outer wire's own lines
    // and arcs (below); a window whose midpoint only the rounding of its
    // model coordinates leaves undecided declines that reading, and the
    // section is handled as before single crossings were admitted on holed
    // faces.
    let holed_single = crossings.len() == 1
        && matches!(face.surface(), FaceSurface::Plane { .. })
        && !face.inner_wires().is_empty()
        && !one_sided;
    let exact_outer = if holed_single {
        PlaneMaterial::new(topo, face, tol).filter(|m| m.outer.exact.is_some())
    } else {
        None
    };
    let exact_sides = exact_outer.as_ref().map(|m| {
        exact_window_sides(
            m,
            line_start,
            line_dir,
            &window_borders(&crossings, &crossings_ext),
        )
    });
    let single_crossing_ok = crossings.len() == 1
        && matches!(face.surface(), FaceSurface::Plane { .. })
        && (face.inner_wires().is_empty() || (!one_sided && !matches!(exact_sides, Some(None))));
    if crossings.len() < 2 && !single_crossing_ok {
        // A curved face's section that crosses the boundary at most at its
        // own endpoints can still lie in the face — see
        // `segment_between_boundary_arcs`. It is then a complete in-face
        // interval on its own.
        let only_endpoint_crossings = crossings
            .iter()
            .all(|t| t.abs() <= t_eps || (t - 1.0).abs() <= t_eps);
        let ruling = match face.surface() {
            FaceSurface::Cylinder(cylinder) => Some(cylinder.axis()),
            FaceSurface::Cone(cone) => Some(line_start + line_dir * 0.5 - cone.apex()),
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => None,
        };
        if only_endpoint_crossings
            && !matches!(face.surface(), FaceSurface::Plane { .. })
            && segment_between_boundary_arcs(&boundary_arcs, line_start, line_end, tol, ruling)
        {
            return Some(vec![(line_start, line_end)]);
        }
        // A plane face's section that never crosses its outer wire lies
        // wholly inside or wholly outside it: a coplanar cap's outline (a
        // prism standing on a disc, gear teeth against a collar's annular
        // cap) runs inside the face and must split it.
        // The chord polygons only decide where the section's own lines and
        // arcs do not: a section 2e-4 inside a bore, between two of its
        // chord samples, read as material (#2488 review).
        if only_endpoint_crossings
            && PlaneMaterial::new(topo, face, tol).is_some_and(|material| {
                material.holds_uncrossed_segment(line_start, line_end)
                    && material.certified_straight_section(line_start, line_end) != Some(false)
            })
        {
            return Some(vec![(line_start, line_end)]);
        }
        // So does one whose only crossing lies beyond one of its ends, where
        // the whole section is certified in the material (see
        // `PlaneMaterial::certified_straight_section`): a crossing behind or
        // ahead of it does not show that it crosses nothing.
        if one_sided
            && certified_section_in_plane_face(topo, face, line_start, line_end, tol) == Some(true)
        {
            return Some(vec![(line_start, line_end)]);
        }
        return None;
    }

    // hot: 16,384+ calls in one criterion --test + native perf pass.
    remus_math::sort_by_partial_order(&mut crossings);
    // Opt-in probe: only emits with BK_CLIP set (see module docs).
    if std::env::var("BK_CLIP").is_ok() {
        log::debug!(
            "CLIP face={face_id:?} line=({:.3},{:.3},{:.3})->({:.3},{:.3},{:.3}) crossings={crossings:?} ext={crossings_ext:?}",
            line_start.x(),
            line_start.y(),
            line_start.z(),
            line_end.x(),
            line_end.y(),
            line_end.z()
        );
    }

    // Select the in-face interval by MIDPOINT CLASSIFICATION rather than the
    // outermost crossing pair. Outermost-pair is only right when every arc
    // bulges OUTWARD (a convex rounded corner extending the face past its
    // chord). A boundary arc that bulges INWARD — a socket-bite circle carving
    // the face, as on the plate-edge junction web between two socket corners —
    // makes the chord crossings OVERSHOOT the true material: the delivered
    // section then extends into the bite (air on this face), the splitter
    // weaves a wrong region, and the cut falls to a mesh fallback (the
    // snap-slot hole cuts). Classify each candidate sub-interval's midpoint
    // against the arc-true boundary polygon and keep EVERY interval that is
    // actually inside the face (a section can cross the face in multiple
    // material windows).
    let plane_frame = match face.surface() {
        FaceSurface::Plane { normal, .. } => {
            let pts: Vec<Point3> = boundary_segments.iter().map(|&(s, _)| s).collect();
            Some(crate::builder::plane_frame::PlaneFrame::from_plane_face(
                *normal, &pts,
            ))
        }
        FaceSurface::Nurbs(_)
        | FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => None,
    };
    let poly: Option<Vec<remus_math::vec::Point2>> = plane_frame
        .as_ref()
        .map(|frame| wire_arc_polygon(&boundary_segments, &boundary_arcs, frame));

    // Midpoint classification only steers hole-free faces: a holed face's
    // sections are the hole weave's input, and that machinery (promotion,
    // coincidence splitting, re-trace discriminants) is calibrated on WHOLE
    // sections — pre-splitting them here breaks its bookkeeping (the groove
    // chain regressed). Hole-free faces have no weave; their concave bites
    // live on the OUTER wire where the outermost-pair heuristic overshoots.
    // The one exception is a single outer crossing (see `single_crossing_ok`):
    // there is no outermost pair, and the outer wire alone decides which side
    // of the crossing is in the face; holes are not read, so nothing is
    // pre-split against them.
    // On a holed face the single-crossing window is read on the outer wire's
    // own lines and arcs where every edge is one: the chord polygon lies
    // inside a convex rim by its sagitta (0.0104 on a closed radius-19.5 rim
    // of 96 chords), so a window ending at the rim from a point between the
    // rim and a chord would read as outside and the section be dropped. A
    // midpoint the exact reading leaves undecided lies within its band of
    // the outline. Where only one arc of the outline lies beside it, the
    // midpoint takes the side of that arc's circle it lies on
    // (`side_beside_one_arc`): a section dipping 5e-7 into a notch's circle
    // runs in the notch there. Otherwise, where the one crossing is a true
    // crossing of an arc of the
    // outline (no tangency, no vertex), the windows either side of it lie on
    // opposite sides of the outline, so an undecided window takes the side
    // opposite its decided neighbour (a section from 1e-6 inside an r 19.5
    // rim out to r 20 keeps its piece inside; one from r 19.495 to 1e-6 past
    // the rim drops its piece outside). Otherwise, and with no decided
    // neighbour, it counts as in the face, as a boundary-coincident midpoint
    // does on the polygon below (a section touching a notch's circle keeps
    // the short window beside the touch).
    let t_intervals: Vec<(f64, f64)> = if (face.inner_wires().is_empty() || single_crossing_ok)
        && let (Some(frame), Some(poly)) = (plane_frame.as_ref(), poly.as_ref())
    {
        // Every in-face sub-interval, not just one: a section can cross the
        // face in MULTIPLE material windows (the slot's z=-1.2 closer runs
        // across the socket bite, leaving material on both sides), and every
        // window is a real section piece the splitter chain needs.
        let borders = window_borders(&crossings, &crossings_ext);
        if let (Some(m), Some(Some(sides))) = (exact_outer.as_ref(), exact_sides.as_ref()) {
            // With one crossing, an undecided window takes the side opposite
            // its decided neighbour only where the line truly crosses an arc
            // of the outline there: at a tangency or a vertex both may lie in
            // the face.
            let crossed = borders.len() == 3 && {
                let at = |t: f64| m.frame.project(line_start + line_dir * t);
                m.outer.crossed_on_one_arc(at(borders[1]), at(0.0), at(1.0))
            };
            borders
                .windows(2)
                .enumerate()
                .filter_map(|(i, w)| {
                    let inside = sides[i].unwrap_or(match sides.as_slice() {
                        [None, Some(other)] | [Some(other), None] if crossed => !*other,
                        _ => true,
                    });
                    inside.then_some((w[0], w[1]))
                })
                .collect()
        } else {
            // The polygon lies inside a convex rim by its sagitta, so a
            // window between a chord and its arc reads as outside it: a
            // plane within 3.2e-3 of a radius-6 rim left the caps whole, and
            // the slice it cuts off was refused for want of them. Such a
            // window is read on the wire's own lines and arcs, whole; an
            // outline of straight edges is its polygon and has none.
            let has_arc = boundary_arcs.iter().any(Option::is_some);
            let outline = std::cell::OnceCell::new();
            let beyond_a_chord = |w: &[f64], mid: Point3| {
                let at = |t: f64| frame.project(line_start + line_dir * t);
                has_arc
                    && outline
                        .get_or_init(|| {
                            MaterialLoop::new((&boundary_segments, &boundary_arcs), frame, tol)
                        })
                        .holds_window(
                            at(w[0]),
                            at(w[1]),
                            midpoint_rounding(frame, line_start, line_dir, mid),
                        )
            };
            borders
                .windows(2)
                .filter_map(|w| {
                    let mid = line_start + line_dir * f64::midpoint(w[0], w[1]);
                    let mid_uv = frame.project(mid);
                    // Boundary-coincident midpoints count as in-face: a section
                    // that re-traces a boundary edge (the load-bearing
                    // whole-edge duplicate of the shelled-cup lip fuses) has
                    // every midpoint ON the polygon, where the even-odd test
                    // is unreliable.
                    let inside = crate::builder::classify_2d::point_in_polygon_2d(mid_uv, poly)
                        || crate::builder::classify_2d::distance_to_polygon_boundary(mid_uv, poly)
                            <= crate::builder::classify_2d::boundary_eps(poly)
                        || beyond_a_chord(w, mid);
                    inside.then_some((w[0], w[1]))
                })
                .collect()
        }
    } else if one_sided
        && certified_section_in_plane_face(topo, face, line_start, line_end, tol) == Some(true)
    {
        // Crossings all on one side clamp the outermost pair below to an
        // empty window; a holed plane face whose section is certified in its
        // material takes it whole, as with no crossing at all.
        vec![(0.0, 1.0)]
    } else {
        // Non-plane fallback: the historical outermost pair.
        vec![(
            crossings[0].clamp(0.0, 1.0),
            crossings[crossings.len() - 1].clamp(0.0, 1.0),
        )]
    };

    let t_tol = tol / line_len;
    let mut out: Vec<(Point3, Point3)> = Vec::new();
    'interval: for (t0, t1) in t_intervals {
        if (t1 - t0).abs() < t_tol {
            continue;
        }
        let clipped_start = line_start + line_dir * t0;
        let clipped_end = line_start + line_dir * t1;
        // Discard pieces that lie entirely ON a single face boundary edge
        // (an adjacent coplanar face's FF section coinciding with a boundary
        // edge contributes no split).
        for (seg_start, seg_end) in &boundary_segments {
            let start_dist = point_to_segment_dist_3d(clipped_start, *seg_start, *seg_end);
            let end_dist = point_to_segment_dist_3d(clipped_end, *seg_start, *seg_end);
            if discard_boundary_retraces && start_dist < tol && end_dist < tol {
                continue 'interval;
            }
        }
        out.push((clipped_start, clipped_end));
    }
    if out.is_empty() { None } else { Some(out) }
}

/// Split a plane face's CURVED sections where they touch the face's own
/// boundary at an interior point (B53).
///
/// Degeneracy: a section arc TANGENT to a boundary line of the face. The
/// finding-17 coplanar-cap cut puts the cone's top rim in the box's top plane
/// tangent to the box's `y = dy` edge; the box-top × cone-lateral section is
/// that rim, clipped to the face, and it only touches the edge at the tangency
/// (it neither ends nor crosses there). EE already paves the tangency on the
/// edge and on the rim, but the section keeps running through it, so the
/// splitter sees one region pinched at a point that is no vertex of its
/// arrangement and emits both lobes as a single figure-eight face.
///
/// Only pave junctions of the face's boundary edges (the interior image
/// vertices the pave machinery minted) are split points: they are exactly the
/// places an operand edge meets this face's boundary. Line sections are left
/// to their calibrated boundary clip, and CLOSED curved sections (a full
/// circle touching the outline, e.g. a cylinder inscribed in a box wall) to
/// the closed-loop machinery that already treats them as holes.
fn split_plane_curved_sections_at_boundary_junctions(
    topo: &Topology,
    face_id: FaceId,
    sections: Vec<crate::builder::split_types::SectionEdge>,
    edge_images: &DetHashMap<EdgeId, Vec<EdgeId>>,
    tol: f64,
) -> Vec<crate::builder::split_types::SectionEdge> {
    let splittable = |s: &crate::builder::split_types::SectionEdge| {
        !matches!(s.curve_3d, EdgeCurve::Line) && (s.end - s.start).length() > tol
    };
    if !sections.iter().any(splittable) {
        return sections;
    }
    let junctions = face_boundary_image_junctions(topo, face_id, edge_images);
    if junctions.is_empty() {
        return sections;
    }
    let empty = remus_math::det_hash::DetHashMap::default();
    let mut out = Vec::with_capacity(sections.len());
    for s in sections {
        if splittable(&s) {
            // A junction within the weld band of the section's own endpoint
            // is that endpoint, reached twice: a grazing contact solved to
            // sqrt-of-residual accuracy (the tangent-boss rim ends at the
            // exact tangency while EF paved the wall edge 1.6e-6 away).
            // Splitting there would mint a micro-edge, not a junction.
            let weld = tol * 100.0;
            let interior: Vec<Point3> = junctions
                .iter()
                .copied()
                .filter(|p| (*p - s.start).length() > weld && (*p - s.end).length() > weld)
                .collect();
            out.extend(presplit_sections_at_registry(
                std::slice::from_ref(&s),
                &empty,
                &interior,
                tol,
            ));
        } else {
            out.push(s);
        }
    }
    out
}

/// Interior pave junctions of a face's boundary edges: every vertex shared by
/// two consecutive images of one split boundary edge.
fn face_boundary_image_junctions(
    topo: &Topology,
    face_id: FaceId,
    edge_images: &DetHashMap<EdgeId, Vec<EdgeId>>,
) -> Vec<Point3> {
    let Ok(face) = topo.face(face_id) else {
        return Vec::new();
    };
    let mut out = Vec::new();
    for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        let Ok(wire) = topo.wire(wid) else {
            continue;
        };
        for oe in wire.edges() {
            let Some(imgs) = edge_images.get(&oe.edge()) else {
                continue;
            };
            for pair in imgs.windows(2) {
                let (Ok(e0), Ok(e1)) = (topo.edge(pair[0]), topo.edge(pair[1])) else {
                    continue;
                };
                for vid in [e0.start(), e0.end()] {
                    if (vid == e1.start() || vid == e1.end())
                        && let Ok(v) = topo.vertex(vid)
                    {
                        out.push(v.point());
                    }
                }
            }
        }
    }
    out
}

/// Positions of every vertex on a face's outer and inner wires (empty when
/// the face or a wire cannot be resolved).
fn face_wire_vertex_positions(topo: &Topology, face_id: FaceId) -> Vec<Point3> {
    let Ok(face) = topo.face(face_id) else {
        return Vec::new();
    };
    let mut out = Vec::new();
    for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        let Ok(wire) = topo.wire(wid) else {
            continue;
        };
        for oe in wire.edges() {
            let Ok(edge) = topo.edge(oe.edge()) else {
                continue;
            };
            for vid in [edge.start(), edge.end()] {
                if let Ok(v) = topo.vertex(vid) {
                    out.push(v.point());
                }
            }
        }
    }
    out
}

/// Distance from a 3D point to a line segment.
fn point_to_segment_dist_3d(pt: Point3, a: Point3, b: Point3) -> f64 {
    let ab = b - a;
    let len_sq = ab.dot(ab);
    if len_sq < 1e-30 {
        return (pt - a).length();
    }
    let t = ((pt - a).dot(ab) / len_sq).clamp(0.0, 1.0);
    let proj = a + ab * t;
    (pt - proj).length()
}

/// Angular u-extent of a face's outer wire on a u-periodic surface,
/// measured as the period minus the largest angular gap between boundary
/// samples (robust against the 2pi wrap).
fn face_u_span(topo: &Topology, face: &remus_topology::face::Face) -> Option<f64> {
    const TAU: f64 = std::f64::consts::TAU;
    let surface = face.surface();
    let wire = topo.wire(face.outer_wire()).ok()?;
    let mut us: Vec<f64> = Vec::new();
    for oe in wire.edges() {
        let edge = topo.edge(oe.edge()).ok()?;
        let sp = topo.vertex(edge.start()).ok()?.point();
        let ep = topo.vertex(edge.end()).ok()?.point();
        let domain = edge.strict_domain().ok()?;
        for i in 0..=8 {
            #[allow(clippy::cast_precision_loss)]
            let t = f64::from(i) / 8.0;
            let p = super::pcurve_compute::evaluate_edge_at_t(edge.curve(), sp, ep, domain, t);
            if let Some((u, _)) = surface.project_point(p) {
                us.push(u.rem_euclid(TAU));
            }
        }
    }
    if us.len() < 2 {
        return None;
    }
    // hot: ~16k n*log2(n) work in one criterion --test + native perf pass.
    remus_math::sort_by_partial_order(&mut us);
    let mut max_gap = TAU - (us[us.len() - 1] - us[0]);
    for w in us.windows(2) {
        max_gap = max_gap.max(w[1] - w[0]);
    }
    Some(TAU - max_gap)
}

/// Build `SurfaceInfo` for a face (periodicity flags).
fn build_surface_info(topo: &Topology, face_id: FaceId) -> Option<SurfaceInfo> {
    let face = topo.face(face_id).ok()?;
    // A partial angular band (e.g. a quarter-cylinder corner of an extruded
    // rounded rectangle) must not be treated as u-periodic: the periodic
    // wire-builder normalizes u into [0, 2pi) and rejects "seam-crossing"
    // loop closures, both of which corrupt loops on faces that merely touch
    // u = 2pi without wrapping.
    // Only quarter-or-less bands are demoted: half-cylinder faces (common
    // after a box cut) still rely on the periodic seam machinery for their
    // own splits, and the wrap-corner unwrap in `split_face_2d` handles
    // sub-half bands without it.
    let u_wraps = || face_u_span(topo, face).is_none_or(|span| span > std::f64::consts::PI + 0.05);
    match face.surface() {
        FaceSurface::Plane { .. } => None,
        FaceSurface::Cylinder(_) => Some(SurfaceInfo::Parametric {
            u_periodic: u_wraps(),
            v_periodic: false,
        }),
        FaceSurface::Cone(_) => Some(SurfaceInfo::Parametric {
            u_periodic: u_wraps(),
            v_periodic: false,
        }),
        FaceSurface::Sphere(_) => Some(SurfaceInfo::Parametric {
            u_periodic: true,
            v_periodic: false,
        }),
        FaceSurface::Torus(_) => Some(SurfaceInfo::Parametric {
            u_periodic: true,
            v_periodic: true,
        }),
        FaceSurface::Nurbs(_) => Some(SurfaceInfo::Parametric {
            u_periodic: false,
            v_periodic: false,
        }),
    }
}

/// Compute quantized position pair for CommonBlock edge lookup.
///
/// When the edge has a `pave_block_id`, uses the PaveBlock's resolved vertex
/// positions (authoritative, from PaveFiller). Otherwise falls back to the
/// edge's `start_3d`/`end_3d` (UV→3D converted, may have floating-point noise).
///
/// Returns `None` if the PaveBlock or vertex lookup fails.
#[allow(dead_code)] // Used by rebuild_face_with_cb_edges; disabled for split sub-faces
fn cb_quantize_pair(
    topo: &Topology,
    arena: &crate::ds::GfaArena,
    edge: &super::split_types::OrientedPCurveEdge,
    scale: f64,
) -> Option<CbEdgeKey> {
    let qpt = |p: Point3| -> (i64, i64, i64) {
        (
            (p.x() * scale).round() as i64,
            (p.y() * scale).round() as i64,
            (p.z() * scale).round() as i64,
        )
    };

    // Prefer PaveBlock vertex positions when available.
    // pave_block_id is the raw arena index of the PaveBlock.
    let (sp, ep) = if let Some(pb_idx) = edge.pave_block_id {
        let pb_id = arena.pave_blocks.id_from_index(pb_idx);
        let pb = pb_id.and_then(|id| arena.pave_blocks.get(id));
        if let Some(pb) = pb {
            let sv = arena.resolve_vertex(pb.start.vertex);
            let ev = arena.resolve_vertex(pb.end.vertex);
            let sp = topo.vertex(sv).ok()?.point();
            let ep = topo.vertex(ev).ok()?.point();
            (sp, ep)
        } else {
            (edge.start_3d, edge.end_3d)
        }
    } else {
        (edge.start_3d, edge.end_3d)
    };

    let qs = qpt(sp);
    let qe = qpt(ep);
    Some(if qs <= qe { (qs, qe) } else { (qe, qs) })
}

/// Build a topology `Face` from a `SplitSubFace`.
///
/// Creates vertices at each 3D endpoint (deduplicating by position),
/// edges between consecutive vertices, a wire from the edges, and
/// a face with the split's surface.
/// Resolve vertices for a wire edge, using PaveBlock identity when available.
///
/// For section edges (with `pave_block_id`): looks up the PaveBlock's
/// start/end vertices from the arena. These are the authoritative vertices
/// created by the PaveFiller, ensuring consistent vertex identity across faces.
///
/// For boundary edges (without `pave_block_id`): falls back to position-based
/// cache lookup, creating new vertices only when none exists at the position.
/// Resolve a quantized vertex key against the layered vertex pools without
/// copying the shared pools into a per-sub-face map.
///
/// Lookup order reproduces the former seeded-cache semantics exactly: a vertex
/// already created during THIS sub-face (`local`) wins, then the VV-merged
/// `seed`, then the rank `pool`; only a genuine miss runs `fallback` (which
/// creates or registry-resolves the vertex) and records it in `local`. Cloning
/// `seed` and copying `pool` into a fresh map for every sub-face was O(pool)
/// per call — quadratic on faces that end up with many inner wires (holes).
fn layered_vertex(
    local: &mut BTreeMap<(i64, i64, i64), remus_topology::vertex::VertexId>,
    seed: &BTreeMap<(i64, i64, i64), remus_topology::vertex::VertexId>,
    pool: Option<&BTreeMap<(i64, i64, i64), remus_topology::vertex::VertexId>>,
    key: (i64, i64, i64),
    fallback: impl FnOnce() -> remus_topology::vertex::VertexId,
) -> remus_topology::vertex::VertexId {
    if let Some(&v) = local.get(&key) {
        return v;
    }
    if let Some(&v) = seed.get(&key) {
        return v;
    }
    if let Some(&v) = pool.and_then(|p| p.get(&key)) {
        return v;
    }
    let v = fallback();
    crate::perf::bump_local_vertex_insert();
    local.insert(key, v);
    v
}

#[allow(clippy::too_many_arguments)]
fn resolve_edge_vertices(
    topo: &mut Topology,
    local: &mut BTreeMap<(i64, i64, i64), remus_topology::vertex::VertexId>,
    seed: &BTreeMap<(i64, i64, i64), remus_topology::vertex::VertexId>,
    pool: Option<&BTreeMap<(i64, i64, i64), remus_topology::vertex::VertexId>>,
    pb_registry: &mut BTreeMap<(i64, i64, i64), remus_topology::vertex::VertexId>,
    edge: &super::split_types::OrientedPCurveEdge,
    arena: &crate::ds::GfaArena,
    quantize: &dyn Fn(Point3) -> (i64, i64, i64),
    tol: Tolerance,
) -> (
    remus_topology::vertex::VertexId,
    remus_topology::vertex::VertexId,
) {
    // Try PaveBlock-based vertex lookup for SHARED section edges only.
    // Only use split-edge vertices when the PB belongs to a CommonBlock
    // (shared across input solids). Non-CB section edges are local to
    // one solid and don't need vertex identity sharing.
    if let Some(pb_idx) = edge.pave_block_id {
        let pb_id = arena.pave_blocks.id_from_index(pb_idx);
        let is_cb = pb_id.is_some_and(|id| arena.pb_to_cb.contains_key(&id));
        let pb = pb_id.and_then(|id| arena.pave_blocks.get(id));
        if let Some(pb) = pb
            && let (true, Some(split_edge)) = (is_cb, pb.split_edge)
        {
            // Use the split edge's actual vertices — these are the topology
            // entities created by MakeSplitEdges and shared via CommonBlocks.
            if let Ok(se) = topo.edge(split_edge) {
                let se_start = se.start();
                let se_end = se.end();

                // Verify position match (section edges can be forward or reversed)
                let start_pos = topo
                    .vertex(se_start)
                    .ok()
                    .map(remus_topology::vertex::Vertex::point);
                let end_pos = topo
                    .vertex(se_end)
                    .ok()
                    .map(remus_topology::vertex::Vertex::point);

                if let (Some(sp), Some(ep)) = (start_pos, end_pos) {
                    let fwd_match = (sp - edge.start_3d).length() < tol.linear
                        && (ep - edge.end_3d).length() < tol.linear;
                    let rev_match = (sp - edge.end_3d).length() < tol.linear
                        && (ep - edge.start_3d).length() < tol.linear;

                    if fwd_match {
                        let qs = quantize(edge.start_3d);
                        let qe = quantize(edge.end_3d);
                        // Use fresh vertex from cache/registry if available
                        // (from rank pool or CB pre-pass). Fall back to
                        // the split_edge's actual vertex only if no fresh
                        // vertex exists. This prevents topology connections
                        // between the GFA result and the PaveFiller's
                        // intermediate split edges.
                        let vs = layered_vertex(local, seed, pool, qs, || {
                            *pb_registry.entry(qs).or_insert(se_start)
                        });
                        let ve = layered_vertex(local, seed, pool, qe, || {
                            *pb_registry.entry(qe).or_insert(se_end)
                        });
                        return (vs, ve);
                    }
                    if rev_match {
                        let qs = quantize(edge.start_3d);
                        let qe = quantize(edge.end_3d);
                        let vs = layered_vertex(local, seed, pool, qs, || {
                            *pb_registry.entry(qs).or_insert(se_end)
                        });
                        let ve = layered_vertex(local, seed, pool, qe, || {
                            *pb_registry.entry(qe).or_insert(se_start)
                        });
                        return (vs, ve);
                    }
                }
            }
        }
    }

    // Fallback: position-based cache lookup.
    // Consult the PB registry first — if another face's PaveBlock
    // vertex was registered at this position, reuse it to ensure
    // cross-face vertex sharing.
    let start_vid = {
        let key = quantize(edge.start_3d);
        layered_vertex(local, seed, pool, key, || {
            pb_registry
                .get(&key)
                .copied()
                .unwrap_or_else(|| topo.add_vertex(Vertex::new(edge.start_3d, tol.linear)))
        })
    };
    let end_vid = {
        let key = quantize(edge.end_3d);
        layered_vertex(local, seed, pool, key, || {
            pb_registry
                .get(&key)
                .copied()
                .unwrap_or_else(|| topo.add_vertex(Vertex::new(edge.end_3d, tol.linear)))
        })
    };
    (start_vid, end_vid)
}

#[allow(
    clippy::too_many_lines,
    clippy::type_complexity,
    clippy::too_many_arguments
)]
fn build_topology_face(
    lineage: &mut super::split_types::EdgeLineageLog,
    topo: &mut Topology,
    split: &super::split_types::SplitSubFace,
    tol: Tolerance,
    max_entity_tolerance: f64,
    _parent_face_id: FaceId,
    _shared_edge_cache: &mut DetHashMap<(usize, usize), remus_topology::edge::EdgeId>,
    _cb_qpair_edges: &DetHashMap<CbEdgeKey, remus_topology::edge::EdgeId>,
    vv_vertex_seed: &BTreeMap<(i64, i64, i64), remus_topology::vertex::VertexId>,
    rank_pool: Option<&BTreeMap<(i64, i64, i64), remus_topology::vertex::VertexId>>,
    pb_vertex_registry: &mut BTreeMap<(i64, i64, i64), remus_topology::vertex::VertexId>,
    arena: &crate::ds::GfaArena,
) -> Result<Option<FaceId>, AlgoError> {
    if split.outer_wire.is_empty() {
        return Ok(None);
    }

    // Refuse every missing, invalid, or geometrically inconsistent carried
    // range before this sub-face allocates any topology. The later per-edge
    // check is deterministic for the same transient edge, so neither an outer
    // boundary nor a later hole can strand an earlier allocation.
    for edge in split
        .outer_wire
        .iter()
        .chain(split.inner_wires.iter().flatten())
    {
        let source_tolerance = carried_edge_tolerance(topo, edge, tol.linear)?;
        preflight_wire_edge(edge, (tol.linear * 100.0).max(source_tolerance))?;
    }

    // Step 1: Create/find vertices for each unique 3D endpoint.
    // Existing vertices are resolved by reference from the VV-merged seed and
    // this rank's fresh-vertex pool (see `layered_vertex`); only vertices
    // created during THIS sub-face land in `local_vertices`. Seeding a fresh
    // per-sub-face map from those shared pools was O(pool) × O(sub-faces) —
    // quadratic on a face that ends up with many inner wires (holes).
    let mut local_vertices: BTreeMap<(i64, i64, i64), remus_topology::vertex::VertexId> =
        BTreeMap::new();

    let quantize = |p: Point3| -> (i64, i64, i64) {
        (
            (p.x() * VERTEX_DEDUP_SCALE).round() as i64,
            (p.y() * VERTEX_DEDUP_SCALE).round() as i64,
            (p.z() * VERTEX_DEDUP_SCALE).round() as i64,
        )
    };

    // Step 2: Create edges and oriented edges for the outer wire.
    let mut oriented_edges = Vec::with_capacity(split.outer_wire.len());

    for pcurve_edge in &split.outer_wire {
        // Vertex resolution priority:
        // 1. PaveBlock vertex identity (section edges from FF intersection)
        // 2. Position-based cache (boundary edges, degenerate edges)
        let (start_vid, end_vid) = resolve_edge_vertices(
            topo,
            &mut local_vertices,
            vv_vertex_seed,
            rank_pool,
            pb_vertex_registry,
            pcurve_edge,
            arena,
            &quantize,
            tol,
        );

        // Edge sharing priority:
        // 0. CommonBlock position match — ONLY for edges with pave_block_id
        //    (section edges from FF intersection). Boundary edges must NOT
        //    use CB lookup because the global cb_qpair_edges map can match
        //    CB edges from unrelated face pairs at the same position
        //    (e.g., edge (1,0,0)→(1,0,1) exists on y=0, y=1, z=0, z=1 planes).
        // 1. pave_block_id cache (cross-face, from FF intersection)
        // 2. source_edge_idx cache (within-face, from forward+reverse loops)
        // 3. New edge (no sharing)
        // Edge sharing for split sub-faces uses pave_block_id cache (cross-face
        // sharing from FF intersection) and source_edge_idx cache (within-face
        // sharing from forward+reverse loops). The global cb_qpair_edges map is
        // NOT used here because it can match CB edges from unrelated face pairs
        // at the same position (e.g., edge at (1,0,0)→(1,0,1) exists on y=0,
        // z=0, and x=1 planes). cb_qpair_edges is only used by
        // rebuild_face_with_cb_edges for unsplit faces.
        // Each sub-face creates its OWN edges with its own per-call vertices.
        // No edge sharing between sub-faces — different sub-faces have
        // different per-call vertex caches, so shared edges would have wrong
        // VertexId connections at wire junctions.
        // merge_duplicate_edges in BuilderSolid handles cross-face sharing.
        let (edge_id, forward) = instantiate_wire_edge(
            topo,
            start_vid,
            end_vid,
            pcurve_edge,
            tol.linear,
            max_entity_tolerance,
        )?;
        if let Some(pb) = pcurve_edge.pave_block_id {
            lineage.to_pave_block.insert(edge_id.index(), pb);
        }
        if let Some(src) = pcurve_edge.source_topo_edge {
            lineage.rewrites.insert(edge_id.index(), src);
        }
        oriented_edges.push(OrientedEdge::new(edge_id, forward));
    }

    if oriented_edges.is_empty() {
        return Ok(None);
    }

    orient_planar_outer_wire(topo, &split.surface, &mut oriented_edges)?;

    // Step 3: Build wire.
    let Some(wire) = Wire::new(oriented_edges, true).ok() else {
        return Ok(None);
    };
    let wire_id = topo.add_wire(wire);

    // Step 4: Build inner wires (holes).
    let mut inner_wire_ids = Vec::new();
    for inner in &split.inner_wires {
        let mut inner_oriented = Vec::with_capacity(inner.len());
        for pcurve_edge in inner {
            let (start_vid, end_vid) = resolve_edge_vertices(
                topo,
                &mut local_vertices,
                vv_vertex_seed,
                rank_pool,
                pb_vertex_registry,
                pcurve_edge,
                arena,
                &quantize,
                tol,
            );
            let (edge_id, forward) = instantiate_wire_edge(
                topo,
                start_vid,
                end_vid,
                pcurve_edge,
                tol.linear,
                max_entity_tolerance,
            )?;
            if let Some(pb) = pcurve_edge.pave_block_id {
                lineage.to_pave_block.insert(edge_id.index(), pb);
            }
            if let Some(src) = pcurve_edge.source_topo_edge {
                lineage.rewrites.insert(edge_id.index(), src);
            }
            inner_oriented.push(OrientedEdge::new(edge_id, forward));
        }
        if let Ok(inner_wire) = Wire::new(inner_oriented, true) {
            inner_wire_ids.push(topo.add_wire(inner_wire));
        }
    }

    // Step 5: Build face.
    let mut face = Face::new(wire_id, inner_wire_ids.clone(), split.surface.clone());
    if split.reversed {
        face.set_reversed(true);
    }
    let face_id = topo.add_face(face);

    // Carry the face-splitter's pcurves onto the new edges' coedge uses —
    // but ONLY the seam-unwrapped NURBS-chart ones the converted-wall band
    // path needs. The tessellator's CDT boundary projects wire points with
    // raw Newton (which collapses the seam side of a closed wall chart),
    // while these pcurves were fitted through exact-chart samples unwrapped
    // to one continuous period copy. Every other pcurve (notably Line2D on
    // planes, whose arc-length parameterization disagrees with the [0,1]
    // coedge range the SameParameter proof evaluates) must NOT be carried:
    // storing it turns a proof the validator can already do into
    // `same_parameter_proof_unavailable` on all-planar imprint results.
    // Store via the coedge path (the face's loops exist now that the face
    // is allocated). A seam edge (two uses on this face) needs the oriented
    // key — `set_pcurve` would refuse it as ambiguous — so resolve each
    // use's coedge through the face loops. Failure to store is non-fatal
    // (CDT falls back to projection).
    {
        let wall_pcurves_only = match &split.surface {
            remus_topology::face::FaceSurface::Nurbs(n) => {
                crate::pave_filler::helpers::rational_cylinder_wall(
                    n,
                    remus_math::tolerance::Tolerance::new(),
                )
                .is_some()
            }
            remus_topology::face::FaceSurface::Plane { .. }
            | remus_topology::face::FaceSurface::Cylinder(_)
            | remus_topology::face::FaceSurface::Cone(_)
            | remus_topology::face::FaceSurface::Sphere(_)
            | remus_topology::face::FaceSurface::Torus(_) => false,
        };
        if !wall_pcurves_only {
            return Ok(Some(face_id));
        }
        let loops: Vec<remus_topology::face_loop::LoopId> =
            topo.loops_of_face(face_id).unwrap_or(&[]).to_vec();
        let mut coedges: Vec<remus_topology::coedge::CoedgeId> = Vec::new();
        for lid in loops {
            if let Ok(lp) = topo.face_loop(lid) {
                coedges.extend(lp.coedges().iter().copied());
            }
        }
        let mut cursor = 0usize;
        let put = |topo: &mut Topology,
                   splits: &[super::split_types::OrientedPCurveEdge],
                   cursor: &mut usize| {
            for pe in splits {
                if *cursor >= coedges.len() {
                    break;
                }
                let cid = coedges[*cursor];
                *cursor += 1;
                let _ = topo.set_coedge_pcurve(
                    cid,
                    remus_topology::pcurve::PCurve::new(pe.pcurve.clone(), 0.0, 1.0),
                );
            }
        };
        put(topo, &split.outer_wire, &mut cursor);
        for inner in &split.inner_wires {
            put(topo, inner, &mut cursor);
        }
    }

    Ok(Some(face_id))
}

/// Orient a planar outer wire to agree with the stored surface normal.
///
/// The face reversal is applied by consumers to both the surface normal and
/// edge uses. Applying it here too reverses split boundaries twice and breaks
/// their orientation against adjacent unsplit faces.
///
/// The planar arrangement may emit a geometrically correct loop with the
/// opposite 3D winding when its local frame has a reversed axis. Sampling the
/// actual curves also handles a wire made from one closed analytic edge.
fn orient_planar_outer_wire(
    topo: &Topology,
    surface: &FaceSurface,
    oriented_edges: &mut [OrientedEdge],
) -> Result<(), AlgoError> {
    let FaceSurface::Plane { normal, .. } = surface else {
        return Ok(());
    };
    let mut points = Vec::with_capacity(oriented_edges.len() * 4);
    // Twice the vector area between each sampled conic arc and its chords.
    // The chord polygon alone can wind the wrong way round a loop narrower
    // than its arcs' sagitta (a crescent between two nearly concentric arcs:
    // a boss rim and a cutter's slightly larger rim on a block top), so the
    // exact segment areas of circle and ellipse arcs are added to it, but
    // only when every curved edge of the wire is one: correcting some arcs
    // and not others (a circle beside a rational arc) can tip the balance
    // the other way, so any other curve keeps the plain chord polygon.
    let mut segments = remus_math::vec::Vec3::new(0.0, 0.0, 0.0);
    let mut every_arc_exact = true;

    for oriented in oriented_edges.iter() {
        let Ok(edge) = topo.edge(oriented.edge()) else {
            return Ok(());
        };
        let (Ok(start), Ok(end)) = (topo.vertex(edge.start()), topo.vertex(edge.end())) else {
            return Ok(());
        };
        let (start, end) = (start.point(), end.point());
        let (t0, t1) = edge.strict_domain().map_err(|error| {
            AlgoError::FaceSplitFailed(format!(
                "planar result edge {:?} lacks authoritative parameter range: {error}",
                oriented.edge()
            ))
        })?;
        let (from, to) = if oriented.is_forward() {
            (t0, t1)
        } else {
            (t1, t0)
        };
        let samples = if matches!(edge.curve(), EdgeCurve::Line) {
            1
        } else {
            4
        };
        for index in 0..samples {
            #[allow(clippy::cast_precision_loss)]
            let fraction = index as f64 / samples as f64;
            points.push(edge.curve().evaluate_with_endpoints(
                (to - from).mul_add(fraction, from),
                start,
                end,
            ));
        }
        // A conic arc swept through `delta` radians bulges past its chord by
        // `a b (delta - sin delta) / 2` on the side its parameter turns
        // towards (`u × v`); `delta` carries the traversal's sign.
        let conic = match edge.curve() {
            EdgeCurve::Circle(circle) => Some((
                circle.u_axis().cross(circle.v_axis()),
                circle.radius() * circle.radius(),
            )),
            EdgeCurve::Ellipse(ellipse) => Some((
                ellipse.u_axis().cross(ellipse.v_axis()),
                ellipse.semi_major() * ellipse.semi_minor(),
            )),
            EdgeCurve::Line => None,
            EdgeCurve::NurbsCurve(_) | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => {
                every_arc_exact = false;
                None
            }
        };
        if let Some((turn, ab)) = conic {
            #[allow(clippy::cast_precision_loss)]
            let delta = (to - from) / samples as f64;
            segments += turn * (ab * (delta - delta.sin()) * samples as f64);
        }
    }

    let mut winding = if every_arc_exact {
        segments
    } else {
        remus_math::vec::Vec3::new(0.0, 0.0, 0.0)
    };
    for index in 0..points.len() {
        let current = points[index];
        let next = points[(index + 1) % points.len()];
        winding = remus_math::vec::Vec3::new(
            winding.x() + (current.y() - next.y()) * (current.z() + next.z()),
            winding.y() + (current.z() - next.z()) * (current.x() + next.x()),
            winding.z() + (current.x() - next.x()) * (current.y() + next.y()),
        );
    }

    if winding.dot(*normal) < 0.0 {
        oriented_edges.reverse();
        for oriented in oriented_edges.iter_mut() {
            *oriented = OrientedEdge::new(oriented.edge(), !oriented.is_forward());
        }
    }
    Ok(())
}

/// Create a topology edge for a wire's pcurve edge, returning the edge id
/// and the oriented-edge forward flag for the wire traversal.
///
/// Open Line edges encode traversal in their vertex order and stay trimless.
/// Reversed open Circle/Ellipse uses preserve their legacy reverse-storage
/// representation. Other curves preserve wire-order storage and reverse the
/// carried bounds instead. Closed curves keep the pcurve use's orientation.
fn instantiate_wire_edge(
    topo: &mut Topology,
    start_vid: remus_topology::vertex::VertexId,
    end_vid: remus_topology::vertex::VertexId,
    pcurve_edge: &super::split_types::OrientedPCurveEdge,
    tolerance: f64,
    max_entity_tolerance: f64,
) -> Result<(remus_topology::edge::EdgeId, bool), AlgoError> {
    let stored_tolerance = carried_edge_tolerance(topo, pcurve_edge, tolerance)?;
    let guard = (tolerance * 100.0).max(stored_tolerance);
    let orientation = preflight_wire_edge(pcurve_edge, guard)?;
    let is_line = matches!(pcurve_edge.curve_3d, EdgeCurve::Line);
    let (storage_start, storage_end) = if orientation.reverse_storage {
        (end_vid, start_vid)
    } else {
        (start_vid, end_vid)
    };
    let mut edge = Edge::with_tolerance(
        storage_start,
        storage_end,
        pcurve_edge.curve_3d.clone(),
        Some(stored_tolerance),
    );
    if !is_line {
        edge.set_trim(orientation.trim);
        edge.strict_domain().map_err(|error| {
            AlgoError::FaceSplitFailed(format!(
                "invalid carried {} range: {error}",
                edge.curve().type_tag()
            ))
        })?;
    }
    if pcurve_edge.source_topo_edge.is_none()
        && matches!(edge.curve(), EdgeCurve::NurbsCurve(_))
        && let Some(domain) = edge.trim()
    {
        let (residual, slack) = stored_endpoint_residual(topo, &edge, domain)?;
        if residual > stored_tolerance && residual <= guard {
            let required = (residual + slack).min(guard);
            if !max_entity_tolerance.is_finite() || required > max_entity_tolerance {
                return Err(AlgoError::FaceSplitFailed(format!(
                    "fitted section endpoint needs edge tolerance {required:e}, above the entity tolerance cap {max_entity_tolerance:e}"
                )));
            }
            edge.set_tolerance(Some(required))?;
        }
    }
    let edge_id = topo.add_edge(edge);
    Ok((edge_id, orientation.forward))
}

/// Larger distance between the stored edge's curve, evaluated at its strict
/// domain ends, and the bounding vertices it is stored against (NaN when an
/// end does not evaluate to a finite point), with the evaluation roundoff
/// slack at the endpoints' coordinate scale.
///
/// The preflight admits a carried edge whose ends land within the weld band
/// of the wire's endpoints. That band is wider than the operation tolerance:
/// a fitted section curve can miss a pave vertex minted on an exact analytic
/// crossing by a few times `tol.linear`. Stamping the operation tolerance on
/// such an edge records a claim its own geometry violates, and every strict
/// reader (the arena codec, and through it each export) then refuses the
/// solid. RFC 0004's max-of-contributors rule makes the stored tolerance
/// cover the measured deviation instead. Consumers re-measure the same ends
/// through other evaluation paths (the STEP writer restricts the carrier by
/// knot insertion first), which reproduce the residual only to roundoff, so
/// the claim carries that roundoff on top.
fn stored_endpoint_residual(
    topo: &Topology,
    edge: &Edge,
    (t_start, t_end): (f64, f64),
) -> Result<(f64, f64), AlgoError> {
    let start = topo.vertex(edge.start())?.point();
    let end = topo.vertex(edge.end())?.point();
    let curve = edge.curve();
    let start_residual = (curve.evaluate_with_endpoints(t_start, start, end) - start).length();
    let end_residual = (curve.evaluate_with_endpoints(t_end, start, end) - end).length();
    // `f64::max` would drop a NaN end; keep it, so a non-finite end never
    // passes the caller's `<= guard` test and never becomes a stored claim.
    let residual = if start_residual.is_nan() || end_residual.is_nan() {
        f64::NAN
    } else {
        start_residual.max(end_residual)
    };
    let scale = [start, end]
        .iter()
        .flat_map(|point| [point.x(), point.y(), point.z()])
        .fold(0.0_f64, |largest, coordinate| largest.max(coordinate.abs()));
    Ok((residual, 64.0 * f64::EPSILON * scale))
}

// Splitting an imported boundary must retain its existing tolerance contract.
// Generated section edges start at the operation tolerance.
fn carried_edge_tolerance(
    topo: &Topology,
    edge: &super::split_types::OrientedPCurveEdge,
    operation_tolerance: f64,
) -> Result<f64, AlgoError> {
    let Some(index) = edge.source_topo_edge else {
        return Ok(operation_tolerance);
    };
    let id = topo
        .edge_id_from_index(index)
        .ok_or_else(|| AlgoError::FaceSplitFailed(format!("missing source edge {index}")))?;
    let source = topo.edge(id)?;
    let vertex_tolerance = topo
        .vertex(source.start())?
        .tolerance()
        .max(topo.vertex(source.end())?.tolerance());
    Ok(operation_tolerance.max(source.effective_tolerance(vertex_tolerance)))
}

#[derive(Clone, Copy)]
struct WireEdgeOrientation {
    reverse_storage: bool,
    trim: Option<(f64, f64)>,
    forward: bool,
}

fn preflight_wire_edge(
    pcurve_edge: &super::split_types::OrientedPCurveEdge,
    tolerance: f64,
) -> Result<WireEdgeOrientation, AlgoError> {
    if matches!(pcurve_edge.curve_3d, EdgeCurve::Line) {
        return Ok(WireEdgeOrientation {
            reverse_storage: false,
            trim: None,
            forward: true,
        });
    }
    if !tolerance.is_finite() || tolerance.is_sign_negative() {
        return Err(AlgoError::FaceSplitFailed(format!(
            "invalid edge tolerance {tolerance} while instantiating {}",
            pcurve_edge.curve_3d.type_tag()
        )));
    }

    let trim = pcurve_edge.trim.ok_or_else(|| {
        AlgoError::FaceSplitFailed(format!(
            "missing carried {} range for {:?}->{:?} forward={} source_edge={:?} pave_block={:?}",
            pcurve_edge.curve_3d.type_tag(),
            pcurve_edge.start_3d,
            pcurve_edge.end_3d,
            pcurve_edge.forward,
            pcurve_edge.source_topo_edge,
            pcurve_edge.pave_block_id
        ))
    })?;
    let trim = canonicalize_carried_trim(&pcurve_edge.curve_3d, trim)?;
    let guard = tolerance;
    let curve_start = pcurve_edge.curve_3d.evaluate_with_endpoints(
        trim.0,
        pcurve_edge.start_3d,
        pcurve_edge.end_3d,
    );
    let curve_end = pcurve_edge.curve_3d.evaluate_with_endpoints(
        trim.1,
        pcurve_edge.start_3d,
        pcurve_edge.end_3d,
    );
    let start_distance = (curve_start - pcurve_edge.start_3d).length();
    let end_distance = (curve_end - pcurve_edge.end_3d).length();
    let reverse_start_distance = (curve_start - pcurve_edge.end_3d).length();
    let reverse_end_distance = (curve_end - pcurve_edge.start_3d).length();
    let direct = start_distance.is_finite()
        && end_distance.is_finite()
        && start_distance <= guard
        && end_distance <= guard;
    let reversed = reverse_start_distance.is_finite()
        && reverse_end_distance.is_finite()
        && reverse_start_distance <= guard
        && reverse_end_distance <= guard;
    if !direct && !reversed {
        return Err(AlgoError::FaceSplitFailed(format!(
            "carried {} range endpoints do not match the wire edge: trim={trim:?} start={:?} end={:?} curve_start={curve_start:?} curve_end={curve_end:?} guard={guard} source={:?} block={:?}",
            pcurve_edge.curve_3d.type_tag(),
            pcurve_edge.start_3d,
            pcurve_edge.end_3d,
            pcurve_edge.source_topo_edge,
            pcurve_edge.pave_block_id
        )));
    }

    let quantized = |point: Point3| {
        (
            (point.x() * VERTEX_DEDUP_SCALE).round() as i64,
            (point.y() * VERTEX_DEDUP_SCALE).round() as i64,
            (point.z() * VERTEX_DEDUP_SCALE).round() as i64,
        )
    };
    // Match the exact vertex-identity policy used by instantiation.  The
    // broader weld band is appropriate for endpoint certification, but it
    // must not turn a short open arc into a closed edge: doing so reverses its
    // oriented use and can weave an out-and-back boundary re-trace.
    let closed = quantized(pcurve_edge.start_3d) == quantized(pcurve_edge.end_3d);
    let authority_reversed = !closed
        && match (direct, reversed) {
            (true, false) => false,
            (false, true) => true,
            (true, true) => !pcurve_edge.forward,
            // Statically excluded by the !direct && !reversed early return.
            (false, false) => false,
        };
    let reverse_storage = authority_reversed
        && matches!(
            pcurve_edge.curve_3d,
            EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_)
        );
    let reverse_trim = authority_reversed && !reverse_storage;
    let strict_trim = if reverse_trim { (trim.1, trim.0) } else { trim };
    let (start, end) = (pcurve_edge.start_3d, pcurve_edge.end_3d);

    // `strict_domain` also needs the closed/open topology bit. Mirror the
    // face-builder's positional vertex dedup in a scratch arena so this
    // validation cannot mutate the result topology.
    let mut scratch = Topology::new();
    let start_id = scratch.add_vertex(Vertex::new(start, tolerance));
    let end_id = if quantized(start) == quantized(end) {
        start_id
    } else {
        scratch.add_vertex(Vertex::new(end, tolerance))
    };
    let (storage_start, storage_end) = if reverse_storage {
        (end_id, start_id)
    } else {
        (start_id, end_id)
    };
    let mut candidate = Edge::with_tolerance(
        storage_start,
        storage_end,
        pcurve_edge.curve_3d.clone(),
        Some(tolerance),
    );
    candidate.set_trim(Some(strict_trim));
    candidate.strict_domain().map_err(|error| {
        AlgoError::FaceSplitFailed(format!(
            "invalid carried {} range: {error}",
            candidate.curve().type_tag()
        ))
    })?;

    Ok(WireEdgeOrientation {
        reverse_storage,
        trim: Some(strict_trim),
        forward: if closed {
            pcurve_edge.forward
        } else {
            !reverse_storage
        },
    })
}

fn canonicalize_carried_trim(curve: &EdgeCurve, trim: (f64, f64)) -> Result<(f64, f64), AlgoError> {
    let EdgeCurve::NurbsCurve(nurbs) = curve else {
        return Ok(trim);
    };
    let (domain_start, domain_end) = nurbs.domain();
    let roundoff = 1024.0 * f64::EPSILON * domain_start.abs().max(domain_end.abs()).max(1.0);
    let canonicalize = |parameter: f64| {
        if parameter < domain_start && domain_start - parameter <= roundoff {
            domain_start
        } else if parameter > domain_end && parameter - domain_end <= roundoff {
            domain_end
        } else {
            parameter
        }
    };
    let canonical = (canonicalize(trim.0), canonicalize(trim.1));
    if canonical.0 < domain_start
        || canonical.0 > domain_end
        || canonical.1 < domain_start
        || canonical.1 > domain_end
    {
        return Err(AlgoError::FaceSplitFailed(format!(
            "carried NURBS range [{}, {}] lies outside [{domain_start}, {domain_end}]",
            trim.0, trim.1
        )));
    }
    Ok(canonical)
}

/// Pre-split sections at registered split points that lie on their curves.
///
/// A plane face's arrangement can split a section at a true interior crossing;
/// a curved face sharing the same FF curve must split at the identical 3D
/// point or the two faces' partitions desynchronize and the shared pieces
/// pair with nothing. Curved faces' marched sections carry no pave block id,
/// so registered points are matched GEOMETRICALLY: a point cuts a section
/// when it lies on the section's curve within the weld band and strictly
/// inside its span. Pieces drop the parent's pave block id (vertex resolution
/// would snap both halves to the un-split PaveBlock endpoints) and clear UV
/// hints so consumers re-derive them.
fn presplit_sections_at_registry(
    sections: &[crate::builder::split_types::SectionEdge],
    registry: &remus_math::det_hash::DetHashMap<usize, Vec<remus_math::vec::Point3>>,
    boundary_vertices: &[remus_math::vec::Point3],
    tol: f64,
) -> Vec<crate::builder::split_types::SectionEdge> {
    // Match only points registered for the same pave block. A point splits a
    // section when it lies on the section's curve within the weld band (the
    // two faces' copies of one FF curve agree to fit error). Dense sampling
    // pre-locates; a local ternary refine certifies the distance.
    //
    // Sections on curved faces arrive WITHOUT pave-block ids; those keep the
    // historical geometric matching against every registered point — scoping
    // them away drops real splits and un-pairs the emitted edges.
    //
    // The face's own boundary vertices split every section regardless of
    // pave block: a section through an existing vertex must break there.
    let all_points: Vec<remus_math::vec::Point3> = registry
        .values()
        .flatten()
        .chain(boundary_vertices)
        .copied()
        .collect();
    let weld = tol * 100.0;
    let on_curve =
        |s: &crate::builder::split_types::SectionEdge, p: remus_math::vec::Point3| -> bool {
            const N: usize = 64;
            let (d0, d1) = s.trim.unwrap_or_else(|| s.domain());
            let mut best_k = 0;
            let mut best = f64::MAX;
            for k in 0..=N {
                #[allow(clippy::cast_precision_loss)]
                let t = d0 + (d1 - d0) * (k as f64 / N as f64);
                let d = (s.curve_3d.evaluate_with_endpoints(t, s.start, s.end) - p).length();
                if d < best {
                    best = d;
                    best_k = k;
                }
            }
            if best <= weld {
                return true;
            }
            #[allow(clippy::cast_precision_loss)]
            let mut lo = d0 + (d1 - d0) * ((best_k.saturating_sub(1)) as f64 / N as f64);
            #[allow(clippy::cast_precision_loss)]
            let mut hi = d0 + (d1 - d0) * (((best_k + 1).min(N)) as f64 / N as f64);
            for _ in 0..40 {
                let m1 = lo + (hi - lo) / 3.0;
                let m2 = hi - (hi - lo) / 3.0;
                let f1 = (s.curve_3d.evaluate_with_endpoints(m1, s.start, s.end) - p).length();
                let f2 = (s.curve_3d.evaluate_with_endpoints(m2, s.start, s.end) - p).length();
                if f1 < f2 {
                    hi = m2;
                } else {
                    lo = m1;
                }
            }
            let tm = 0.5 * (lo + hi);
            (s.curve_3d.evaluate_with_endpoints(tm, s.start, s.end) - p).length() <= weld
        };
    let mut out = Vec::with_capacity(sections.len());
    for s in sections {
        let parent_trim = s.trim.unwrap_or_else(|| s.domain());
        let scoped: Vec<remus_math::vec::Point3>;
        let points: &[remus_math::vec::Point3] = match s.pave_block_id {
            Some(pb_id) => {
                scoped = registry
                    .get(&pb_id)
                    .map_or(&[][..], Vec::as_slice)
                    .iter()
                    .chain(boundary_vertices)
                    .copied()
                    .collect();
                &scoped
            }
            None => &all_points,
        };
        let chord = s.end - s.start;
        let cl2 = chord.dot(chord);
        if cl2 <= tol * tol {
            out.push(s.clone());
            continue;
        }
        let guard = tol * 10.0;
        let mut cuts: Vec<(f64, remus_math::vec::Point3)> = points
            .iter()
            .filter(|p| ((**p) - s.start).length() > guard && ((**p) - s.end).length() > guard)
            .filter(|p| on_curve(s, **p))
            .map(|p| (((*p) - s.start).dot(chord) / cl2, *p))
            .filter(|(t, _)| *t > 0.0 && *t < 1.0)
            .collect();
        if cuts.is_empty() {
            out.push(s.clone());
            continue;
        }
        cuts.compact_sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
        cuts.dedup_by(|a, b| (a.1 - b.1).length() < guard);
        let mut prev = s.start;
        for (_, p) in &cuts {
            let mut piece = s.clone();
            piece.trim = super::split_types::sub_trim(&s.curve_3d, parent_trim, prev, *p);
            piece.start = prev;
            piece.end = *p;
            piece.start_uv_a = None;
            piece.end_uv_a = None;
            piece.start_uv_b = None;
            piece.end_uv_b = None;
            piece.pave_block_id = None;
            out.push(piece);
            prev = *p;
        }
        let mut last = s.clone();
        last.trim = super::split_types::sub_trim(&s.curve_3d, parent_trim, prev, s.end);
        last.start = prev;
        last.start_uv_a = None;
        last.end_uv_a = None;
        last.start_uv_b = None;
        last.end_uv_b = None;
        last.pave_block_id = None;
        out.push(last);
    }
    out
}

#[cfg(test)]
mod clip_tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]
    use super::clip_line_to_face_boundary;
    use remus_math::curves::Circle3D;
    use remus_math::vec::{Point3, Vec3};
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::{Face, FaceId, FaceSurface};
    use remus_topology::topology::Topology;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    fn disc_face(topo: &mut Topology, r: f64) -> FaceId {
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), r).unwrap();
        let seam = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
        let mut edge = Edge::new(seam, seam, EdgeCurve::Circle(circle));
        edge.set_trim(Some((0.0, std::f64::consts::TAU)));
        let e = topo.add_edge(edge);
        let wire = Wire::new(vec![OrientedEdge::new(e, true)], true).unwrap();
        let wid = topo.add_wire(wire);
        topo.add_face(Face::new(
            wid,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ))
    }

    #[test]
    fn through_chord_far_from_seam_clips_to_rim_crossings() {
        // A chord crossing the disc well away from its seam vertex (the seam
        // sits at (+r, 0)). The rim is ONE closed circle edge; sampling it
        // through the endpoint span collapses every polygon vertex to the
        // seam, so the in-face interval's midpoint classified outside and the
        // whole chord was dropped (the lite pad top-disc's north wall chord —
        // its east twin only survived by passing within the boundary band of
        // the degenerate seam-point polygon).
        let mut topo = Topology::new();
        let face = disc_face(&mut topo, 4.45);
        let out = clip_line_to_face_boundary(
            &topo,
            face,
            Point3::new(-20.0, 4.4, 0.0),
            Point3::new(20.0, 4.4, 0.0),
            1e-7,
        );
        let segs = out.expect("a through-chord far from the seam must be kept");
        assert_eq!(segs.len(), 1);
        let (a, b) = segs[0];
        let half = (4.45_f64 * 4.45 - 4.4 * 4.4).sqrt();
        assert!((a.x().abs() - half).abs() < 1e-6, "start {a:?}");
        assert!((b.x().abs() - half).abs() < 1e-6, "end {b:?}");
        assert!((a.y() - 4.4).abs() < 1e-6 && (b.y() - 4.4).abs() < 1e-6);
    }

    #[test]
    fn single_crossing_interior_endpoint_chord_is_kept() {
        // A chord from an interior point out past the rim crosses the disc's
        // boundary circle exactly once. It must clip to [interior, rim], not be
        // dropped — the box-corner cap-disc bite, where each chord runs from the
        // interior corner vertex to the rim. Before the fix the `crossings < 2`
        // bail discarded it and the whole cap disc fell through unsplit.
        let mut topo = Topology::new();
        let face = disc_face(&mut topo, 8.0);
        let out = clip_line_to_face_boundary(
            &topo,
            face,
            Point3::new(5.0, 5.0, 0.0),
            Point3::new(12.0, 5.0, 0.0),
            1e-7,
        );
        let segs = out.expect("single-crossing interior→rim chord must be kept");
        assert_eq!(segs.len(), 1);
        let (s, e) = segs[0];
        let rim = 39.0_f64.sqrt();
        let eq = |p: Point3, q: Point3| (p - q).length() < 1e-6;
        assert!(
            (eq(s, Point3::new(5.0, 5.0, 0.0)) && eq(e, Point3::new(rim, 5.0, 0.0)))
                || (eq(e, Point3::new(5.0, 5.0, 0.0)) && eq(s, Point3::new(rim, 5.0, 0.0))),
            "clipped to interior→rim, got {s:?}..{e:?}"
        );
    }

    /// Four quarter arcs of an r circle about the origin in z = 0, trimmed,
    /// as one wire: counter-clockwise, or clockwise for a hole.
    fn quarter_arc_wire(topo: &mut Topology, r: f64, hole: bool) -> remus_topology::wire::WireId {
        use std::f64::consts::FRAC_PI_2;
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), r).unwrap();
        let vertices: Vec<_> = (0..4)
            .map(|k| {
                let p = circle.evaluate(f64::from(k) * FRAC_PI_2);
                topo.add_vertex(Vertex::new(p, 1e-7))
            })
            .collect();
        let mut edges: Vec<OrientedEdge> = (0..4)
            .map(|k| {
                let mut edge = Edge::new(
                    vertices[k],
                    vertices[(k + 1) % 4],
                    EdgeCurve::Circle(circle.clone()),
                );
                let t0 = f64::from(u32::try_from(k).unwrap()) * FRAC_PI_2;
                edge.set_trim(Some((t0, t0 + FRAC_PI_2)));
                OrientedEdge::new(topo.add_edge(edge), true)
            })
            .collect();
        if hole {
            edges.reverse();
            for oe in &mut edges {
                *oe = OrientedEdge::new(oe.edge(), false);
            }
        }
        topo.add_wire(Wire::new(edges, true).unwrap())
    }

    /// The annular cap of a bored tee run (#2452): an r15 outline and an
    /// r12 bore, each four quarter arcs.
    fn annulus_face(topo: &mut Topology) -> FaceId {
        let outer = quarter_arc_wire(topo, 15.0, false);
        let hole = quarter_arc_wire(topo, 12.0, true);
        topo.add_face(Face::new(
            outer,
            vec![hole],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ))
    }

    #[test]
    fn section_whose_line_crosses_the_chords_behind_it_is_kept_whole() {
        // #2452: the sides of a 1 × 1 square at 45° in the annulus. Each
        // side's line crosses the quarter arcs' chords only behind the side
        // (the side along y = 9 meets them at x = 6 and x = −6), and the true
        // rim not at all within it. The outermost chord pair clamped to an
        // empty window and dropped every side, so the cap was never split.
        let mut topo = Topology::new();
        let face = annulus_face(&mut topo);
        let corners = [
            Point3::new(9.0, 9.0, 0.0),
            Point3::new(10.0, 9.0, 0.0),
            Point3::new(10.0, 10.0, 0.0),
            Point3::new(9.0, 10.0, 0.0),
        ];
        for i in 0..4 {
            let (a, b) = (corners[i], corners[(i + 1) % 4]);
            for (s, e) in [(a, b), (b, a)] {
                let out = clip_line_to_face_boundary(&topo, face, s, e, 1e-7);
                assert!(out.is_some(), "side {s:?}..{e:?} dropped");
                let segs = out.unwrap();
                assert_eq!(segs.len(), 1, "{s:?}..{e:?}: {segs:?}");
                let (cs, ce) = segs[0];
                assert!(
                    (cs - s).length() < 1e-12 && (ce - e).length() < 1e-12,
                    "{s:?}..{e:?} clipped to {cs:?}..{ce:?}"
                );
            }
        }
    }

    #[test]
    fn section_whose_line_crosses_the_chords_behind_it_off_the_material_is_dropped() {
        // The same reading must not keep a section that lies off the face,
        // its lines' chord crossings again all behind it: past the outline
        // at 45° (r from 15.6 to 16.3), or in the bore outside the outline's
        // chords (r from 10.7 to 11.1).
        let mut topo = Topology::new();
        let face = annulus_face(&mut topo);
        for (s, e) in [
            (Point3::new(11.0, 11.0, 0.0), Point3::new(11.5, 11.0, 0.0)),
            (Point3::new(11.0, 11.0, 0.0), Point3::new(11.0, 11.5, 0.0)),
            (Point3::new(7.6, 7.6, 0.0), Point3::new(8.1, 7.6, 0.0)),
            (Point3::new(7.6, 7.6, 0.0), Point3::new(7.6, 8.1, 0.0)),
        ] {
            let out = clip_line_to_face_boundary(&topo, face, s, e, 1e-7);
            assert!(out.is_none(), "{s:?}..{e:?} kept as {out:?}");
        }
    }

    /// A tangent-direction section 0.016 long, centred at `radius` and
    /// angle pi/4 + pi/384 about the annulus' axis: between two samples of
    /// the bore's chord polygon, where a radius under 12 still reads as
    /// outside that polygon.
    fn tangent_section(radius: f64) -> (Point3, Point3) {
        use std::f64::consts::FRAC_PI_4;
        let angle = FRAC_PI_4 + std::f64::consts::PI / 384.0;
        let (sin, cos) = angle.sin_cos();
        let centre = Point3::new(radius * cos, radius * sin, 0.0);
        let along = Vec3::new(-sin, cos, 0.0) * 0.008;
        (centre - along, centre + along)
    }

    #[test]
    fn section_in_the_bore_between_its_chord_samples_is_dropped() {
        // Sol's first review finding on #2488: the section lies wholly in the
        // r12 bore, 2e-4 inside its circle. Read on the bore's chord polygon
        // it lies outside the hole, in material, and was kept.
        let mut topo = Topology::new();
        let face = annulus_face(&mut topo);
        let (a, b) = tangent_section(11.9998);
        for (s, e) in [(a, b), (b, a)] {
            let out = clip_line_to_face_boundary(&topo, face, s, e, 1e-7);
            assert!(out.is_none(), "{s:?}..{e:?} kept as {out:?}");
        }
    }

    #[test]
    fn section_beside_the_bore_in_the_material_is_kept_whole() {
        // The control: the same section 2e-4 outside the bore's circle.
        let mut topo = Topology::new();
        let face = annulus_face(&mut topo);
        let (a, b) = tangent_section(12.0002);
        for (s, e) in [(a, b), (b, a)] {
            let out = clip_line_to_face_boundary(&topo, face, s, e, 1e-7);
            assert_eq!(out, Some(vec![(s, e)]), "{s:?}..{e:?}");
        }
    }

    #[test]
    fn section_across_the_bore_whose_line_crosses_the_chords_behind_it_is_kept_whole() {
        // A holed face takes a section crossing a hole whole (its weave
        // splits it there), as when the section's line crosses the outline
        // nowhere: radially at 45° from r 11 in the bore to r 13 in the
        // material, the line's chord crossings all behind it.
        let mut topo = Topology::new();
        let face = annulus_face(&mut topo);
        let unit = std::f64::consts::FRAC_1_SQRT_2;
        let (a, b) = (
            Point3::new(11.0 * unit, 11.0 * unit, 0.0),
            Point3::new(13.0 * unit, 13.0 * unit, 0.0),
        );
        for (s, e) in [(a, b), (b, a)] {
            let out = clip_line_to_face_boundary(&topo, face, s, e, 1e-7);
            assert_eq!(out, Some(vec![(s, e)]), "{s:?}..{e:?}");
        }
    }

    /// One closed circle of radius `r` about the origin in `z = 0`, its seam
    /// at `(r, 0, 0)`: counter-clockwise, or clockwise for a hole.
    fn closed_circle_wire(topo: &mut Topology, r: f64, hole: bool) -> remus_topology::wire::WireId {
        closed_circle_wire_at(topo, Point3::new(0.0, 0.0, 0.0), r, hole)
    }

    fn closed_circle_wire_at(
        topo: &mut Topology,
        center: Point3,
        r: f64,
        hole: bool,
    ) -> remus_topology::wire::WireId {
        let circle = Circle3D::new(center, Vec3::new(0.0, 0.0, 1.0), r).unwrap();
        let seam = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
        let mut edge = Edge::new(seam, seam, EdgeCurve::Circle(circle));
        edge.set_trim(Some((0.0, std::f64::consts::TAU)));
        let e = topo.add_edge(edge);
        topo.add_wire(Wire::new(vec![OrientedEdge::new(e, !hole)], true).unwrap())
    }

    #[test]
    fn single_crossing_window_between_the_rim_and_its_chord_is_kept() {
        // A holed cap whose rim is one closed r 19.5 circle, sampled as 96
        // chords standing 19.4896 from the centre halfway between samples. A
        // radial section there from r 19.495 out to r 20 crosses the outline
        // once, at the rim; the window inside it lies between the rim and
        // the chord, so the chord polygon read it as off the face and the
        // section was dropped. The rim's own circle keeps it.
        let mut topo = Topology::new();
        let outer = closed_circle_wire(&mut topo, 19.5, false);
        let hole = closed_circle_wire(&mut topo, 12.0, true);
        let face = topo.add_face(Face::new(
            outer,
            vec![hole],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ));
        let angle = std::f64::consts::PI / 96.0;
        let at = |r: f64| Point3::new(r * angle.cos(), r * angle.sin(), 0.0);
        // A start 1e-6 inside the rim leaves a window whose midpoint lies
        // within the arc band, where the exact reading defers.
        for start in [19.495, 19.499_999] {
            let (inner, rim, outside) = (at(start), at(19.5), at(20.0));
            for (s, e) in [(inner, outside), (outside, inner)] {
                let out = clip_line_to_face_boundary(&topo, face, s, e, 1e-7);
                assert!(out.is_some(), "{s:?}..{e:?} dropped");
                let out = out.unwrap();
                assert_eq!(out.len(), 1, "{s:?}..{e:?}: {out:?}");
                let (cs, ce) = out[0];
                let (want_s, want_e) = if s == inner {
                    (inner, rim)
                } else {
                    (rim, inner)
                };
                assert!(
                    (cs - want_s).length() < 1e-9 && (ce - want_e).length() < 1e-9,
                    "{s:?}..{e:?} clipped to {cs:?}..{ce:?}"
                );
            }
        }
        // A section from r 19.495 to 1e-6 past the rim keeps only its piece
        // inside the rim: the piece past it lies within the arc band, and
        // takes the side opposite the decided piece inside.
        let (inner, rim, beyond) = (at(19.495), at(19.5), at(19.500_001));
        for (s, e) in [(inner, beyond), (beyond, inner)] {
            let out = clip_line_to_face_boundary(&topo, face, s, e, 1e-7);
            assert!(out.is_some(), "{s:?}..{e:?} dropped");
            let out = out.unwrap();
            assert_eq!(out.len(), 1, "{s:?}..{e:?}: {out:?}");
            let (cs, ce) = out[0];
            let (want_s, want_e) = if s == inner {
                (inner, rim)
            } else {
                (rim, inner)
            };
            assert!(
                (cs - want_s).length() < 1e-9 && (ce - want_e).length() < 1e-9,
                "{s:?}..{e:?} clipped to {cs:?}..{ce:?}"
            );
        }
        // The control: the same section moved out past the rim lies off the
        // face (no crossing within it, the line's only crossing behind it).
        let (s, e) = (at(19.6), at(20.0));
        assert_eq!(clip_line_to_face_boundary(&topo, face, s, e, 1e-7), None);
    }

    /// An arc of `circle` from `a` to `b`, counter-clockwise about +z.
    fn ccw_arc(topo: &mut Topology, circle: &Circle3D, a: Point3, b: Point3) -> Edge {
        let (va, vb) = (
            topo.add_vertex(Vertex::new(a, 1e-7)),
            topo.add_vertex(Vertex::new(b, 1e-7)),
        );
        let t0 = circle.project(a);
        let t1 = t0 + (circle.project(b) - t0).rem_euclid(std::f64::consts::TAU);
        let mut edge = Edge::new(va, vb, EdgeCurve::Circle(circle.clone()));
        edge.set_trim(Some((t0, t1)));
        edge
    }

    /// An r 5 disc with an r 1 notch about (0, 5) bitten out of its rim and
    /// a small hole at its centre.
    fn notched_disc(topo: &mut Topology) -> FaceId {
        let z = Vec3::new(0.0, 0.0, 1.0);
        let rim = Circle3D::new(Point3::new(0.0, 0.0, 0.0), z, 5.0).unwrap();
        let notch = Circle3D::new(Point3::new(0.0, 5.0, 0.0), z, 1.0).unwrap();
        let x = 0.99_f64.sqrt();
        let (p1, p2) = (Point3::new(x, 4.9, 0.0), Point3::new(-x, 4.9, 0.0));
        let rim_edge = ccw_arc(topo, &rim, p2, p1);
        let mut notch_edge = ccw_arc(topo, &notch, p2, p1);
        // Both arcs share their vertices.
        notch_edge.set_start(rim_edge.start());
        notch_edge.set_end(rim_edge.end());
        let (rim_id, notch_id) = (topo.add_edge(rim_edge), topo.add_edge(notch_edge));
        let outer = topo.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(rim_id, true),
                    OrientedEdge::new(notch_id, false),
                ],
                true,
            )
            .unwrap(),
        );
        let hole = closed_circle_wire(topo, 0.5, true);
        topo.add_face(Face::new(
            outer,
            vec![hole],
            FaceSurface::Plane { normal: z, d: 0.0 },
        ))
    }

    /// The length of `s..e` the clip keeps on `face`, in both directions.
    fn kept_both_ways(topo: &Topology, face: FaceId, s: Point3, e: Point3) -> [f64; 2] {
        [(s, e), (e, s)].map(|(s, e)| {
            clip_line_to_face_boundary(topo, face, s, e, 1e-7)
                .map_or(0.0, |out| out.iter().map(|(a, b)| (*b - *a).length()).sum())
        })
    }

    #[test]
    fn single_tangent_touch_keeps_both_windows() {
        // A section along y = 4 from x = −1/1024 to 1/8 touches the notch's
        // circle at (0, 4) and lies in material on both sides of the touch;
        // the short window beside it lies within the arc band of the notch.
        // One touch is no crossing, so the window keeps its in-face reading.
        let mut topo = Topology::new();
        let face = notched_disc(&mut topo);
        let (s, e) = (
            Point3::new(-1.0 / 1024.0, 4.0, 0.0),
            Point3::new(0.125, 4.0, 0.0),
        );
        for kept in kept_both_ways(&topo, face, s, e) {
            assert!(
                ((s - e).length() - kept).abs() < 1e-12,
                "kept {kept} of {}",
                (s - e).length()
            );
        }
    }

    #[test]
    fn shallow_dip_into_a_notch_drops_the_window_in_it() {
        // A section along y = 4 + 5e-7 from x = −1/8 to 0 enters the notch's
        // circle (5e-7 deep, inside the arc band) near x = −0.001 and ends
        // in the notch: the short window is air, though within the band of
        // the notch's arc. The long window stays; only it is kept. A section
        // 5e-7 below y = 4 never reaches the notch and is kept whole.
        let mut topo = Topology::new();
        let face = notched_disc(&mut topo);
        let depth = 5e-7_f64;
        let enters = -(1.0 - (1.0 - depth) * (1.0 - depth)).sqrt();
        let (s, e) = (
            Point3::new(-0.125, 4.0 + depth, 0.0),
            Point3::new(0.0, 4.0 + depth, 0.0),
        );
        for kept in kept_both_ways(&topo, face, s, e) {
            assert!(
                (kept - (enters + 0.125)).abs() < 1e-9,
                "kept {kept}, material {}",
                enters + 0.125
            );
        }
        let (s, e) = (
            Point3::new(-0.125, 4.0 - depth, 0.0),
            Point3::new(0.0, 4.0 - depth, 0.0),
        );
        for kept in kept_both_ways(&topo, face, s, e) {
            assert!((kept - 0.125).abs() < 1e-12, "kept {kept} of 0.125");
        }
    }

    #[test]
    fn a_midpoint_rounded_across_the_rim_far_out_is_not_read_beside_it() {
        // An annulus 2³² out, where model coordinates are spaced 2⁻²⁰: a
        // section from just inside its r 5 rim out past it crosses the rim
        // 1.4e-6 from its start. Its first window's midpoint lies 2.5e-7
        // inside the rim, but formed in model coordinates it rounds 2.3e-7
        // outside, which must not drop the window as air while keeping the
        // window outside. Scaled by eight (2³⁵ out, r 40), the midpoint lies
        // 2e-6 inside and rounds 1.8e-6 outside, past the arc band, which
        // must not decide it either. The clip may decline the section, never
        // keep it past the rim.
        for k in [0, 3] {
            let scale = 2f64.powi(k);
            let mut topo = Topology::new();
            let far = 2f64.powi(32 + k);
            let center = Point3::new(far, far, 0.0);
            let outer = closed_circle_wire_at(&mut topo, center, 5.0 * scale, false);
            let hole = closed_circle_wire_at(&mut topo, center, 0.5 * scale, true);
            let face = topo.add_face(Face::new(
                outer,
                vec![hole],
                FaceSurface::Plane {
                    normal: Vec3::new(0.0, 0.0, 1.0),
                    d: 0.0,
                },
            ));
            let unit = 2f64.powi(-20 + k);
            let (s, e) = ((218_145.0, 5_238_339.0), (137_822.0, 5_325_643.0));
            let at = |(x, y): (f64, f64)| Point3::new(far + x * unit, far + y * unit, 0.0);
            // The material along the section, read about the centre.
            let (sx, sy) = (s.0 * unit, s.1 * unit);
            let (dx, dy) = ((e.0 - s.0) * unit, (e.1 - s.1) * unit);
            let (qa, qb, qc) = (
                dx.mul_add(dx, dy * dy),
                sx.mul_add(dx, sy * dy),
                sx.mul_add(sx, sy * sy) - 25.0 * scale * scale,
            );
            let t = (-qb + qb.mul_add(qb, -qa * qc).sqrt()) / qa;
            let material = t * qa.sqrt();
            assert!(
                material > 1e-6 * scale && material < 2e-6 * scale,
                "material {material} at 2^{k}"
            );
            for kept in kept_both_ways(&topo, face, at(s), at(e)) {
                assert!(
                    kept < material + 4e-6 * scale,
                    "kept {kept}, material {material} at 2^{k}"
                );
            }
        }
    }

    #[test]
    fn a_midpoint_rounded_onto_a_straight_rim_far_out_is_declined() {
        // A holed rectangle whose right side is `x = far`, and a section
        // `x = far - 1 + 2t`, `y = 0`, with a window from its crossing at
        // `t = 0.5` to `0.5 + 2⁻¹⁸`. 2³⁵ out the window's midpoint, half a
        // unit in the last place past the side, rounds onto it, undecided at
        // any slack, and must decline the reading rather than leave the
        // window to the fallback, which keeps it. At the origin the
        // midpoint lies 3.8e-6 past the side and is read outside.
        for (far, declined) in [(2f64.powi(35), true), (0.0, false)] {
            let mut topo = Topology::new();
            let outer = polygon_wire(
                &mut topo,
                &[
                    (far - 80.0, -40.0),
                    (far, -40.0),
                    (far, 40.0),
                    (far - 80.0, 40.0),
                ],
            );
            let hole = polygon_wire(
                &mut topo,
                &[
                    (far - 41.0, 19.0),
                    (far - 41.0, 21.0),
                    (far - 39.0, 21.0),
                    (far - 39.0, 19.0),
                ],
            );
            let face = topo.add_face(Face::new(
                outer,
                vec![hole],
                FaceSurface::Plane {
                    normal: Vec3::new(0.0, 0.0, 1.0),
                    d: 0.0,
                },
            ));
            let material =
                super::PlaneMaterial::new(&topo, topo.face(face).unwrap(), 1e-7).unwrap();
            let start = Point3::new(far - 1.0, 0.0, 0.0);
            let dir = Vec3::new(2.0, 0.0, 0.0);
            let borders = [0.0, 0.5, 0.5 + 2f64.powi(-18)];
            let sides = super::exact_window_sides(&material, start, dir, &borders);
            if declined {
                assert_eq!(sides, None, "at {far}");
            } else {
                assert_eq!(sides, Some(vec![Some(true), Some(false)]), "at {far}");
            }
        }
    }

    #[test]
    fn windows_rounding_leaves_undecided_keep_no_air_far_out() {
        // The same annulus 2³⁵ out (r 40, r 4): a radial section 2⁻¹¹ long
        // across the rim. Its windows' midpoints lie 2⁻¹³ either side of the
        // rim, within the rounding charged to midpoints formed there, so
        // neither is read; the clip declines the section rather than keep
        // the window outside.
        let mut topo = Topology::new();
        let far = 2f64.powi(35);
        let center = Point3::new(far, far, 0.0);
        let outer = closed_circle_wire_at(&mut topo, center, 40.0, false);
        let hole = closed_circle_wire_at(&mut topo, center, 4.0, true);
        let face = topo.add_face(Face::new(
            outer,
            vec![hole],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ));
        let step = 2f64.powi(-12);
        let (s, e) = (
            Point3::new(far, far + 40.0 - step, 0.0),
            Point3::new(far, far + 40.0 + step, 0.0),
        );
        for kept in kept_both_ways(&topo, face, s, e) {
            assert!(kept <= step + 1e-5, "kept {kept} of {}", 2.0 * step);
        }
    }

    /// A closed wire of straight edges through `points`.
    fn polygon_wire(topo: &mut Topology, points: &[(f64, f64)]) -> remus_topology::wire::WireId {
        let vertices: Vec<_> = points
            .iter()
            .map(|&(x, y)| topo.add_vertex(Vertex::new(Point3::new(x, y, 0.0), 1e-7)))
            .collect();
        let n = vertices.len();
        let edges = (0..n)
            .map(|k| {
                let edge = Edge::new(vertices[k], vertices[(k + 1) % n], EdgeCurve::Line);
                OrientedEdge::new(topo.add_edge(edge), true)
            })
            .collect();
        topo.add_wire(Wire::new(edges, true).unwrap())
    }

    /// The rectangle `x = -1000..300000`, `y = 0..100`, with a small square
    /// hole about `(100000, 50)`.
    fn long_holed_rectangle(topo: &mut Topology) -> FaceId {
        let outer = polygon_wire(
            topo,
            &[
                (-1000.0, 0.0),
                (300_000.0, 0.0),
                (300_000.0, 100.0),
                (-1000.0, 100.0),
            ],
        );
        let hole = polygon_wire(
            topo,
            &[
                (99_999.0, 49.0),
                (99_999.0, 51.0),
                (100_001.0, 51.0),
                (100_001.0, 49.0),
            ],
        );
        topo.add_face(Face::new(
            outer,
            vec![hole],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ))
    }

    #[test]
    fn section_crossing_an_edge_its_parallel_test_skips_is_not_kept_whole() {
        // Sol's second review finding on #2488: the section climbs 1e-2 over
        // 2e5, a slope of 5e-8 the chord crossing test reads as parallel to
        // the rectangle's y = 0 edge, which it crosses at x = 20000. Its only
        // recorded crossing (x = 300000) lies beyond its end, and its
        // midpoint lies in the material: kept whole, 20000 of it ran outside
        // the face.
        let mut topo = Topology::new();
        let face = long_holed_rectangle(&mut topo);
        let (a, b) = (
            Point3::new(0.0, -0.001, 0.0),
            Point3::new(200_000.0, 0.009, 0.0),
        );
        for (s, e) in [(a, b), (b, a)] {
            let out = clip_line_to_face_boundary(&topo, face, s, e, 1e-7);
            let outside = out.iter().flatten().any(|&(cs, ce)| {
                [cs, ce, cs + (ce - cs) * 0.5]
                    .into_iter()
                    .any(|p| p.y() < -1e-7 || p.x() < -1e-7)
            });
            assert!(!outside, "{s:?}..{e:?} kept as {out:?}");
        }
    }

    #[test]
    fn section_along_the_long_edge_inside_the_rectangle_is_kept() {
        // The control: the same slope wholly inside, its line crossing the
        // outline on both sides.
        let mut topo = Topology::new();
        let face = long_holed_rectangle(&mut topo);
        let (a, b) = (
            Point3::new(0.0, 0.001, 0.0),
            Point3::new(200_000.0, 0.011, 0.0),
        );
        for (s, e) in [(a, b), (b, a)] {
            let out = clip_line_to_face_boundary(&topo, face, s, e, 1e-7);
            assert!(out.is_some(), "{s:?}..{e:?} dropped");
            let segs = out.unwrap();
            assert_eq!(segs.len(), 1, "{s:?}..{e:?}: {segs:?}");
            let (cs, ce) = segs[0];
            assert!(
                (cs - s).length() < 1e-12 && (ce - e).length() < 1e-12,
                "{s:?}..{e:?} clipped to {cs:?}..{ce:?}"
            );
        }
    }

    #[test]
    fn chord_entirely_outside_disc_is_dropped() {
        // The relaxed bail must still reject a segment with no material inside:
        // the midpoint classification returns no in-face window.
        let mut topo = Topology::new();
        let face = disc_face(&mut topo, 8.0);
        let out = clip_line_to_face_boundary(
            &topo,
            face,
            Point3::new(20.0, 20.0, 0.0),
            Point3::new(20.0, -20.0, 0.0),
            1e-7,
        );
        assert!(out.is_none());
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]
    use super::*;
    use remus_math::curves::{Circle3D, Ellipse3D, Hyperbola3D, Parabola3D};

    /// The section-to-wire-edge distance against closed forms: crossings
    /// read as 0 however far the ends lie, an arc's distance off its angular
    /// range from its ends, a circle's from inside and outside.
    #[test]
    fn section_to_loop_edge_distance_matches_closed_forms() {
        use crate::builder::classify_2d::PlanarLoopEdge;
        use remus_math::vec::Point2;
        let band = 1e-6;
        let d = |a: (f64, f64), b: (f64, f64), edge| {
            segment_to_loop_edge_distance(Point2::new(a.0, a.1), Point2::new(b.0, b.1), edge, band)
        };
        let close = |x: f64, y: f64| (x - y).abs() <= 1e-12 * y.abs().max(1.0);
        // Two segments: an X whose ends are all 1 away, a slope-5e-8
        // crossing 2e4 from the section's start, and a parallel offset.
        let seg = |p: (f64, f64), q: (f64, f64)| {
            PlanarLoopEdge::Segment(Point2::new(p.0, p.1), Point2::new(q.0, q.1))
        };
        assert!(d((-1.0, 0.0), (1.0, 0.0), seg((0.0, -1.0), (0.0, 1.0))) == 0.0);
        let edge = seg((-1000.0, 0.0), (300_000.0, 0.0));
        assert!(d((0.0, -0.001), (200_000.0, 0.009), edge) == 0.0);
        assert!(d((200_000.0, 0.009), (0.0, -0.001), edge) == 0.0);
        assert!(close(d((0.0, 0.001), (200_000.0, 0.011), edge), 0.001));
        assert!(close(
            d((0.0, 0.5), (4.0, 0.5), seg((5.0, 0.0), (9.0, 0.0))),
            0.5f64.hypot(1.0)
        ));

        // A quarter arc of the unit circle from (1, 0) to (0, 1).
        let h = std::f64::consts::FRAC_1_SQRT_2;
        let arc = PlanarLoopEdge::Arc {
            center: Point2::new(0.0, 0.0),
            radius: 1.0,
            start: Point2::new(1.0, 0.0),
            mid: Point2::new(h, h),
            end: Point2::new(0.0, 1.0),
        };
        // Crossing it, tangent to its circle above it, inside it.
        assert!(d((0.0, 0.0), (2.0, 2.0), arc) < 1e-15);
        assert!(close(d((-1.0, 1.25), (1.0, 1.25), arc), 0.25));
        assert!(close(
            d((0.25, 0.25), (0.5, 0.25), arc),
            1.0 - 0.5f64.hypot(0.25)
        ));
        // Off its angular range, crossing the rest of the circle: its
        // nearest point is the end (1, 0).
        assert!(close(d((0.0, -2.0), (2.0, -2.0), arc), 2.0));
        assert!(close(d((-2.0, -0.5), (2.0, -0.5), arc), 0.5));
        // A major arc (three quarters, through (−1, 0)) crossed where the
        // quarter arc is not.
        let major = PlanarLoopEdge::Arc {
            center: Point2::new(0.0, 0.0),
            radius: 1.0,
            start: Point2::new(0.0, 1.0),
            mid: Point2::new(-h, -h),
            end: Point2::new(1.0, 0.0),
        };
        assert!(d((-2.0, -0.5), (2.0, -0.5), major) < 1e-15);
        // Inside the circle in the quarter the major arc leaves out: its
        // nearest point is the end (1, 0), not the circle 0.2 away.
        assert!(close(d((0.5, 0.5), (0.6, 0.5), major), 0.4f64.hypot(0.5)));
        // Inside it beside the major arc: the radial offset.
        assert!(close(
            d((-0.5, -0.5), (-0.6, -0.5), major),
            1.0 - 0.6f64.hypot(0.5)
        ));

        // A whole circle of radius 12: a section 2e-4 inside it, one 2e-4
        // outside, one crossing it.
        let circle = PlanarLoopEdge::Circle {
            center: Point2::new(0.0, 0.0),
            radius: 12.0,
            sense: -1.0,
        };
        let inner = d((11.9998, -0.008), (11.9998, 0.008), circle);
        assert!(inner > 1.9e-4 && inner < 2e-4, "{inner}");
        assert!(close(d((12.0002, -0.008), (12.0002, 0.008), circle), 2e-4));
        assert!(d((11.0, 0.0), (13.0, 0.0), circle) < 1e-15);
    }

    /// A crescent 0.18 wide between arcs of radius 9 and 9.18 spanning 160°:
    /// the outer arc one edge, the inner arc four (a cutter's rim and a boss
    /// rim split at its quadrant vertices, #2072). The outer arc's four
    /// chords sag 0.54, past the crescent and the inner arc's chords, so the
    /// chord polygon alone winds it the wrong way round. The exact segment
    /// areas keep a counter-clockwise wire as it is and reverse a clockwise
    /// one.
    #[test]
    fn planar_outer_wire_orientation_reads_a_crescent_by_its_arcs() {
        let mut topo = Topology::new();
        let z = Vec3::new(0.0, 0.0, 1.0);
        let origin = Point3::new(0.0, 0.0, 0.0);
        let (inner, outer) = (
            Circle3D::new(origin, z, 9.0).unwrap(),
            Circle3D::new(origin, z, 9.18).unwrap(),
        );
        let (a, b) = (std::f64::consts::PI - 1.4, std::f64::consts::PI + 1.4);
        let vertex = |topo: &mut Topology, p: Point3| topo.add_vertex(Vertex::new(p, 1e-7));
        let arc = |topo: &mut Topology, circle: Circle3D, from, to, trim| {
            let mut edge = Edge::new(from, to, EdgeCurve::Circle(circle));
            edge.set_trim(Some(trim));
            topo.add_edge(edge)
        };
        let o0 = vertex(&mut topo, outer.evaluate(a));
        let o1 = vertex(&mut topo, outer.evaluate(b));
        let outer_arc = arc(&mut topo, outer, o0, o1, (a, b));
        // The inner arc from `b` back to `a` in four pieces.
        let steps: Vec<f64> = (0..=4)
            .map(|k| (a - b).mul_add(f64::from(k) / 4.0, b))
            .collect();
        let inner_vertices: Vec<_> = steps
            .iter()
            .map(|&t| vertex(&mut topo, inner.evaluate(t)))
            .collect();
        let inner_arcs: Vec<_> = (0..4)
            .map(|k| {
                // Stored ascending, used reversed.
                arc(
                    &mut topo,
                    inner.clone(),
                    inner_vertices[k + 1],
                    inner_vertices[k],
                    (steps[k + 1], steps[k]),
                )
            })
            .collect();
        let top = topo.add_edge(Edge::new(o1, inner_vertices[0], EdgeCurve::Line));
        let bottom = topo.add_edge(Edge::new(inner_vertices[4], o0, EdgeCurve::Line));
        let surface = FaceSurface::Plane { normal: z, d: 0.0 };
        let uses = |wire: &[OrientedEdge]| {
            wire.iter()
                .map(|oe| (oe.edge(), oe.is_forward()))
                .collect::<Vec<_>>()
        };
        let counter_clockwise: Vec<_> = [
            OrientedEdge::new(outer_arc, true),
            OrientedEdge::new(top, true),
        ]
        .into_iter()
        .chain(inner_arcs.iter().map(|&e| OrientedEdge::new(e, false)))
        .chain([OrientedEdge::new(bottom, true)])
        .collect();
        let mut wire = counter_clockwise.clone();
        orient_planar_outer_wire(&topo, &surface, &mut wire).unwrap();
        assert_eq!(
            uses(&wire),
            uses(&counter_clockwise),
            "a counter-clockwise crescent stays"
        );
        let mut wire: Vec<_> = counter_clockwise
            .iter()
            .rev()
            .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward()))
            .collect();
        orient_planar_outer_wire(&topo, &surface, &mut wire).unwrap();
        assert_eq!(
            uses(&wire),
            uses(&counter_clockwise),
            "a clockwise crescent is reversed"
        );
    }

    /// Review of #2128: a quarter annulus between a circle of radius 1 and
    /// an exact rational quadratic arc of radius 1.005. Only the circle has
    /// an exact segment area, and adding it alone outweighs the rational
    /// arc's chords and reversed a counter-clockwise wire; the plain chord
    /// polygon, as on main, keeps it.
    #[test]
    fn planar_outer_wire_orientation_keeps_chords_beside_a_rational_arc() {
        let mut topo = Topology::new();
        let z = Vec3::new(0.0, 0.0, 1.0);
        let (r_in, r_out) = (1.0, 1.005);
        // The quarter from the circle's own zero angle to a quarter turn on.
        let circle = Circle3D::new(Point3::new(0.0, 0.0, 0.0), z, r_in).unwrap();
        let (a, b) = (
            circle.evaluate(0.0),
            circle.evaluate(std::f64::consts::FRAC_PI_2),
        );
        let scaled = |p: Point3, s: f64| Point3::new(p.x() * s, p.y() * s, p.z() * s);
        let vertex = |topo: &mut Topology, p: Point3| topo.add_vertex(Vertex::new(p, 1e-7));
        let (o0, o1) = (
            vertex(&mut topo, scaled(a, r_out)),
            vertex(&mut topo, scaled(b, r_out)),
        );
        let (i0, i1) = (vertex(&mut topo, a), vertex(&mut topo, b));
        let quarter = remus_math::nurbs::curve::NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![
                scaled(a, r_out),
                Point3::new((a.x() + b.x()) * r_out, (a.y() + b.y()) * r_out, 0.0),
                scaled(b, r_out),
            ],
            vec![1.0, std::f64::consts::FRAC_1_SQRT_2, 1.0],
        )
        .unwrap();
        let mut outer = Edge::new(o0, o1, EdgeCurve::NurbsCurve(quarter));
        outer.set_trim(Some((0.0, 1.0)));
        let outer_arc = topo.add_edge(outer);
        let mut inner = Edge::new(i0, i1, EdgeCurve::Circle(circle));
        inner.set_trim(Some((0.0, std::f64::consts::FRAC_PI_2)));
        let inner_arc = topo.add_edge(inner);
        let top = topo.add_edge(Edge::new(o1, i1, EdgeCurve::Line));
        let bottom = topo.add_edge(Edge::new(i0, o0, EdgeCurve::Line));
        let surface = FaceSurface::Plane { normal: z, d: 0.0 };
        let counter_clockwise = vec![
            OrientedEdge::new(outer_arc, true),
            OrientedEdge::new(top, true),
            OrientedEdge::new(inner_arc, false),
            OrientedEdge::new(bottom, true),
        ];
        let uses = |wire: &[OrientedEdge]| {
            wire.iter()
                .map(|oe| (oe.edge(), oe.is_forward()))
                .collect::<Vec<_>>()
        };
        let mut wire = counter_clockwise.clone();
        orient_planar_outer_wire(&topo, &surface, &mut wire).unwrap();
        assert_eq!(
            uses(&wire),
            uses(&counter_clockwise),
            "a counter-clockwise quarter annulus stays"
        );
    }

    /// The opposite rim's chords have their closest points inside those
    /// chords too. They cannot extend a ruling to the far side's height.
    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn cylinder_ruling_stops_at_its_own_oblique_rim() {
        use remus_math::surfaces::CylindricalSurface;
        use std::f64::consts::{FRAC_PI_4, TAU};

        let mut topo = Topology::new();
        let o = Point3::new(0., 0., 0.);
        let z = Vec3::new(0., 0., 1.);
        let x = Vec3::new(1., 0., 0.);
        let lower = Circle3D::new_with_ref(o, z, 5., x).unwrap();
        let upper =
            Ellipse3D::new_with_ref(o + z * 10., z - x * 0.5, 5. * 1.25_f64.sqrt(), 5., x).unwrap();
        let step = TAU / 16.;
        let corner = |i: i32| (f64::from(i) - 0.5) * step;
        let mut edges = Vec::new();
        let mut chain = |curve: EdgeCurve, high: bool| {
            let point = |i| {
                if high {
                    upper.evaluate(corner(i))
                } else {
                    lower.evaluate(corner(i))
                }
            };
            let start = topo.add_vertex(Vertex::new(point(0), 1e-7));
            let mut a = start;
            let mut row = Vec::new();
            for i in 0..16 {
                let b = if i == 15 {
                    start
                } else {
                    topo.add_vertex(Vertex::new(point(i + 1), 1e-7))
                };
                let mut e = Edge::new(a, b, curve.clone());
                e.set_trim(Some((corner(i), corner(i + 1))));
                row.push(OrientedEdge::new(topo.add_edge(e), !high));
                a = b;
            }
            if high {
                row.reverse();
            }
            (start, row)
        };
        let (bottom, base) = chain(EdgeCurve::Circle(lower.clone()), false);
        let (top, cap) = chain(EdgeCurve::Ellipse(upper.clone()), true);
        let seam = topo.add_edge(Edge::new(bottom, top, EdgeCurve::Line));
        edges.extend(base);
        edges.push(OrientedEdge::new(seam, true));
        edges.extend(cap);
        edges.push(OrientedEdge::new(seam, false));
        let wire = topo.add_wire(Wire::new(edges, true).unwrap());
        let cylinder = CylindricalSurface::new(o, z, 5.).unwrap();
        let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Cylinder(cylinder)));
        let angle = 3. * FRAC_PI_4;
        let foot = lower.evaluate(angle);
        let clipped =
            clip_line_to_face_extent(&topo, face, foot - z, foot + z * 15., 1e-7, false).unwrap();
        assert_eq!(clipped.len(), 1);
        assert!((clipped[0].0 - foot).length() < 1e-7);
        assert!(
            (clipped[0].1 - upper.evaluate(angle)).length() < 1e-7,
            "{clipped:?}"
        );
    }

    /// A straight section along a prism wall's ruling, clipped against the
    /// wall's boundary, ends where the ruling meets the wall's bottom and top
    /// profile edges however the prism is placed. The ruling misses those
    /// edges' chords by their sagitta, so a crossing read in a coordinate
    /// plane moved with the placement (a turned spline prism's ruling came
    /// out 0.0147 short of the cap it had to split).
    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn wall_ruling_clips_to_its_profile_edges_in_any_placement() {
        use remus_math::mat::Mat4;
        use remus_math::nurbs::curve::NurbsCurve;
        use remus_math::nurbs::surface::NurbsSurface;
        let height = 2.0;
        // One cubic span bulging 0.75 off its chord, and the wall over it.
        let poles = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(2.0, 1.0, 0.0),
            Point3::new(3.0, 0.0, 0.0),
        ];
        let ruling = Point3::new(1.5, 0.75, 0.0);
        let rise = Vec3::new(0.0, 0.0, height);
        let placements = [
            Mat4::rotation_x(0.0),
            Mat4::rotation_x(0.7) * Mat4::rotation_y(1.2) * Mat4::rotation_z(0.3),
            Mat4::rotation_z(2.1) * Mat4::rotation_x(-1.9),
            Mat4::rotation_y(0.45) * Mat4::rotation_x(0.2),
        ];
        for (k, m) in placements.iter().enumerate() {
            let place = |p: Point3| {
                let q = m.mul_point(p);
                Point3::new(q.x() - 41.1, q.y() + 5.99, q.z() + 19.1)
            };
            let lift = |p: Point3| place(p + rise);
            let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
            let curve = |f: &dyn Fn(Point3) -> Point3| {
                NurbsCurve::new(3, knots.clone(), poles.map(f).to_vec(), vec![1.0; 4]).unwrap()
            };
            let (bottom, top) = (curve(&place), curve(&lift));
            let surface = NurbsSurface::new(
                1,
                3,
                vec![0.0, 0.0, 1.0, 1.0],
                knots.clone(),
                vec![poles.map(place).to_vec(), poles.map(lift).to_vec()],
                vec![vec![1.0; 4], vec![1.0; 4]],
            )
            .unwrap();
            let mut topo = Topology::new();
            let corners = [
                place(poles[0]),
                place(poles[3]),
                lift(poles[3]),
                lift(poles[0]),
            ]
            .map(|p| topo.add_vertex(Vertex::new(p, 1e-7)));
            let mut edge = |a: usize, b: usize, curve: EdgeCurve| {
                let mut edge = Edge::new(corners[a], corners[b], curve);
                edge.set_trim(Some((0.0, 1.0)));
                topo.add_edge(edge)
            };
            let uses = vec![
                OrientedEdge::new(edge(0, 1, EdgeCurve::NurbsCurve(bottom)), true),
                OrientedEdge::new(edge(1, 2, EdgeCurve::Line), true),
                OrientedEdge::new(edge(3, 2, EdgeCurve::NurbsCurve(top)), false),
                OrientedEdge::new(edge(0, 3, EdgeCurve::Line), false),
            ];
            let wire = topo.add_wire(Wire::new(uses, true).unwrap());
            let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Nurbs(surface)));
            let below = place(ruling - rise * 0.5);
            let above = place(ruling + rise * 1.5);
            let clipped = clip_line_to_face_extent(&topo, face, below, above, 1e-7, false)
                .expect("the ruling is kept");
            assert_eq!(clipped.len(), 1, "placement {k}: {clipped:?}");
            let (start, end) = clipped[0];
            assert!(
                (start - place(ruling)).length() < 1e-9 && (end - lift(ruling)).length() < 1e-9,
                "placement {k}: clipped to {start:?}..{end:?}, not {:?}..{:?}",
                place(ruling),
                lift(ruling)
            );
        }
    }

    #[test]
    fn opposing_face_extent_keeps_its_boundary_interval() {
        let mut topo = Topology::new();
        let points = [
            Point3::new(-10.0, -10.0, 0.0),
            Point3::new(10.0, -10.0, 0.0),
            Point3::new(10.0, 10.0, 0.0),
            Point3::new(-10.0, 10.0, 0.0),
        ];
        let vertices = points.map(|p| topo.add_vertex(Vertex::new(p, 1e-7)));
        let edges = (0..4)
            .map(|i| {
                OrientedEdge::new(
                    topo.add_edge(Edge::new(
                        vertices[i],
                        vertices[(i + 1) % 4],
                        EdgeCurve::Line,
                    )),
                    true,
                )
            })
            .collect();
        let wire = topo.add_wire(Wire::new(edges, true).unwrap());
        let normal = Vec3::new(0.0, 0.0, 1.0);
        let face = topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Plane { normal, d: 0.0 },
        ));
        let start = Point3::new(-20.0, -10.0, 0.0);
        let end = Point3::new(20.0, -10.0, 0.0);
        // A retrace contributes no split on this face, but defines the valid
        // section extent for the opposing face.
        assert!(clip_line_to_face_boundary(&topo, face, start, end, 1e-7).is_none());
        let clipped = clip_line_to_face_extent(&topo, face, start, end, 1e-7, false).unwrap();
        assert_eq!(clipped.len(), 1);
        assert!((clipped[0].0 - points[0]).length() < 1e-7);
        assert!((clipped[0].1 - points[1]).length() < 1e-7);

        // Exercise the section-builder call site: this perpendicular face is
        // wider, and its intersection must stop at the partner's boundary.
        let own_points = [
            Point3::new(-20.0, -10.0, -5.0),
            Point3::new(20.0, -10.0, -5.0),
            Point3::new(20.0, -10.0, 5.0),
            Point3::new(-20.0, -10.0, 5.0),
        ];
        let own_vertices = own_points.map(|p| topo.add_vertex(Vertex::new(p, 1e-7)));
        let own_edges = (0..4)
            .map(|i| {
                OrientedEdge::new(
                    topo.add_edge(Edge::new(
                        own_vertices[i],
                        own_vertices[(i + 1) % 4],
                        EdgeCurve::Line,
                    )),
                    true,
                )
            })
            .collect();
        let own_wire = topo.add_wire(Wire::new(own_edges, true).unwrap());
        let own_face = topo.add_face(Face::new(
            own_wire,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 1.0, 0.0),
                d: -10.0,
            },
        ));
        let va = topo.add_vertex(Vertex::new(start, 1e-7));
        let vb = topo.add_vertex(Vertex::new(end, 1e-7));
        let mut edge = Edge::new(va, vb, EdgeCurve::Line);
        edge.set_trim(Some((0.0, 1.0)));
        let eid = topo.add_edge(edge);
        let mut arena = GfaArena::new();
        let mut pb = crate::ds::PaveBlock::new(
            eid,
            crate::ds::Pave::new(va, 0.0),
            crate::ds::Pave::new(vb, 1.0),
        );
        pb.split_edge = Some(eid);
        let pid = arena.pave_blocks.alloc(pb);
        let sources: DetHashMap<_, _> =
            std::iter::once((own_face, vec![SectionSource::PaveBlock(pid, Some(face))])).collect();
        let sections =
            build_section_edges(&topo, &arena, own_face, &sources, &BTreeMap::new(), 1e-7).unwrap();
        assert_eq!(sections.len(), 1);
        assert!((sections[0].start - points[0]).length() < 1e-7);
        assert!((sections[0].end - points[1]).length() < 1e-7);
    }

    #[test]
    fn curved_pave_block_preserves_its_face_space_arc() {
        use crate::ds::{Pave, PaveBlock};
        let mut topo = Topology::new();
        let points = [
            Point3::new(-10.0, -10.0, 0.0),
            Point3::new(10.0, -10.0, 0.0),
            Point3::new(10.0, 10.0, 0.0),
            Point3::new(-10.0, 10.0, 0.0),
        ];
        let vertices = points.map(|p| topo.add_vertex(Vertex::new(p, 1e-7)));
        let edges = (0..4)
            .map(|i| {
                OrientedEdge::new(
                    topo.add_edge(Edge::new(
                        vertices[i],
                        vertices[(i + 1) % 4],
                        EdgeCurve::Line,
                    )),
                    true,
                )
            })
            .collect();
        let wire = topo.add_wire(Wire::new(edges, true).unwrap());
        let normal = Vec3::new(0.0, 0.0, 1.0);
        let face = topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Plane { normal, d: 0.0 },
        ));
        let circle = Circle3D::new(Point3::new(0.0, 0.0, 0.0), normal, 3.0).unwrap();
        let frame = super::super::plane_frame::PlaneFrame::from_plane_face(normal, &points);
        // Include a descending interval and a branch crossing the periodic seam.
        for trim in [(0.2, 2.0), (2.0, 0.2), (5.5, 7.0)] {
            let mut arena = GfaArena::new();
            let a = circle.evaluate(trim.0);
            let b = circle.evaluate(trim.1);
            let va = topo.add_vertex(Vertex::new(a, 1e-7));
            let vb = topo.add_vertex(Vertex::new(b, 1e-7));
            let mut edge = Edge::new(va, vb, EdgeCurve::Circle(circle.clone()));
            edge.set_trim(Some(trim));
            let eid = topo.add_edge(edge);
            let mut pb = PaveBlock::new(eid, Pave::new(va, trim.0), Pave::new(vb, trim.1));
            pb.split_edge = Some(eid);
            let pid = arena.pave_blocks.alloc(pb);
            let sources: DetHashMap<_, _> =
                std::iter::once((face, vec![SectionSource::PaveBlock(pid, None)])).collect();
            let result =
                build_section_edges(&topo, &arena, face, &sources, &BTreeMap::new(), 1e-7).unwrap();
            assert_eq!(result.len(), 1);
            let section = &result[0];
            assert_eq!(section.trim, Some(trim));
            assert_eq!(section.pave_block_id, Some(pid.index()));
            assert!(!matches!(section.pcurve_a, Curve2D::Line(_)));
            let expected = frame.project(circle.evaluate((trim.0 + trim.1) * 0.5));
            for pcurve in [&section.pcurve_a, &section.pcurve_b] {
                let actual = pcurve.evaluate(0.5);
                assert!(
                    (actual - expected).length() < 1e-7,
                    "{actual:?} != {expected:?}"
                );
            }
        }
    }

    /// Mutation testing found `radius - SEAM_ON_CIRCLE_TOL` survives
    /// `radius / SEAM_ON_CIRCLE_TOL` (a disc a million times too wide): the
    /// helper was only ever reached through full booleans. Pin it directly.
    #[test]
    fn pb_strictly_inside_circle_reads_the_midpoint_against_the_disc() {
        use crate::ds::{Pave, PaveBlock};
        use remus_topology::edge::Edge;
        use remus_topology::vertex::Vertex;

        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
        let mut topo = Topology::new();
        let mut arena = GfaArena::new();
        let mut block = |a: Point3, b: Point3| {
            let va = topo.add_vertex(Vertex::new(a, 1e-7));
            let vb = topo.add_vertex(Vertex::new(b, 1e-7));
            let mut edge = Edge::new(va, vb, EdgeCurve::Line);
            edge.set_trim(Some((0.0, 1.0)));
            let e = topo.add_edge(edge);
            arena
                .pave_blocks
                .alloc(PaveBlock::new(e, Pave::new(va, 0.0), Pave::new(vb, 1.0)))
        };
        let outside = block(Point3::new(2.0, 0.0, 0.0), Point3::new(4.0, 0.0, 0.0));
        let inside = block(Point3::new(-0.2, 0.0, 0.0), Point3::new(0.2, 0.0, 0.0));
        let on_rim = block(Point3::new(0.0, -1.0, 0.0), Point3::new(2.0, -1.0, 0.0));

        assert!(!pb_strictly_inside_circle(&topo, &arena, outside, &circle).unwrap());
        assert!(pb_strictly_inside_circle(&topo, &arena, inside, &circle).unwrap());
        assert!(!pb_strictly_inside_circle(&topo, &arena, on_rim, &circle).unwrap());
    }
    use remus_math::curves2d::{Curve2D, Line2D};
    use remus_math::nurbs::fitting::interpolate;
    use remus_math::traits::ParametricCurve;
    use remus_math::vec::{Point2, Vec2, Vec3};

    /// A full torus is periodic in BOTH directions, so it has no boundary:
    /// its fundamental polygon (a b a⁻¹ b⁻¹) collapses both seams onto ONE
    /// vertex and every seam Line is zero-length. The extended-seam search
    /// finds nothing there, so the degenerate seam vertex must supply the
    /// seam u — otherwise a closed section circle on a torus never gets an
    /// anchor, its start vertex is arbitrary, and the band wires cannot
    /// share a VertexId with the partner face's hole wire.
    ///
    /// Geometry: torus R=10 ρ=2 seamed at (12,0,0) (u=0), cut by a concentric
    /// sphere of radius 10. The sections are the two circles at s=9.8,
    /// z=±1.98997; anchoring each at u=0 puts the shared vertex on the
    /// tube meridian through the seam.
    #[test]
    fn torus_section_circle_anchors_on_the_degenerate_seam_vertex() {
        use remus_math::surfaces::ToroidalSurface;
        use remus_topology::wire::Wire;

        let (rmaj, rmin) = (10.0, 2.0);
        let mut topo = Topology::new();
        let surface = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), rmaj, rmin).unwrap();

        // Faithful to `make_torus`: 1 vertex, 2 degenerate seam Lines,
        // wire a → b → a⁻¹ → b⁻¹.
        let v0 = topo.add_vertex(Vertex::new(Point3::new(rmaj + rmin, 0.0, 0.0), 1e-7));
        let ea = topo.add_edge(Edge::new(v0, v0, EdgeCurve::Line));
        let eb = topo.add_edge(Edge::new(v0, v0, EdgeCurve::Line));
        let wire = Wire::new(
            vec![
                OrientedEdge::new(ea, true),
                OrientedEdge::new(eb, true),
                OrientedEdge::new(ea, false),
                OrientedEdge::new(eb, false),
            ],
            true,
        )
        .unwrap();
        let wid = topo.add_wire(wire);
        let fid = topo.add_face(Face::new(wid, vec![], FaceSurface::Torus(surface)));
        let face = topo.face(fid).unwrap();

        // Both exact torus×sphere section circles.
        for z in [1.989_974_874_213_239_f64, -1.989_974_874_213_239] {
            let circle =
                Circle3D::new(Point3::new(0.0, 0.0, z), Vec3::new(0.0, 0.0, 1.0), 9.8).unwrap();
            let anchor = seam_anchor_on_circle(&topo, face, &circle)
                .expect("degenerate seam vertex must yield an anchor");
            // On the seam meridian (u = 0 ⇒ y = 0, x > 0) and on the circle.
            assert!(
                (anchor.x() - 9.8).abs() < 1e-9
                    && anchor.y().abs() < 1e-9
                    && (anchor.z() - z).abs() < 1e-9,
                "anchor {anchor:?} is not the u=0 point of the section circle at z={z}"
            );
        }
    }

    fn circle_wire_edge(
        trim: Option<(f64, f64)>,
        forward: bool,
    ) -> super::super::split_types::OrientedPCurveEdge {
        let circle =
            Circle3D::new(Point3::new(3.0, -2.0, 5.0), Vec3::new(0.0, 0.0, 1.0), 4.0).unwrap();
        let (native_start, native_end) = trim.map_or_else(
            || (circle.evaluate(0.0), circle.evaluate(1.0)),
            |(start, end)| (circle.evaluate(start), circle.evaluate(end)),
        );
        let (start_3d, end_3d) = if forward {
            (native_start, native_end)
        } else {
            (native_end, native_start)
        };
        super::super::split_types::OrientedPCurveEdge {
            curve_3d: EdgeCurve::Circle(circle),
            trim,
            pcurve: Curve2D::Line(Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap()),
            start_uv: Point2::new(0.0, 0.0),
            end_uv: Point2::new(1.0, 0.0),
            start_3d,
            end_3d,
            forward,
            source_edge_idx: None,
            pave_block_id: None,
            source_topo_edge: None,
        }
    }

    fn instantiate_test_edge(
        topo: &mut Topology,
        edge: &super::super::split_types::OrientedPCurveEdge,
    ) -> Result<(EdgeId, bool), AlgoError> {
        let start_id = topo.add_vertex(Vertex::new(edge.start_3d, 1e-7));
        let end_id = topo.add_vertex(Vertex::new(edge.end_3d, 1e-7));
        instantiate_wire_edge(
            topo,
            start_id,
            end_id,
            edge,
            1e-7,
            remus_math::context::DEFAULT_MAX_ENTITY_TOLERANCE,
        )
    }

    #[test]
    fn final_edge_writer_refuses_missing_and_mismatched_authority_without_allocating_edge() {
        let mut topo = Topology::new();
        let missing = circle_wire_edge(None, true);
        let start_id = topo.add_vertex(Vertex::new(missing.start_3d, 1e-7));
        let end_id = topo.add_vertex(Vertex::new(missing.end_3d, 1e-7));
        let edge_count = topo.num_edges();
        let error = instantiate_wire_edge(
            &mut topo,
            start_id,
            end_id,
            &missing,
            1e-7,
            remus_math::context::DEFAULT_MAX_ENTITY_TOLERANCE,
        )
        .expect_err("missing authority must refuse");
        assert!(matches!(error, AlgoError::FaceSplitFailed(_)));
        assert_eq!(topo.num_edges(), edge_count);

        let mut mismatch = circle_wire_edge(Some((0.2, 1.7)), true);
        mismatch.end_3d = Point3::new(20.0, 30.0, 40.0);
        let start_id = topo.add_vertex(Vertex::new(mismatch.start_3d, 1e-7));
        let end_id = topo.add_vertex(Vertex::new(mismatch.end_3d, 1e-7));
        let edge_count = topo.num_edges();
        let error = instantiate_wire_edge(
            &mut topo,
            start_id,
            end_id,
            &mismatch,
            1e-7,
            remus_math::context::DEFAULT_MAX_ENTITY_TOLERANCE,
        )
        .expect_err("endpoint mismatch must refuse");
        assert!(matches!(error, AlgoError::FaceSplitFailed(_)));
        assert_eq!(topo.num_edges(), edge_count);
    }

    /// Write a fitted section whose stored vertices sit `offset` off its
    /// ends, under the entity tolerance cap `cap`.
    fn write_offset_section(
        offset: f64,
        cap: f64,
    ) -> (Topology, Result<remus_topology::edge::EdgeId, AlgoError>) {
        let trim = (0.2, 0.8);
        let mut edge = circle_wire_edge(Some(trim), true);
        let points: Vec<_> = (0..=6)
            .map(|index| {
                let x = f64::from(index);
                Point3::new(x, 0.1 * x * x, 0.0)
            })
            .collect();
        let curve = interpolate(&points, 3).unwrap();
        edge.start_3d = ParametricCurve::evaluate(&curve, trim.0);
        edge.end_3d = ParametricCurve::evaluate(&curve, trim.1);
        edge.curve_3d = EdgeCurve::NurbsCurve(curve);
        let lift = Vec3::new(0.0, 0.0, offset);
        let mut topo = Topology::new();
        let start_id = topo.add_vertex(Vertex::new(edge.start_3d + lift, 1e-7));
        let end_id = topo.add_vertex(Vertex::new(edge.end_3d + lift, 1e-7));
        let written = instantiate_wire_edge(&mut topo, start_id, end_id, &edge, 1e-7, cap);
        (topo, written.map(|(id, _)| id))
    }

    /// The claim stored for such a section and its measured residual.
    fn instantiate_offset_section(offset: f64) -> (Option<f64>, f64) {
        let (topo, written) =
            write_offset_section(offset, remus_math::context::DEFAULT_MAX_ENTITY_TOLERANCE);
        let edge_id = written.unwrap();
        let stored = topo.edge(edge_id).unwrap();
        let (t0, t1) = stored.strict_domain().unwrap();
        let start = topo.vertex(stored.start()).unwrap().point();
        let end = topo.vertex(stored.end()).unwrap().point();
        let residual = [(t0, start), (t1, end)]
            .into_iter()
            .map(|(t, p)| (stored.curve().evaluate_with_endpoints(t, start, end) - p).length())
            .fold(0.0_f64, f64::max);
        (stored.tolerance(), residual)
    }

    #[test]
    fn final_edge_writer_claims_the_measured_endpoint_residual_within_the_weld_band() {
        // #1831: a fitted section span lands a few tolerances off its pave
        // vertices. The writer accepts it (weld band = 100 x tol) and must
        // then claim a tolerance that covers what it accepted.
        let (claim, residual) = instantiate_offset_section(4.9e-7);
        let claim = claim.expect("generated edges carry an explicit tolerance");
        assert!(residual > 1e-7);
        assert!(
            claim >= residual,
            "claim {claim:e} below residual {residual:e}"
        );
        assert!(
            claim - residual < 1e-12,
            "claim {claim:e} is not the residual {residual:e}"
        );

        // An exact edge keeps the operation tolerance.
        assert_eq!(instantiate_offset_section(0.0).0, Some(1e-7));
    }

    #[test]
    fn final_edge_writer_refuses_a_residual_above_the_entity_tolerance_cap() {
        let (topo, written) = write_offset_section(4.9e-7, 2e-7);
        let error = written.expect_err("the residual exceeds the cap");
        assert!(
            matches!(&error, AlgoError::FaceSplitFailed(reason)
                if reason.contains("above the entity tolerance cap")),
            "unexpected refusal: {error}"
        );
        assert_eq!(topo.num_edges(), 0);

        // The same section under a cap that covers it is stored.
        assert!(write_offset_section(4.9e-7, 6e-7).1.is_ok());
        // A section on its vertices never meets the cap.
        assert!(write_offset_section(0.0, 2e-7).1.is_ok());
    }

    #[test]
    fn final_edge_writer_does_not_widen_past_the_band_it_certified() {
        // A residual beyond the weld band was never certified by the
        // preflight (it measured the wire's own endpoints), so it is not
        // laundered into a claim: the strict readers keep refusing it.
        let (claim, residual) = instantiate_offset_section(5e-5);
        assert!(residual > 1e-5);
        assert_eq!(claim, Some(1e-7));
    }

    #[test]
    fn final_edge_writer_refuses_two_turn_circle_without_allocating_edge() {
        use std::f64::consts::TAU;

        let edge = circle_wire_edge(Some((0.0, 2.0 * TAU)), true);
        let mut topo = Topology::new();
        let seam = topo.add_vertex(Vertex::new(edge.start_3d, 1e-7));
        let edge_count = topo.num_edges();
        let error = instantiate_wire_edge(
            &mut topo,
            seam,
            seam,
            &edge,
            1e-7,
            remus_math::context::DEFAULT_MAX_ENTITY_TOLERANCE,
        )
        .expect_err("multi-turn authority must refuse");
        assert!(matches!(error, AlgoError::FaceSplitFailed(_)));
        assert_eq!(topo.num_edges(), edge_count);
    }

    #[test]
    fn final_edge_writer_preserves_reversed_major_wrapped_circle_range() {
        let trim = (5.5, 9.7);
        let edge = circle_wire_edge(Some(trim), false);
        let circle = match &edge.curve_3d {
            EdgeCurve::Circle(circle) => circle.clone(),
            EdgeCurve::Line
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => unreachable!(),
        };
        let mut topo = Topology::new();
        let (edge_id, forward) = instantiate_test_edge(&mut topo, &edge).unwrap();
        let stored = topo.edge(edge_id).unwrap();
        let start = topo.vertex(stored.start()).unwrap().point();
        let end = topo.vertex(stored.end()).unwrap().point();

        assert!(!forward);
        assert_eq!(stored.strict_domain().unwrap(), trim);
        assert_eq!(stored.tolerance(), Some(1e-7));
        assert!((start - circle.evaluate(trim.0)).length() < 1e-12);
        assert!((end - circle.evaluate(trim.1)).length() < 1e-12);
        assert!((end - edge.start_3d).length() < 1e-12);
        assert!((start - edge.end_3d).length() < 1e-12);
        let midpoint = stored
            .curve()
            .evaluate_with_endpoints((trim.0 + trim.1) * 0.5, start, end);
        assert!((midpoint - circle.evaluate((trim.0 + trim.1) * 0.5)).length() < 1e-12);
    }

    #[test]
    fn final_edge_writer_preserves_reversed_ellipse_range_with_reverse_storage() {
        let ellipse = Ellipse3D::new(
            Point3::new(-1.0, 3.0, 2.0),
            Vec3::new(0.0, 0.0, 1.0),
            5.0,
            2.0,
        )
        .unwrap();
        let trim = (0.4, 4.9);
        let transient = super::super::split_types::OrientedPCurveEdge {
            curve_3d: EdgeCurve::Ellipse(ellipse.clone()),
            trim: Some(trim),
            pcurve: Curve2D::Line(Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap()),
            start_uv: Point2::new(0.0, 0.0),
            end_uv: Point2::new(1.0, 0.0),
            start_3d: ellipse.evaluate(trim.1),
            end_3d: ellipse.evaluate(trim.0),
            forward: false,
            source_edge_idx: None,
            pave_block_id: None,
            source_topo_edge: None,
        };
        let mut topo = Topology::new();
        let (edge_id, forward) = instantiate_test_edge(&mut topo, &transient).unwrap();
        let stored = topo.edge(edge_id).unwrap();
        let stored_start = topo.vertex(stored.start()).unwrap().point();
        let stored_end = topo.vertex(stored.end()).unwrap().point();

        assert!(!forward);
        assert_eq!(stored.strict_domain().unwrap(), trim);
        assert!((stored_start - ellipse.evaluate(trim.0)).length() < 1e-12);
        assert!((stored_end - ellipse.evaluate(trim.1)).length() < 1e-12);
        assert!((stored_end - transient.start_3d).length() < 1e-12);
        assert!((stored_start - transient.end_3d).length() < 1e-12);
    }

    #[test]
    fn final_edge_writer_reverses_hyperbola_and_parabola_ranges_in_wire_order() {
        let curves = [
            EdgeCurve::Hyperbola(
                Hyperbola3D::with_axes(
                    Point3::new(1.0, 2.0, 3.0),
                    Vec3::new(0.0, 0.0, 1.0),
                    Vec3::new(1.0, 0.0, 0.0),
                    2.0,
                    1.5,
                )
                .unwrap(),
            ),
            EdgeCurve::Parabola(
                Parabola3D::with_axes(
                    Point3::new(-2.0, 1.0, 4.0),
                    Vec3::new(0.0, 1.0, 0.0),
                    Vec3::new(1.0, 0.0, 0.0),
                    1.25,
                )
                .unwrap(),
            ),
        ];
        let trim = (-0.6, 0.8);

        for curve in curves {
            let start = curve.evaluate_with_endpoints(
                trim.1,
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(0.0, 0.0, 0.0),
            );
            let end = curve.evaluate_with_endpoints(
                trim.0,
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(0.0, 0.0, 0.0),
            );
            let transient = super::super::split_types::OrientedPCurveEdge {
                curve_3d: curve.clone(),
                trim: Some(trim),
                pcurve: Curve2D::Line(
                    Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap(),
                ),
                start_uv: Point2::new(0.0, 0.0),
                end_uv: Point2::new(1.0, 0.0),
                start_3d: start,
                end_3d: end,
                forward: false,
                source_edge_idx: None,
                pave_block_id: None,
                source_topo_edge: None,
            };
            let mut topo = Topology::new();
            let (edge_id, forward) = instantiate_test_edge(&mut topo, &transient).unwrap();
            let stored = topo.edge(edge_id).unwrap();
            let stored_start = topo.vertex(stored.start()).unwrap().point();
            let stored_end = topo.vertex(stored.end()).unwrap().point();

            assert!(forward, "{} use must follow storage", curve.type_tag());
            assert_eq!(stored.strict_domain().unwrap(), (trim.1, trim.0));
            assert!((stored_start - start).length() < 1e-12);
            assert!((stored_end - end).length() < 1e-12);
            let midpoint = stored.curve().evaluate_with_endpoints(
                (trim.0 + trim.1) * 0.5,
                stored_start,
                stored_end,
            );
            let expected =
                curve.evaluate_with_endpoints((trim.0 + trim.1) * 0.5, stored_start, stored_end);
            assert!((midpoint - expected).length() < 1e-12);
        }
    }

    #[test]
    fn final_edge_writer_uses_nurbs_range_endpoints_as_orientation_authority() {
        let points: Vec<Point3> = (0..=6)
            .map(|index| {
                let x = f64::from(index);
                Point3::new(x, 0.1 * x * x, 0.0)
            })
            .collect();
        let nurbs = interpolate(&points, 3).unwrap();
        let trim = (0.2, 0.8);
        let start = ParametricCurve::evaluate(&nurbs, trim.0);
        let end = ParametricCurve::evaluate(&nurbs, trim.1);
        let transient = super::super::split_types::OrientedPCurveEdge {
            curve_3d: EdgeCurve::NurbsCurve(nurbs.clone()),
            trim: Some(trim),
            pcurve: Curve2D::Line(Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap()),
            start_uv: Point2::new(0.0, 0.0),
            end_uv: Point2::new(1.0, 0.0),
            start_3d: start,
            end_3d: end,
            // Some arrangement paths flip this use flag without reversing
            // the already-authoritative carried range and endpoints.
            forward: false,
            source_edge_idx: None,
            pave_block_id: None,
            source_topo_edge: None,
        };
        let mut topo = Topology::new();
        let (edge_id, forward) = instantiate_test_edge(&mut topo, &transient).unwrap();
        let stored = topo.edge(edge_id).unwrap();
        let stored_start = topo.vertex(stored.start()).unwrap().point();
        let stored_end = topo.vertex(stored.end()).unwrap().point();

        assert!(forward);
        assert_eq!(stored.strict_domain().unwrap(), trim);
        assert!((stored_start - start).length() < 1e-12);
        assert!((stored_end - end).length() < 1e-12);
        let midpoint = stored
            .curve()
            .evaluate_with_endpoints(0.5, stored_start, stored_end);
        assert!((midpoint - ParametricCurve::evaluate(&nurbs, 0.5)).length() < 1e-12);
    }

    #[test]
    fn final_edge_writer_reverses_nurbs_range_without_reversing_wire_storage() {
        let points: Vec<Point3> = (0..=6)
            .map(|index| {
                let x = f64::from(index);
                Point3::new(x, 0.1 * x * x, 0.0)
            })
            .collect();
        let nurbs = interpolate(&points, 3).unwrap();
        let trim = (0.2, 0.8);
        let start = ParametricCurve::evaluate(&nurbs, trim.1);
        let end = ParametricCurve::evaluate(&nurbs, trim.0);
        let transient = super::super::split_types::OrientedPCurveEdge {
            curve_3d: EdgeCurve::NurbsCurve(nurbs),
            trim: Some(trim),
            pcurve: Curve2D::Line(Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap()),
            start_uv: Point2::new(0.0, 0.0),
            end_uv: Point2::new(1.0, 0.0),
            start_3d: start,
            end_3d: end,
            forward: false,
            source_edge_idx: None,
            pave_block_id: None,
            source_topo_edge: None,
        };
        let mut topo = Topology::new();
        let (edge_id, forward) = instantiate_test_edge(&mut topo, &transient).unwrap();
        let stored = topo.edge(edge_id).unwrap();
        let stored_start = topo.vertex(stored.start()).unwrap().point();
        let stored_end = topo.vertex(stored.end()).unwrap().point();
        let reversed_trim = (trim.1, trim.0);

        assert!(forward);
        assert_eq!(stored.strict_domain().unwrap(), reversed_trim);
        assert!((stored_start - start).length() < 1e-12);
        assert!((stored_end - end).length() < 1e-12);
        assert!(
            (stored
                .curve()
                .evaluate_with_endpoints(reversed_trim.0, stored_start, stored_end)
                - start)
                .length()
                < 1e-12
        );
        assert!(
            (stored
                .curve()
                .evaluate_with_endpoints(reversed_trim.1, stored_start, stored_end)
                - end)
                .length()
                < 1e-12
        );
    }

    #[test]
    fn final_edge_writer_keeps_lines_trimless() {
        let mut edge = circle_wire_edge(Some((0.2, 1.7)), false);
        edge.curve_3d = EdgeCurve::Line;
        let mut topo = Topology::new();
        let (edge_id, forward) = instantiate_test_edge(&mut topo, &edge).unwrap();
        let stored = topo.edge(edge_id).unwrap();
        assert!(forward);
        assert_eq!(stored.trim(), None);
        assert_eq!(stored.strict_domain().unwrap(), (0.0, 1.0));
    }

    #[test]
    fn registry_presplit_ignores_other_pave_blocks() {
        let pcurve =
            Curve2D::Line(Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
        let section = crate::builder::split_types::SectionEdge {
            curve_3d: EdgeCurve::Line,
            trim: None,
            pcurve_a: pcurve.clone(),
            pcurve_b: pcurve,
            start: Point3::new(0.0, 0.0, 0.0),
            end: Point3::new(1.0, 0.0, 0.0),
            start_uv_a: None,
            end_uv_a: None,
            start_uv_b: None,
            end_uv_b: None,
            target_face: None,
            pave_block_id: Some(7),
        };
        let registry: remus_math::det_hash::DetHashMap<_, _> = [
            (7, vec![Point3::new(0.5, 0.0, 0.0)]),
            (99, vec![Point3::new(0.25, 0.0, 0.0)]),
        ]
        .into_iter()
        .collect();

        let pieces = presplit_sections_at_registry(&[section], &registry, &[], 1e-7);

        assert_eq!(pieces.len(), 2);
        assert!((pieces[0].end - Point3::new(0.5, 0.0, 0.0)).length() < 1e-9);
    }

    #[test]
    fn registry_presplit_preserves_reversed_wrapped_ellipse_authority() {
        let ellipse = Ellipse3D::new(
            Point3::new(2.0, -3.0, 1.0),
            Vec3::new(0.0, 0.0, 1.0),
            6.0,
            2.5,
        )
        .unwrap();
        let trim = (7.0, 5.5);
        let cut = 6.4;
        let pcurve =
            Curve2D::Line(Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
        let section = crate::builder::split_types::SectionEdge {
            curve_3d: EdgeCurve::Ellipse(ellipse.clone()),
            trim: Some(trim),
            pcurve_a: pcurve.clone(),
            pcurve_b: pcurve,
            start: ellipse.evaluate(trim.0),
            end: ellipse.evaluate(trim.1),
            start_uv_a: None,
            end_uv_a: None,
            start_uv_b: None,
            end_uv_b: None,
            target_face: None,
            pave_block_id: None,
        };
        let registry: remus_math::det_hash::DetHashMap<_, _> =
            std::iter::once((3, vec![ellipse.evaluate(cut)])).collect();

        let pieces = presplit_sections_at_registry(&[section], &registry, &[], 1e-7);

        assert_eq!(pieces.len(), 2);
        assert_eq!(pieces[0].trim, Some((trim.0, cut)));
        assert_eq!(pieces[1].trim, Some((cut, trim.1)));
        for piece in &pieces {
            let (t0, t1) = piece.trim.unwrap();
            assert!((ellipse.evaluate(t0) - piece.start).length() < 1e-9);
            assert!((ellipse.evaluate(t1) - piece.end).length() < 1e-9);
            let midpoint = ellipse.evaluate(0.5 * (t0 + t1));
            assert!(midpoint.x().is_finite() && midpoint.y().is_finite());
        }
    }

    #[test]
    fn closed_rim_chord_crossing_keeps_seam_angle_hit() {
        // A diameter chord of a closed cap rim crosses it twice; one of the
        // crossings lands exactly at the rim's seam angle. The closed-rim
        // path must keep BOTH (the major-arc complement filter used to drop
        // the seam-angle hit, costing the cap its half-disc split).
        let circle =
            Circle3D::new(Point3::new(10.0, 10.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 3.0).unwrap();
        let seam = remus_math::traits::ParametricCurve::evaluate(&circle, 0.0);
        let hits = arc_segment_crossings(
            &EdgeCurve::Circle(circle),
            seam,
            seam,
            true,
            Some((0.0, std::f64::consts::TAU)),
            Point3::new(20.0, 10.0, 0.0),
            Point3::new(0.0, 10.0, 0.0),
            1e-7,
            None,
        );
        assert_eq!(hits.len(), 2, "both chord crossings must survive");
        let xs: Vec<f64> = hits.iter().map(|(p, _)| p.x()).collect();
        assert!(
            xs.iter().any(|&x| (x - 13.0).abs() < 1e-6)
                && xs.iter().any(|&x| (x - 7.0).abs() < 1e-6),
            "expected crossings at x=7 and x=13, got {xs:?}"
        );
    }

    #[test]
    fn trimmed_nurbs_boundary_crossing_uses_true_curve_span() {
        let points: Vec<Point3> = (0..=6)
            .map(|k| {
                let x = f64::from(k);
                Point3::new(x, 0.1 * x * x, 0.0)
            })
            .collect();
        let nurbs = interpolate(&points, 3).unwrap();
        let edge_start = ParametricCurve::evaluate(&nurbs, 0.2);
        let edge_end = ParametricCurve::evaluate(&nurbs, 0.8);
        let expected = ParametricCurve::evaluate(&nurbs, 0.43);

        let hits = arc_segment_crossings(
            &EdgeCurve::NurbsCurve(nurbs),
            edge_start,
            edge_end,
            false,
            Some((0.2, 0.8)),
            Point3::new(expected.x(), -10.0, 0.0),
            Point3::new(expected.x(), 10.0, 0.0),
            1e-7,
            Some(Vec3::new(0.0, 0.0, 1.0)),
        );

        assert_eq!(hits.len(), 1);
        assert!((hits[0].0 - expected).length() < 1e-7);
    }
    #[test]
    fn copied_boundary_retains_source_tolerance_without_inflating_it() {
        let curve = interpolate(
            &[
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(0.5, 0.2, 0.0),
                Point3::new(1.0, 0.0, 0.0),
            ],
            2,
        )
        .unwrap();
        let start = Point3::new(0.0, 4e-5, 0.0);
        let end = Point3::new(1.0, 0.0, 0.0);
        let mut topo = Topology::new();
        let a = topo.add_vertex(Vertex::new(start, 1e-7));
        let b = topo.add_vertex(Vertex::new(end, 1e-7));
        let mut source =
            Edge::with_tolerance(a, b, EdgeCurve::NurbsCurve(curve.clone()), Some(5e-5));
        source.set_trim(Some((0.0, 1.0)));
        let source_id = topo.add_edge(source);
        let mut transient = super::super::split_types::OrientedPCurveEdge {
            curve_3d: EdgeCurve::NurbsCurve(curve),
            trim: Some((0.0, 1.0)),
            pcurve: Curve2D::Line(Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap()),
            start_uv: Point2::new(0.0, 0.0),
            end_uv: Point2::new(1.0, 0.0),
            start_3d: start,
            end_3d: end,
            forward: true,
            source_edge_idx: None,
            pave_block_id: None,
            source_topo_edge: None,
        };
        assert!(instantiate_test_edge(&mut topo, &transient).is_err());
        transient.source_topo_edge = Some(source_id.index());
        let (id, _) = instantiate_test_edge(&mut topo, &transient).unwrap();
        assert_eq!(topo.edge(id).unwrap().tolerance(), Some(5e-5));
        transient.start_3d = Point3::new(0.0, 6e-5, 0.0);
        assert!(instantiate_test_edge(&mut topo, &transient).is_err());
    }
}

#[cfg(test)]
mod helper_oracle_tests;

/// Whether `face_id` is a complete torus: a toroidal face with no inner wires
/// whose outer wire is only the degenerate seam `Line` edges of the
/// fundamental polygon (each starting and ending at the one seam vertex).
pub fn closed_torus_face(topo: &Topology, face_id: FaceId) -> Result<bool, AlgoError> {
    let face = topo.face(face_id)?;
    if !matches!(face.surface(), FaceSurface::Torus(_)) || !face.inner_wires().is_empty() {
        return Ok(false);
    }
    let wire = topo.wire(face.outer_wire())?;
    if wire.edges().is_empty() {
        return Ok(false);
    }
    for oriented in wire.edges() {
        let edge = topo.edge(oriented.edge())?;
        if edge.start() != edge.end() || !matches!(edge.curve(), EdgeCurve::Line) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether `section` is a closed curved loop of real length: its ends meet
/// and its midpoint lies away from them.
fn closed_section_loop(section: &SectionEdge, tol: f64) -> bool {
    if matches!(section.curve_3d, EdgeCurve::Line) || (section.start - section.end).length() > tol {
        return false;
    }
    let (t0, t1) = section.domain();
    let mid =
        section
            .curve_3d
            .evaluate_with_endpoints(f64::midpoint(t0, t1), section.start, section.end);
    (mid - section.start).length() > tol
}
