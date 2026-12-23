// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Thin wrappers around `remus-blend` for the operations API.

/// The boss-corner record a fitted carrier holds, when the cap reader trusts
/// it: the check the STEP writer and reader apply before they keep a record.
pub use remus_blend::cap_reblend::verified_corner_record;
use remus_blend::chamfer_builder::ChamferBuilder;
use remus_blend::fillet_builder::FilletBuilder;
pub use remus_blend::{BlendEngine, BlendError, BlendFaceOrigins, BlendResult, BlendSkip};
use remus_math::compact_sort::CompactSort;
use remus_math::context::OperationContext;
use remus_math::det_hash::{DetHashMap, DetHashSet};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use crate::OperationsError;
use crate::evolution::EvolutionMap;
use crate::fillet::RollingBallMode;

pub(crate) mod preview_checks;
mod refusal_location;
pub(crate) mod ridge_continuation;
mod rim_clearance;
#[cfg(not(target_arch = "wasm32"))]
pub(crate) use rim_clearance::loose_bound;
mod runout_clearance;

pub use refusal_location::{RefusalSite, locate_blend_refusal};

thread_local! {
    static DISPLAY_ONLY_BLENDS: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Build blends for display only: skip the two measuring postconditions.
///
/// A live preview rebuilds a blend for every step of a drag, and on a body
/// with curved faces nearly all of that time goes to two checks rather than
/// to the blend: the volume oracle (`validate_blend_volume`), which
/// tessellates the whole result finely, and the convex material guard, which
/// classifies thousands of sample points against input and result. With this
/// switch on, every blend on this thread skips both (and the guard's rebuild).
/// The structural checks still run: the result covers every named edge, has
/// a closed outer shell and no validation error the input did not have.
///
/// Face moves and cylinder resizes (`push_pull`, `prepared_move`, the
/// blend-aware translation and the blend-group resize routes) follow the
/// same switch: they keep their analytic refusals and structural checks
/// (swept-region and clearance bounds, unchanged entity counts, closed
/// shells) and skip strict validation, their volume oracles and the
/// whole-body mesh closure. A blend-group resize re-fillets as a preview
/// frame does (`Gate::Preview`).
///
/// A result built this way is for display only. Keeping it requires a rebuild
/// with the switch off, or completion of the exact deferred guards on a private
/// candidate (prepared group edits), since an unchecked band can look plausible.
pub fn set_display_only_blends(enabled: bool) {
    DISPLAY_ONLY_BLENDS.with(|flag| flag.set(enabled));
}

/// Run `f` with [`set_display_only_blends`] on, restoring the previous
/// setting afterwards however `f` ends.
pub(crate) fn display_only_scope<T>(f: impl FnOnce() -> T) -> T {
    struct Restore(bool);
    impl Drop for Restore {
        fn drop(&mut self) {
            set_display_only_blends(self.0);
        }
    }
    let _restore = Restore(display_only_blends());
    set_display_only_blends(true);
    f()
}

/// Whether [`set_display_only_blends`] is on for this thread.
#[must_use]
pub fn display_only_blends() -> bool {
    DISPLAY_ONLY_BLENDS.with(std::cell::Cell::get)
}

/// Run a blend attempt transactionally: on any failure, roll the arena back
/// to its pre-attempt state.
///
/// The blend engines mutate shared topology in place — `trim_face`'s
/// `propagate_split` rewrites the wires of every face referencing a split
/// edge, and the stitched assembly rewrites cap wires. A failure partway
/// through therefore leaves the INPUT solid mutated: trimmed side faces,
/// arcs where sharp corners were, and free edges from half-applied splits.
/// A caller that reports the failure and keeps using its original solid
/// handle (as the OpenZCAD adapter does) then ships a corrupted body that
/// meshes with holes. Snapshot/restore makes a failed blend a true no-op.
///
/// Handle slots are preserved so IDs handed out before the attempt stay
/// valid after a rollback.
fn transactional<T>(
    topo: &mut Topology,
    attempt: impl FnOnce(&mut Topology) -> Result<T, OperationsError>,
) -> Result<T, OperationsError> {
    // Every engine attempt starts at a safe point: a governed blend that was
    // cancelled or spent its budget refuses here instead of starting another
    // engine (`remus_blend::governor`; a no-op when ungoverned).
    remus_blend::governor::checkpoint()?;
    preview_checks::transaction(topo, attempt)
}

/// Collapse repeated seed edges, keeping the caller's order.
///
/// Selections are routinely assembled from face adjacency, where every shared
/// edge is named once per face; a repeat carries no extra information about the
/// geometry, so it is dropped rather than refused. First occurrence wins
/// because blend results depend on the order the seeds are walked in.
fn dedup_seed_edges(edges: &[EdgeId]) -> Vec<EdgeId> {
    let mut seen = std::collections::HashSet::with_capacity(edges.len());
    let mut unique = Vec::with_capacity(edges.len());
    for &edge in edges {
        if seen.insert(edge) {
            unique.push(edge);
        }
    }
    unique
}

/// Two straight edges must share a positive length, not just a vertex.
/// Test collinearity in both projections containing an axis of overlap.
/// No distance allowance: even a very narrow gap separates two ridges.
fn share_line_segment(
    [a, b]: [remus_math::vec::Point3; 2],
    [c, d]: [remus_math::vec::Point3; 2],
) -> bool {
    use remus_math::predicates::orient2d;
    use remus_math::vec::{Point2, Point3};

    let Some(axis) = (0..3).find(|&i| {
        a.0[i].min(b.0[i]).max(c.0[i].min(d.0[i])) < a.0[i].max(b.0[i]).min(c.0[i].max(d.0[i]))
    }) else {
        return false;
    };
    (0..3).filter(|&i| i != axis).all(|i| {
        let project = |p: Point3| Point2::new(p.0[axis], p.0[i]);
        [c, d]
            .into_iter()
            .all(|p| orient2d(project(a), project(b), project(p)) == 0.)
    })
}

/// Validate before any engine or fallback can build a subset of a request.
/// Distinct edge IDs can each name two faces yet occupy the same segment.
/// At such a self-contact there is no unique pair of faces to blend.
///
/// The only defensible ceiling on a blend selection is the body itself.
/// "Blend every edge" is everyday work — baseplates, heat sinks, lattices run
/// to hundreds or thousands of edges — so it must be admissible by
/// construction, while a de-duplicated selection larger than the solid's own
/// edge count cannot be naming its geometry and is bounded input abuse.
///
/// Call with an already de-duplicated selection.
fn validate_seed_selection(
    topo: &Topology,
    solid: SolidId,
    operation: &str,
    edges: &[EdgeId],
) -> Result<(), OperationsError> {
    use remus_math::aabb::Aabb3;
    use remus_math::bvh::Bvh;

    // Count and visit the solid's edges in stable order, including cavities.
    let incident = remus_topology::explorer::edge_to_face_map(topo, solid)?;
    let available = incident.len();
    if edges.len() > available {
        return Err(OperationsError::InvalidInput {
            reason: format!(
                "{operation} selection names {} distinct edges but the solid has {available}",
                edges.len()
            ),
        });
    }

    let refuse = |edge: EdgeId| OperationsError::InvalidInput {
        reason: format!(
            "{operation} edge {} lies on a self-contact shared by four faces",
            edge.index()
        ),
    };
    // Index only selected straight segments. Even a whole-body selection
    // need only compare overlapping boxes, and a curved selection stops here.
    let mut lines = Vec::new();
    let mut bounds = Vec::new();
    for &edge in edges {
        let Some(SeedCarrier::Line(a, b)) = SeedCarrier::of(topo, edge) else {
            continue;
        };
        let Some(faces) = incident.get(&edge.index()) else {
            continue;
        };
        if a == b {
            continue;
        }
        if faces.len() >= 4 && faces.iter().collect::<DetHashSet<_>>().len() >= 4 {
            return Err(refuse(edge));
        }
        if let &[first, second] = faces.as_slice()
            && first != second
        {
            bounds.push((lines.len(), Aabb3::from_points([a, b])));
            lines.push((edge, [a, b], first, second));
        }
    }
    if lines.is_empty() {
        return Ok(());
    }
    let tree = Bvh::build(&bounds);
    let mut hits = Vec::new();
    for (index, faces) in incident {
        let &[left, right] = faces.as_slice() else {
            continue;
        };
        if left == right {
            continue;
        }
        let Some(SeedCarrier::Line(c, d)) = topo
            .edge_id_from_index(index)
            .and_then(|id| SeedCarrier::of(topo, id))
        else {
            continue;
        };
        tree.query_overlap_into(&Aabb3::from_points([c, d]), &mut hits);
        for &hit in &hits {
            let (edge, segment, first, second) = lines[hit];
            if !faces.contains(&first)
                && !faces.contains(&second)
                && share_line_segment(segment, [c, d])
            {
                return Err(refuse(edge));
            }
        }
    }
    Ok(())
}

/// Classify a blended edge as convex (material on the inside of the dihedral)
/// or concave, by testing a point just inside the inward normal bisector.
///
/// Returns `None` when the edge's neighbourhood cannot be classified
/// (non-manifold edge, degenerate normals, on-boundary sample).
///
/// `adjacency` must be the solid's own edge-to-face index and `classifier`
/// must be built for the same solid with deflection `0.01` and tolerance
/// `1e-7`. Callers classifying several edges share both: the classifier
/// tessellates the solid once and reuses that mesh for every probe point,
/// where a one-shot robust classification rebuilt it per point. Each verdict
/// is the one the one-shot classification reaches.
pub(crate) fn edge_is_convex(
    topo: &Topology,
    adjacency: &remus_topology::adjacency::AdjacencyIndex,
    edge: EdgeId,
    probe: f64,
    classifier: &mut crate::classify::RobustClassifier<'_>,
) -> Result<Option<bool>, OperationsError> {
    let faces = adjacency.faces_for_edge(edge);
    if faces.len() != 2 {
        return Ok(None);
    }
    let Ok(e) = topo.edge(edge) else {
        return Ok(None);
    };
    let (Ok(start_vertex), Ok(end_vertex)) = (topo.vertex(e.start()), topo.vertex(e.end())) else {
        return Ok(None);
    };
    let start = start_vertex.point();
    let end = end_vertex.point();

    // For planar faces, use only the two boundary edges incident to the
    // target edge.  Looking at the complete face boundary makes this local
    // property depend on unrelated holes or distant concave portions.
    let (Ok(face1_data), Ok(face2_data)) = (topo.face(faces[0]), topo.face(faces[1])) else {
        return Ok(None);
    };
    if let (FaceSurface::Plane { normal: n1, .. }, FaceSurface::Plane { normal: n2, .. }) =
        (face1_data.surface(), face2_data.surface())
    {
        let inward1 = if face1_data.is_reversed() { *n1 } else { -*n1 };
        let inward2 = if face2_data.is_reversed() { *n2 } else { -*n2 };
        let local_witness = |face: &remus_topology::face::Face,
                             other_normal: remus_math::vec::Vec3|
         -> Option<f64> {
            for wire_id in
                std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                let wire = topo.wire(wire_id).ok()?;
                let edges = wire.edges();
                let Some(index) = edges.iter().position(|oriented| oriented.edge() == edge) else {
                    continue;
                };
                let mut extreme = 0.0_f64;
                for neighbor in [
                    edges[(index + edges.len() - 1) % edges.len()].edge(),
                    edges[(index + 1) % edges.len()].edge(),
                ] {
                    let neighbor = topo.edge(neighbor).ok()?;
                    for vertex in [neighbor.start(), neighbor.end()] {
                        if vertex != e.start() && vertex != e.end() {
                            let signed =
                                other_normal.dot(topo.vertex(vertex).ok()?.point() - start);
                            if signed.abs() > extreme.abs() {
                                extreme = signed;
                            }
                        }
                    }
                }
                return Some(extreme);
            }
            None
        };
        let (Some(w1), Some(w2)) = (
            local_witness(face1_data, inward2),
            local_witness(face2_data, inward1),
        ) else {
            return Ok(None);
        };
        if w1.abs() > 1e-9 && w2.abs() > 1e-9 {
            return Ok(Some(!(w1 < -1e-9 && w2 < -1e-9)));
        }
    }

    let mid = e.curve().evaluate_with_endpoints(
        if matches!(e.curve(), EdgeCurve::Line) {
            0.5
        } else {
            let (t0, t1) = crate::authoritative_edge_domain(e, "blend convexity classification")?;
            f64::midpoint(t0, t1)
        },
        start,
        end,
    );

    let outward = |fid: remus_topology::face::FaceId| {
        let face = topo.face(fid).ok()?;
        let (u, v) = face.surface().project_point(mid)?;
        let n = face.surface().normal(u, v);
        let n = if face.is_reversed() { -n } else { n };
        n.normalize().ok()
    };
    let Some(n1) = outward(faces[0]) else {
        return Ok(None);
    };
    let Some(n2) = outward(faces[1]) else {
        return Ok(None);
    };
    let Ok(bisector) = (n1 + n2).normalize() else {
        return Ok(None);
    };

    // Step inward along the bisector. Inside the material ⇒ convex edge.
    let sample = mid - bisector * probe;
    let Ok(classification) = classifier.classify(sample) else {
        return Ok(None);
    };
    Ok(match classification {
        crate::classify::PointClassification::Inside => Some(true),
        crate::classify::PointClassification::Outside => Some(false),
        crate::classify::PointClassification::OnBoundary => None,
    })
}

/// Classify an edge as convex or concave by stepping across it rather than
/// into it: from the edge's midpoint along the difference of its two faces'
/// outward normals, both ways. Both steps leave the material at a convex
/// edge (each lands beyond one face's tangent plane) and both stay in it at
/// a concave one. Unlike a step along the normals' bisector, which stays in
/// the material either way, the verdict does not depend on which side of
/// the edge the probe started.
///
/// Returns `None` when the two steps disagree or a face normal cannot be
/// evaluated at the midpoint.
fn edge_is_convex_across(
    topo: &Topology,
    adjacency: &remus_topology::adjacency::AdjacencyIndex,
    edge: EdgeId,
    step: f64,
    classifier: &mut crate::classify::RobustClassifier<'_>,
) -> Result<Option<bool>, OperationsError> {
    let faces = adjacency.faces_for_edge(edge);
    if faces.len() != 2 {
        return Ok(None);
    }
    let e = topo.edge(edge)?;
    let (start, end) = (
        topo.vertex(e.start())?.point(),
        topo.vertex(e.end())?.point(),
    );
    let t = if matches!(e.curve(), EdgeCurve::Line) {
        0.5
    } else {
        let (t0, t1) = crate::authoritative_edge_domain(e, "blend convexity classification")?;
        f64::midpoint(t0, t1)
    };
    let mid = e.curve().evaluate_with_endpoints(t, start, end);
    let outward = |fid: FaceId| {
        let face = topo.face(fid).ok()?;
        // A plane has no UV projection; its normal is its own.
        let surface = face.surface();
        let n = match surface {
            FaceSurface::Plane { normal, .. } => *normal,
            FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Nurbs(_) => {
                let (u, v) = surface.project_point(mid)?;
                surface.normal(u, v)
            }
        };
        let n = if face.is_reversed() { -n } else { n };
        n.normalize().ok()
    };
    let (Some(n1), Some(n2)) = (outward(faces[0]), outward(faces[1])) else {
        return Ok(None);
    };
    let Ok(across) = (n1 - n2).normalize() else {
        return Ok(None);
    };
    let mut inside = [false; 2];
    for (slot, sign) in inside.iter_mut().zip([1.0, -1.0]) {
        let Ok(classification) = classifier.classify(mid + across * (sign * step)) else {
            return Ok(None);
        };
        *slot = match classification {
            crate::classify::PointClassification::Inside => true,
            crate::classify::PointClassification::Outside => false,
            crate::classify::PointClassification::OnBoundary => return Ok(None),
        };
    }
    Ok(match inside {
        [false, false] => Some(true),
        [true, true] => Some(false),
        _ => None,
    })
}

/// The size a blend was asked for, as the volume oracle needs it.
#[derive(Debug, Clone, Copy)]
pub(crate) enum BlendSize {
    /// Constant-radius fillet.
    Fillet {
        /// The requested radius.
        radius: f64,
    },
    /// Variable-radius fillet: the law's extremes over the selection.
    VariableFillet {
        /// Smallest radius the law reaches.
        min_radius: f64,
        /// Largest radius the law reaches.
        max_radius: f64,
    },
    /// Two-distance chamfer, `d1` along one face and `d2` along the other.
    Chamfer {
        /// Setback along the first face.
        d1: f64,
        /// Setback along the second face.
        d2: f64,
    },
}

impl BlendSize {
    /// How far from an edge the blend can reach: the upper-bound scale.
    const fn reach(self) -> f64 {
        match self {
            Self::Fillet { radius } => radius,
            Self::VariableFillet { max_radius, .. } => max_radius,
            Self::Chamfer { d1, d2 } => d1.max(d2),
        }
    }

    /// A lower bound on the cross-section area the blend moves on an edge
    /// whose outward normals meet at angle `phi` (0 = tangent, π/2 = a right
    /// angle). Exact for planar faces below the clamp; a strict under-estimate
    /// above it and everywhere the faces curve.
    fn min_section_area(self, phi: f64) -> f64 {
        // The fillet section grows without bound as the edge sharpens; clamp
        // the angle so a knife edge asks for a finite, still-valid minimum.
        let phi = phi.clamp(0.0, 2.0 * std::f64::consts::FRAC_PI_3);
        match self {
            Self::Fillet { radius } => radius * radius * ((0.5 * phi).tan() - 0.5 * phi),
            Self::VariableFillet { min_radius, .. } => {
                min_radius * min_radius * ((0.5 * phi).tan() - 0.5 * phi)
            }
            Self::Chamfer { d1, d2 } => 0.5 * d1 * d2 * phi.sin(),
        }
    }
}

/// The input-only facts the blend postconditions read, each computed at most
/// once: the part-scaled validation options and the input's per-check error
/// magnitudes.
///
/// [`validate_blend_solid_against_input`] and [`validate_blend_volume`] run
/// back to back on one topology state, and each recomputed both: an
/// edge-length pass over the input and a whole-solid validation of it. Both
/// are deterministic functions of that state, so the value the first check
/// computes is the one the second would, and an error still surfaces from
/// the first check that computes the fact. The borrow on the topology keeps
/// a baseline from outliving the state it describes.
pub(crate) struct BlendBaseline<'a> {
    topo: &'a Topology,
    input: SolidId,
    options: Option<remus_check::validate::ValidateOptions>,
    magnitudes: Option<std::collections::HashMap<remus_check::validate::CheckId, f64>>,
}

impl<'a> BlendBaseline<'a> {
    /// A baseline for blends of `input` in the current topology state.
    pub(crate) const fn new(topo: &'a Topology, input: SolidId) -> Self {
        Self {
            topo,
            input,
            options: None,
            magnitudes: None,
        }
    }

    /// [`postcondition_options`] of the input.
    fn options(&mut self) -> Result<&remus_check::validate::ValidateOptions, OperationsError> {
        match self.options {
            Some(ref options) => Ok(options),
            None => Ok(self
                .options
                .insert(postcondition_options(self.topo, self.input)?)),
        }
    }

    /// [`error_magnitudes`] of the input under [`Self::options`].
    fn magnitudes(
        &mut self,
    ) -> Result<&std::collections::HashMap<remus_check::validate::CheckId, f64>, OperationsError>
    {
        if let Some(ref magnitudes) = self.magnitudes {
            Ok(magnitudes)
        } else {
            let (topo, input) = (self.topo, self.input);
            let magnitudes = error_magnitudes(topo, input, self.options()?)?;
            Ok(self.magnitudes.insert(magnitudes))
        }
    }
}

/// The convexity of each blended edge the volume sign rule can decide.
///
/// Each edge asks the exact classifier first: the prepared analytic ray vote
/// ([`crate::query::ConcavityProbe`]), the authority the robust mesh
/// classifier itself defers to whenever its winding number is ambiguous. It
/// answers the four material-quadrant probes from the input's own surfaces,
/// so its cost does not grow with the body's size. The robust classifier
/// tessellated the whole input at an absolute 0.01 deflection for these few
/// probes — 271 k triangles for an r 73.5 sphere carrying a boss, rebuilt for
/// every attempt because it overflows the scoped mesh memo — and that mesh
/// and its winding sums were 90% of such a fillet's time.
///
/// A probe that comes out on the far side of a plate thinner than itself
/// reads a post's foot as a corner. So the edge's own two faces are asked as
/// well, by their outward normals and the sides of the edge they lie on. That
/// reading depends on nothing behind them, but it does on the winding of the
/// input's wires, which need not be right. Where the two differ, the closest
/// probe that can tell decides.
///
/// An edge the exact probe cannot classify (an error from a trim it cannot
/// sample) is retried on the robust mesh classifier, built at most once, so
/// every edge that was classified before still is.
fn blended_edge_convexities(
    topo: &Topology,
    input_solid: SolidId,
    adjacency: &remus_topology::adjacency::AdjacencyIndex,
    edges: &[EdgeId],
    reach: f64,
) -> Vec<bool> {
    use crate::query::EdgeConcavity;

    // The classifier refuses to guess when the probe overshoots the local
    // geometry (`probe > local_scale/4` → Unknown) — which is exactly what an
    // absurd radius does (r=50 on a 10 mm edge). Retry at shrinking probes so
    // an oversized blend still gets classified and the sign rule still fires;
    // a genuinely ambiguous edge keeps its Unknown verdict and stays excluded.
    let probes = [reach * 0.25, reach * 0.25 / 64.0, reach * 0.25 / 4096.0];
    // `Some(answer)` ends the probe sequence; `None` tries a smaller probe.
    let decide = |verdict: EdgeConcavity| match verdict {
        EdgeConcavity::Convex => Some(Some(true)),
        EdgeConcavity::Concave => Some(Some(false)),
        EdgeConcavity::Tangent => Some(None),
        EdgeConcavity::Unknown => None,
    };
    // The answer of a probe sequence for an edge its faces read as `faces`.
    let settle =
        |faces: Option<bool>,
         verdict_at: &mut dyn FnMut(f64) -> Result<EdgeConcavity, crate::OperationsError>|
         -> Result<Option<bool>, crate::OperationsError> {
            let mut closest = None;
            for probe in probes {
                match decide(verdict_at(probe)?) {
                    Some(Some(convex)) => {
                        closest = Some(convex);
                        if faces.is_none_or(|faces| faces == convex) {
                            break;
                        }
                    }
                    Some(None) if closest.is_none() => return Ok(None),
                    Some(None) => break,
                    None => {}
                }
            }
            Ok(closest)
        };
    let mut exact = crate::query::ConcavityProbe::new(topo, input_solid);
    let mut robust: Option<crate::classify::RobustClassifier<'_>> = None;
    edges
        .iter()
        .filter_map(|&edge| {
            // Non-manifold or a self-seam: Unknown on either classifier.
            let [face_a, face_b] = *adjacency.faces_for_edge(edge) else {
                return None;
            };
            if face_a == face_b {
                return None;
            }
            let faces = remus_blend::query::edge_material_frames_at(topo, edge, face_a, face_b)
                .ok()
                .flatten()
                .and_then(|frames| frames.concave())
                .map(|concave| !concave);
            if let Ok(answer) = settle(faces, &mut |probe| {
                exact.concavity(edge, face_a, face_b, probe)
            }) {
                return answer;
            }
            let classifier = robust.get_or_insert_with(|| {
                crate::classify::RobustClassifier::new(topo, input_solid, 0.01, 1.0e-7)
            });
            settle(faces, &mut |probe| {
                crate::query::edge_concavity_with(topo, adjacency, edge, probe, classifier)
            })
            .ok()
            .flatten()
        })
        .collect()
}

/// Reject a blend whose volume change is geometrically impossible.
///
/// A blend only moves material inside a bounded tube around each edge the
/// engine actually blends. Its radius is not generally the requested fillet
/// radius: at a shallow dihedral, the contact setback is larger. For effective
/// outward-normal angle `theta`, the convex and concave centre offsets are
/// bounded by `size / cos(theta/2)` and `size / sin(theta/2)`, respectively.
/// The magnitude guard uses the larger because a local convexity classifier
/// can itself be indeterminate. A fillet seed expands across its complete G1
/// chain, so the bound covers that chain rather than only the caller-named
/// segment. Each edge contributes the volume of a capsule at the
/// angle-adjusted reach; summing capsules is conservative even where
/// neighbouring capsules overlap. The sign is fixed by convexity: rounding a
/// convex edge cuts material away, a concave one fills it in. A result that
/// breaks either rule is wrong even when it is a topologically valid closed
/// solid — the failure mode a wrong-side trim produces, which the shell and
/// Euler checks alone accept.
///
/// The same convexity that fixes the sign also fixes a floor: on edges whose
/// dihedral is known, a blend of this size must move at least the material
/// its own cross-section sweeps along them. A closed, well-wound result that
/// left the input's volume untouched is a no-op wearing a fresh handle, and
/// this is the only oracle that can see it. Δ is a difference between two
/// measurements of nearly the same body, so the tessellation error the two
/// share cancels and the floor stays meaningful on a small blend — the noise
/// gate excuses only a blend too small for its own strip to register.
///
/// `pub(crate)` so the legacy v1 engines (`fillet::fillet`,
/// `fillet::fillet_variable`, `fillet::fillet_rolling_ball_with_origins`)
/// apply the same oracle: they are public API and must be fail-closed even
/// when called without the v2 dispatcher's guards. `baseline` describes the
/// input solid in the current topology state.
#[allow(clippy::too_many_lines)]
pub(crate) fn validate_blend_volume(
    baseline: &mut BlendBaseline<'_>,
    operation: &'static str,
    result_solid: SolidId,
    edges: &[EdgeId],
    size: BlendSize,
) -> Result<(), OperationsError> {
    if display_only_blends() {
        preview_checks::volume(baseline, operation, result_solid, edges, size);
        return Ok(());
    }
    let _span = crate::performance::span("blend.volume_guard");
    let (topo, input_solid) = (baseline.topo, baseline.input);
    let before = crate::measure::solid_volume(topo, input_solid, 0.1)?;
    let after = crate::measure::solid_volume(topo, result_solid, 0.1)?;
    let delta = after - before;
    let reach = size.reach();

    let budget_edges = if operation == "fillet" {
        let tol = remus_math::tolerance::Tolerance::new();
        let mut seen = std::collections::HashSet::new();
        let mut expanded = Vec::new();
        for chain in remus_blend::g1_chain::g1_chains(topo, input_solid, edges, tol)? {
            for edge in chain {
                if seen.insert(edge) {
                    expanded.push(edge);
                }
            }
        }
        expanded
    } else {
        edges.to_vec()
    };

    let adjacency = topo.build_adjacency(input_solid)?;
    let mut budget = 0.0;
    let mut min_move = 0.0;
    for &edge in &budget_edges {
        let length = crate::measure::edge_length(topo, edge)?;
        let edge_data = topo.edge(edge)?;
        let start = topo.vertex(edge_data.start())?.point();
        let end = topo.vertex(edge_data.end())?.point();
        let (t0, t1) =
            crate::authoritative_edge_domain(edge_data, "blend-volume angle-adjusted reach")?;
        let mut faces = adjacency.faces_for_edge(edge).to_vec();
        faces.compact_sort_unstable_by_key(|face| face.index());
        faces.dedup();
        let mut edge_reach = reach;
        if let [face_a, face_b] = faces.as_slice() {
            for index in 0..=16 {
                let parameter = (t1 - t0).mul_add(f64::from(index) / 16.0, t0);
                let point = edge_data
                    .curve()
                    .evaluate_with_endpoints(parameter, start, end);
                let Some(normal_a) = crate::query::effective_face_normal(topo, *face_a, point)
                else {
                    continue;
                };
                let Some(normal_b) = crate::query::effective_face_normal(topo, *face_b, point)
                else {
                    continue;
                };
                let angle = normal_a
                    .cross(normal_b)
                    .length()
                    .atan2(normal_a.dot(normal_b));
                let half_angle = angle * 0.5;
                let denominator = half_angle.sin().min(half_angle.cos()).max(1.0e-6);
                edge_reach = edge_reach.max(reach / denominator);
            }

            if let Some(phi) = crate::query::edge_normal_angle(topo, edge, *face_a, *face_b)? {
                min_move += size.min_section_area(phi) * length;
            }
        }
        budget += std::f64::consts::PI * edge_reach * edge_reach * length
            + (4.0 / 3.0) * std::f64::consts::PI * edge_reach * edge_reach * edge_reach;
    }

    if delta.abs() > budget {
        return Err(OperationsError::InvalidInput {
            reason: format!(
                "{operation} changed volume by {delta:+.3}, beyond the {budget:.3} \
                 a blend of this size can move — the result is geometrically wrong"
            ),
        });
    }

    // Sign rule, applied only when every blended edge shares one convexity
    // (a mixed set can legitimately net out either way).
    let convexities = blended_edge_convexities(topo, input_solid, &adjacency, &budget_edges, reach);
    // Point-in-solid convexity depends on a consistently oriented input shell.
    // The blend postcondition deliberately permits repairing baseline defects,
    // so do not turn an inherited orientation error into a confident sign
    // verdict. The angle-adjusted magnitude bound still applies.
    let input_is_validation_clean = baseline.magnitudes()?.is_empty();
    if input_is_validation_clean
        && convexities.len() == budget_edges.len()
        && !convexities.is_empty()
    {
        let all_convex = convexities.iter().all(|&c| c);
        let all_concave = convexities.iter().all(|&c| !c);
        // Allow a hair of tessellation noise either way. The noise lives at the
        // scale of the MEASUREMENT, not of the request: an absurd radius makes
        // `budget` enormous (it grows as size³) and a budget-proportional band
        // would hide exactly the blown-up result the rule exists to catch —
        // measured: r = 50·edge on a 10⁴-scale box "added" 5.8·10¹³ mm³ under
        // a 2.5·10¹⁴ noise floor. The volumes actually involved bound the
        // tessellation error instead.
        let noise = budget.min(before.abs() + after.abs()) * 1e-3;
        if all_convex && delta > noise {
            return Err(OperationsError::InvalidInput {
                reason: format!(
                    "{operation} on convex edges added {delta:+.3} of material; \
                     rounding a convex edge must remove it"
                ),
            });
        }
        if all_concave && delta < -noise {
            return Err(OperationsError::InvalidInput {
                reason: format!(
                    "{operation} on concave edges removed {:.3} of material; \
                     rounding a concave edge must add it",
                    -delta
                ),
            });
        }
        // The floor. Its quarter is the margin for what the section formula
        // cannot see: setbacks where a neighbouring blend eats into this
        // edge's strip (the corner still removes material, just not on this
        // edge's account) and the curvature of non-planar supports. The
        // noise here is `budget`-scaled, so it tracks the request rather
        // than the body: a fillet stays accountable on a large part.
        if (all_convex || all_concave) && min_move > 4.0 * noise && delta.abs() < 0.25 * min_move {
            return Err(OperationsError::InvalidInput {
                reason: format!(
                    "{operation} moved {:.3} of material where a blend of this size on these \
                     edges must move at least {:.3} — the request was not applied",
                    delta.abs(),
                    0.25 * min_move
                ),
            });
        }
    }

    Ok(())
}

/// Per-check error magnitudes of a solid's validation report: the summed
/// deviation (or 1 per issue when absent) of Error-severity issues.
fn error_magnitudes(
    topo: &Topology,
    solid: SolidId,
    options: &remus_check::validate::ValidateOptions,
) -> Result<std::collections::HashMap<remus_check::validate::CheckId, f64>, OperationsError> {
    let report = remus_check::validate::validate_solid(topo, solid, options)?;
    let mut map = std::collections::HashMap::new();
    for issue in &report.issues {
        if issue.severity == remus_check::validate::Severity::Error {
            *map.entry(issue.check).or_insert(0.0) += issue.deviation.unwrap_or(1.0);
        }
    }
    Ok(map)
}

/// Validate the blend result against the INPUT solid as a baseline: defects
/// already present in the input (e.g. boolean-inherited orientation quirks
/// on closed circle edges) do not fail the blend; only regressions do. Then
/// apply [`validate_blend_volume`] on the same baseline.
fn validate_complete_blend(
    topo: &Topology,
    operation: &'static str,
    input_solid: SolidId,
    result: &BlendResult,
    edges: &[EdgeId],
    size: BlendSize,
) -> Result<(), OperationsError> {
    validate_blend_result(topo, operation, input_solid, result, edges, size)?;
    rim_clearance::refuse_rim_band_crossings(topo, operation, result)
}

/// [`validate_complete_blend`] without its search round circular rims, for an
/// engine that has proven its bands clear of the rest of the body.
fn validate_blend_result(
    topo: &Topology,
    operation: &'static str,
    input_solid: SolidId,
    result: &BlendResult,
    edges: &[EdgeId],
    size: BlendSize,
) -> Result<(), OperationsError> {
    // Validation tessellates and integrates; do not start it for a governed
    // blend that has already been cancelled.
    remus_blend::governor::checkpoint()?;
    if result.is_partial {
        return Err(OperationsError::PartialResult {
            operation,
            succeeded: result.succeeded.len(),
            failed: result.failed.len(),
        });
    }
    let mut baseline = BlendBaseline::new(topo, input_solid);
    validate_blend_solid_against_input(&mut baseline, operation, result.solid)?;
    validate_blend_volume(&mut baseline, operation, result.solid, edges, size)
}

/// The baseline-regression half of [`validate_complete_blend`], for engines
/// that do not produce a [`BlendResult`] (the legacy v1 fillet/chamfer
/// functions): the result solid must not carry any Error-severity validation
/// issue beyond what the input already had.
///
/// `pub(crate)` so every public blend entry point applies the same bar.
/// Validation options for a blend postcondition, with the validator's
/// tolerance scaled down to the part's own feature size.
///
/// The validator's default geometric tolerance is an absolute 1e-6, so on a
/// part whose edges are shorter than a few microns its wire self-intersection
/// check reads every pair of non-adjacent edges as touching: a 2 µm box with a
/// 0.3 µm fillet came back "self-intersecting" at exactly the fillet chord
/// (0.42 µm) although the geometry was right, and the fail-closed
/// postcondition refused it. The scale follows the input's shortest edge
/// (1 at 10 µm and above), and never drops below 1e-2 so a degenerate input
/// edge cannot switch the check off.
fn postcondition_options(
    topo: &Topology,
    input_solid: SolidId,
) -> Result<remus_check::validate::ValidateOptions, OperationsError> {
    let mut shortest = f64::INFINITY;
    for edge in remus_topology::explorer::solid_edges(topo, input_solid)? {
        let length = crate::measure::edge_length(topo, edge)?;
        if length.is_finite() {
            shortest = shortest.min(length);
        }
    }
    let scale = if shortest.is_finite() {
        (shortest / 1e-5).clamp(1e-2, 1.0)
    } else {
        1.0
    };
    Ok(remus_check::validate::ValidateOptions {
        tolerance_scale: scale,
        ..Default::default()
    })
}

pub(crate) fn validate_blend_solid_against_input(
    baseline: &mut BlendBaseline<'_>,
    operation: &'static str,
    result_solid: SolidId,
) -> Result<(), OperationsError> {
    let topo = baseline.topo;
    let report = remus_check::validate::validate_solid(topo, result_solid, baseline.options()?)?;
    if report.is_valid() {
        return Ok(());
    }
    let after = {
        let mut map = std::collections::HashMap::new();
        for issue in &report.issues {
            if issue.severity == remus_check::validate::Severity::Error {
                *map.entry(issue.check).or_insert(0.0) += issue.deviation.unwrap_or(1.0);
            }
        }
        map
    };
    let before = baseline.magnitudes()?;
    let regressed = after
        .iter()
        .any(|(check, &mag)| mag > before.get(check).copied().unwrap_or(0.0));
    if regressed {
        let summary = report
            .issues
            .iter()
            .filter(|issue| issue.severity == remus_check::validate::Severity::Error)
            .take(3)
            .map(|issue| issue.description.as_str())
            .collect::<Vec<_>>()
            .join("; ");
        // The input passed its own baseline; the regression is the engine's.
        return Err(OperationsError::PostconditionFailed {
            operation,
            error_count: report.error_count(),
            summary,
        });
    }
    Ok(())
}

/// Shortest distance from `p` to the segment `a`–`b`.
fn point_segment_distance(
    p: remus_math::vec::Point3,
    a: remus_math::vec::Point3,
    b: remus_math::vec::Point3,
) -> f64 {
    let ab = b - a;
    let len_sq = ab.dot(ab);
    if len_sq <= 0.0 {
        return (p - a).length();
    }
    let t = ((p - a).dot(ab) / len_sq).clamp(0.0, 1.0);
    (p - (a + ab * t)).length()
}

/// Sample a closed or open edge into points, endpoints included.
fn sample_edge(
    topo: &Topology,
    edge: EdgeId,
    samples: usize,
) -> Result<Vec<remus_math::vec::Point3>, OperationsError> {
    let e = topo.edge(edge)?;
    let (t0, t1) = crate::authoritative_edge_domain(e, "blend edge sampling")?;
    sample_edge_between(topo, edge, (t0, t1), samples)
}

/// [`sample_edge`] over the parameter interval `range` of the edge's curve,
/// `samples + 1` points evenly spaced in parameter, ends included.
fn sample_edge_between(
    topo: &Topology,
    edge: EdgeId,
    (t0, t1): (f64, f64),
    samples: usize,
) -> Result<Vec<remus_math::vec::Point3>, OperationsError> {
    let e = topo.edge(edge)?;
    let start = topo.vertex(e.start())?.point();
    let end = topo.vertex(e.end())?.point();
    Ok((0..=samples)
        .map(|i| {
            let t = t0
                + (t1 - t0) * f64::from(u32::try_from(i).unwrap_or(u32::MAX))
                    / f64::from(u32::try_from(samples).unwrap_or(1).max(1));
            e.curve().evaluate_with_endpoints(t, start, end)
        })
        .collect())
}

/// Chords a curved edge's nearest stretch is re-sampled into.
const CLEARANCE_REFINE: usize = 64;

/// The parameter of sample `i` of `n + 1` evenly spaced over `(t0, t1)`.
#[allow(clippy::cast_precision_loss)]
fn sample_parameter((t0, t1): (f64, f64), i: usize, n: usize) -> f64 {
    t0 + (t1 - t0) * (i as f64) / (n.max(1) as f64)
}

/// A curved blended edge, for measuring how close a hole comes to it.
///
/// A circular arc is measured exactly ([`remus_check::distance::point_to_edge`]).
/// Any other curve is measured on its parameter-uniform polyline, re-sampled
/// [`CLEARANCE_REFINE`]-fold around the nearest chord: a polyline chord lies
/// inside the arc's bulge, so on a long edge at the sample cap its distance
/// alone can understate the clearance enough to refuse a radius that fits.
struct CurvedSpine {
    edge: EdgeId,
    exact: bool,
    domain: (f64, f64),
    points: Vec<remus_math::vec::Point3>,
    /// The polyline's box, grown by its longest chord: a chord's arc bows
    /// out of the box by less than the chord's length.
    bounds: ([f64; 3], [f64; 3]),
}

impl CurvedSpine {
    fn new(topo: &Topology, edge: EdgeId, step: f64) -> Result<Self, OperationsError> {
        let e = topo.edge(edge)?;
        let points = edge_polyline(topo, edge, step)?;
        let chord = points
            .windows(2)
            .map(|w| (w[1] - w[0]).length())
            .fold(0.0, f64::max);
        let (mut lo, mut hi) = polyline_box(&points);
        for axis in 0..3 {
            lo[axis] -= chord;
            hi[axis] += chord;
        }
        Ok(Self {
            edge,
            exact: matches!(e.curve(), EdgeCurve::Circle(_)),
            domain: crate::authoritative_edge_domain(e, "blend edge sampling")?,
            points,
            bounds: (lo, hi),
        })
    }

    fn distance(
        &self,
        topo: &Topology,
        p: remus_math::vec::Point3,
    ) -> Result<f64, OperationsError> {
        if self.exact {
            return Ok(remus_check::distance::point_to_edge(topo, p, self.edge)?.0);
        }
        let n = self.points.len().saturating_sub(1);
        if n == 0 {
            return Ok(self
                .points
                .first()
                .map_or(f64::INFINITY, |&q| (p - q).length()));
        }
        let chords: Vec<f64> = self
            .points
            .windows(2)
            .map(|w| point_segment_distance(p, w[0], w[1]))
            .collect();
        let nearest = (0..n).fold(0, |best, i| if chords[i] < chords[best] { i } else { best });
        // The chords either side of the nearest, re-sampled finely; the rest
        // are farther by their chord distance.
        let (lo, hi) = (nearest.saturating_sub(1), (nearest + 2).min(n));
        let range = (
            sample_parameter(self.domain, lo, n),
            sample_parameter(self.domain, hi, n),
        );
        let fine = sample_edge_between(topo, self.edge, range, CLEARANCE_REFINE)?;
        let near = fine
            .windows(2)
            .map(|w| point_segment_distance(p, w[0], w[1]))
            .fold(f64::INFINITY, f64::min);
        let far = chords
            .iter()
            .enumerate()
            .filter(|&(i, _)| i < lo || i >= hi)
            .map(|(_, &d)| d)
            .fold(f64::INFINITY, f64::min);
        Ok(near.min(far))
    }
}

/// The shortest distance from a hole's edge to a curved blended edge: the
/// hole edge's parameter-uniform samples, then the stretch around the nearest
/// of them re-sampled [`CLEARANCE_REFINE`]-fold, each measured with
/// [`CurvedSpine::distance`].
fn curved_clearance(
    topo: &Topology,
    spine: &CurvedSpine,
    hole_edge: EdgeId,
    samples: &[remus_math::vec::Point3],
) -> Result<f64, OperationsError> {
    let n = samples.len().saturating_sub(1);
    let mut best = f64::INFINITY;
    let mut nearest = 0;
    for (i, &p) in samples.iter().enumerate() {
        let d = spine.distance(topo, p)?;
        if d < best {
            best = d;
            nearest = i;
        }
    }
    if n > 0 {
        let domain =
            crate::authoritative_edge_domain(topo.edge(hole_edge)?, "blend edge sampling")?;
        let range = (
            sample_parameter(domain, nearest.saturating_sub(1), n),
            sample_parameter(domain, (nearest + 1).min(n), n),
        );
        for p in sample_edge_between(topo, hole_edge, range, CLEARANCE_REFINE)? {
            best = best.min(spine.distance(topo, p)?);
        }
    }
    Ok(best)
}

/// `tan(θ/2)` for an edge between the two planar faces `faces`, `θ` the angle
/// between their outward normals: the in-face setback of a constant-size
/// rolling blend per unit of its size (one at a right angle). `None` when the
/// edge does not have exactly two distinct planar neighbours. Not finite, or
/// astronomically large, as the faces fold onto each other (`θ → π`).
fn planar_setback_per_unit(
    topo: &Topology,
    faces: &[FaceId],
) -> Result<Option<f64>, OperationsError> {
    let &[first, second] = faces else {
        return Ok(None);
    };
    if first == second {
        return Ok(None);
    }
    let normal = |face: FaceId| -> Result<Option<remus_math::vec::Vec3>, OperationsError> {
        Ok(topo
            .face(face)?
            .effective_plane_normal()
            .and_then(|normal| normal.normalize().ok()))
    };
    let (Some(a), Some(b)) = (normal(first)?, normal(second)?) else {
        return Ok(None);
    };
    // atan2 keeps θ accurate at both ends, where acos(dot) loses it.
    let theta = a.cross(b).length().atan2(a.dot(b));
    Ok(Some((0.5 * theta).tan()))
}

/// In-face distance from a straight edge to the contact line of a fillet of
/// `radius` rolling between its two neighbours `faces`.
///
/// Between two planes the ball touches each face `radius / tan(α/2)` from the
/// edge, `α` the dihedral angle on the ball's side. With `θ` the angle between
/// the outward normals that is `radius · tan(θ/2)` for a convex and a concave
/// edge alike: larger than `radius` for any edge sharper than 90°, smaller for
/// an obtuse one. It grows without bound as the faces fold onto each other
/// (`θ → π`), where no finite contact exists and this returns
/// `f64::INFINITY`; it shrinks to zero as they flatten out (`θ → 0`).
///
/// When a neighbour is not a plane the setback depends on its curvature as
/// well; this then keeps `radius`, the bound this guard has always used.
pub(crate) fn fillet_contact_setback(
    topo: &Topology,
    faces: &[FaceId],
    radius: f64,
) -> Result<f64, OperationsError> {
    let Some(per_unit) = planar_setback_per_unit(topo, faces)? else {
        return Ok(radius);
    };
    let setback = radius * per_unit;
    Ok(if setback.is_finite() {
        setback
    } else {
        f64::INFINITY
    })
}

#[cfg(test)]
thread_local! {
    /// Rim bands `reject_blend_into_hole` has read.
    static RIM_BAND_READS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// Refuse a blend whose setback would run into a hole in one of its own
/// neighbouring faces.
///
/// The blend's contact curve on a planar neighbour lies at the setback from
/// the blended edge (see [`fillet_contact_setback`]: `radius` only at a right
/// angle, more on a sharper edge), so the neighbour's boundary is rebuilt that
/// far in; on an obtuse edge the bound stays `radius`, where an engine that
/// cannot classify the edge trims. If an inner loop of that face — a drilled
/// hole, a pocket — sits closer than that, the rebuilt boundary crosses its
/// own hole. Expressing that would require the blend and the hole to merge
/// into one surface, which none of these engines can do.
///
/// Emitting it anyway is the dangerous option: a wire crossing its own inner
/// loop still passes the closed-shell and Euler checks, so the result looks
/// valid and meshes into a self-intersecting body. The cause is genuinely the
/// radius — the same edge blends fine below the clearance — so this reports
/// `CliffEncountered` with the largest radius whose bound stays inside the
/// clearance as the achievable maximum (zero when the setback is unbounded).
///
/// Straight edges and open curved edges (an arc of a plate's outline that
/// passes close to a boss's foot) are considered; a curved edge is measured
/// along a polyline whose chords are an eighth of the reach. A closed rim
/// edge IS an inner loop, and the analytic rim assemblers have their own
/// clearance guard.
///
/// A circular rim between a cap and a coaxial cylindrical wall is checked on
/// the wall as well, closed or split into arcs: the blend rounds it all the
/// way round, so no other boundary of the wall (a cross-hole, a step where
/// the wall stops being exposed) may reach into the band its contact cuts
/// off ([`remus_blend::query::rim_wall_band_obstruction`]). The rolling-ball
/// rebuild rounded a rim of arcs in the wall's outer wire straight through a
/// cross-hole and shipped a valid, open body (#2129). A rim is read once
/// however many of its arcs are selected, and each read answers to the
/// blend governor's cancellation.
fn reject_blend_into_hole(
    topo: &Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
) -> Result<(), OperationsError> {
    let adjacency = topo.build_adjacency(solid)?;
    // Rims whose band was read clear, with their walls: the band depends on
    // the rim, wall and radius alone, so another arc of the same rim on the
    // same wall reads the same answer, and a rim of many arcs is read once.
    let mut clear_rims: Vec<(FaceId, Vec<EdgeId>)> = Vec::new();
    for &edge_id in edges {
        let e = topo.edge(edge_id)?;
        let neighbours = adjacency.faces_for_edge(edge_id);
        // A rim round a cylindrical wall is rounded all the way round, its
        // wall contact `radius` along the axis from the rim (the cap is
        // square to the wall). A wall boundary in that band, such as a
        // cross-hole under a boss's top rim, has no wall for the band to lie
        // on, and every engine that takes a rim of arcs in the wall's outer
        // wire would leave it open (#2129).
        let read = clear_rims.iter().any(|(wall, rim)| {
            neighbours.contains(wall)
                && rim
                    .binary_search_by_key(&edge_id.index(), |e| e.index())
                    .is_ok()
        });
        if matches!(e.curve(), EdgeCurve::Circle(_)) && !read {
            remus_blend::governor::checkpoint()?;
            #[cfg(test)]
            RIM_BAND_READS.with(|reads| reads.set(reads.get() + 1));
            match remus_blend::query::rim_wall_band_obstruction(topo, edge_id, neighbours, radius)?
            {
                Some((wall, _, Some(reach))) => {
                    return Err(OperationsError::Blend(BlendError::CliffEncountered {
                        edge: edge_id,
                        face: wall,
                        requested_radius: radius,
                        available_radius: reach.clamp(0.0, radius),
                        margin_only: false,
                    }));
                }
                Some((wall, rim, None)) => clear_rims.push((wall, rim)),
                None => {}
            }
        }
        let straight = matches!(e.curve(), EdgeCurve::Line);
        if !straight && e.is_closed() {
            continue;
        }
        // The rolling-ball rebuild places contacts at the exact setback only
        // when it can classify the edge's material side; otherwise it trims
        // `radius` away. So the shorter setback of an obtuse edge is not a
        // safe bound, and the guard never goes below `radius`.
        let reach = fillet_contact_setback(topo, neighbours, radius)?.max(radius);
        let step = reach / 8.0;
        let (a, b) = (
            topo.vertex(e.start())?.point(),
            topo.vertex(e.end())?.point(),
        );
        let curved = if straight {
            None
        } else {
            Some(CurvedSpine::new(topo, edge_id, step)?)
        };

        for &face_id in neighbours {
            let face = topo.face(face_id)?;
            if !matches!(face.surface(), FaceSurface::Plane { .. }) {
                continue;
            }
            for &inner in face.inner_wires() {
                let wire_edges: Vec<_> = topo.wire(inner)?.edges().to_vec();
                if wire_edges.iter().any(|oe| oe.edge() == edge_id) {
                    // The blended edge is part of this loop; the loop is the
                    // blend's own spine, not an obstacle.
                    continue;
                }
                let mut clearance = f64::INFINITY;
                for oe in &wire_edges {
                    let Some(spine) = curved.as_ref() else {
                        for p in sample_edge(topo, oe.edge(), 64)? {
                            clearance = clearance.min(point_segment_distance(p, a, b));
                        }
                        continue;
                    };
                    let samples = edge_polyline(topo, oe.edge(), step)?;
                    // A loop edge whose box clears the spine's by twice the
                    // reach cannot come within the reach.
                    if box_gap(&polyline_box(&samples), &spine.bounds) > 2.0 * reach {
                        continue;
                    }
                    clearance = clearance.min(curved_clearance(topo, spine, oe.edge(), &samples)?);
                }
                if clearance <= reach {
                    // The reach is linear in the radius.
                    let per_unit = reach / radius;
                    let available_radius = if per_unit > 0.0 && per_unit.is_finite() {
                        clearance / per_unit
                    } else {
                        0.0
                    };
                    return Err(OperationsError::Blend(BlendError::CliffEncountered {
                        edge: edge_id,
                        face: face_id,
                        requested_radius: radius,
                        available_radius,
                        margin_only: false,
                    }));
                }
            }
        }
    }
    Ok(())
}

/// Return whether every requested edge is a manifold line between two planar
/// faces. These inputs are handled by the polygon-rebuilding chamfer path,
/// which also closes the two end faces of a finite chamfer. The walking
/// builder remains necessary for analytic curved edges and surfaces.
fn is_planar_line_blend(
    topo: &Topology,
    solid: SolidId,
    edges: &[EdgeId],
) -> Result<bool, OperationsError> {
    let adjacency = topo.build_adjacency(solid)?;

    for &edge_id in edges {
        if !matches!(topo.edge(edge_id)?.curve(), EdgeCurve::Line) {
            return Ok(false);
        }

        let faces = adjacency.faces_for_edge(edge_id);
        if faces.len() != 2 {
            return Ok(false);
        }
        for &face_id in faces {
            if !matches!(topo.face(face_id)?.surface(), FaceSurface::Plane { .. }) {
                return Ok(false);
            }
        }
    }

    Ok(true)
}
fn has_cavity_shells(topo: &Topology, solid: SolidId) -> Result<bool, OperationsError> {
    Ok(!topo.solid(solid)?.inner_shells().is_empty())
}

/// Refuse a walking blend that could reach a cavity.
///
/// The walking builders rebuild the outer shell and carry cavity shells
/// through unchanged, which is right only while the band stays clear of
/// them. Only one straight ridge between planar supports, ending at
/// perpendicular planar caps, has a certified reach here. Check its complete
/// G1-expanded spine and conservative cavity-face bounds; samples of curved
/// supports cannot establish clearance.
fn refuse_cavity_in_blend_reach(
    topo: &Topology,
    solid: SolidId,
    edges: &[EdgeId],
    size: f64,
    operation: &'static str,
) -> Result<(), OperationsError> {
    let cavities = topo.solid(solid)?.inner_shells().to_vec();
    if cavities.is_empty() {
        return Ok(());
    }
    let refusal = || OperationsError::Unsupported {
        operation,
        reason: "cavity clearance is not certified for this blend; the walking builder \
                 would carry the cavity shell through unchanged"
            .into(),
    };
    let adjacency = topo.build_adjacency(solid)?;
    let chains = remus_blend::g1_chain::g1_chains(
        topo,
        solid,
        edges,
        remus_math::tolerance::Tolerance::new(),
    )?;
    let [expanded] = chains.as_slice() else {
        return Err(refusal());
    };
    if !cavity_spine_is_straight(topo, solid, &adjacency, expanded)? {
        return Err(refusal());
    }
    let mut edge_boxes = Vec::with_capacity(expanded.len());
    for &edge in expanded {
        let bound = remus_check::distance::face_bounds::edge_span_bound(topo, edge)?;
        let reach = blend_reach(topo, &adjacency, edge, size)?;
        match reach {
            Some(reach) if bound.is_prunable() => edge_boxes.push(bound.aabb().expanded(reach)),
            _ => return Err(refusal()),
        }
    }
    for shell in cavities {
        for &face in topo.shell(shell)?.faces() {
            let cavity = remus_check::distance::face_bounds::face_bound(topo, face)?;
            if !cavity.prunable
                || edge_boxes
                    .iter()
                    .any(|edge_box| edge_box.intersects(cavity.aabb))
            {
                return Err(refusal());
            }
        }
    }
    Ok(())
}

/// Certify a single open straight ridge, with one fixed planar support pair
/// and perpendicular planar end caps. Arbitrary vertex blends and slanted
/// end caps need their own reach proof before they can preserve a cavity.
fn cavity_spine_is_straight(
    topo: &Topology,
    solid: SolidId,
    adjacency: &remus_topology::adjacency::AdjacencyIndex,
    edges: &[EdgeId],
) -> Result<bool, OperationsError> {
    let Some(&first) = edges.first() else {
        return Ok(false);
    };
    let first = topo.edge(first)?;
    let Ok(direction) =
        (topo.vertex(first.end())?.point() - topo.vertex(first.start())?.point()).normalize()
    else {
        return Ok(false);
    };
    let mut supports = adjacency.faces_for_edge(edges[0]).to_vec();
    supports.compact_sort_unstable();
    if supports.len() != 2 || supports[0] == supports[1] {
        return Ok(false);
    }
    let outer = topo.shell(topo.solid(solid)?.outer_shell())?;
    if supports.iter().any(|face| !outer.faces().contains(face)) {
        return Ok(false);
    }
    let mut uses = DetHashMap::default();
    for &edge in edges {
        let mut faces = adjacency.faces_for_edge(edge).to_vec();
        faces.compact_sort_unstable();
        if faces != supports {
            return Ok(false);
        }
        let edge = topo.edge(edge)?;
        if !matches!(edge.curve(), EdgeCurve::Line) {
            return Ok(false);
        }
        let Ok(tangent) =
            (topo.vertex(edge.end())?.point() - topo.vertex(edge.start())?.point()).normalize()
        else {
            return Ok(false);
        };
        if direction.cross(tangent).length() > 1e-12 {
            return Ok(false);
        }
        for vertex in [edge.start(), edge.end()] {
            *uses.entry(vertex).or_insert(0_usize) += 1;
        }
    }
    if uses.values().any(|&count| count > 2) {
        return Ok(false);
    }
    let ends: Vec<_> = uses
        .iter()
        .filter_map(|(&vertex, &count)| (count == 1).then_some(vertex))
        .collect();
    if ends.len() != 2 {
        return Ok(false);
    }
    for end in ends {
        let mut found_cap = false;
        for &face_id in outer.faces() {
            if supports.contains(&face_id) {
                continue;
            }
            let face = topo.face(face_id)?;
            for wire_id in
                std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                for oriented in topo.wire(wire_id)?.edges() {
                    let edge = topo.edge(oriented.edge())?;
                    if edge.start() != end && edge.end() != end {
                        continue;
                    }
                    let Some(normal) = face
                        .effective_plane_normal()
                        .and_then(|n| n.normalize().ok())
                    else {
                        return Ok(false);
                    };
                    if normal.cross(direction).length() > 1e-12 {
                        return Ok(false);
                    }
                    found_cap = true;
                }
            }
        }
        if !found_cap {
            return Ok(false);
        }
    }
    Ok(true)
}

/// How far from `edge` a blend of `size` can change material, or `None` when
/// that cannot be bounded.
///
/// Twice the larger of the band's setback (see [`planar_ridge_setback`]) and
/// `size` conservatively covers the rounded band.
/// [`cavity_spine_is_straight`] excludes vertex blends and slanted end caps.
fn blend_reach(
    topo: &Topology,
    adjacency: &remus_topology::adjacency::AdjacencyIndex,
    edge: EdgeId,
    size: f64,
) -> Result<Option<f64>, OperationsError> {
    if !size.is_finite() || size <= 0.0 {
        return Ok(None);
    }
    let Some(setback) = planar_ridge_setback(topo, adjacency, edge)? else {
        return Ok(None);
    };
    let reach = 2.0 * size * setback.max(1.0);
    Ok(reach.is_finite().then_some(reach))
}

/// How far, per unit blend size, a blend band on a straight ridge between two
/// planar supports runs up each face.
///
/// The band meets each face `size * tan(theta / 2)` from the edge, where
/// `theta` is the angle between the faces' outward normals: one size for a
/// right-angle edge, growing without bound as the wedge closes. Returns
/// `None` when `edge` is not a straight ridge between two distinct planar
/// faces, and `Some(f64::INFINITY)` when the wedge is too thin to trust a
/// finite setback.
fn planar_ridge_setback(
    topo: &Topology,
    adjacency: &remus_topology::adjacency::AdjacencyIndex,
    edge: EdgeId,
) -> Result<Option<f64>, OperationsError> {
    // Past this the setback exceeds a dozen blend sizes (a wedge under ~10°):
    // treat it as unbounded rather than trust a box that large.
    const MAX_SETBACK: f64 = 12.0;
    if !matches!(topo.edge(edge)?.curve(), EdgeCurve::Line) {
        return Ok(None);
    }
    let Some(setback) = planar_setback_per_unit(topo, adjacency.faces_for_edge(edge))? else {
        return Ok(None);
    };
    if !setback.is_finite() || setback > MAX_SETBACK {
        return Ok(Some(f64::INFINITY));
    }
    Ok(Some(setback))
}

fn planar_chamfer_result(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    d1: f64,
    d2: f64,
) -> Result<BlendResult, OperationsError> {
    let (result_solid, face_origins) =
        crate::chamfer::chamfer_asymmetric_with_origins(topo, solid, edges, d1, d2)?;
    let result = BlendResult {
        solid: result_solid,
        succeeded: edges.to_vec(),
        failed: Vec::new(),
        is_partial: false,
        skipped: Vec::new(),
        face_origins: Some(face_origins),
        engine: BlendEngine::PlanarBevel,
    };
    // The fast path gets the same volume guard as the walking path. Closedness
    // and manifoldness alone do not prove a bevel is right: a setback that
    // overruns its face folds the polygon through itself and still validates.
    validate_complete_blend(
        topo,
        "chamfer",
        solid,
        &result,
        edges,
        BlendSize::Chamfer { d1, d2 },
    )?;
    Ok(result)
}

/// Run the production planar chamfer engine and return its construction
/// history. This exists for the WASM engine cascade, which must preserve the
/// same first-choice geometry as `chamfer` while exposing provenance.
#[doc(hidden)]
pub fn planar_chamfer_with_origins(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    distance: f64,
) -> Result<(SolidId, BlendFaceOrigins), OperationsError> {
    crate::chamfer::chamfer_with_origins(topo, solid, edges, distance)
}

#[allow(deprecated)]
fn planar_fillet_result(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
    mode: RollingBallMode,
) -> Result<BlendResult, OperationsError> {
    let (result_solid, face_origins) =
        crate::fillet::fillet_rolling_ball_with_origins(topo, solid, edges, radius, mode)?;
    // The fast path gets the same postconditions as the walking path — and
    // needs the volume guard more since it learned to rebuild holed caps: a
    // setback that crosses an inner loop folds the cap through itself and
    // still validates as a closed 2-manifold. The engine applies both checks,
    // with exactly these arguments, to the state it returns, so they are not
    // repeated here.
    Ok(BlendResult {
        solid: result_solid,
        succeeded: edges.to_vec(),
        failed: Vec::new(),
        is_partial: false,
        skipped: Vec::new(),
        face_origins: Some(face_origins),
        engine: BlendEngine::RollingBall,
    })
}

/// Sample an edge into a polyline whose chords are no longer than `step`.
///
/// The count is capped so a very long edge beside a very small radius cannot
/// turn a proximity test into a quadratic blow-up; at the cap the chords are
/// coarser than `step`, which the caller absorbs with its own slack.
fn edge_polyline(
    topo: &Topology,
    edge: EdgeId,
    step: f64,
) -> Result<Vec<remus_math::vec::Point3>, OperationsError> {
    const MAX_SAMPLES: usize = 256;
    let coarse = sample_edge(topo, edge, 8)?;
    let rough: f64 = coarse.windows(2).map(|w| (w[1] - w[0]).length()).sum();
    let wanted = if step > 0.0 && rough.is_finite() {
        (rough / step).ceil().max(8.0)
    } else {
        8.0
    };
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let samples = if wanted >= MAX_SAMPLES as f64 {
        MAX_SAMPLES
    } else {
        wanted as usize
    };
    sample_edge(topo, edge, samples)
}

/// Axis-aligned box of a sampled polyline: `(min, max)` corners.
fn polyline_box(points: &[remus_math::vec::Point3]) -> ([f64; 3], [f64; 3]) {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in points {
        for (axis, value) in [p.x(), p.y(), p.z()].into_iter().enumerate() {
            lo[axis] = lo[axis].min(value);
            hi[axis] = hi[axis].max(value);
        }
    }
    (lo, hi)
}

/// Euclidean gap between two axis-aligned boxes (zero when they overlap).
fn box_gap(a: &([f64; 3], [f64; 3]), b: &([f64; 3], [f64; 3])) -> f64 {
    let mut gap_sq = 0.0;
    for axis in 0..3 {
        let gap = (a.0[axis] - b.1[axis]).max(b.0[axis] - a.1[axis]);
        if gap > 0.0 {
            gap_sq += gap * gap;
        }
    }
    f64::sqrt(gap_sq)
}

/// Whether the shortest distance between two sampled polylines is at most
/// `reach`: the verdict `polyline_distance(a, b) <= reach` would give, without
/// computing the minimum.
///
/// Two exact shortcuts. A pair whose boxes are further apart than `reach`
/// cannot have a point within it, since every point and segment lies in its
/// polyline's box; the box gap must clear `reach` by a margin far above the
/// rounding of `point_segment_distance` (a few ulps of the coordinates) so a
/// tie is never decided differently. Otherwise the scan visits the terms of
/// the same minimum in the same order and stops at the first one within
/// `reach`, which the minimum would have been at or below.
fn polylines_within(
    a: &[remus_math::vec::Point3],
    a_box: &([f64; 3], [f64; 3]),
    b: &[remus_math::vec::Point3],
    b_box: &([f64; 3], [f64; 3]),
    reach: f64,
) -> bool {
    let mut gap_sq = 0.0;
    let mut magnitude = 0.0f64;
    for axis in 0..3 {
        let gap = (a_box.0[axis] - b_box.1[axis]).max(b_box.0[axis] - a_box.1[axis]);
        if gap > 0.0 {
            gap_sq += gap * gap;
        }
        for bound in [a_box.0[axis], a_box.1[axis], b_box.0[axis], b_box.1[axis]] {
            magnitude = magnitude.max(bound.abs());
        }
    }
    let margin = 1e-9 * (magnitude + reach.abs()) + f64::MIN_POSITIVE;
    if gap_sq.sqrt() > reach + margin {
        return false;
    }
    #[cfg(test)]
    grouping_oracle_tests::SCANNED_PAIRS.with(|n| n.set(n.get() + 1));
    for &p in a {
        for w in b.windows(2) {
            if point_segment_distance(p, w[0], w[1]) <= reach {
                return true;
            }
        }
    }
    for &p in b {
        for w in a.windows(2) {
            if point_segment_distance(p, w[0], w[1]) <= reach {
                return true;
            }
        }
    }
    false
}

/// Union-find root of `i`, path-compressing on the way up.
fn union_find_root(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

/// Partition a selection into groups of edges whose blends cannot reach each
/// other.
///
/// A constant-size blend reshapes material within its band of its own edge:
/// `size` on a right-angle edge, but the full setback `size * tan(theta / 2)`
/// on a straight edge between planes whose outward normals are `theta` apart
/// (`1.73·size` on a 60° ridge; see [`planar_ridge_setback`]). Two edges
/// further apart than the sum of their bands — and not joined through the
/// same tangent-continuous ridgeline — round into surfaces that never meet.
/// They are separate features that happen to have been named in one call, and
/// nothing about how one of them is built constrains the other. A ridge too
/// thin for a finite setback reaches everything and keeps its whole selection
/// together. Curved edges keep the `size` band: their setback is not
/// certified here.
///
/// This matters because the two fillet engines are complementary rather than
/// ranked. The planar rebuild is the only one that closes a vertex blend where
/// two rounded edges meet at a corner; the walking builder is the only one
/// that assembles a closed rim. The choice between them was made once for the
/// whole selection, on an all-or-nothing "every edge is a straight line
/// between two planes" test, so a plate's top perimeter picked together with a
/// bore rim sent the perimeter to the walking builder as well — and that
/// builder refuses every corner it is handed. The rim's own seam vertex was
/// never the problem: the vertex named in the refusal is a plate corner far
/// from the bore.
///
/// Grouping is deliberately conservative: any pair that could possibly interact
/// stays in one group, so nothing is ever applied in sequence that has to be
/// solved together. It is also only consulted after one engine has already
/// refused the selection whole, so a selection that works today never reaches
/// it at all — four corner edges of a box further apart than `2·size` would split,
/// but the planar rebuild takes them together and is never asked twice.
///
/// Groups keep the caller's edge order, and are themselves ordered by first
/// appearance, so the partition is deterministic.
fn independent_blend_groups(
    topo: &Topology,
    solid: SolidId,
    edges: &[EdgeId],
    size: f64,
) -> Result<Vec<Vec<EdgeId>>, OperationsError> {
    if edges.len() < 2 {
        return Ok(vec![edges.to_vec()]);
    }
    let tol = remus_math::tolerance::Tolerance::new();

    // What each seed actually blends: both engines expand a seed to its whole
    // G1 ridgeline first, so two distant seeds on one smooth run belong
    // together even though the seeds themselves are far apart.
    let index = remus_blend::g1_chain::G1ChainIndex::build(topo, solid)?;
    let adjacency = topo.build_adjacency(solid)?;
    let mut chains: Vec<Vec<EdgeId>> = Vec::with_capacity(edges.len());
    let mut outlines: Vec<Vec<remus_math::vec::Point3>> = Vec::with_capacity(edges.len());
    // How far each seed's band runs from its ridgeline: the widest setback of
    // any member, never below `size`.
    let mut bands: Vec<f64> = Vec::with_capacity(edges.len());
    for &edge in edges {
        let chain = remus_blend::g1_chain::expand_g1_chain_with(&index, &[edge], tol)?;
        let chain = if chain.is_empty() { vec![edge] } else { chain };
        let mut outline = Vec::new();
        let mut setback = 1.0f64;
        for &member in &chain {
            outline.extend(edge_polyline(topo, member, size * 0.25)?);
            if let Some(member_setback) = planar_ridge_setback(topo, &adjacency, member)? {
                setback = setback.max(member_setback);
            }
        }
        chains.push(chain);
        outlines.push(outline);
        bands.push(size * setback);
    }

    // Union-find over the seeds.
    let mut parent: Vec<usize> = (0..edges.len()).collect();
    let boxes: Vec<_> = outlines.iter().map(|o| polyline_box(o)).collect();
    // A polyline chord may sit up to half its own length from the true curve,
    // so widen the reach test by that much rather than risk splitting a pair
    // that in fact touches.
    let slack = size * 0.25;
    for i in 0..edges.len() {
        for j in (i + 1)..edges.len() {
            let (ri, rj) = (
                union_find_root(&mut parent, i),
                union_find_root(&mut parent, j),
            );
            // Joining a pair already in one group changes nothing, so its
            // proximity is never needed. This is what keeps a whole-body
            // selection (one group, reached through shared vertices) from
            // paying for every pairwise distance.
            if ri == rj {
                continue;
            }
            let shares_ridgeline = chains[i].iter().any(|e| chains[j].contains(e));
            let reach = bands[i] + bands[j] + slack;
            let touches = shares_ridgeline
                || !reach.is_finite()
                || polylines_within(&outlines[i], &boxes[i], &outlines[j], &boxes[j], reach);
            if touches {
                parent[ri] = rj;
            }
        }
    }

    let mut order: Vec<usize> = Vec::new();
    let mut groups: Vec<Vec<EdgeId>> = Vec::new();
    for i in 0..edges.len() {
        let root = union_find_root(&mut parent, i);
        let slot = if let Some(pos) = order.iter().position(|&r| r == root) {
            pos
        } else {
            order.push(root);
            groups.push(Vec::new());
            groups.len() - 1
        };
        groups[slot].push(edges[i]);
    }
    Ok(groups)
}

/// Pristine-input material guard for all-convex fillet selections (B71).
///
/// Captured from the restored pristine input only when a trial result
/// introduces a NURBS face: a clone of the input topology plus the
/// G1-expanded edge chains the engines actually blend.
/// [`check`](Self::check) runs after a successful build and refuses
/// NURBS-band results that added material outside the input — the wrong-side
/// trim signature — via the mesh-independent oracle in
/// [`crate::blend_material`]. Non-convex selections capture no guard (a
/// concave blend adds material by design), and analytic-band results skip the
/// sampling loop, so previously supported families never reach it.
struct ConvexMaterialGuard {
    pristine: Topology,
    input: SolidId,
    chains: Vec<Vec<EdgeId>>,
    reach: f64,
}

impl ConvexMaterialGuard {
    fn capture(
        topo: &Topology,
        solid: SolidId,
        edges: &[EdgeId],
        radius: f64,
    ) -> Result<Option<Self>, OperationsError> {
        let _span = crate::performance::span("blend.material.capture");
        let tol = remus_math::tolerance::Tolerance::new();
        let mut seen = std::collections::HashSet::new();
        let mut chains = Vec::new();
        for chain in remus_blend::g1_chain::g1_chains(topo, solid, edges, tol)? {
            let mut unique = Vec::new();
            for edge in chain {
                if seen.insert(edge) {
                    unique.push(edge);
                }
            }
            if !unique.is_empty() {
                chains.push(unique);
            }
        }
        let flat: Vec<EdgeId> = chains.iter().flatten().copied().collect();
        if !crate::blend_material::all_convex_analytic(topo, solid, &flat, radius * 0.25)? {
            return Ok(None);
        }
        Ok(Some(Self {
            pristine: topo.clone(),
            input: solid,
            chains,
            reach: radius,
        }))
    }

    fn check(
        &self,
        live: &Topology,
        operation: &'static str,
        result: SolidId,
    ) -> Result<(), OperationsError> {
        if display_only_blends() {
            return Ok(());
        }
        let _span = crate::performance::span("blend.material_guard");
        if !crate::blend_material::result_has_nurbs_band(&self.pristine, self.input, live, result)?
        {
            return Ok(());
        }
        if self.reach < crate::blend_material::MIN_RESOLVED_REACH {
            return Err(OperationsError::Unsupported {
                operation,
                reason: format!(
                    "convex NURBS blend reach {:.3e} is below the {:.3e} material-check minimum",
                    self.reach,
                    crate::blend_material::MIN_RESOLVED_REACH
                ),
            });
        }
        let Some(tube) = crate::performance::timed("blend.material.tube", || {
            crate::blend_material::sample_reach_tube(&self.pristine, &self.chains, self.reach)
        })?
        else {
            return Ok(());
        };
        let estimate = crate::blend_material::estimate_added_material(
            &self.pristine,
            self.input,
            live,
            result,
            &tube,
        )?;
        let allowance = crate::blend_material::added_allowance(
            &self.pristine,
            &self.chains,
            self.reach,
            tube.volume(),
        )?;
        crate::blend_material::refuse_if_added_material(operation, &estimate, allowance)
    }
}

// Share the guard and rollback code across engines. Dispatch once per
// build attempt, outside the geometry loops, with the closure on the stack.
type FilletAttempt<'a> = dyn Fn(&mut Topology) -> Result<BlendResult, OperationsError> + 'a;

/// Run the common analytic result once, without cloning the input or ray
/// classifying every selected edge. A newly NURBS result is rolled back and
/// rebuilt with the pristine-input guard before it can be committed.
fn attempt_with_lazy_material_guard(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
    build: &FilletAttempt<'_>,
) -> Result<BlendResult, OperationsError> {
    enum ProbeError {
        Build(OperationsError),
        NeedsGuard,
    }

    // A display-only build keeps whatever the engine made: there is no guard
    // to rebuild under.
    if display_only_blends() {
        let pristine = preview_checks::active().then(|| topo.clone());
        let result = transactional(topo, build)?;
        if let Some(pristine) = pristine {
            preview_checks::material(pristine, topo, solid, result.solid, edges, radius);
        }
        return Ok(result);
    }

    let mut original_nurbs: DetHashSet<FaceId> = DetHashSet::default();
    for face in remus_topology::explorer::solid_faces(topo, solid)? {
        if matches!(topo.face(face)?.surface(), FaceSurface::Nurbs(_)) {
            original_nurbs.insert(face);
        }
    }

    let first = crate::blend_ops::preview_checks::transaction(topo, |t| {
        let result = build(t).map_err(ProbeError::Build)?;
        for face in remus_topology::explorer::solid_faces(t, result.solid)
            .map_err(OperationsError::from)
            .map_err(ProbeError::Build)?
        {
            if !original_nurbs.contains(&face)
                && matches!(
                    t.face(face)
                        .map_err(OperationsError::from)
                        .map_err(ProbeError::Build)?
                        .surface(),
                    FaceSurface::Nurbs(_)
                )
            {
                return Err(ProbeError::NeedsGuard);
            }
        }
        Ok(result)
    });
    match first {
        Ok(result) => Ok(result),
        Err(ProbeError::Build(error)) => Err(error),
        Err(ProbeError::NeedsGuard) => {
            let guard = ConvexMaterialGuard::capture(topo, solid, edges, radius)?;
            transactional(topo, |t| {
                let result = build(t)?;
                if let Some(guard) = guard.as_ref() {
                    guard.check(t, "fillet", result.solid)?;
                }
                Ok(result)
            })
        }
    }
}

/// Fillet one group of edges, choosing the engine that fits its shape.
///
/// The planar rebuild is tried first when every edge is a straight line
/// between two planes — it is the only engine that closes a vertex blend — and
/// the walking builder takes everything else, including closed rims. Both
/// paths validate the group against the solid they were given.
fn fillet_group(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
) -> Result<BlendResult, OperationsError> {
    // The planar rebuild reassembles the outer shell alone and refuses a
    // solid with cavities; the walking builder carries them through when the
    // band stays clear of them.
    refuse_cavity_in_blend_reach(topo, solid, edges, radius, "fillet")?;
    if !has_cavity_shells(topo, solid)? && is_planar_line_blend(topo, solid, edges)? {
        // The rolling-ball rebuild handles the validated planar classes
        // (simple prisms), closes multi-edge corner patches, and carries the
        // inner loops of a holed cap through as topology. On richer topology
        // (L-shaped side faces, coplanar slivers) it emits an open shell; fall
        // through to the walking builder, whose stitched planar assembly
        // handles those shapes. Each attempt is transactional, so the
        // fall-through starts from a clean arena.
        match attempt_with_lazy_material_guard(topo, solid, edges, radius, &|t| {
            planar_fillet_result(t, solid, edges, radius, RollingBallMode::Standard)
        }) {
            Ok(result) => return Ok(result),
            Err(
                error @ OperationsError::Blend(
                    BlendError::RadiusTooLarge { .. } | BlendError::CliffEncountered { .. },
                ),
            ) => {
                return Err(error);
            }
            Err(e) => {
                log::warn!("planar fillet fast path failed ({e}); falling back to walking builder");
            }
        }
    }
    // Preserve the fork's constant-radius compatibility route as the next
    // choice. Run it transactionally as well so a failed legacy attempt can
    // never contaminate the repaired concave fallback below.
    let legacy_refusal = match attempt_with_lazy_material_guard(topo, solid, edges, radius, &|t| {
        walking_fillet(t, solid, edges, radius, &|builder| {
            builder.add_edges(edges, radius);
        })
    }) {
        Ok(result) => return Ok(result),
        Err(error) => error,
    };

    // The radius-law builder contains the upstream concave-side and
    // orientation repairs, but selecting it for every constant-radius call
    // would lift the fork's compatibility pin. Retry only when every requested
    // edge is positively classified as concave and the legacy route above has
    // already failed closed.
    let mut all_concave = true;
    if let Ok(adjacency) = topo.build_adjacency(solid) {
        let mut classifier = crate::classify::RobustClassifier::new(topo, solid, 0.01, 1e-7);
        for &edge in edges {
            if edge_is_convex(topo, &adjacency, edge, radius * 0.25, &mut classifier)?
                != Some(false)
            {
                all_concave = false;
                break;
            }
        }
    } else {
        // The one-shot form reports an unindexable solid as unclassified.
        all_concave = edges.is_empty();
    }
    if !all_concave {
        return Err(legacy_refusal);
    }

    attempt_with_lazy_material_guard(topo, solid, edges, radius, &|t| {
        walking_fillet(t, solid, edges, radius, &|builder| {
            builder.add_edges_with_law(edges, remus_blend::radius_law::RadiusLaw::Constant(radius));
        })
    })
}

/// The walking builder, validated, with rail chains only as a last resort.
///
/// It first runs exactly as it did before rail chains, so every selection
/// that built or refused then keeps that outcome. Only a chain it refuses as
/// a seam crossing is built again as one band along a shared face, and when
/// that band fails validation the seam-crossing refusal stands: a prefixed
/// bracket's tab-base chain at a radius past its reach is recognised as a
/// rail chain, builds a self-intersecting wire, and must still report
/// `unsupported-seam-crossing`, not the postcondition's `invalid-input`.
fn walking_fillet(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
    configure: &dyn Fn(&mut FilletBuilder<'_>),
) -> Result<BlendResult, OperationsError> {
    // A band that runs out at both ends has no stripe end or vertex blend to
    // stop a radius too large for the part; its clearance is read from the
    // band itself.
    let runs_out = remus_blend::query::fillet_runs_out_at_both_ends(topo, solid, edges)?;
    let build = |t: &mut Topology, rail_chains: bool| {
        let mut builder = FilletBuilder::new(t, solid);
        configure(&mut builder);
        if !rail_chains {
            builder.without_rail_chains();
        }
        if runs_out {
            builder.with_runout_bands();
        }
        let result = builder.build()?;
        // The clearance proof first: a radius too large for the part shows
        // there by name (a contact past its support's end), where the
        // postconditions would only see what the misplaced band did to the
        // volume.
        if runs_out {
            runout_clearance::refuse_band_off_input(t, "fillet", solid, &result, radius)?;
        }
        validate_complete_blend(
            t,
            "fillet",
            solid,
            &result,
            edges,
            BlendSize::Fillet { radius },
        )?;
        Ok(result)
    };
    let refusal = match transactional(topo, |t| build(t, false)) {
        Ok(result) => return Ok(result),
        Err(error) => error,
    };
    if !matches!(
        refusal,
        OperationsError::Blend(BlendError::UnsupportedSeamCrossing { .. })
    ) {
        return Err(refusal);
    }
    let retried = transactional(topo, |t| build(t, true));
    if let Err(error) = &retried {
        log::debug!("rail-chain fillet candidate refused: {error}");
    }
    retried.or(Err(refusal))
}

type FeatureSeedGeometry =
    std::collections::HashMap<usize, (remus_math::vec::Point3, remus_math::vec::Point3, u8)>;

fn remap_feature_group(
    topo: &Topology,
    current: SolidId,
    group: &[EdgeId],
    seed_geom: &FeatureSeedGeometry,
) -> Result<Vec<EdgeId>, OperationsError> {
    let tol = remus_math::tolerance::Tolerance::new();
    let adjacency = topo.build_adjacency(current)?;
    let live = |eid: EdgeId| adjacency.faces_for_edge(eid).len() == 2;
    let mut remapped = Vec::with_capacity(group.len());
    let mut unresolvable = Vec::new();
    for &eid in group {
        if live(eid) {
            remapped.push(eid);
            continue;
        }
        let Some((s, e, tag)) = seed_geom.get(&eid.index()) else {
            unresolvable.push(eid);
            continue;
        };
        // Endpoints certify a line segment; they cannot certify a curved span.
        if *tag != 0 {
            unresolvable.push(eid);
            continue;
        }
        let mut candidates = Vec::new();
        for ceid in remus_topology::explorer::solid_edges(topo, current)? {
            if !live(ceid) {
                continue;
            }
            let Ok(edge) = topo.edge(ceid) else {
                continue;
            };
            let edge_tag = match edge.curve() {
                EdgeCurve::Line => 0,
                EdgeCurve::Circle(_) => 1,
                EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_)
                | EdgeCurve::NurbsCurve(_) => 2,
            };
            if edge_tag != *tag {
                continue;
            }
            let (Ok(a), Ok(b)) = (topo.vertex(edge.start()), topo.vertex(edge.end())) else {
                continue;
            };
            let (a, b) = (a.point(), b.point());
            let same = |p: remus_math::vec::Point3, q: remus_math::vec::Point3| {
                (p - q).length() <= tol.linear * 100.0
            };
            if (same(a, *s) && same(b, *e)) || (same(a, *e) && same(b, *s)) {
                candidates.push(ceid);
            }
        }
        if candidates.len() == 1 {
            remapped.push(candidates[0]);
        } else {
            unresolvable.push(eid);
        }
    }
    if !unresolvable.is_empty() {
        return Err(OperationsError::Blend(BlendError::EdgesNotBlended {
            edges: unresolvable,
            reason: "an earlier feature in the same selection rebuilt the faces \
                     carrying these edges, so they no longer name anything to blend"
                .into(),
        }));
    }
    let mut counts = std::collections::HashMap::new();
    for mapped in &remapped {
        *counts.entry(mapped.index()).or_insert(0_usize) += 1;
    }
    let colliding: Vec<_> = group
        .iter()
        .zip(&remapped)
        .filter_map(|(&seed, mapped)| (counts[&mapped.index()] > 1).then_some(seed))
        .collect();
    if !colliding.is_empty() {
        return Err(OperationsError::Blend(BlendError::EdgesNotBlended {
            edges: colliding,
            reason: "multiple selected edges resolve to the same rebuilt edge".into(),
        }));
    }
    Ok(remapped)
}

/// Fillet a selection that splits into features which cannot reach each other,
/// one feature at a time, on whichever engine each one needs.
///
/// This runs only after a single engine has refused the selection whole, so it
/// never displaces a working route; it turns a refusal into an answer or into a
/// better-aimed refusal.
///
/// The order is not arbitrary. The planar rebuild re-mints the loops of every
/// cap it rebuilds, so a bore rim that has not been blended yet loses its edge
/// identity when the cap above it is rebuilt; the rim assembler, by contrast,
/// carries the cap's other loops through verbatim, so straight edges named for
/// a later feature survive it — and any that do not re-resolve by position
/// (see `remap_feature_group`). Features the planar path cannot take therefore
/// go first, and refusals name the caller's edges.
///
/// The identity assumption is checked rather than trusted, then repaired:
/// a feature whose edges did not survive an earlier one is re-resolved by
/// position (unique straight-segment match) against the current
/// solid, because rebuilds re-mint edges at identical positions. Only an
/// edge with no unique live counterpart is reported as
/// [`BlendError::EdgesNotBlended`] naming it, never dropped. Failure anywhere
/// aborts the whole call, and the caller's `transactional` wrapper puts the
/// input back exactly as it was.
fn fillet_by_feature(
    topo: &mut Topology,
    solid: SolidId,
    groups: &[Vec<EdgeId>],
    edges: &[EdgeId],
    radius: f64,
) -> Result<BlendResult, OperationsError> {
    // Seed geometry for position remapping: rebuilt edges keep identical
    // positions; only straight segments can be certified from endpoints.
    let mut seed_geom: std::collections::HashMap<
        usize,
        (remus_math::vec::Point3, remus_math::vec::Point3, u8),
    > = std::collections::HashMap::new();
    for &eid in edges {
        let Ok(edge) = topo.edge(eid) else {
            continue;
        };
        let (Ok(a), Ok(b)) = (topo.vertex(edge.start()), topo.vertex(edge.end())) else {
            continue;
        };
        let tag = match edge.curve() {
            EdgeCurve::Line => 0,
            EdgeCurve::Circle(_) => 1,
            EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_)
            | EdgeCurve::NurbsCurve(_) => 2,
        };
        seed_geom.insert(eid.index(), (a.point(), b.point(), tag));
    }
    // Merge all planar-line groups into one when non-planar groups exist:
    // the rolling-ball rebuild closes multi-corner planar selections
    // (notch/mirror torus patches, balls) in a single call, while piecemeal
    // planar features re-break analytic sharing across steps (re-minted
    // spans that no tolerance can merge). Non-planar groups (rims, curved
    // spines) keep their own engine each. All-planar selections keep today's
    // piecemeal behavior (the merged set is the whole selection, which
    // already failed above).
    let mut planar_merged: Vec<EdgeId> = Vec::new();
    let mut rest: Vec<&[EdgeId]> = Vec::new();
    for group in groups {
        if is_planar_line_blend(topo, solid, group)? {
            planar_merged.extend(group.iter().copied());
        } else {
            rest.push(group.as_slice());
        }
    }
    let owned_merged;
    let groups: Vec<&[EdgeId]> = if planar_merged.is_empty() || rest.is_empty() {
        groups.iter().map(Vec::as_slice).collect()
    } else {
        owned_merged = planar_merged;
        std::iter::once(owned_merged.as_slice())
            .chain(rest)
            .collect()
    };
    let mut ordered: Vec<(bool, &[EdgeId])> = Vec::with_capacity(groups.len());
    for &group in &groups {
        ordered.push((is_planar_line_blend(topo, solid, group)?, group));
    }
    ordered.compact_sort_by_key(|&(planar, _)| planar);

    let mut current = solid;
    let mut engine: Option<BlendEngine> = None;
    for (_, group) in &ordered {
        let group = remap_feature_group(topo, current, group, &seed_geom)?;
        let step = fillet_group(topo, current, &group, radius)?;
        engine = Some(match engine {
            Some(seen) if seen != step.engine => BlendEngine::Mixed,
            Some(seen) => seen,
            None => step.engine,
        });
        current = step.solid;
    }

    let result = BlendResult {
        solid: current,
        succeeded: edges.to_vec(),
        failed: Vec::new(),
        is_partial: false,
        skipped: Vec::new(),
        // Each feature was blended on whichever engine fitted it, and a face
        // created by one step can be trimmed by the next. Composing the steps'
        // records is not the same as concatenating them, so this path reports
        // none rather than a record that is right only when every step happened
        // to take the walking builder.
        face_origins: None,
        engine: engine.unwrap_or(BlendEngine::Mixed),
    };
    // Per-feature validation compared each step with the step before it; this
    // compares the finished body with what the caller actually handed in, so
    // the volume budget covers every named edge at once.
    validate_complete_blend(
        topo,
        "fillet",
        solid,
        &result,
        edges,
        BlendSize::Fillet { radius },
    )?;
    Ok(result)
}

/// Fillet edges with constant radius (v2 walking-based engine).
///
/// The current overflow policy is **stop at cliff**. If a requested band
/// reaches the outer or inner boundary of a support face, the whole operation
/// is rolled back and returns [`BlendError::CliffEncountered`]. Remus does not
/// yet roll the band onto the next support face.
///
/// # Errors
/// Returns `OperationsError` if radius is non-positive, edges are empty,
/// the stop-at-cliff boundary is reached, or the blend computation fails.
pub fn fillet_v2(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
) -> Result<BlendResult, OperationsError> {
    if radius.is_finite() && radius > 0. && !edges.is_empty() {
        validate_seed_selection(topo, solid, "fillet", &dedup_seed_edges(edges))?;
    }
    crate::measure::volume_memo::scoped(|| {
        independent_hollow_fillet(topo, solid, &|t| {
            fillet_v2_attempts(t, solid, edges, radius)
        })
    })
}

// Walking blends retain untouched faces and cavity shells. Capture the finished
// body, rewind the speculative build (including any source edits), then mint its
// independent topology. Source IDs in the construction record stay meaningful.
fn independent_hollow_fillet(
    topo: &mut Topology,
    solid: SolidId,
    build: &FilletAttempt<'_>,
) -> Result<BlendResult, OperationsError> {
    if topo.solid(solid)?.inner_shells().is_empty() {
        return build(topo);
    }
    independent_fillet(topo, build)
}

fn independent_fillet(
    topo: &mut Topology,
    build: &FilletAttempt<'_>,
) -> Result<BlendResult, OperationsError> {
    let mark = remus_topology::transaction::RollbackSnapshot::capture(topo);
    let capture = build(topo).and_then(|result| {
        let plan = crate::copy::build_copy_plan(topo, result.solid)?;
        Ok((result, plan))
    });
    mark.restore(topo);
    let (mut result, plan) = capture?;
    transactional(topo, |t| {
        let output = crate::copy::restore_planned_body(t, plan)?;
        if let Some(origins) = &mut result.face_origins {
            // Missing targets were discarded by assembly and must remain
            // unresolved, just as they were in the original construction record.
            for dst in origins
                .survived
                .iter_mut()
                .map(|(_, dst)| dst)
                .chain(origins.created.iter_mut().map(|(dst, _)| dst))
                .chain(origins.created_unattributed.iter_mut())
            {
                if let Some(new) = output.face_map.get(&dst.index()) {
                    *dst = *new;
                }
            }
        }
        result.solid = output.solid;
        Ok(result)
    })
}

fn fillet_v2_attempts(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
) -> Result<BlendResult, OperationsError> {
    if !radius.is_finite() || radius <= 0.0 {
        return Err(OperationsError::InvalidInput {
            reason: format!("radius must be finite and positive, got {radius}"),
        });
    }
    if edges.is_empty() {
        return Err(OperationsError::InvalidInput {
            reason: "no edges specified".into(),
        });
    }
    let deduped = dedup_seed_edges(edges);
    let edges = deduped.as_slice();
    reject_blend_into_hole(topo, solid, edges, radius)?;

    // The whole selection on one engine, first and unchanged: everything that
    // works today keeps working exactly as it does, and this is the only path a
    // selection that is one feature ever takes.
    let refusal = match transactional(topo, |t| fillet_group(t, solid, edges, radius)) {
        Ok(result) => return Ok(result),
        Err(e) => e,
    };

    // One engine could not take the selection whole. When the selection is
    // really several features that cannot reach each other, that is not a
    // verdict on any of them — it only says no single engine covers the mix —
    // so give each feature the engine that fits it.
    let groups = independent_blend_groups(topo, solid, edges, radius)?;
    if groups.len() < 2 {
        return Err(refusal);
    }
    transactional(topo, |t| {
        fillet_by_feature(t, solid, &groups, edges, radius)
    })
}

/// What a fillet run under an [`OperationContext`] did.
pub struct GovernedBlend {
    /// The blend, exactly as the ungoverned entry point returns it.
    pub result: BlendResult,
    /// Walker step attempts the operation made: a deterministic work count,
    /// comparable to [`WorkBudgets::blend_walk_steps`](remus_math::context::WorkBudgets::blend_walk_steps).
    pub walk_steps: usize,
}

/// Runs one blend operation under `context`'s cancellation token and blend
/// step budget, as a single transaction.
///
/// The engines answer to the context at their safe points (every walker
/// step, every engine attempt, validation), see [`remus_blend::governor`].
/// A cancelled or over-budget run refuses with
/// [`MathError::Cancelled`](remus_math::MathError::Cancelled) or
/// [`MathError::ResourceLimitExceeded`](remus_math::MathError::ResourceLimitExceeded)
/// (resource [`remus_blend::governor::STEP_RESOURCE`]) and restores the
/// topology, even when a later engine attempt happened to finish without
/// reaching a checkpoint: once a run trips, it is refused.
fn governed_blend(
    topo: &mut Topology,
    context: &OperationContext,
    run: impl FnOnce(&mut Topology) -> Result<BlendResult, OperationsError>,
) -> Result<GovernedBlend, OperationsError> {
    context.check_cancelled()?;
    crate::blend_ops::preview_checks::transaction(topo, |t| {
        let governed = remus_blend::governor::governed(
            context.cancellation.clone(),
            context.budgets.blend_walk_steps,
            || run(t),
        );
        if let Some(trip) = governed.trip {
            return Err(OperationsError::Math(trip));
        }
        Ok(GovernedBlend {
            result: governed.result?,
            walk_steps: governed.steps,
        })
    })
}

/// [`fillet_cascade`] under an [`OperationContext`].
///
/// The same engines and result, bounded by the context's cancellation token
/// and [`WorkBudgets::blend_walk_steps`](remus_math::context::WorkBudgets::blend_walk_steps).
/// Only those two context fields apply; the engines keep their own
/// tolerances and fallback rules. With [`OperationContext::new`] the result is
/// [`fillet_cascade`]'s.
///
/// # Errors
///
/// [`fillet_cascade`]'s errors, plus `Math(Cancelled)` and
/// `Math(ResourceLimitExceeded)` for a cancelled or over-budget run. Every
/// error leaves the topology as it was.
pub fn fillet_cascade_with_context(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
    context: &OperationContext,
) -> Result<GovernedBlend, OperationsError> {
    governed_blend(topo, context, |t| fillet_cascade(t, solid, edges, radius))
}

/// [`fillet_v2`] under an [`OperationContext`], as
/// [`fillet_cascade_with_context`] is for the cascade.
///
/// # Errors
///
/// [`fillet_v2`]'s errors, plus `Math(Cancelled)` and
/// `Math(ResourceLimitExceeded)`. Every error leaves the topology as it was.
pub fn fillet_v2_with_context(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
    context: &OperationContext,
) -> Result<GovernedBlend, OperationsError> {
    governed_blend(topo, context, |t| fillet_v2(t, solid, edges, radius))
}

/// The one fillet cascade every handle-returning surface runs.
///
/// Engine order is a product decision (2026-07, restated for B23): the
/// walking engine [`fillet_v2`] first — it carries the validated fail-closed
/// contracts and, for a planar-line selection, already tries the rolling-ball
/// rebuild ahead of the walking builder — then the rolling-ball rebuild on its
/// own for the selections `fillet_v2` does not route to it. Both attempts run
/// under the closed-shell and volume guards and inside a transaction, so a
/// rejected attempt never leaves the input partly filleted. The flat bevel is
/// not a fillet and is no longer a fallback for one: a request only a bevel
/// could satisfy is refused. The engine that produced the result is disclosed
/// in [`BlendResult::engine`].
///
/// # Errors
///
/// When no engine produces a valid closed solid, returns the walking engine's
/// typed error — the one with meaningful diagnostics (`UnsupportedVertexBlend`,
/// `RadiusTooLarge`, …) — and leaves the topology exactly as it was.
pub fn fillet_cascade(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
) -> Result<BlendResult, OperationsError> {
    if radius.is_finite() && radius > 0. && !edges.is_empty() {
        validate_seed_selection(topo, solid, "fillet", &dedup_seed_edges(edges))?;
    }
    // Every attempt's volume guard measures the same input, and a rolled-back
    // attempt rebuilt under the material guard measures an identical result.
    crate::classify::mesh_memo::scoped(|| {
        crate::measure::volume_memo::scoped(|| {
            #[cfg(not(target_arch = "wasm32"))]
            if let Some((roof, plane, rims)) = affine_fillet_support(topo, solid, edges) {
                // Use a temporary representation with the original face and edge
                // IDs. Commit only the independent result and its remapped history.
                return independent_fillet(topo, &|t| {
                    t.face_mut(roof)?.set_surface(plane.clone());
                    for &id in &rims {
                        let uses: Vec<_> = t
                            .pcurves_for_edge(id)
                            .into_iter()
                            .map(|(face, forward, _)| (face, forward))
                            .collect();
                        for (face, forward) in uses {
                            t.remove_pcurve_oriented(id, face, forward)?;
                        }
                        let edge = t.edge_mut(id)?;
                        if !matches!(edge.curve(), EdgeCurve::Line) {
                            edge.set_curve(EdgeCurve::Line);
                            edge.set_trim(None);
                        }
                    }
                    fillet_cascade_attempts(t, solid, &edges[..1], radius)
                });
            }
            independent_hollow_fillet(topo, solid, &|topo| {
                let refusal = match fillet_cascade_attempts(topo, solid, edges, radius) {
                    Ok(result) => return Ok(result),
                    Err(error) => error,
                };
                // Preserve every existing engine/reorder/cavity success. This bounded
                // cavity-free analytic family is attempted only after their final
                // refusal, outside the outer-shell proxy used by cavity carrying.
                crate::fillet::arc_torus::inner_tangent_tab_fillet(topo, solid, edges, radius)
                    .or_else(|_| section_round_attempt(topo, solid, edges, radius))
                    .or(Err(refusal))
            })
        })
    })
}

/// The section round ([`crate::fillet::section_round`]) under the guards
/// every engine's result passes.
fn section_round_attempt(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
) -> Result<BlendResult, OperationsError> {
    // A cancelled or spent run gets no further attempt.
    remus_blend::governor::checkpoint()?;
    let edges = dedup_seed_edges(edges);
    transactional(topo, |topo| {
        let result = crate::fillet::section_round::section_round(topo, solid, &edges, radius)
            .ok_or_else(|| OperationsError::Unsupported {
                operation: "fillet",
                reason: "no constant section holds the round".into(),
            })?;
        reject_open_shell(topo, result.solid)?;
        validate_complete_blend(
            topo,
            "fillet",
            solid,
            &result,
            &edges,
            BlendSize::Fillet { radius },
        )?;
        Ok(result)
    })
}

/// Round straight edges on planar supports, joining rectangular turns
/// at an elliptical mitre.
///
/// Both runs use the same radius in model units.
/// The radius must be finite and greater than the kernel's linear tolerance.
///
/// Select at least one two-edge corner. At an outside rim or a pocket
/// floor the runs trim back. At a reflex rim or a post foot they extend
/// past the vertex. The ordinary fillet cascade keeps its smooth corners.
///
/// # Errors
/// Refuses invalid picks, unsupported junctions, insufficient clearance
/// and unqualified trims. A refusal preserves the live input and does
/// not retry with a different corner convention.
#[cfg(not(target_arch = "wasm32"))]
pub fn fillet_mitered(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
) -> Result<BlendResult, OperationsError> {
    let minimum = remus_math::tolerance::Tolerance::new().linear;
    if !(radius.is_finite() && radius > minimum) {
        return Err(OperationsError::InvalidInput {
            reason: format!(
                "mitered fillet radius must be finite and greater than the linear tolerance ({minimum}), got {radius}"
            ),
        });
    }
    let edges = dedup_seed_edges(edges);
    validate_seed_selection(topo, solid, "fillet", &edges)?;
    attempt_with_lazy_material_guard(topo, solid, &edges, radius, &|t| {
        let result = planar_fillet_result(t, solid, &edges, radius, RollingBallMode::Mitered)?;
        reject_open_shell(t, result.solid)?;
        Ok(result)
    })
}

/// Use elliptical mitres on rectangular two-edge turns and the ordinary
/// [fillet_cascade] for other constant-radius selections.
///
/// The radius is in model units. The expanded selection must consist of
/// straight planar ridges on a solid without cavity shells for mitres to
/// apply. Every selected junction must be a perpendicular pair of like
/// convexity with a single sharp third edge.
///
/// A turn whose walls are square to each other but lean off the face the
/// runs share (a pocket's leaning end wall) is tried as a mitre too: the
/// runs meet on their bisector up to where the lower one leaves its wall.
/// When that mitre does not apply, the ordinary cascade builds the corner.
///
/// # Errors
/// Propagates the selected construction's error. When every selected turn
/// is rectangular, an infeasible mitre leaves the live topology unchanged
/// and never retries a smooth corner. Selections that include an oblique
/// turn can fall back to the ordinary cascade for the entire selection.
#[cfg(not(target_arch = "wasm32"))]
pub fn fillet_cascade_mitered(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
) -> Result<BlendResult, OperationsError> {
    mitered_engines(topo, solid, edges, radius)
        .or_else(|refusal| cap_rim_attempt(topo, solid, edges, radius).or(Err(refusal)))
}

/// The engines [`fillet_cascade_mitered`] tries, in their order.
#[cfg(not(target_arch = "wasm32"))]
fn mitered_engines(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
) -> Result<BlendResult, OperationsError> {
    if edges.len() >= 2 && radius.is_finite() && radius > 0. {
        let seeds = dedup_seed_edges(edges);
        // A failed read cannot establish a mitre. Leave the ordinary
        // cascade in charge of its own diagnostics in that case.
        if seeds.len() >= 2 {
            match rectangular_turns(topo, solid, &seeds) {
                Ok(Turns::Rectangular) => return fillet_mitered(topo, solid, &seeds, radius),
                // A refused oblique mitre leaves the topology as it was.
                Ok(Turns::Oblique) => {
                    if let Ok(result) = fillet_mitered(topo, solid, &seeds, radius) {
                        return Ok(result);
                    }
                }
                Ok(Turns::None) | Err(_) => {}
            }
        }
    }
    fillet_cascade(topo, solid, edges, radius)
}

/// Rounds along flat caps joined in closed form
/// ([`crate::fillet::cap_rim`]), under the guards every engine's result
/// passes.
#[cfg(not(target_arch = "wasm32"))]
pub(crate) fn cap_rim_attempt(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
) -> Result<BlendResult, OperationsError> {
    // A cancelled or spent run gets no further attempt.
    remus_blend::governor::checkpoint()?;
    let edges = dedup_seed_edges(edges);
    transactional(topo, |topo| {
        let result =
            crate::fillet::cap_rim::cap_rims(topo, solid, &edges, radius).ok_or_else(|| {
                OperationsError::Unsupported {
                    operation: "fillet",
                    reason: "no flat cap holds the rounds".into(),
                }
            })?;
        reject_open_shell(topo, result.solid)?;
        validate_blend_result(
            topo,
            "fillet",
            solid,
            &result,
            &edges,
            BlendSize::Fillet { radius },
        )?;
        Ok(result)
    })
}

/// How the selected turns of [`fillet_cascade_mitered`] qualify.
#[cfg(not(target_arch = "wasm32"))]
#[derive(Clone, Copy, PartialEq, Eq)]
enum Turns {
    /// Some turn is no square planar corner.
    None,
    /// Every turn's two runs and three faces are mutually square.
    Rectangular,
    /// Every turn's runs and walls are square to each other, but some wall
    /// leans off the face both runs share.
    Oblique,
}

#[cfg(not(target_arch = "wasm32"))]
fn rectangular_turns(
    topo: &Topology,
    solid: SolidId,
    seeds: &[EdgeId],
) -> Result<Turns, OperationsError> {
    use remus_math::tolerance::Tolerance;

    if has_cavity_shells(topo, solid)? {
        return Ok(Turns::None);
    }
    let mut oblique = false;
    let tol = Tolerance::new();
    let adjacency = topo.build_adjacency(solid)?;
    let mut runs = DetHashMap::default();
    let mut corners = DetHashSet::default();
    for &id in seeds {
        let edge = topo.edge(id)?;
        let &[a, b] = adjacency.faces_for_edge(id) else {
            return Ok(Turns::None);
        };
        if !matches!(edge.curve(), EdgeCurve::Line) || a == b {
            return Ok(Turns::None);
        }
        let normal = |f| -> Result<_, OperationsError> {
            Ok(topo
                .face(f)?
                .effective_plane_normal()
                .and_then(|n| n.normalize().ok()))
        };
        let (Some(na), Some(nb)) = (normal(a)?, normal(b)?) else {
            return Ok(Turns::None);
        };
        let (start, end) = (edge.start(), edge.end());
        let Ok(dir) = (topo.vertex(end)?.point() - topo.vertex(start)?.point()).normalize() else {
            return Ok(Turns::None);
        };
        for (vertex, away) in [(start, dir), (end, -dir)] {
            let Some((prev, faces)) = runs.insert(vertex, (away, [(a, na), (b, nb)])) else {
                continue;
            };
            if !corners.insert(vertex) || prev.dot(away).abs() > tol.angular {
                return Ok(Turns::None);
            }
            // The unshared walls must lie on the same side of both
            // departing runs. Opposite signs mean a mixed-convexity pair.
            let [(f, n), (g, m)] = faces;
            // An isolated ridge has no corner to qualify. At a rectangular
            // turn both ridges have mutually perpendicular supports; at an
            // oblique one only the walls are square to each other.
            if na.dot(nb).abs() > tol.angular || n.dot(m).abs() > tol.angular {
                oblique = true;
            }
            let (opposite, other) = if a == f {
                (nb, m)
            } else if a == g {
                (nb, n)
            } else if b == f {
                (na, m)
            } else if b == g {
                (na, n)
            } else {
                return Ok(Turns::None);
            };
            if opposite.dot(other).abs() > tol.angular || prev.dot(opposite) * away.dot(other) <= 0.
            {
                return Ok(Turns::None);
            }
        }
    }
    if corners.is_empty() {
        return Ok(Turns::None);
    }
    let mut degree = DetHashMap::default();
    for (id, _) in adjacency.edge_faces_iter() {
        let edge = topo.edge(id)?;
        for vertex in [edge.start(), edge.end()] {
            if corners.contains(&vertex) {
                if !matches!(edge.curve(), EdgeCurve::Line) {
                    return Ok(Turns::None);
                }
                *degree.entry(vertex).or_insert(0usize) += 1;
            }
        }
    }
    // A G1 continuation would introduce a collinear or curved join.
    // Only expand after the cheap exclusions (including all-edge rounds).
    if !(corners.iter().all(|v| degree.get(v) == Some(&3))
        && remus_blend::g1_chain::expand_g1_chain(topo, solid, seeds, tol)?.len() == seeds.len())
    {
        return Ok(Turns::None);
    }
    Ok(if oblique {
        Turns::Oblique
    } else {
        Turns::Rectangular
    })
}

#[cfg(all(test, not(target_arch = "wasm32")))]
mod mitered_tests;

/// [`fillet_cascade`] with a radius of its own for each edge set: one
/// feature whose edges are rounded at different radii.
///
/// Sets of one radius are [`fillet_cascade`] of all their edges. Otherwise
/// the walking builder takes the sets together, as one call: a concave
/// seam along a boss whose runs differ in radius (a seam up a block wall at
/// one radius, the shoulder across its top at another) is built as one chain,
/// each band at its own radius, mitring where two meet — a later convex
/// round then closes the corner between unequal seam and shoulder bands.
/// Run separately, the second band would have to end on the first, which no
/// engine builds. The result passes the same closed-shell, validation and
/// volume postconditions as every fillet, the volume bounded by the
/// smallest and largest radius.
///
/// # Errors
///
/// `InvalidInput` for an empty selection or a radius that is not finite and
/// positive; otherwise the walking engine's typed refusal. Every error leaves
/// the topology as it was.
pub fn fillet_cascade_radii(
    topo: &mut Topology,
    solid: SolidId,
    sets: &[(Vec<EdgeId>, f64)],
) -> Result<BlendResult, OperationsError> {
    let mut edges: Vec<EdgeId> = Vec::new();
    let (mut smallest, mut largest) = (f64::INFINITY, 0.0f64);
    for (set, radius) in sets {
        if !radius.is_finite() || *radius <= 0.0 {
            return Err(OperationsError::InvalidInput {
                reason: format!("radius must be finite and positive, got {radius}"),
            });
        }
        if set.is_empty() {
            continue;
        }
        smallest = smallest.min(*radius);
        largest = largest.max(*radius);
        edges.extend(set.iter().copied());
    }
    if edges.is_empty() {
        return Err(OperationsError::InvalidInput {
            reason: "no edges specified".into(),
        });
    }
    if smallest.to_bits() == largest.to_bits() {
        return fillet_cascade(topo, solid, &edges, largest);
    }
    let deduped = dedup_seed_edges(&edges);
    if deduped.len() != edges.len() {
        return Err(OperationsError::InvalidInput {
            reason: "an edge is named in more than one radius set".into(),
        });
    }
    validate_seed_selection(topo, solid, "fillet", &edges)?;
    for (set, radius) in sets {
        if !set.is_empty() {
            reject_blend_into_hole(topo, solid, set, *radius)?;
            refuse_cavity_in_blend_reach(topo, solid, set, *radius, "fillet")?;
        }
    }
    crate::classify::mesh_memo::scoped(|| {
        crate::measure::volume_memo::scoped(|| {
            independent_hollow_fillet(topo, solid, &|topo| {
                attempt_with_lazy_material_guard(topo, solid, &edges, largest, &|t| {
                    transactional(t, |t| {
                        let mut builder = FilletBuilder::new(t, solid);
                        for (set, radius) in sets {
                            if !set.is_empty() {
                                builder.add_edges(set, *radius);
                            }
                        }
                        let result = builder.build()?;
                        validate_complete_blend(
                            t,
                            "fillet",
                            solid,
                            &result,
                            &edges,
                            BlendSize::VariableFillet {
                                min_radius: smallest,
                                max_radius: largest,
                            },
                        )?;
                        reject_open_shell(t, result.solid)?;
                        Ok(result)
                    })
                })
            })
        })
    })
}

/// A complete Bézier graph can be an affine map. In that case
/// walking the spline as a curved support fits a different runout on each
/// end plane. Qualify the whole control net and its four parameter edges
/// before using the same circular section as for a planar polyhedron.
///
/// The net may have any degree in either direction (a bicubic height field,
/// or the bilinear patch a STEP file writes for a flat roof); its sides are
/// its four rims, each the matching NURBS row or a straight line between its
/// corners (within the corner vertices' tolerances).
#[cfg(not(target_arch = "wasm32"))]
fn affine_fillet_support(
    t: &Topology,
    solid: SolidId,
    edges: &[EdgeId],
) -> Option<(FaceId, FaceSurface, Vec<EdgeId>)> {
    use remus_math::{tolerance::Tolerance, vec::Point3};
    use remus_topology::explorer::solid_faces;

    let &seed = edges.first()?;
    if !matches!(
        t.edge(seed).ok()?.curve(),
        EdgeCurve::NurbsCurve(_) | EdgeCurve::Line
    ) || edges.iter().any(|&id| id != seed)
        || !t.solid(solid).ok()?.inner_shells().is_empty()
    {
        return None;
    }
    let mut roof = None;
    for fid in solid_faces(t, solid).ok()? {
        let f = t.face(fid).ok()?;
        if !f.inner_wires().is_empty() {
            return None;
        }
        match f.surface() {
            FaceSurface::Plane { .. } => (),
            FaceSurface::Nurbs(s) if roof.is_none() => roof = Some((fid, s)),
            FaceSurface::Nurbs(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => return None,
        }
    }
    let (fid, s) = roof?;
    let (du, dv) = (s.degree_u(), s.degree_v());
    let bezier = |degree: usize| -> Vec<f64> {
        std::iter::repeat_n(0., degree + 1)
            .chain(std::iter::repeat_n(1., degree + 1))
            .collect()
    };
    let (knots_u, knots_v) = (bezier(du), bezier(dv));
    if du == 0
        || dv == 0
        || s.knots_u() != knots_u
        || s.knots_v() != knots_v
        || s.weights()
            .iter()
            .flatten()
            .any(|&w| w.to_bits() != 1_f64.to_bits())
    {
        return None;
    }
    let p = s.control_points();
    let origin = p[0][0];
    let u = p[du][0] - origin;
    let v = p[0][dv] - origin;
    let cross = u.cross(v);
    let span = u.length().max(v.length());
    if cross.length() <= Tolerance::new().linear * span {
        return None;
    }
    let normal = cross.normalize().ok()?;
    let zero = Point3::new(0., 0., 0.);
    let d = normal.dot(origin - zero);
    if !d.is_finite() {
        return None;
    }
    // Nonnegative Bernstein coefficients sum to one, so deviations
    // from the degree-elevated plane are bounded by the worst pole.
    // Charge the local arithmetic plus the rounding already present in
    // the placed poles and in the plane offset. Neither term can raise
    // the allowance above a small fraction of linear tolerance.
    let local = 32. * f64::EPSILON * (u.length() + v.length());
    let storage = 4. * f64::EPSILON * (origin - zero).length();
    let bound = (local + storage).min(Tolerance::new().linear / 64.);
    for (i, row) in p.iter().enumerate() {
        for (j, &pole) in row.iter().enumerate() {
            #[allow(clippy::cast_precision_loss)]
            let gap = (pole - origin) - u * (i as f64 / du as f64) - v * (j as f64 / dv as f64);
            let error = gap.length();
            if !error.is_finite() || error > bound || (normal.dot(pole - zero) - d).abs() > bound {
                return None;
            }
        }
    }
    // The four rims as pole rows: v = 0, u = 1, v = 1, u = 0.
    let rows: [Vec<Point3>; 4] = [
        (0..=du).map(|i| p[i][0]).collect(),
        (0..=dv).map(|j| p[du][j]).collect(),
        (0..=du).map(|i| p[i][dv]).collect(),
        (0..=dv).map(|j| p[0][j]).collect(),
    ];
    let sides = t.wire(t.face(fid).ok()?.outer_wire()).ok()?.edges();
    let mut rims = vec![seed; 4];
    let mut seen = [false; 4];
    if sides.len() != 4 {
        return None;
    }
    for side in sides {
        let edge = t.edge(side.edge()).ok()?;
        let start = t.vertex(edge.start()).ok()?;
        let end = t.vertex(edge.end()).ok()?;
        let rim = match edge.curve() {
            EdgeCurve::NurbsCurve(c) => {
                let poles = c.control_points();
                if edge.trim() != Some((0., 1.))
                    || c.knots() != bezier(c.degree())
                    || c.weights().iter().any(|&w| w.to_bits() != 1_f64.to_bits())
                    || Some(&start.point()) != poles.first()
                    || Some(&end.point()) != poles.last()
                {
                    return None;
                }
                (0..4).find(|&k| rows[k].as_slice() == poles)?
            }
            // A straight side between a rim's two corners: the rim of an
            // affine net is that segment.
            EdgeCurve::Line => {
                let near = |vertex: &remus_topology::vertex::Vertex, corner: Point3| {
                    (vertex.point() - corner).length()
                        <= vertex.tolerance().max(Tolerance::new().linear)
                };
                (0..4).find(|&k| {
                    let (a, b) = (rows[k][0], rows[k][rows[k].len() - 1]);
                    (near(start, a) && near(end, b)) || (near(start, b) && near(end, a))
                })?
            }
            EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return None,
        };
        if seen[rim] {
            return None;
        }
        seen[rim] = true;
        rims[rim] = side.edge();
    }
    for id in remus_topology::explorer::solid_edges(t, solid).ok()? {
        if !rims.contains(&id) && !matches!(t.edge(id).ok()?.curve(), EdgeCurve::Line) {
            return None;
        }
    }
    rims.contains(&seed)
        .then_some((fid, FaceSurface::Plane { normal, d }, rims))
}

fn fillet_cascade_attempts(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
) -> Result<BlendResult, OperationsError> {
    let refusal = match fillet_cascade_attempts_as_given(topo, solid, edges, radius) {
        Ok(result) => return Ok(result),
        Err(error) => error,
    };
    // A boss the boolean left in pieces: the same attempts with the pieces
    // the selection runs along merged into one face. Last, so every
    // selection that builds as given keeps its result.
    match preview_checks::optional(|| {
        transactional(topo, |t| fillet_on_merged_boss(t, solid, edges, radius))
    }) {
        Ok(Some(result)) => Ok(result),
        Ok(None) | Err(_) => Err(refusal),
    }
}

/// Whether `face`, a cylinder face, shares an edge with another face on the
/// same cylinder and of the same orientation: one piece of a face a boolean
/// left split.
fn split_cylinder_piece(
    topo: &Topology,
    adjacency: &remus_topology::adjacency::AdjacencyIndex,
    face: FaceId,
) -> Result<bool, OperationsError> {
    let data = topo.face(face)?;
    if !matches!(data.surface(), FaceSurface::Cylinder(_)) {
        return Ok(false);
    }
    for edge in remus_topology::explorer::face_edges(topo, face)? {
        for &other in adjacency.faces_for_edge(edge) {
            if other == face {
                continue;
            }
            let neighbour = topo.face(other)?;
            if neighbour.is_reversed() == data.is_reversed()
                && crate::heal::surfaces_equivalent_pub(neighbour.surface(), data.surface())
            {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// The cascade with the pieces of a boss the selection runs along merged
/// into one face first, or `None` when no selected edge borders such a piece
/// (or merging them changes nothing).
///
/// A boolean keeps a fused boss's side in the pieces its trimming left, each
/// valid on its own. With a cylinder's parameter seam where a block's corner
/// cuts it, the side comes out as one face; turned so the seam is anywhere
/// else, the part above the block's top and the part beside the block (split
/// again at the seam) stay separate faces on one cylinder, and the concave
/// arc between the boss and the top is cut where they meet. The seam blend
/// wants one face carrying the whole concave chain, and the boss corner one
/// boss face bordering both its bands, so a selection that builds on the
/// first body was refused on the second (`unsupported-vertex-blend`) though
/// the two are the same solid.
///
/// Only the groups of same-cylinder faces that hold a face the selection
/// runs along are merged, on a new shell over the input's faces: the input
/// keeps its own faces and shell. The retry stands only when it honours the
/// selection as given and keeps a usable face record; otherwise everything
/// it made is rolled back and the selection stays refused:
///
/// - a selection that stops partway along an edge the boolean cut in pieces
///   (part of the top arc) is refused, since on the merged body the band
///   would run on over the pieces left out;
/// - the record composes the merge with the blend's, so it reads from the
///   input's faces, and a face the blend built on the merged boss names only
///   the pieces bordering the selected edges it was built along
///   ([`trace_merged_pieces`]); a blend without a record is refused.
///
/// The private merged body and the intermediate solids of the retry are
/// retired once the result stands; if one cannot be, the retry stands down
/// and is rolled back like any other.
fn fillet_on_merged_boss(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
) -> Result<Option<BlendResult>, OperationsError> {
    let source = topo.solid(solid)?;
    if !source.inner_shells().is_empty() {
        return Ok(None);
    }
    let faces = topo.shell(source.outer_shell())?.faces().to_vec();
    let adjacency = topo.build_adjacency(solid)?;
    let mut pieces: DetHashSet<FaceId> = DetHashSet::default();
    for &edge in edges {
        for &face in adjacency.faces_for_edge(edge) {
            if split_cylinder_piece(topo, &adjacency, face)? {
                pieces.insert(face);
            }
        }
    }
    if pieces.is_empty() {
        return Ok(None);
    }
    // Nothing the retry makes outlives a retry that does not stand.
    let scaffold = remus_topology::transaction::RollbackSnapshot::capture(topo);
    match merged_boss_attempt(topo, solid, faces, &pieces, &adjacency, edges, radius) {
        Ok(Some(result)) => {
            drop(scaffold);
            Ok(Some(result))
        }
        Ok(None) => {
            scaffold.restore(topo);
            Ok(None)
        }
        Err(error) => {
            scaffold.restore(topo);
            Err(error)
        }
    }
}

/// The body of [`fillet_on_merged_boss`], run under its rollback snapshot:
/// `Ok(None)` and every error leave the snapshot to restore, and only a
/// result whose scratch solids are all retired stands.
fn merged_boss_attempt(
    topo: &mut Topology,
    solid: SolidId,
    faces: Vec<FaceId>,
    pieces: &DetHashSet<FaceId>,
    adjacency: &remus_topology::adjacency::AdjacencyIndex,
    edges: &[EdgeId],
    radius: f64,
) -> Result<Option<BlendResult>, OperationsError> {
    use remus_topology::shell::Shell;
    use remus_topology::solid::Solid;

    let live_before: DetHashSet<SolidId> = topo.solids().iter().map(|(id, _)| id).collect();
    let shell = topo.add_shell(Shell::new(faces)?);
    let work = topo.add_solid(Solid::new(shell, Vec::new()));
    let history = crate::heal::unify_faces_with_history_selecting(topo, work, |topo, group| {
        // The merged face keeps the carrier of a piece the selection runs
        // along; groups the selection does not touch stay as they are.
        let keep = group.iter().copied().find(|face| pieces.contains(face))?;
        matches!(topo.face(keep).ok()?.surface(), FaceSurface::Cylinder(_)).then(|| {
            std::iter::once(keep)
                .chain(group.iter().copied().filter(|&face| face != keep))
                .collect()
        })
    })?;
    splice_merged_boss_cycles(topo, &history.modified)?;
    // A selected edge between two pieces is gone; that selection is not this.
    let merged = topo.build_adjacency(work)?;
    if history.faces_merged == 0
        || edges
            .iter()
            .any(|&edge| merged.faces_for_edge(edge).len() != 2)
        || stops_partway(topo, &merged, edges)?
    {
        return Ok(None);
    }
    let mut result = fillet_cascade_attempts_as_given(topo, work, edges, radius)?;
    let merge = BlendFaceOrigins {
        survived: history.modified.clone(),
        ..BlendFaceOrigins::default()
    };
    let Some(mut origins) = result
        .face_origins
        .as_ref()
        .and_then(|origins| merge.then(origins))
    else {
        return Ok(None);
    };
    trace_merged_pieces(&mut origins, &history.modified, adjacency, edges);
    result.face_origins = Some(origins);
    validate_complete_blend(
        topo,
        "fillet",
        solid,
        &result,
        edges,
        BlendSize::Fillet { radius },
    )?;
    // Retire the private merged body and the retry's intermediates; the
    // result keeps every entity it shares with them.
    let made: Vec<SolidId> = topo
        .solids()
        .iter()
        .map(|(id, _)| id)
        .filter(|id| *id != result.solid && !live_before.contains(id))
        .collect();
    for scratch in made {
        // A scratch solid that cannot be retired (an arena problem the
        // deletion trips over) would stay live beside the result: the
        // retry does not stand, and its caller rolls everything back.
        if let Err(error) = topo.delete_solid(scratch) {
            log::debug!(
                "fillet_on_merged_boss: scratch solid not retired, retry withdrawn: {error}"
            );
            return Ok(None);
        }
    }
    Ok(Some(result))
}

/// Give each merged boss wall one boundary walk.
///
/// Unification stores a cylinder wall that stands partly outside the block
/// and rises above its top as touching cycles (the part beside the block,
/// the seam slit and the ring above it, meeting at the seam's vertices; see
/// [`remus_topology::touching_cycles`]), and chart readers splice them on
/// read. The boss-corner construction reads the stored wires and refuses a
/// boss face with inner wires, so on the retry's private merged body each
/// merged cylinder face whose cycles all splice into its outer walk gets that
/// walk as its only wire: the same oriented edges, so the same region. Faces
/// with a cycle that does not splice are left as stored. Only faces the merge
/// built are touched, never the input's.
///
/// The cycles a face gives up are handed to a holder face of the same carrier
/// in a scratch solid of its own, never left as standalone wires (which
/// solid deletion keeps as roots, with their edges and vertices). The retry's
/// cleanup deletes that solid with its other scratch solids, and a retry that
/// does not stand rolls it back with everything else.
fn splice_merged_boss_cycles(
    topo: &mut Topology,
    modified: &[(FaceId, FaceId)],
) -> Result<(), OperationsError> {
    let mut merged: Vec<FaceId> = modified
        .iter()
        .filter(|(from, into)| from != into)
        .map(|&(_, into)| into)
        .collect();
    merged.compact_sort_unstable_by_key(|face| face.index());
    merged.dedup();
    for face in merged {
        let data = topo.face(face)?;
        if data.inner_wires().is_empty() || !matches!(data.surface(), FaceSurface::Cylinder(_)) {
            continue;
        }
        let walks = remus_topology::touching_cycles::chart_walks(topo, data, true)?;
        if !walks.spliced || !walks.holes.is_empty() {
            continue;
        }
        let (outer, inner, surface) = (
            data.outer_wire(),
            data.inner_wires().to_vec(),
            data.surface().clone(),
        );
        let holder = if data.is_reversed() {
            remus_topology::face::Face::new_reversed(outer, inner, surface)
        } else {
            remus_topology::face::Face::new(outer, inner, surface)
        };
        let wire = topo.add_wire(remus_topology::wire::Wire::new(walks.outer, true)?);
        topo.set_face_boundary_wires(face, wire, Vec::new())?;
        let holder = topo.add_face(holder);
        let shell = topo.add_shell(remus_topology::shell::Shell::new(vec![holder])?);
        topo.add_solid(remus_topology::solid::Solid::new(shell, Vec::new()));
    }
    Ok(())
}

/// Whether a selected edge runs on, past one of its ends, into an edge that
/// is not selected but lies on the same line or circle between the same two
/// faces of the merged body: the selection stops partway along an edge the
/// boolean cut in pieces.
fn stops_partway(
    topo: &Topology,
    merged: &remus_topology::adjacency::AdjacencyIndex,
    edges: &[EdgeId],
) -> Result<bool, OperationsError> {
    let mut at_vertex: DetHashMap<usize, Vec<EdgeId>> = DetHashMap::default();
    for (edge, _) in merged.edge_faces_iter() {
        let data = topo.edge(edge)?;
        for vertex in [data.start(), data.end()] {
            at_vertex.entry(vertex.index()).or_default().push(edge);
        }
    }
    let pair = |edge: EdgeId| {
        let mut faces = merged.faces_for_edge(edge).to_vec();
        faces.compact_sort_unstable_by_key(|face| face.index());
        faces
    };
    for &edge in edges {
        let data = topo.edge(edge)?;
        let faces = pair(edge);
        for vertex in [data.start(), data.end()] {
            for &other in at_vertex
                .get(&vertex.index())
                .map_or(&[][..], Vec::as_slice)
            {
                if other != edge
                    && !edges.contains(&other)
                    && pair(other) == faces
                    && same_carrier(topo, edge, other)?
                {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// Whether two edges may lie on one carrier curve, for [`stops_partway`].
///
/// Lines and circles are compared exactly. Every other pairing that could
/// share a carrier answers `true`: a wrong `false` here would let
/// [`stops_partway`] accept a selection that stops partway along a cut edge,
/// whereas a wrong `true` only stands the merged-boss retry down and keeps
/// the original refusal. Only pairings that can never share a carrier (a
/// line beside a conic, a circle beside a line or an open conic) answer
/// `false`.
fn same_carrier(topo: &Topology, a: EdgeId, b: EdgeId) -> Result<bool, OperationsError> {
    let tolerance = remus_math::tolerance::Tolerance::new().linear * 100.0;
    let (ea, eb) = (topo.edge(a)?, topo.edge(b)?);
    Ok(match ea.curve() {
        EdgeCurve::Line => match eb.curve() {
            EdgeCurve::Line => {
                let p = topo.vertex(ea.start())?.point();
                let q = topo.vertex(ea.end())?.point();
                let Ok(along) = (q - p).normalize() else {
                    return Ok(true);
                };
                let mut on = true;
                for vertex in [eb.start(), eb.end()] {
                    let d = topo.vertex(vertex)?.point() - p;
                    on &= (d - along * d.dot(along)).length() <= tolerance;
                }
                on
            }
            EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => false,
            // A NURBS curve may be a straight line in disguise.
            EdgeCurve::NurbsCurve(_) => true,
        },
        EdgeCurve::Circle(ca) => match eb.curve() {
            EdgeCurve::Circle(cb) => {
                (ca.center() - cb.center()).length() <= tolerance
                    && (ca.radius() - cb.radius()).abs() <= tolerance
                    && ca.normal().cross(cb.normal()).length() <= 1e-9
            }
            EdgeCurve::Line | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => false,
            // An ellipse with equal axes or a rational NURBS may be this
            // circle in another form.
            EdgeCurve::Ellipse(_) | EdgeCurve::NurbsCurve(_) => true,
        },
        // Carriers not compared here: assume the selection may run on, so
        // the retry stands down rather than widen it.
        EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Ellipse(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => true,
    })
}

/// Trace the faces a merged-boss retry built back to the boss pieces they
/// really meet.
///
/// Composed through the merge, a face built on the merged boss names every
/// piece the merge consumed, including pieces nowhere near it. Each built
/// face keeps, of each merged group, the pieces that border a selected edge
/// whose other face is among its own sources (a band's run lies between its
/// support and those pieces); failing that, the group's pieces that border
/// any selected edge; failing that, the group's pieces it names.
fn trace_merged_pieces(
    origins: &mut BlendFaceOrigins,
    modified: &[(FaceId, FaceId)],
    adjacency: &remus_topology::adjacency::AdjacencyIndex,
    edges: &[EdgeId],
) {
    let mut consumed: DetHashMap<usize, usize> = DetHashMap::default();
    for &(from, into) in modified {
        if from != into {
            *consumed.entry(into.index()).or_default() += 1;
        }
    }
    let group_of: DetHashMap<usize, usize> = modified
        .iter()
        .filter(|(from, into)| from != into && consumed.get(&into.index()) > Some(&1))
        .map(|(from, into)| (from.index(), into.index()))
        .collect();
    let borders = |piece: FaceId, others: &[FaceId]| {
        edges.iter().any(|&edge| {
            let faces = adjacency.faces_for_edge(edge);
            faces.contains(&piece)
                && (others.is_empty() || faces.iter().any(|face| others.contains(face)))
        })
    };
    for (_, sources) in &mut origins.created {
        let others: Vec<FaceId> = sources
            .iter()
            .copied()
            .filter(|face| !group_of.contains_key(&face.index()))
            .collect();
        let mut keep: DetHashSet<usize> = DetHashSet::default();
        let mut groups: Vec<usize> = sources
            .iter()
            .filter_map(|face| group_of.get(&face.index()).copied())
            .collect();
        groups.compact_sort_unstable();
        groups.dedup();
        for group in groups {
            let members: Vec<FaceId> = sources
                .iter()
                .copied()
                .filter(|face| group_of.get(&face.index()) == Some(&group))
                .collect();
            let mut chosen: Vec<FaceId> = members
                .iter()
                .copied()
                .filter(|&piece| !others.is_empty() && borders(piece, &others))
                .collect();
            if chosen.is_empty() {
                chosen = members
                    .iter()
                    .copied()
                    .filter(|&piece| borders(piece, &[]))
                    .collect();
            }
            if chosen.is_empty() {
                chosen = members;
            }
            keep.extend(chosen.iter().map(|face| face.index()));
        }
        sources
            .retain(|face| !group_of.contains_key(&face.index()) || keep.contains(&face.index()));
    }
}

/// [`fillet_cascade_attempts`] on the body as it stands: every engine and
/// reordering, without merging a boss's pieces.
fn fillet_cascade_attempts_as_given(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
) -> Result<BlendResult, OperationsError> {
    let refusal = match fillet_cascade_engines(topo, solid, edges, radius) {
        Ok(result) => return Ok(result),
        Err(error) => error,
    };
    // A chain that runs onto an earlier band can be refused only because of
    // the order the fillets were made in: rebuild those bands after this one,
    // as the order that builds would have. The original refusal stays the
    // answer when that does not apply or does not build.
    if let Ok(Some(result)) = preview_checks::optional(|| {
        transactional(topo, |t| {
            crate::resize_blend::fillet_across_earlier_blends(
                t,
                solid,
                edges,
                radius,
                fillet_cascade_engines,
            )
        })
    }) {
        return Ok(result);
    }
    // A chain that runs into a recognized blend group (bands ending on
    // sampled corners, which the reorder above cannot take off one by one):
    // remove the whole group to sharp and re-fillet it with the selection as
    // one more stage, in the planner's order.
    if let Ok(Some(edit)) = preview_checks::optional(|| {
        crate::blend_cluster::fillet_through_blend_group(topo, solid, edges, radius)
    }) {
        return Ok(crate::blend_cluster::group_fillet_result(edges, edit));
    }
    // Features that touch each other, which no engine takes in one pass,
    // can each build once the one before it has: a seam, then the edges
    // that run into its band, then those that run into theirs.
    if let Ok(Some(result)) = preview_checks::optional(|| {
        transactional(topo, |t| {
            fillet_touching_features_in_steps(t, solid, edges, radius)
        })
    }) {
        return Ok(result);
    }
    match preview_checks::optional(|| {
        transactional(topo, |t| fillet_carrying_cavities(t, solid, edges, radius))
    }) {
        Ok(Some(result)) => Ok(result),
        Ok(None) | Err(_) => Err(refusal),
    }
}

/// Where a selected edge lies, so a later step can find what is left of it
/// after an earlier step trimmed its faces.
#[derive(Clone, Copy)]
pub(crate) enum SeedCarrier {
    /// A straight edge: the segment it spanned.
    Line(remus_math::vec::Point3, remus_math::vec::Point3),
    /// A circular edge: its circle.
    Circle {
        center: remus_math::vec::Point3,
        normal: remus_math::vec::Vec3,
        radius: f64,
    },
}

impl SeedCarrier {
    pub(crate) fn of(topo: &Topology, edge: EdgeId) -> Option<Self> {
        let edge = topo.edge(edge).ok()?;
        match edge.curve() {
            EdgeCurve::Line => Some(Self::Line(
                topo.vertex(edge.start()).ok()?.point(),
                topo.vertex(edge.end()).ok()?.point(),
            )),
            EdgeCurve::Circle(circle) => Some(Self::Circle {
                center: circle.center(),
                normal: circle.normal(),
                radius: circle.radius(),
            }),
            EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_)
            | EdgeCurve::NurbsCurve(_) => None,
        }
    }

    /// Whether `edge` lies on this carrier: a straight edge inside the
    /// seed's segment, or an arc of the seed's circle.
    pub(crate) fn carries(&self, topo: &Topology, edge: EdgeId, tolerance: f64) -> bool {
        let Ok(data) = topo.edge(edge) else {
            return false;
        };
        let (Ok(start), Ok(end)) = (topo.vertex(data.start()), topo.vertex(data.end())) else {
            return false;
        };
        let ends = [start.point(), end.point()];
        let curve = data.curve();
        match self {
            Self::Line(a, b) => {
                if !matches!(curve, EdgeCurve::Line) {
                    return false;
                }
                let span = *b - *a;
                let length = span.length();
                if length <= tolerance {
                    return false;
                }
                let along = span * (1.0 / length);
                ends.iter().all(|&p| {
                    let t = (p - *a).dot(along);
                    let off = (p - *a) - along * t;
                    off.length() <= tolerance && t >= -tolerance && t <= length + tolerance
                })
            }
            Self::Circle {
                center,
                normal,
                radius,
            } => match curve {
                EdgeCurve::Circle(circle) => {
                    (circle.center() - *center).length() <= tolerance
                        && (circle.radius() - radius).abs() <= tolerance
                        && circle.normal().cross(*normal).length() <= tolerance
                }
                EdgeCurve::Line
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_)
                | EdgeCurve::NurbsCurve(_) => false,
            },
        }
    }
}

/// Fillet a selection whose features touch, one feature at a time, when no
/// engine takes it whole.
///
/// A concave seam where a boss meets a block, the block's top edges that
/// run into it and a block corner edge that meets one of those form one
/// selection in any CAD tool, but meet at vertices where two stripes cross
/// and no engine builds that vertex blend. Each feature builds once the one
/// it runs into exists: the seam as one band, then each top edge rounding
/// into that band, then the corner edge rounding into the top edge's.
///
/// Features are the selection's connected runs of one convexity, concave
/// first, since a convex edge ending at a concave seam rounds into the seam's
/// band and not the reverse. A run that refuses as a whole is retried an
/// edge at a time; an edge that refuses waits until the others have built.
/// Each step finds what is left of its edges on the solid the step before
/// it made (a trimmed edge keeps its line or circle). Nothing is reported
/// unless every named edge built, and the finished body is checked against
/// the input as one blend.
///
/// `Ok(None)` is reserved for declining before any step runs. Once the
/// first step can have built a solid, return an error on every refusal so
/// the caller's transaction rolls back all earlier steps. The cascade
/// still reports the original walking engine's refusal.
fn fillet_touching_features_in_steps(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
) -> Result<Option<BlendResult>, OperationsError> {
    const MAX_EDGES: usize = 32;
    if edges.len() < 2 || edges.len() > MAX_EDGES {
        return Ok(None);
    }
    let tolerance = remus_math::tolerance::Tolerance::new().linear * 100.0;

    let mut carriers = Vec::with_capacity(edges.len());
    for &edge in edges {
        let Some(carrier) = SeedCarrier::of(topo, edge) else {
            return Ok(None);
        };
        carriers.push(carrier);
    }
    let mut concave = Vec::with_capacity(edges.len());
    {
        let adjacency = topo.build_adjacency(solid)?;
        let mut classifier = crate::classify::RobustClassifier::new(topo, solid, 0.01, 1e-7);
        for &edge in edges {
            let convex =
                match edge_is_convex(topo, &adjacency, edge, radius * 0.25, &mut classifier)? {
                    Some(convex) => Some(convex),
                    None => edge_is_convex_across(
                        topo,
                        &adjacency,
                        edge,
                        radius * 0.05,
                        &mut classifier,
                    )?,
                };
            match convex {
                Some(convex) => concave.push(!convex),
                None => return Ok(None),
            }
        }
    }

    // Runs: edges of one convexity joined through shared vertices.
    let mut parent: Vec<usize> = (0..edges.len()).collect();
    let ends: Vec<[usize; 2]> = edges
        .iter()
        .map(|&edge| {
            topo.edge(edge)
                .map(|e| [e.start().index(), e.end().index()])
        })
        .collect::<Result<_, _>>()?;
    let mut touching = false;
    for i in 0..edges.len() {
        for j in i + 1..edges.len() {
            if ends[i].iter().any(|v| ends[j].contains(v)) {
                touching = true;
                if concave[i] == concave[j] {
                    let (a, b) = (
                        union_find_root(&mut parent, i),
                        union_find_root(&mut parent, j),
                    );
                    parent[b] = a;
                }
            }
        }
    }
    if !touching {
        return Ok(None);
    }
    let mut runs: Vec<(bool, Vec<usize>)> = Vec::new();
    for i in 0..edges.len() {
        let r = union_find_root(&mut parent, i);
        match runs
            .iter_mut()
            .find(|(_, members)| union_find_root(&mut parent, members[0]) == r)
        {
            Some((_, members)) => members.push(i),
            None => runs.push((concave[i], vec![i])),
        }
    }
    if runs.len() < 2 {
        return Ok(None);
    }
    runs.compact_sort_by_key(|&(is_concave, _)| !is_concave);

    let mut queue: std::collections::VecDeque<Vec<usize>> =
        runs.into_iter().map(|(_, members)| members).collect();
    let mut current = solid;
    let mut engine: Option<BlendEngine> = None;
    // The steps' face records, composed: `None` once a step kept none, or
    // once two do not chain.
    let mut origins: Option<Option<BlendFaceOrigins>> = None;
    let mut waiting = 0_usize;
    while let Some(group) = queue.pop_front() {
        // What is left of each edge on the current solid.
        let adjacency = topo.build_adjacency(current)?;
        let live = |edge: EdgeId| adjacency.faces_for_edge(edge).len() == 2;
        let current_edges = remus_topology::explorer::solid_edges(topo, current)?;
        let mut step_edges = Vec::with_capacity(group.len());
        for &i in &group {
            if live(edges[i]) && carriers[i].carries(topo, edges[i], tolerance) {
                step_edges.push(edges[i]);
                continue;
            }
            let found: Vec<EdgeId> = current_edges
                .iter()
                .copied()
                .filter(|&edge| live(edge) && carriers[i].carries(topo, edge, tolerance))
                .collect();
            let [edge] = found.as_slice() else {
                return Err(OperationsError::Unsupported {
                    operation: "fillet",
                    reason: "cannot identify a unique edge after an earlier fillet step".into(),
                });
            };
            step_edges.push(*edge);
        }
        match transactional(topo, |t| {
            fillet_cascade_engines(t, current, &step_edges, radius)
        }) {
            Ok(step) => {
                engine = Some(match engine {
                    Some(seen) if seen != step.engine => BlendEngine::Mixed,
                    Some(seen) => seen,
                    None => step.engine,
                });
                origins = Some(match origins {
                    None => step.face_origins,
                    Some(before) => before
                        .zip(step.face_origins)
                        .and_then(|(before, step)| before.then(&step)),
                });
                current = step.solid;
                waiting = 0;
            }
            Err(_) if group.len() > 1 => {
                for &i in group.iter().rev() {
                    queue.push_front(vec![i]);
                }
            }
            Err(error) => {
                queue.push_back(group);
                waiting += 1;
                if waiting > queue.len() {
                    return Err(error);
                }
            }
        }
    }

    let result = BlendResult {
        solid: current,
        succeeded: edges.to_vec(),
        failed: Vec::new(),
        is_partial: false,
        skipped: Vec::new(),
        // A band built by one step is trimmed by the next, so the steps'
        // records are composed, not concatenated
        // ([`BlendFaceOrigins::then`]).
        face_origins: origins.flatten(),
        engine: engine.unwrap_or(BlendEngine::Mixed),
    };
    validate_complete_blend(
        topo,
        "fillet",
        solid,
        &result,
        edges,
        BlendSize::Fillet { radius },
    )?;
    Ok(Some(result))
}

/// The cascade on a hollow body's outer shell alone, with its cavity shells
/// carried through, or `None` when the body has no cavity.
///
/// The rolling-ball engine and the band-removal heal refuse cavity shells,
/// and the walking builder carries them only when it can certify its own
/// reach. A cavity shell shares no edge with the outer shell, so the outer
/// shell can be filleted on its own. Everything the fillet changed is
/// enclosed by the faces it removed and the faces it built, so a cavity clear
/// of all their bounds is untouched and still enclosed by the result.
fn fillet_carrying_cavities(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
) -> Result<Option<BlendResult>, OperationsError> {
    use remus_topology::solid::Solid;
    let source = topo.solid(solid)?;
    let cavities = source.inner_shells().to_vec();
    if cavities.is_empty() {
        return Ok(None);
    }
    let outer = source.outer_shell();
    let input_faces: DetHashSet<FaceId> = topo.shell(outer)?.faces().iter().copied().collect();
    let outer_only = topo.add_solid(Solid::new(outer, Vec::new()));
    let mut result = fillet_cascade_attempts(topo, outer_only, edges, radius)?;

    let refusal = || OperationsError::Unsupported {
        operation: "fillet",
        reason: "the fillet reaches a cavity shell".into(),
    };
    let built = topo.solid(result.solid)?;
    if !built.inner_shells().is_empty() {
        return Err(refusal());
    }
    let result_outer = built.outer_shell();
    let result_faces: DetHashSet<FaceId> =
        topo.shell(result_outer)?.faces().iter().copied().collect();
    let mut changed = Vec::new();
    for &face in input_faces.symmetric_difference(&result_faces) {
        changed.push(face_containment_box(topo, face)?.ok_or_else(refusal)?);
    }
    for &shell in &cavities {
        for &face in topo.shell(shell)?.faces() {
            let cavity = face_containment_box(topo, face)?.ok_or_else(refusal)?;
            if changed.iter().any(|aabb| aabb.intersects(cavity)) {
                return Err(refusal());
            }
        }
    }

    let carried = topo.add_solid(Solid::new(result_outer, cavities.clone()));
    reject_open_shell(topo, carried)?;
    if let Some(origins) = result.face_origins.as_mut() {
        for &shell in &cavities {
            origins
                .survived
                .extend(topo.shell(shell)?.faces().iter().map(|&face| (face, face)));
        }
    }
    result.solid = carried;
    Ok(Some(result))
}

/// A box containing every point of `face`, or `None` where none is
/// certified.
///
/// The distance bounds certify planes, spheres, tori and NURBS faces. They
/// leave a cylinder patch to their exhaustive path, but its axial coordinate
/// peaks on its wire, which their fallback box covers, and the patch never
/// leaves its carrier: the box around the carrier's discs at those axial
/// extremes contains it.
pub(super) fn face_containment_box(
    topo: &Topology,
    face: FaceId,
) -> Result<Option<remus_math::aabb::Aabb3>, OperationsError> {
    let bound = remus_check::distance::face_bounds::face_bound(topo, face)?;
    if bound.prunable {
        return Ok(Some(bound.aabb));
    }
    let FaceSurface::Cylinder(cylinder) = topo.face(face)?.surface() else {
        return Ok(None);
    };
    // Any other reason means a wire bound was not established either.
    if bound.unprunable_reason != Some("cylinder_projection_outside_edge_bounds") {
        return Ok(None);
    }
    let (origin, axis, radius) = (cylinder.origin(), cylinder.axis(), cylinder.radius());
    let (min, max) = (bound.aabb.min, bound.aabb.max);
    let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
    for x in [min.x(), max.x()] {
        for y in [min.y(), max.y()] {
            for z in [min.z(), max.z()] {
                let along = (remus_math::vec::Point3::new(x, y, z) - origin).dot(axis);
                low = low.min(along);
                high = high.max(along);
            }
        }
    }
    let reach = remus_math::vec::Vec3::new(radius, radius, radius);
    Ok(Some(remus_math::aabb::Aabb3::from_points(
        [low, high].into_iter().flat_map(|along| {
            let centre = origin + axis * along;
            [centre + reach, centre - reach]
        }),
    )))
}

fn fillet_cascade_engines(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
) -> Result<BlendResult, OperationsError> {
    let walking_refusal = match transactional(topo, |t| {
        let result = fillet_v2_attempts(t, solid, edges, radius)?;
        reject_open_shell(t, result.solid)?;
        Ok(result)
    }) {
        Ok(result) => return Ok(result),
        Err(error) => error,
    };
    if let Ok(result) = transactional(topo, |t| {
        // The rolling-ball rebuild carries holed caps through as topology but
        // does not itself check that the setback clears their holes; without
        // this the fallback quietly succeeds where `fillet_v2` refused.
        reject_blend_into_hole(t, solid, edges, radius)?;
        // The same lazy B71 material guard `fillet_v2` gives its own
        // rolling-ball attempt, so the fallback cannot ship a wrong-side band
        // the walking engine's route would have refused.
        // Only here may a straight stripe that runs into a step close with a
        // section facet: the walking engine has already refused the
        // selection, so no result it would have produced is replaced.
        let result = attempt_with_lazy_material_guard(t, solid, edges, radius, &|t| {
            planar_fillet_result(t, solid, edges, radius, RollingBallMode::CloseRunouts)
        })?;
        reject_open_shell(t, result.solid)?;
        Ok(result)
    }) {
        return Ok(result);
    }
    Err(walking_refusal)
}

/// A candidate is acceptable only if its outer shell is a closed 2-manifold.
/// The weaker manifold-only check accepts open shells (a fillet that leaves a
/// cap untrimmed at a contact circle), which tessellate to a plausible but
/// wrong volume.
fn reject_open_shell(topo: &Topology, solid: SolidId) -> Result<(), OperationsError> {
    let shell = topo.shell(topo.solid(solid)?.outer_shell())?;
    remus_topology::validation::validate_shell_closed(shell, topo).map_err(|_| {
        OperationsError::InvalidInput {
            reason: "fillet produced an open shell".into(),
        }
    })
}

/// Stable machine-readable code for a blend failure.
///
/// Consumers on the far side of the WASM boundary (e.g. the OpenZCAD
/// adapter) receive errors as strings, so the bindings prefix messages with
/// this code to let callers branch on the cause without matching prose.
/// Codes are API: never rename one, only add.
#[must_use]
pub fn blend_failure_code(error: &OperationsError) -> &'static str {
    match error {
        OperationsError::Blend(BlendError::UnsupportedVertexBlend { .. }) => {
            "unsupported-vertex-blend"
        }
        OperationsError::Blend(BlendError::SetbackMismatch { .. }) => "setback-mismatch",
        OperationsError::Blend(BlendError::UnsupportedSetbackCorner { .. }) => {
            "unsupported-setback-corner"
        }
        OperationsError::Blend(BlendError::UnsupportedFaceFaceBlend { .. }) => {
            "unsupported-face-face-blend"
        }
        OperationsError::Blend(BlendError::TrimmingFailure { .. }) => "trimming-failure",
        OperationsError::Blend(BlendError::CliffEncountered { .. }) => "cliff-encountered",
        OperationsError::Blend(BlendError::RadiusTooLarge { .. }) => "radius-too-large",
        OperationsError::Blend(BlendError::CornerFailure { .. }) => "corner-failure",
        OperationsError::Blend(BlendError::EdgesNotBlended { .. }) => "edges-not-blended",
        OperationsError::Blend(BlendError::UnsupportedSurface { .. }) => "unsupported-surface",
        OperationsError::Blend(BlendError::UnsupportedVariableSupport { .. }) => {
            "unsupported-variable-support"
        }
        OperationsError::Blend(BlendError::UnsupportedSeamCrossing { .. }) => {
            "unsupported-seam-crossing"
        }
        OperationsError::Blend(_) => "blend-failed",
        OperationsError::Math(remus_math::MathError::Cancelled) => "cancelled",
        OperationsError::Math(remus_math::MathError::ResourceLimitExceeded { .. }) => {
            "resource-limit"
        }
        OperationsError::PartialResult { .. } => "partial-result",
        OperationsError::ChamferTangentChainRequired { .. } => "chamfer-tangent-chain-required",
        OperationsError::InvalidInput { .. } => "invalid-input",
        OperationsError::PostconditionFailed { .. } => "postcondition-failed",
        OperationsError::Unsupported {
            operation: "fillet_variable",
            ..
        } => "unsupported-variable-boundary",
        _ => "fillet-failed",
    }
}

/// Chamfer edges with two distances (v2 engine).
///
/// Exactly the selected edges are chamfered; the selection never propagates
/// along tangent continuations ([`chamfer_v2_tangent_chain`] does). When the
/// selection alone does not build but ends inside a longer tangent chain
/// whose chamfer builds — a free-end edge running on through a round's end
/// arc and down a vertical edge — the refusal is
/// [`OperationsError::ChamferTangentChainRequired`], naming the chain so the
/// caller can select it. Every other refusal is returned as it stands.
///
/// # Errors
/// Returns `OperationsError` if distances are non-positive, edges are empty,
/// or the blend computation fails.
pub fn chamfer_v2(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    d1: f64,
    d2: f64,
) -> Result<BlendResult, OperationsError> {
    let refusal = match chamfer_v2_selection(topo, solid, edges, d1, d2) {
        Ok(result) => return Ok(result),
        Err(refusal) => refusal,
    };
    // The planar fit check can reject a setback at an artificial split
    // even though it fits on the full straight ridge. Only probe this
    // refusal for one valid seed. The probe must still build the chain.
    let check_split = matches!(refusal, OperationsError::InvalidInput { .. })
        && d1.is_finite()
        && d2.is_finite()
        && d1 > 0.0
        && d2 > 0.0
        && dedup_seed_edges(edges).len() == 1;
    if edges.is_empty() || (chamfer_refusal_stands(&refusal) && !check_split) {
        return Err(refusal);
    }
    let tolerance = remus_math::tolerance::Tolerance::new();
    let Ok(chains) = remus_blend::g1_chain::g1_chains(topo, solid, edges, tolerance) else {
        return Err(refusal);
    };
    let mut chain: Vec<EdgeId> = Vec::new();
    for edge in chains.into_iter().flatten() {
        if !chain.contains(&edge) {
            chain.push(edge);
        }
    }
    if chain.len() <= dedup_seed_edges(edges).len() || edges.iter().any(|e| !chain.contains(e)) {
        return Err(refusal);
    }
    if check_split {
        let Ok(adjacency) = topo.build_adjacency(solid) else {
            return Err(refusal);
        };
        let [a, b] = adjacency.faces_for_edge(edges[0]) else {
            return Err(refusal);
        };
        if a == b
            || !chain.iter().all(|&id| {
                let faces = adjacency.faces_for_edge(id);
                faces.len() == 2
                    && faces.contains(a)
                    && faces.contains(b)
                    && topo
                        .edge(id)
                        .is_ok_and(|e| matches!(e.curve(), EdgeCurve::Line))
            })
        {
            return Err(refusal);
        }
    }
    // Name the chain only when its chamfer builds: probed, then rolled back.
    let snapshot = remus_topology::transaction::RollbackSnapshot::capture(topo);
    let builds = chamfer_v2_selection(topo, solid, &chain, d1, d2).is_ok();
    snapshot.restore(topo);
    if !builds {
        return Err(refusal);
    }
    Err(OperationsError::ChamferTangentChainRequired {
        selected: edges.iter().map(|edge| edge.index()).collect(),
        chain: chain.iter().map(|edge| edge.index()).collect(),
        reason: refusal.to_string(),
    })
}

/// Whether [`chamfer_v2`] returns a selection's refusal as it stands, without
/// probing its tangent chain: size verdicts, malformed requests, and a
/// result that failed its validation postcondition. The postcondition
/// refusal was `InvalidInput` until #1814 gave it its own variant; it stays
/// here so that change does not alter which refusals are probed.
const fn chamfer_refusal_stands(refusal: &OperationsError) -> bool {
    matches!(
        refusal,
        OperationsError::Blend(BlendError::RadiusTooLarge { .. })
            | OperationsError::InvalidInput { .. }
            | OperationsError::PostconditionFailed { .. }
    )
}

/// [`chamfer_v2`] of exactly `edges`, without the tangent-chain diagnosis.
fn chamfer_v2_selection(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    d1: f64,
    d2: f64,
) -> Result<BlendResult, OperationsError> {
    if !d1.is_finite() || !d2.is_finite() || d1 <= 0.0 || d2 <= 0.0 || edges.is_empty() {
        return chamfer_v2_engines(topo, solid, edges, d1, d2);
    }
    // A smooth join can also be the line where a second pair of faces
    // touches. Check the requested seeds before dropping tangent joins.
    validate_seed_selection(topo, solid, "chamfer", &dedup_seed_edges(edges))?;
    // Seams and tangent joins have no dihedral to bevel and are dropped here;
    // the result names them in `skipped`, so a caller that asked for them
    // can tell they were not chamfered without the result being partial.
    let selection = crate::query::normalize_chamfer_selection_with_skips(topo, solid, edges)?;
    let normalized = dedup_seed_edges(&selection.kept);
    // A selection that ends inside a ridge must not come back bevelled along
    // the rest of it (#2443).
    let continuations = ridge_continuation::RidgeContinuations::capture(topo, solid, &normalized)?;
    let snapshot = (!continuations.is_empty())
        .then(|| remus_topology::transaction::RollbackSnapshot::capture(topo));
    let mut result = chamfer_v2_normalized(topo, solid, &normalized, d1, d2)?;
    if let Some(snapshot) = snapshot
        && let Err(refusal) = continuations.require_kept(topo, result.solid, &normalized)
    {
        snapshot.restore(topo);
        return Err(refusal);
    }
    result.skipped = selection.skipped;
    Ok(result)
}

/// [`chamfer_v2_selection`] of an already normalized, deduplicated selection
/// with valid distances.
fn chamfer_v2_normalized(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    d1: f64,
    d2: f64,
) -> Result<BlendResult, OperationsError> {
    let refusal = match chamfer_v2_engines(topo, solid, edges, d1, d2) {
        Ok(result) => return Ok(result),
        Err(error) => error,
    };
    if matches!(
        refusal,
        OperationsError::Blend(BlendError::RadiusTooLarge { .. })
    ) {
        return Err(refusal);
    }
    // The additive cutter routes qualify cavity-free bodies. The section
    // chamfers prove their clearance from every face, a cavity's included.
    if has_cavity_shells(topo, solid)? {
        return section_chamfer(topo, solid, edges, d1, d2).or(Err(refusal));
    }
    match transactional(topo, |t| {
        chamfer_by_feature(t, solid, edges, d1, d2)?.ok_or_else(|| OperationsError::Unsupported {
            operation: "chamfer",
            reason: "the selection is not independent chamfer features".into(),
        })
    }) {
        Ok(result) => return Ok(result),
        Err(error) => log::debug!("chamfer by independent features refused: {error}"),
    }
    if d1.is_finite() && d2.is_finite() && d1 > 0.0 && d2 > 0.0 && !edges.is_empty() {
        let rebuilt = transactional(topo, |t| {
            let result = crate::chamfer::analytic_tools::try_chamfer(t, solid, edges, d1, d2)?
                .ok_or_else(|| OperationsError::Unsupported {
                    operation: "chamfer",
                    reason: "no qualified analytic cutter for this selection".to_owned(),
                })?;
            validate_complete_blend(
                t,
                "chamfer",
                solid,
                &result,
                edges,
                BlendSize::Chamfer { d1, d2 },
            )?;
            Ok(result)
        });
        match rebuilt {
            Ok(result) => return Ok(result),
            Err(error) => log::debug!("analytic chamfer cutter refused: {error}"),
        }
    }
    section_chamfer(topo, solid, edges, d1, d2).or(Err(refusal))
}

/// The chamfers worked out in closed form from the body's own section: along
/// whole smooth outlines ([`crate::chamfer::outline_rim`]), else along edges
/// with one constant section each
/// ([`crate::fillet::section_round::section_chamfer`]). Either is under the
/// guards every engine's result passes.
pub(crate) fn section_chamfer(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    d1: f64,
    d2: f64,
) -> Result<BlendResult, OperationsError> {
    let attempts: [SectionAttempt; 2] = [
        crate::chamfer::outline_rim::try_chamfer,
        crate::fillet::section_round::section_chamfer,
    ];
    first_sound_section(topo, solid, &dedup_seed_edges(edges), (d1, d2), &attempts)
}

/// One way to work a chamfer out of the body's own section: `None` when it
/// does not fit, whatever it has built by then.
type SectionAttempt = fn(&mut Topology, SolidId, &[EdgeId], (f64, f64)) -> Option<BlendResult>;

/// The first of `attempts` whose result passes the guards. Each runs in its
/// own transaction, and one that gives up or fails a guard is rolled back.
fn first_sound_section(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    (d1, d2): (f64, f64),
    attempts: &[SectionAttempt],
) -> Result<BlendResult, OperationsError> {
    let unfit = || OperationsError::Unsupported {
        operation: "chamfer",
        reason: "the edges are no smooth outline of a cap with walls square to it, and have no \
                 constant section that holds the cut"
            .into(),
    };
    let mut refusal = unfit();
    for attempt in attempts {
        // A cancelled or spent run gets no further attempt.
        remus_blend::governor::checkpoint()?;
        // An attempt that gives up has said nothing about the edges, so its
        // refusal does not replace an earlier guard's.
        let mut gave_up = false;
        let made = transactional(topo, |topo| {
            let result = attempt(topo, solid, edges, (d1, d2)).ok_or_else(|| {
                gave_up = true;
                unfit()
            })?;
            reject_open_shell(topo, result.solid)?;
            validate_complete_blend(
                topo,
                "chamfer",
                solid,
                &result,
                &result.succeeded,
                BlendSize::Chamfer { d1, d2 },
            )?;
            Ok(result)
        });
        match made {
            Ok(result) => return Ok(result),
            Err(error) if !gave_up => refusal = error,
            Err(_) => {}
        }
    }
    Err(refusal)
}

/// Chamfer a chain of edges with equal setback on both faces.
///
/// Follow each seed in both directions. At a junction take the closest
/// continuation of the same convexity, up to `max_turn` radians inclusive.
/// Exact ties prefer the lower edge ID. Convexity is read at the edge
/// midpoint and must be consistent along the edge. Closed seeds stand alone.
///
/// # Errors
/// Rejects empty or foreign selections, nonpositive or nonfinite distance,
/// and turn limits outside 0 to π. Refuses unresolved tangents or material
/// frames, and propagates the selected chamfer builder's errors.
#[cfg(not(target_arch = "wasm32"))]
pub fn chamfer_angle_chain(
    topo: &mut Topology,
    solid: SolidId,
    seeds: &[EdgeId],
    distance: f64,
    max_turn: f64,
) -> Result<BlendResult, OperationsError> {
    if !(distance.is_finite() && distance > 0.) {
        return Err(OperationsError::InvalidInput {
            reason: "chain chamfer distance must be finite and positive".into(),
        });
    }
    let edges = chamfer_chain_edges(topo, solid, seeds, max_turn)?;
    chamfer_v2_selection(topo, solid, &edges, distance, distance)
}

#[cfg(not(target_arch = "wasm32"))]
fn chamfer_chain_edges(
    topo: &Topology,
    solid: SolidId,
    seeds: &[EdgeId],
    max_turn: f64,
) -> Result<Vec<EdgeId>, OperationsError> {
    use remus_math::vec::Vec3;
    use remus_topology::vertex::VertexId;

    let invalid = |reason: &str| OperationsError::InvalidInput {
        reason: reason.into(),
    };
    let unresolved = |reason: &str| OperationsError::Unsupported {
        operation: "chamfer_angle_chain",
        reason: reason.into(),
    };
    if seeds.is_empty() || !(0.0..=std::f64::consts::PI).contains(&max_turn) {
        return Err(invalid(
            "expected seeds and a turn limit in [0, pi] radians",
        ));
    }
    let adjacency = topo.build_adjacency(solid)?;
    let mut incident: DetHashMap<VertexId, Vec<EdgeId>> = DetHashMap::default();
    for (id, faces) in adjacency.edge_faces_iter() {
        let edge = topo.edge(id)?;
        if edge.is_closed() || matches!(faces, [a,b] if a == b) {
            continue;
        }
        for end in [edge.start(), edge.end()] {
            incident.entry(end).or_default().push(id);
        }
    }
    let side = |id| -> Result<Option<bool>, OperationsError> {
        let [a, b] = adjacency.faces_for_edge(id) else {
            return Err(unresolved("chain requires a two-sided edge"));
        };
        // The generic evaluator uses a placeholder direction at a
        // stationary spline point. Require a real tangent for convexity.
        let edge = topo.edge(id)?;
        if let EdgeCurve::NurbsCurve(n) = edge.curve() {
            let (lo, hi) = edge
                .strict_domain()
                .map_err(|_| unresolved("missing chain edge domain"))?;
            n.tangent(lo.midpoint(hi))
                .map_err(|_| unresolved("cannot resolve chain tangent"))?;
        }
        let frame = remus_blend::query::edge_material_frames_at(topo, id, *a, *b)?
            .ok_or_else(|| unresolved("cannot resolve edge material frames"))?;
        match frame.concave() {
            Some(kind) => Ok(Some(kind)),
            None if frame.outward1.dot(frame.outward2) > 0.0
                && frame.outward1.cross(frame.outward2).length()
                    <= remus_math::tolerance::Tolerance::new().angular =>
            {
                Ok(None)
            }
            None => Err(unresolved("cannot resolve the edge convexity")),
        }
    };
    // Tangent pointing away from this vertex, irrespective of edge storage.
    let away = |id, end| -> Result<Vec3, OperationsError> {
        let e = topo.edge(id)?;
        let start = e.start() == end;
        let (a, b) = e
            .strict_domain()
            .map_err(|_| unresolved("missing chain edge domain"))?;
        let t = if start { a } else { b };
        let v = match e.curve() {
            EdgeCurve::NurbsCurve(n) => n.tangent(t),
            EdgeCurve::Line => {
                (topo.vertex(e.end())?.point() - topo.vertex(e.start())?.point()).normalize()
            }
            curve => curve
                .tangent_with_endpoints(
                    t,
                    topo.vertex(e.start())?.point(),
                    topo.vertex(e.end())?.point(),
                )
                .normalize(),
        }
        .map_err(|_| unresolved("cannot resolve chain tangent"))?;
        Ok(if start == (a < b) { v } else { -v })
    };

    let mut ordered = Vec::new();
    let mut included = DetHashSet::default();
    let mut visited = DetHashSet::default();
    for &seed in seeds {
        if adjacency.faces_for_edge(seed).is_empty() {
            return Err(invalid("chamfer seed does not belong to this solid"));
        }
        if included.insert(seed) {
            ordered.push(seed);
        }
        let edge = topo.edge(seed)?;
        if edge.is_closed() {
            continue;
        }
        let Some(kind) = side(seed)? else {
            return Err(invalid("a smooth seam has no chamfer convexity"));
        };
        for mut end in [edge.start(), edge.end()] {
            let mut current = seed;
            while visited.insert((current, end)) {
                let incoming = -away(current, end)?;
                let mut best: Option<(f64, EdgeId)> = None;
                for &id in incident.get(&end).into_iter().flatten() {
                    if id == current {
                        continue;
                    }
                    let v = away(id, end)?;
                    let turn = incoming.cross(v).length().atan2(incoming.dot(v));
                    if turn <= max_turn
                        && side(id)? == Some(kind)
                        && best.is_none_or(|(angle, prev)| {
                            turn.total_cmp(&angle)
                                .then_with(|| id.index().cmp(&prev.index()))
                                .is_lt()
                        })
                    {
                        best = Some((turn, id));
                    }
                }
                let Some((_, next)) = best else { break };
                if included.insert(next) {
                    ordered.push(next);
                }
                let e = topo.edge(next)?;
                end = if end == e.start() { e.end() } else { e.start() };
                current = next;
            }
        }
    }
    Ok(ordered)
}

/// [`chamfer_v2`] of the whole tangent-continuous chain through each seed.
///
/// Picking one edge of a smooth outline — a block's bottom edge that runs on
/// through concave seam rounds and round a boss's foot — chamfers the whole
/// outline, as a fillet of that edge would. [`chamfer_v2`] itself chamfers
/// exactly the edges it is given.
///
/// # Errors
///
/// Returns the same refusals as [`chamfer_v2`] for the expanded selection.
pub fn chamfer_v2_tangent_chain(
    topo: &mut Topology,
    solid: SolidId,
    seeds: &[EdgeId],
    d1: f64,
    d2: f64,
) -> Result<BlendResult, OperationsError> {
    let tol = remus_math::tolerance::Tolerance::new();
    let mut edges: Vec<EdgeId> = Vec::new();
    for chain in remus_blend::g1_chain::g1_chains(topo, solid, seeds, tol)? {
        for edge in chain {
            if !edges.contains(&edge) {
                edges.push(edge);
            }
        }
    }
    if edges.is_empty() {
        edges = seeds.to_vec();
    }
    chamfer_v2_selection(topo, solid, &edges, d1, d2)
}

/// Disjoint rims and outer ridges can require different construction engines.
/// The existing reach proof keeps independent bands apart; each remaining
/// seed is found by its exact line or circle carrier after earlier groups.
fn chamfer_by_feature(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    d1: f64,
    d2: f64,
) -> Result<Option<BlendResult>, OperationsError> {
    let groups = independent_blend_groups(topo, solid, edges, d1.max(d2))?;
    if groups.len() < 2 {
        return Ok(None);
    }
    let mut planar = Vec::new();
    let mut ordered = Vec::new();
    for group in groups {
        if is_planar_line_blend(topo, solid, &group)? {
            planar.extend(group);
        } else {
            ordered.push(group);
        }
    }
    if !planar.is_empty() {
        ordered.push(planar);
    }
    if ordered.len() < 2 {
        return Ok(None);
    }
    let mut planned = Vec::new();
    for group in &ordered {
        let mut carriers = Vec::new();
        for &edge in group {
            let Some(carrier) = SeedCarrier::of(topo, edge) else {
                return Ok(None);
            };
            carriers.push(carrier);
        }
        planned.push(carriers);
    }
    let mut current = solid;
    let tolerance = remus_math::tolerance::Tolerance::new().linear;
    for (group, carriers) in ordered.iter().zip(planned) {
        let adjacency = topo.build_adjacency(current)?;
        let current_edges = remus_topology::explorer::solid_edges(topo, current)?;
        let mut live = Vec::new();
        for (&seed, carrier) in group.iter().zip(carriers) {
            if adjacency.faces_for_edge(seed).len() == 2 && carrier.carries(topo, seed, tolerance) {
                live.push(seed);
                continue;
            }
            let found: Vec<_> = current_edges
                .iter()
                .copied()
                .filter(|&edge| {
                    adjacency.faces_for_edge(edge).len() == 2
                        && carrier.carries(topo, edge, tolerance)
                })
                .collect();
            let [edge] = found.as_slice() else {
                return Err(OperationsError::Unsupported {
                    operation: "chamfer",
                    reason: "an independent chamfer edge no longer has one exact carrier".into(),
                });
            };
            live.push(*edge);
        }
        current = chamfer_v2_selection(topo, current, &live, d1, d2)?.solid;
    }
    let result = BlendResult {
        solid: current,
        succeeded: edges.to_vec(),
        failed: Vec::new(),
        is_partial: false,
        skipped: Vec::new(),
        face_origins: None,
        engine: BlendEngine::Mixed,
    };
    validate_complete_blend(
        topo,
        "chamfer",
        solid,
        &result,
        edges,
        BlendSize::Chamfer { d1, d2 },
    )?;
    Ok(Some(result))
}

fn chamfer_v2_engines(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    d1: f64,
    d2: f64,
) -> Result<BlendResult, OperationsError> {
    if !d1.is_finite() || !d2.is_finite() || d1 <= 0.0 || d2 <= 0.0 {
        return Err(OperationsError::InvalidInput {
            reason: format!("distances must be finite and positive, got d1={d1}, d2={d2}"),
        });
    }
    if edges.is_empty() {
        return Err(OperationsError::InvalidInput {
            reason: "no edges specified".into(),
        });
    }
    // A repeated seed chamfers the same edge twice and lands a non-manifold
    // shell, so collapse repeats here for the same reason fillet does.
    let deduped = dedup_seed_edges(edges);
    let edges = deduped.as_slice();
    let walking = |t: &mut Topology, ridge_chains: bool| {
        let mut builder = ChamferBuilder::new(t, solid);
        builder.add_edges_asymmetric(edges, d1, d2);
        if ridge_chains {
            builder.with_ridge_chains();
        }
        let result = builder.build()?;
        validate_complete_blend(
            t,
            "chamfer",
            solid,
            &result,
            edges,
            BlendSize::Chamfer { d1, d2 },
        )?;
        Ok(result)
    };
    let refusal = if is_planar_line_blend(topo, solid, edges)? {
        match transactional(topo, |t| planar_chamfer_result(t, solid, edges, d1, d2)) {
            Ok(result) => return Ok(result),
            Err(error) => error,
        }
    } else {
        refuse_cavity_in_blend_reach(topo, solid, edges, d1.max(d2), "chamfer")?;
        match transactional(topo, |t| walking(t, false)) {
            Ok(result) => return Ok(result),
            Err(error) => error,
        }
    };
    // A selection whose tangent chain changes faces along the way (a box
    // edge running into an earlier seam band) is one band; every other
    // refusal stands, and so does this one when that band does not build.
    if d1.to_bits() != d2.to_bits() || has_cavity_shells(topo, solid)? {
        return Err(refusal);
    }
    match transactional(topo, |t| walking(t, true)) {
        Ok(result) => Ok(result),
        // A size verdict from the band that qualified is the answer: the
        // caller can retry smaller. Any other ridge refusal is secondary to
        // the first route's.
        Err(verdict @ OperationsError::Blend(BlendError::RadiusTooLarge { .. })) => Err(verdict),
        Err(ridge) => {
            log::debug!("chamfer refused by every walking route: {refusal}; ridge chain: {ridge}");
            Err(refusal)
        }
    }
}

/// Chamfer edges with distance and angle (v2 engine).
///
/// # Errors
/// Returns `OperationsError` if distance is non-positive, angle is out of
/// range (0, pi/2), edges are empty, or the blend computation fails.
pub fn chamfer_distance_angle(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    distance: f64,
    angle: f64,
) -> Result<BlendResult, OperationsError> {
    if !distance.is_finite() || distance <= 0.0 {
        return Err(OperationsError::InvalidInput {
            reason: format!("distance must be finite and positive, got {distance}"),
        });
    }
    if !angle.is_finite() || angle <= 0.0 || angle >= std::f64::consts::FRAC_PI_2 {
        return Err(OperationsError::InvalidInput {
            reason: "angle must be between 0 and \u{03c0}/2".into(),
        });
    }
    if edges.is_empty() {
        return Err(OperationsError::InvalidInput {
            reason: "no edges specified".into(),
        });
    }
    let d2 = distance * angle.tan();
    chamfer_v2(topo, solid, edges, distance, d2)
}

// ── Face provenance ────────────────────────────────────────────

/// [`evolution_from_blend_origins`] for a [`BlendResult`] this crate produced.
fn evolution_for_blend(
    topo: &Topology,
    result: &BlendResult,
    input_signatures: &[crate::evolution::FaceSignature],
) -> Result<EvolutionMap, OperationsError> {
    evolution_from_blend_origins(
        topo,
        result.solid,
        result.face_origins.as_ref(),
        input_signatures,
    )
}

/// Turn a blend engine's own construction record into an [`EvolutionMap`],
/// falling back to geometric matching when the engine that ran kept none.
///
/// `input_signatures` must have been snapshotted **before** the blend: a
/// successful blend trims the input solid's faces in place, so collecting them
/// afterwards would compare the result against itself.
///
/// The construction record is checked against the result shell rather than
/// trusted. A result face the record does not name is reported as unresolved,
/// so a record that has drifted from the assembler produces a refusal rather
/// than a confident half-answer.
///
/// Exposed for callers that drive the blend engines themselves — the WASM
/// bindings run their own engine cascade — and so still need to turn whatever
/// record came back into a map.
///
/// # Errors
///
/// Returns an error if the result solid's faces cannot be read.
pub fn evolution_from_blend_origins(
    topo: &Topology,
    result_solid: SolidId,
    origins: Option<&BlendFaceOrigins>,
    input_signatures: &[crate::evolution::FaceSignature],
) -> Result<EvolutionMap, OperationsError> {
    use remus_topology::explorer::solid_faces;

    let Some(origins) = origins else {
        let output_signatures = crate::boolean::collect_face_signatures(topo, result_solid)?;
        return Ok(crate::evolution::build_evolution_by_geometry(
            input_signatures,
            &output_signatures,
        ));
    };

    let result_faces: std::collections::HashSet<usize> = solid_faces(topo, result_solid)?
        .into_iter()
        .map(remus_topology::arena::Id::index)
        .collect();

    let mut evo = EvolutionMap::exact();
    let mut named: std::collections::HashSet<usize> = std::collections::HashSet::new();

    for &(src, dst) in &origins.survived {
        if result_faces.contains(&dst.index()) {
            evo.add_modified(src.index(), dst.index());
            named.insert(dst.index());
        } else {
            // The assembler dropped this face from the shell after recording
            // it. Saying "deleted" would be a claim; the record disagrees with
            // the result, so say nothing about the input and let the consumer
            // fail closed.
            log::debug!(
                "blend provenance: recorded survivor {} is not in the result shell",
                dst.index()
            );
        }
    }
    for &src in &origins.deleted {
        evo.add_deleted(src.index());
    }
    for (face, sources) in &origins.created {
        if !result_faces.contains(&face.index()) {
            continue;
        }
        named.insert(face.index());
        if sources.is_empty() {
            evo.add_unresolved(face.index(), Vec::new());
            continue;
        }
        for src in sources {
            evo.add_generated(src.index(), face.index());
        }
    }
    for face in &origins.created_unattributed {
        if result_faces.contains(&face.index()) {
            named.insert(face.index());
            evo.add_unresolved(face.index(), Vec::new());
        }
    }

    for &fid in &result_faces {
        if !named.contains(&fid) {
            evo.add_unresolved(fid, Vec::new());
        }
    }

    Ok(evo)
}

/// Fillet edges and report how each input face evolved.
///
/// The walking builder trims the faces it touches rather than re-minting them,
/// so it knows exactly which output face carries each input face and which two
/// base faces every blend band was built between. When that builder ran, the
/// returned map is [`EvolutionOrigin::Construction`] — fact, not inference.
///
/// The planar rolling-ball path records each face specification through
/// assembly and same-surface unification, so it is construction-derived too.
/// The per-feature fallback composes independently rebuilt operations and
/// cannot yet compose their histories; that route returns an
/// [`EvolutionOrigin::Geometry`] map in the Rust API, with anything the matcher
/// cannot separate left in
/// [`EvolutionMap::unresolved`]. Check
/// [`EvolutionMap::origin`](crate::evolution::EvolutionMap::origin) before
/// binding a persistent reference.
///
/// [`EvolutionOrigin::Construction`]: crate::evolution::EvolutionOrigin::Construction
/// [`EvolutionOrigin::Geometry`]: crate::evolution::EvolutionOrigin::Geometry
/// [`EvolutionMap::unresolved`]: crate::evolution::EvolutionMap::unresolved
///
/// # Errors
/// Returns whatever [`fillet_cascade`] returns. The blend and the evolution
/// computation commit or roll back together: an evolution-construction
/// failure never leaves the fillet half-applied behind an `Err`.
pub fn fillet_with_evolution(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
) -> Result<(BlendResult, EvolutionMap), OperationsError> {
    crate::blend_ops::preview_checks::transaction(topo, |topo| {
        let input_signatures = crate::boolean::collect_face_signatures(topo, solid)?;
        let result = fillet_cascade(topo, solid, edges, radius)?;
        let evo = evolution_for_blend(topo, &result, &input_signatures)?;
        Ok((result, evo))
    })
}

/// Chamfer edges with two distances and report how each input face evolved.
///
/// Same provenance contract as [`fillet_with_evolution`].
///
/// # Errors
/// Returns whatever [`chamfer_v2`] returns. The chamfer and the evolution
/// computation commit or roll back together, as in [`fillet_with_evolution`].
pub fn chamfer_with_evolution(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    d1: f64,
    d2: f64,
) -> Result<(BlendResult, EvolutionMap), OperationsError> {
    crate::blend_ops::preview_checks::transaction(topo, |topo| {
        let input_signatures = crate::boolean::collect_face_signatures(topo, solid)?;
        let result = chamfer_v2(topo, solid, edges, d1, d2)?;
        let evo = evolution_for_blend(topo, &result, &input_signatures)?;
        Ok((result, evo))
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    /// Every way an attempt at a section chamfer can stop after it has built
    /// something: it gives up, its shell is open, or an edge stays sharp.
    #[test]
    fn a_refused_section_attempt_leaves_nothing_behind() {
        use super::{SectionAttempt, first_sound_section};
        use crate::OperationsError;
        use remus_blend::BlendResult;
        use remus_topology::{
            Topology, explorer::solid_edges, shell::Shell, solid::Solid, topology::live_state,
        };

        fn blend(solid: super::SolidId, edges: &[super::EdgeId]) -> BlendResult {
            BlendResult {
                solid,
                succeeded: edges.to_vec(),
                failed: Vec::new(),
                face_origins: None,
                is_partial: false,
                skipped: Vec::new(),
                engine: remus_blend::BlendEngine::Walking,
            }
        }
        const GIVES_UP: SectionAttempt = |topo, solid, _, _| {
            crate::copy::copy_solid(topo, solid).unwrap();
            None
        };
        const OPEN: SectionAttempt = |topo, solid, edges, _| {
            let copy = crate::copy::copy_solid(topo, solid).unwrap();
            let shell = topo.solid(copy).unwrap().outer_shell();
            let faces = topo.shell(shell).unwrap().faces()[1..].to_vec();
            let shell = topo.add_shell(Shell::new(faces).unwrap());
            Some(blend(topo.add_solid(Solid::new(shell, Vec::new())), edges))
        };
        const SHARP: SectionAttempt = |topo, solid, edges, _| {
            Some(blend(crate::copy::copy_solid(topo, solid).unwrap(), edges))
        };

        let mut topo = Topology::new();
        let solid = crate::primitives::make_box(&mut topo, 4.0, 3.0, 2.0).unwrap();
        let edges = solid_edges(&topo, solid).unwrap()[..1].to_vec();
        let seen = |topo: &Topology| {
            (
                topo.num_faces(),
                topo.num_edges(),
                topo.num_vertices(),
                topo.num_solids(),
                live_state(topo),
            )
        };
        let before = seen(&topo);
        let mut refuse = |attempts: &[SectionAttempt]| {
            let error = first_sound_section(&mut topo, solid, &edges, (0.5, 0.5), attempts)
                .err()
                .unwrap();
            assert!(seen(&topo) == before, "{error}: left something behind");
            error
        };
        let unfit = refuse(&[GIVES_UP]);
        assert!(matches!(unfit, OperationsError::Unsupported { .. }));
        let open = refuse(&[OPEN]).to_string();
        assert!(open.contains("open shell"), "{open}");
        let sharp = refuse(&[SHARP]).to_string();
        assert!(sharp != open && sharp != unfit.to_string(), "{sharp}");
        // Giving up says nothing about the edges: a guard's reason stands.
        assert_eq!(refuse(&[OPEN, GIVES_UP]).to_string(), open);
        assert_eq!(refuse(&[GIVES_UP, SHARP]).to_string(), sharp);
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn affine_roof_round_has_the_circular_section_on_all_four_sides() {
        check_affine_round(false);
        check_affine_round(true);
    }

    #[cfg(not(target_arch = "wasm32"))]
    fn check_affine_round(placed: bool) {
        use crate::measure::{mass_properties, solid_area_with_ruled_walls};
        use remus_topology::{Topology, explorer::solid_faces, face::FaceSurface};
        let mut t = Topology::new();
        let q = [0., 0., 0., 0., 1., 1., 1., 1.];
        let heights = (0..4)
            .map(|i| {
                (0..4)
                    .map(|j| 4. + 0.5 * i as f64 + 0.2 * j as f64)
                    .collect()
            })
            .collect::<Vec<Vec<f64>>>();
        let s = crate::primitives::make_height_field(&mut t, [12., 9.], &q, &q, &heights).unwrap();
        if placed {
            crate::transform::transform_solid(
                &mut t,
                s,
                &remus_math::mat::Mat4::translation(1400., -1200., 1050.),
            )
            .unwrap();
        }
        let roof = solid_faces(&t, s)
            .unwrap()
            .into_iter()
            .find(|&f| matches!(t.face(f).unwrap().surface(), FaceSurface::Nurbs(_)))
            .unwrap();
        let edges = t
            .wire(t.face(roof).unwrap().outer_wire())
            .unwrap()
            .edges()
            .to_vec();
        let (a, b) = (1.0_f64 / 8., 1.0_f64 / 15.);
        let slope = (1. + a * a + b * b).sqrt();
        let v = 12. * 9. * 5.05;
        let area = 12. * 9. * (1. + slope) + 2. * (12. + 9.) * 5.05;
        let r = 0.75;
        for (oe, (dot, length, along)) in
            edges
                .iter()
                .zip([(b, 12., a), (-a, 9., b), (-b, 12., a), (a, 9., b)])
        {
            let edge = oe.edge();
            assert!(
                super::affine_fillet_support(&t, s, &[edge]).is_some(),
                "placed {placed}"
            );
            let picks = [edge, edge];
            let selection = if dot < 0. { &picks[..] } else { &picks[..1] };
            let result = super::fillet_cascade(&mut t, s, selection, r).unwrap();
            let dst = result.solid;
            assert!(crate::validate::validate_solid(&t, dst).unwrap().is_valid());
            // An oblique extrusion of a tangent wedge minus its circular sector.
            let angle = (dot / slope).acos();
            let setback = r * (angle / 2.).tan();
            let cut = r * setback - r * r * angle / 2.;
            let sec = (1. + along * along).sqrt();
            let want_v = v - cut * length * sec;
            let want_a = area + (r * angle - 2. * setback) * length * sec - 2. * cut * sec;
            let got_v = mass_properties(&t, dst).unwrap().mass;
            let got_a = solid_area_with_ruled_walls(&t, dst, 1e-4).unwrap();
            assert!((got_v - want_v).abs() < 1e-8, "{got_v} vs {want_v}");
            assert!((got_a - want_a).abs() < 1e-8, "{got_a} vs {want_a}");
            assert_eq!(result.succeeded, [edge]);
            let history = result.face_origins.unwrap();
            let output = solid_faces(&t, dst).unwrap();
            assert!(
                history
                    .survived
                    .iter()
                    .any(|&(src, target)| src == roof && output.contains(&target))
            );
            assert!(
                history
                    .created
                    .iter()
                    .any(|(target, parents)| parents.contains(&roof) && output.contains(target))
            );
            assert!(matches!(
                t.face(roof).unwrap().surface(),
                FaceSurface::Nurbs(_)
            ));
            assert!(matches!(
                t.edge(edge).unwrap().curve(),
                super::EdgeCurve::NurbsCurve(_)
            ));
            assert!(t.pcurve(edge, roof).unwrap().is_some());
        }
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn affine_support_requires_whole_straight_rims_and_an_affine_interior() {
        use remus_topology::{
            Topology, explorer::solid_faces, face::FaceSurface, topology::live_state,
        };
        let mut t = Topology::new();
        let q = [0., 0., 0., 0., 1., 1., 1., 1.];
        for bump in [0., 1e-9] {
            let mut heights = vec![vec![4.; 4]; 4];
            heights[1][2] += bump;
            let s =
                crate::primitives::make_height_field(&mut t, [12., 9.], &q, &q, &heights).unwrap();
            let roof = solid_faces(&t, s)
                .unwrap()
                .into_iter()
                .find(|&f| matches!(t.face(f).unwrap().surface(), FaceSurface::Nurbs(_)))
                .unwrap();
            let rims = t.wire(t.face(roof).unwrap().outer_wire()).unwrap().edges();
            let edge = rims[0].edge();
            let opposite = rims[2].edge();
            let reads_plane = |t: &Topology| super::affine_fillet_support(t, s, &[edge]).is_some();
            if bump != 0. {
                // All four sides are still straight.
                assert!(!reads_plane(&t));
                continue;
            }
            assert!(reads_plane(&t));
            let before = live_state(&t);
            let error = super::fillet_cascade(&mut t, s, &[edge], 50.)
                .err()
                .unwrap();
            let mut control = Topology::new();
            let body = crate::primitives::make_box(&mut control, 12., 9., 4.).unwrap();
            let line = remus_topology::explorer::solid_edges(&control, body).unwrap()[0];
            let expected = super::fillet_cascade(&mut control, body, &[line], 50.)
                .err()
                .unwrap();
            assert_eq!(
                std::mem::discriminant(&error),
                std::mem::discriminant(&expected)
            );
            assert_eq!(error.refusal_kind(), expected.refusal_kind());
            assert_eq!(live_state(&t), before);
            t.edge_mut(opposite).unwrap().set_trim(Some((0.25, 1.)));
            assert!(!reads_plane(&t));
        }
    }

    /// A result that is a copy of the input passes every shell, Euler, and
    /// orientation check and both the volume budget and the sign rule (Δ = 0
    /// is within budget and on neither side of the noise band). Only the
    /// floor sees it.
    #[test]
    fn blend_volume_floor_refuses_a_no_op_result() {
        use super::{BlendSize, validate_blend_volume};

        let mut topo = remus_topology::Topology::new();
        let solid = crate::primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
        let copy = crate::copy::copy_solid(&mut topo, solid).unwrap();
        let edges = remus_topology::explorer::solid_edges(&topo, solid).unwrap();
        let selection = [edges[0], edges[1]];

        for (name, size) in [
            ("fillet", BlendSize::Fillet { radius: 1.0 }),
            ("chamfer", BlendSize::Chamfer { d1: 1.0, d2: 1.0 }),
            (
                "fillet",
                BlendSize::VariableFillet {
                    min_radius: 0.8,
                    max_radius: 1.5,
                },
            ),
        ] {
            let mut baseline = super::BlendBaseline::new(&topo, solid);
            let error = validate_blend_volume(&mut baseline, name, copy, &selection, size)
                .unwrap_err()
                .to_string();
            assert!(error.contains("must move at least"), "{size:?}: {error}");
        }

        // The noise band scales with the request, not the body, so on planar
        // faces (measured exactly) even a hairline no-op is visible.
        let error = validate_blend_volume(
            &mut super::BlendBaseline::new(&topo, solid),
            "fillet",
            copy,
            &selection,
            BlendSize::Fillet { radius: 0.01 },
        )
        .unwrap_err()
        .to_string();
        assert!(error.contains("must move at least"), "{error}");
    }

    use remus_math::vec::{Point3, Vec3};
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::vertex::Vertex;

    use super::*;

    /// The reach is twice the band's setback `r * tan(theta / 2)`, never
    /// below `2r`: `2r` on a right-angle box edge, and `2r * tan(67.5°)` on
    /// the 45° edge of a wedge, where the band runs 2.41 r up each face.
    #[test]
    fn blend_reach_follows_the_setback() {
        let r = 1.5;
        let reach_at = |topo: &Topology, solid: SolidId, at: Point3| {
            let adjacency = topo.build_adjacency(solid).unwrap();
            let edge = remus_topology::explorer::solid_edges(topo, solid)
                .unwrap()
                .into_iter()
                .find(|&e| {
                    let edge = topo.edge(e).unwrap();
                    let a = topo.vertex(edge.start()).unwrap().point();
                    let b = topo.vertex(edge.end()).unwrap().point();
                    ((a + (b - a) * 0.5) - at).length() < 1e-9
                })
                .unwrap();
            blend_reach(topo, &adjacency, edge, r).unwrap().unwrap()
        };

        let mut topo = Topology::new();
        let cube = crate::primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
        let reach = reach_at(&topo, cube, Point3::new(5.0, 0.0, 10.0));
        assert!((reach - 2.0 * r).abs() < 1e-9, "box edge: {reach}");

        // Triangle (0,0)-(10,0)-(10,10) extruded along z: 45° at the origin.
        let wire = remus_topology::builder::make_polygon_wire(
            &mut topo,
            &[
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(10.0, 0.0, 0.0),
                Point3::new(10.0, 10.0, 0.0),
            ],
            1e-7,
        )
        .unwrap();
        let face = remus_topology::builder::make_face_from_wire(&mut topo, wire).unwrap();
        let wedge = crate::extrude::extrude(
            &mut topo,
            face,
            remus_math::vec::Vec3::new(0.0, 0.0, 1.0),
            4.0,
        )
        .unwrap();
        let reach = reach_at(&topo, wedge, Point3::new(0.0, 0.0, 2.0));
        let expected = 2.0 * r * (3.0 * std::f64::consts::PI / 8.0).tan();
        assert!(
            (reach - expected).abs() < 1e-9,
            "45° edge: {reach} vs {expected}"
        );
    }

    /// The edge of `solid` whose chord midpoint is `at`.
    fn edge_at(topo: &Topology, solid: SolidId, at: Point3) -> EdgeId {
        remus_topology::explorer::solid_edges(topo, solid)
            .unwrap()
            .into_iter()
            .find(|&e| {
                let edge = topo.edge(e).unwrap();
                let a = topo.vertex(edge.start()).unwrap().point();
                let b = topo.vertex(edge.end()).unwrap().point();
                ((a + (b - a) * 0.5) - at).length() < 1e-9
            })
            .unwrap()
    }

    /// `profile` (in the XY plane) extruded `depth` along +z.
    fn prism(topo: &mut Topology, profile: &[Point3], depth: f64) -> SolidId {
        let wire = remus_topology::builder::make_polygon_wire(topo, profile, 1e-7).unwrap();
        let face = remus_topology::builder::make_face_from_wire(topo, wire).unwrap();
        crate::extrude::extrude(topo, face, remus_math::vec::Vec3::new(0.0, 0.0, 1.0), depth)
            .unwrap()
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn chamfer_chain_limits_turns_in_both_directions() {
        let mut topo = Topology::new();
        let p = |x, y| Point3::new(x, y, 0.);
        let low = 4_f64.to_radians();
        let high = 7_f64.to_radians();
        let a = 4. * low.tan();
        let b = 4. * high.tan();
        let body = prism(
            &mut topo,
            &[
                p(-4., a),
                p(0., 0.),
                p(4., 0.),
                p(8., b),
                p(8., 6.),
                p(-4., 6.),
            ],
            3.,
        );
        let seed = edge_at(&topo, body, p(2., 0.));
        let left = edge_at(&topo, body, p(-2., a / 2.));
        let right = edge_at(&topo, body, p(6., b / 2.));
        let limit = 5_f64.to_radians();
        assert_eq!(
            chamfer_chain_edges(&topo, body, &[seed], limit).unwrap(),
            vec![seed, left]
        );
        assert_eq!(
            chamfer_chain_edges(&topo, body, &[left, left], limit).unwrap(),
            vec![left, seed]
        );
        assert_eq!(
            chamfer_chain_edges(&topo, body, &[right], limit).unwrap(),
            vec![right]
        );
        let all = chamfer_chain_edges(&topo, body, &[seed], 8_f64.to_radians()).unwrap();
        assert_eq!(all.len(), 3);
        assert!(all.contains(&left) && all.contains(&right));
        let count = topo.allocated_slot_count();
        for angle in [-1., f64::NAN, f64::INFINITY, 4.] {
            assert!(matches!(
                chamfer_angle_chain(&mut topo, body, &[seed], 0.2, angle),
                Err(OperationsError::InvalidInput { .. })
            ));
        }
        assert_eq!(topo.allocated_slot_count(), count);
        chamfer_angle_chain(&mut topo, body, &[seed], 0.2, 0.).unwrap();
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn chamfer_chain_ignores_opposite_convexity_and_rejects_foreign_seeds() {
        let mut topo = Topology::new();
        let p = |x, y| Point3::new(x, y, 0.);
        let body = prism(
            &mut topo,
            &[
                p(0., 0.),
                p(8., 0.),
                p(8., 3.),
                p(3., 3.),
                p(3., 8.),
                p(0., 8.),
            ],
            4.,
        );
        let concave = edge_at(&topo, body, Point3::new(3., 3., 2.));
        assert_eq!(
            chamfer_chain_edges(&topo, body, &[concave], std::f64::consts::PI).unwrap(),
            vec![concave]
        );
        let other = crate::primitives::make_box(&mut topo, 1., 1., 1.).unwrap();
        let before = topo.allocated_slot_count();
        assert!(matches!(
            chamfer_angle_chain(&mut topo, other, &[concave], 0.1, 0.),
            Err(OperationsError::InvalidInput { .. })
        ));
        assert_eq!(topo.allocated_slot_count(), before);
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn chamfer_chain_uses_each_edge_once_on_a_rounded_rim() {
        use std::f64::consts::PI;
        let mut topo = Topology::new();
        let block = crate::primitives::make_box(&mut topo, 20., 20., 20.).unwrap();
        let verticals = [(0., 0.), (20., 0.), (20., 20.), (0., 20.)]
            .map(|(x, y)| edge_at(&topo, block, Point3::new(x, y, 10.)));
        let body = fillet_cascade(&mut topo, block, &verticals, 3.)
            .unwrap()
            .solid;
        let seed = edge_at(&topo, body, Point3::new(10., 0., 20.));
        let limit = PI / 36.;
        let chain = chamfer_chain_edges(&topo, body, &[seed], limit).unwrap();
        assert_eq!(chain.len(), 8);
        let cut = chamfer_angle_chain(&mut topo, body, &[seed], 1., limit).unwrap();
        let expected = (400. - (4. - PI) * 9.) * 20. - (28. + 3. * PI) + PI / 3.;
        let volume = crate::measure::solid_volume(&topo, cut.solid, 0.01).unwrap();
        assert!((volume - expected).abs() < 1e-8, "{volume} vs {expected}");

        // Change the representation of a trim without changing its traversal.
        let mut arcs = 0;
        for &edge in &chain {
            let data = topo.edge_mut(edge).unwrap();
            if let EdgeCurve::Circle(c) = data.curve() {
                let (a, b) = data.strict_domain().unwrap();
                let backwards = c.reversed();
                data.set_curve(EdgeCurve::Circle(backwards));
                data.set_trim(Some((-a, -b)));
                arcs += 1;
            }
        }
        assert_eq!(arcs, 4);
        assert_eq!(
            chamfer_chain_edges(&topo, body, &[seed, chain[3]], limit).unwrap(),
            chain
        );
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn chamfer_chain_declines_a_stationary_spline_tangent() {
        use remus_math::nurbs::curve::NurbsCurve;
        let mut topo = Topology::new();
        let body = crate::primitives::make_box(&mut topo, 2., 2., 2.).unwrap();
        let seed = edge_at(&topo, body, Point3::new(1., 0., 0.));
        let next = edge_at(&topo, body, Point3::new(2., 1., 0.));
        let p = Point3::new(2., 0., 0.);
        let ascending = topo
            .vertex(topo.edge(next).unwrap().start())
            .unwrap()
            .point()
            == p;
        let spline = NurbsCurve::new(
            2,
            vec![0., 0., 0., 1., 1., 1.],
            vec![p, p, Point3::new(2., 2., 0.)],
            vec![1.; 3],
        )
        .unwrap();
        assert!(spline.tangent(0.).is_err());
        let edge = topo.edge_mut(next).unwrap();
        edge.set_curve(EdgeCurve::NurbsCurve(spline));
        edge.set_trim(Some(if ascending { (0., 1.) } else { (1., 0.) }));
        let result = chamfer_chain_edges(&topo, body, &[seed], 5_f64.to_radians());
        assert!(
            matches!(&result,Err(OperationsError::Unsupported{reason,..}) if reason=="cannot resolve chain tangent"),
            "{result:?}"
        );
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn chamfer_chain_declines_a_stationary_midpoint() {
        use remus_math::nurbs::curve::NurbsCurve;
        let mut topo = Topology::new();
        let body = crate::primitives::make_box(&mut topo, 2., 2., 2.).unwrap();
        let seed = edge_at(&topo, body, Point3::new(1., 0., 0.));
        let edge = topo.edge(seed).unwrap();
        let a = topo.vertex(edge.start()).unwrap().point();
        let b = topo.vertex(edge.end()).unwrap().point();
        let curve = NurbsCurve::new(
            3,
            vec![0., 0., 0., 0., 1., 1., 1., 1.],
            vec![a, b, a, b],
            vec![1.; 4],
        )
        .unwrap();
        assert!(curve.tangent(0.).is_ok() && curve.tangent(1.).is_ok());
        assert!(curve.tangent(0.5).is_err());
        let edge = topo.edge_mut(seed).unwrap();
        edge.set_curve(EdgeCurve::NurbsCurve(curve));
        edge.set_trim(Some((0., 1.)));
        let result = chamfer_chain_edges(&topo, body, &[seed], 5_f64.to_radians());
        assert!(
            matches!(&result,Err(OperationsError::Unsupported{reason,..}) if reason=="cannot resolve chain tangent"),
            "{result:?}"
        );
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn chamfer_chain_prefers_the_nearest_same_convexity_exit() {
        let mut topo = Topology::new();
        let origin = Point3::new(0., 0., 0.);
        let seed_end = Point3::new(-4., 0., 0.);
        let near = Point3::new(4., 0., 4. * 2_f64.to_radians().tan());
        let far = Point3::new(4., 4. * 4_f64.to_radians().tan(), 0.);
        for pair in [[far, near], [near, far]] {
            let body = crate::primitives::make_convex_hull(
                &mut topo,
                &[seed_end, origin, pair[0], pair[1]],
            )
            .unwrap();
            let mid = |p| origin + (p - origin) * 0.5;
            let seed = edge_at(&topo, body, mid(seed_end));
            let next = edge_at(&topo, body, mid(near));
            assert_eq!(
                chamfer_chain_edges(&topo, body, &[seed], 5_f64.to_radians()).unwrap(),
                vec![seed, next]
            );
        }
    }

    /// Two parallel 60° edges 3r apart bound one floor face. Each band runs
    /// `r * tan(60°) = 1.73 r` across that floor, so the two overlap there
    /// (3.46 r > 3 r) although the edges are further apart than `2r`. Grouping
    /// by the radius alone split them into two features filleted in sequence.
    #[test]
    fn acute_ridges_within_their_setbacks_stay_one_group() {
        let r = 1.0;
        let inset = 2.0 / 3.0f64.sqrt();
        let mut topo = Topology::new();
        // Trapezoid with 60° base angles at (0,0) and (3,0), height 2.
        let body = prism(
            &mut topo,
            &[
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(3.0, 0.0, 0.0),
                Point3::new(3.0 - inset, 2.0, 0.0),
                Point3::new(inset, 2.0, 0.0),
            ],
            10.0,
        );
        let left = edge_at(&topo, body, Point3::new(0.0, 0.0, 5.0));
        let right = edge_at(&topo, body, Point3::new(3.0, 0.0, 5.0));

        let adjacency = topo.build_adjacency(body).unwrap();
        for edge in [left, right] {
            let setback = planar_ridge_setback(&topo, &adjacency, edge)
                .unwrap()
                .unwrap();
            assert!((setback - 3.0f64.sqrt()).abs() < 1e-9, "{setback}");
        }

        let groups = independent_blend_groups(&topo, body, &[left, right], r).unwrap();
        assert_eq!(groups, vec![vec![left, right]]);

        // Halving the radius halves both bands (1.73 + 1.73 + 0.25 slack
        // = 3.71 half-radii < 6): now they really are independent.
        let groups = independent_blend_groups(&topo, body, &[left, right], 0.5 * r).unwrap();
        assert_eq!(groups, vec![vec![left], vec![right]]);
    }

    /// A ridge too thin for a finite setback reaches everything: it keeps the
    /// whole selection together however far apart the edges are.
    #[test]
    fn unbounded_setback_keeps_the_selection_together() {
        let mut topo = Topology::new();
        // A 5° sliver at the origin, a right-angle edge 100 away.
        let tip = 5.0f64.to_radians().tan() * 100.0;
        let body = prism(
            &mut topo,
            &[
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(100.0, 0.0, 0.0),
                Point3::new(100.0, tip, 0.0),
            ],
            4.0,
        );
        let sliver = edge_at(&topo, body, Point3::new(0.0, 0.0, 2.0));
        let square = edge_at(&topo, body, Point3::new(100.0, 0.0, 2.0));
        let adjacency = topo.build_adjacency(body).unwrap();
        assert_eq!(
            planar_ridge_setback(&topo, &adjacency, sliver).unwrap(),
            Some(f64::INFINITY)
        );
        let groups = independent_blend_groups(&topo, body, &[sliver, square], 0.1).unwrap();
        assert_eq!(groups, vec![vec![sliver, square]]);
    }

    /// Right-angle edges keep the `2·size` reach: four vertical box edges 10
    /// apart split below a radius of 10 / 2.25 and join above it, exactly as
    /// before setbacks were read.
    #[test]
    fn box_corner_grouping_is_unchanged() {
        let mut topo = Topology::new();
        let cube = crate::primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
        let verticals: Vec<EdgeId> = [(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]
            .into_iter()
            .map(|(x, y)| edge_at(&topo, cube, Point3::new(x, y, 5.0)))
            .collect();

        let groups = independent_blend_groups(&topo, cube, &verticals, 4.4).unwrap();
        assert_eq!(groups.len(), 4, "{groups:?}");
        let groups = independent_blend_groups(&topo, cube, &verticals, 4.5).unwrap();
        assert_eq!(groups, vec![verticals.clone()]);

        // A top edge shares a corner with two verticals.
        let top = edge_at(&topo, cube, Point3::new(5.0, 0.0, 10.0));
        let groups =
            independent_blend_groups(&topo, cube, &[verticals[0], verticals[2], top], 1.0).unwrap();
        assert_eq!(groups, vec![vec![verticals[0], top], vec![verticals[2]]]);
    }

    /// The plate perimeter and a bore rim 7.75 away stay two features at R2
    /// (the `regress_mixed_rim_perimeter_fillet` part): the perimeter's
    /// right-angle edges and the curved rim both keep the `size` band.
    #[test]
    fn plate_perimeter_and_bore_rim_stay_separate() {
        let mut topo = Topology::new();
        let plate = crate::primitives::make_box(&mut topo, 80.0, 60.0, 6.0).unwrap();
        let drill = crate::primitives::make_cylinder(&mut topo, 2.25, 10.0).unwrap();
        crate::transform::transform_solid(
            &mut topo,
            drill,
            &remus_math::mat::Mat4::translation(10.0, 10.0, -2.0),
        )
        .unwrap();
        let body = crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, plate, drill)
            .unwrap();

        let mut perimeter = Vec::new();
        let mut rim = Vec::new();
        for edge_id in remus_topology::explorer::solid_edges(&topo, body).unwrap() {
            let edge = topo.edge(edge_id).unwrap();
            let a = topo.vertex(edge.start()).unwrap().point();
            let b = topo.vertex(edge.end()).unwrap().point();
            if (a.z() - 6.0).abs() > 1e-9 || (b.z() - 6.0).abs() > 1e-9 {
                continue;
            }
            match edge.curve() {
                EdgeCurve::Line if edge.start() != edge.end() => perimeter.push(edge_id),
                EdgeCurve::Circle(_) => rim.push(edge_id),
                EdgeCurve::Line
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_)
                | EdgeCurve::NurbsCurve(_) => {}
            }
        }
        assert_eq!((perimeter.len(), rim.is_empty()), (4, false));

        let mut selection = perimeter.clone();
        selection.extend(&rim);
        let groups = independent_blend_groups(&topo, body, &selection, 2.0).unwrap();
        assert_eq!(groups, vec![perimeter, rim]);
    }

    #[test]
    fn feature_remap_refuses_a_different_circle_with_the_same_endpoint() {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_cylinder(&mut topo, 3.0, 10.0).unwrap();
        let rim = remus_topology::explorer::solid_edges(&topo, solid)
            .unwrap()
            .into_iter()
            .find(|&id| {
                let edge = topo.edge(id).unwrap();
                matches!(edge.curve(), EdgeCurve::Circle(_)) && edge.start() == edge.end()
            })
            .unwrap();
        let vertex = topo.edge(rim).unwrap().start();
        let point = topo.vertex(vertex).unwrap().point();
        let curve = remus_math::curves::Circle3D::new(
            point - remus_math::vec::Vec3::new(6.0, 0.0, 0.0),
            remus_math::vec::Vec3::new(0.0, 0.0, 1.0),
            6.0,
        )
        .unwrap();
        let mut edge = Edge::new(vertex, vertex, EdgeCurve::Circle(curve));
        edge.set_trim(Some((0.0, std::f64::consts::TAU)));
        let stale = topo.add_edge(edge);
        let seeds = FeatureSeedGeometry::from([(stale.index(), (point, point, 1))]);

        let error = remap_feature_group(&topo, solid, &[stale], &seeds).unwrap_err();
        assert!(matches!(
            error,
            OperationsError::Blend(BlendError::EdgesNotBlended { edges, .. })
                if edges == vec![stale]
        ));
        assert_eq!(
            remap_feature_group(&topo, solid, &[rim], &seeds).unwrap(),
            vec![rim]
        );
    }

    #[test]
    fn feature_remap_accepts_a_unique_rebuilt_line() {
        let mut topo = Topology::new();
        let original = crate::primitives::make_box(&mut topo, 4.0, 5.0, 6.0).unwrap();
        let current = crate::copy::copy_solid(&mut topo, original).unwrap();
        let stale = remus_topology::explorer::solid_edges(&topo, original).unwrap()[0];
        let edge = topo.edge(stale).unwrap();
        let start = topo.vertex(edge.start()).unwrap().point();
        let end = topo.vertex(edge.end()).unwrap().point();
        let seeds = FeatureSeedGeometry::from([(stale.index(), (start, end, 0))]);

        let remapped = remap_feature_group(&topo, current, &[stale], &seeds).unwrap();
        assert_eq!(remapped.len(), 1);
        assert_ne!(remapped[0], stale);
        assert!(
            remus_topology::explorer::solid_edges(&topo, current)
                .unwrap()
                .contains(&remapped[0])
        );
    }

    #[test]
    fn feature_remap_refuses_two_seeds_claiming_one_rebuilt_line() {
        let mut topo = Topology::new();
        let original = crate::primitives::make_box(&mut topo, 4.0, 5.0, 6.0).unwrap();
        let current = crate::copy::copy_solid(&mut topo, original).unwrap();
        let first = remus_topology::explorer::solid_edges(&topo, original).unwrap()[0];
        let edge = topo.edge(first).unwrap().clone();
        let start = topo.vertex(edge.start()).unwrap().point();
        let end = topo.vertex(edge.end()).unwrap().point();
        let second = topo.add_edge(edge);
        let seeds = FeatureSeedGeometry::from([
            (first.index(), (start, end, 0)),
            (second.index(), (start, end, 0)),
        ]);
        let error = remap_feature_group(&topo, current, &[first, second], &seeds).unwrap_err();
        assert!(matches!(
            error,
            OperationsError::Blend(BlendError::EdgesNotBlended { edges, .. })
                if edges == vec![first, second]
        ));
    }

    #[test]
    fn analytic_result_uses_one_material_guard_attempt() {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();
        let builds = std::cell::Cell::new(0);
        let result = attempt_with_lazy_material_guard(&mut topo, solid, &[], 0.2, &|_| {
            builds.set(builds.get() + 1);
            Ok(BlendResult {
                solid,
                succeeded: Vec::new(),
                failed: Vec::new(),
                is_partial: false,
                skipped: Vec::new(),
                face_origins: None,
                engine: BlendEngine::RollingBall,
            })
        })
        .unwrap();
        assert_eq!(result.solid, solid);
        assert_eq!(builds.get(), 1);
    }

    #[test]
    fn new_nurbs_result_rebuilds_from_pristine_input() {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();
        let face = remus_topology::explorer::solid_faces(&topo, solid).unwrap()[0];
        let patch = crate::cap::bilinear_cap_patch(&[
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(2.0, 2.0, 0.0),
            Point3::new(0.0, 2.0, 0.0),
        ])
        .unwrap();
        let builds = std::cell::Cell::new(0);
        let result = attempt_with_lazy_material_guard(&mut topo, solid, &[], 0.2, &|t| {
            builds.set(builds.get() + 1);
            if builds.get() == 2 {
                assert!(matches!(
                    t.face(face).unwrap().surface(),
                    FaceSurface::Plane { .. }
                ));
            }
            t.face_mut(face)
                .unwrap()
                .set_surface(FaceSurface::Nurbs(patch.clone()));
            Ok(BlendResult {
                solid,
                succeeded: Vec::new(),
                failed: Vec::new(),
                is_partial: false,
                skipped: Vec::new(),
                face_origins: None,
                engine: BlendEngine::RollingBall,
            })
        })
        .unwrap();
        assert_eq!(result.solid, solid);
        assert_eq!(builds.get(), 2);
        assert!(matches!(
            topo.face(face).unwrap().surface(),
            FaceSurface::Nurbs(_)
        ));
    }

    /// Force the external common tangent on a convex rim. This is a
    /// deliberately wrong candidate, independent of normal branch choice.
    /// Exercise the same speculative rebuild and material check as `fillet_v2`.
    #[test]
    fn cross_drilled_hole_rim_fillet_refuses_wrong_side_material() {
        use crate::boolean::{BooleanOp, boolean};
        use crate::primitives::make_cylinder;
        use crate::transform::transform_solid;
        use remus_io::arena_io::serialize_solid;
        use remus_math::mat::Mat4;

        let live = |t: &Topology| {
            [
                t.num_vertices(),
                t.num_edges(),
                t.num_wires(),
                t.num_faces(),
                t.num_shells(),
                t.num_solids(),
                t.num_loops(),
                t.num_coedges(),
                t.num_pcurves(),
            ]
        };
        for (scale, bore, height) in [
            (1.0, 1.0, 12.0),
            (0.1, 1.0, 12.0),
            (10.0, 1.0, 12.0),
            (1.0, 2.0, 30.0),
        ] {
            let mut topo = Topology::new();
            let shaft = make_cylinder(&mut topo, 3.0 * scale, height * scale).unwrap();
            let tool = make_cylinder(&mut topo, bore * scale, 10.0 * scale).unwrap();
            transform_solid(
                &mut topo,
                tool,
                &Mat4::rotation_y(std::f64::consts::FRAC_PI_2),
            )
            .unwrap();
            transform_solid(
                &mut topo,
                tool,
                &Mat4::translation(-5.0 * scale, 0.0, height * scale / 2.0),
            )
            .unwrap();
            let solid = boolean(&mut topo, BooleanOp::Cut, shaft, tool).unwrap();
            let adj = topo.build_adjacency(solid).unwrap();
            let edge = remus_topology::explorer::solid_edges(&topo, solid)
                .unwrap()
                .into_iter()
                .find(|e| {
                    let faces = adj.faces_for_edge(*e);
                    faces.len() == 2
                        && faces[0] != faces[1]
                        && faces.iter().all(|f| {
                            matches!(topo.face(*f).unwrap().surface(), FaceSurface::Cylinder(_))
                        })
                })
                .unwrap();
            let before = (serialize_solid(&topo, solid).unwrap(), live(&topo));
            let radius = 0.15 * scale;
            let err = attempt_with_lazy_material_guard(&mut topo, solid, &[edge], radius, &|t| {
                let mut builder = FilletBuilder::new(t, solid);
                builder
                    .use_external_support_side()
                    .add_edges(&[edge], radius);
                Ok(builder.build()?)
            })
            .err()
            .unwrap();
            assert!(
                err.to_string().contains("convex edges added")
                    && err.to_string().contains("outside the input"),
                "scale {scale}, bore {bore}: {err}"
            );
            assert_eq!(
                (serialize_solid(&topo, solid).unwrap(), live(&topo)),
                before
            );
        }
    }

    #[test]
    fn convex_nurbs_guard_refuses_reach_below_ray_resolution() {
        let mut live = Topology::new();
        let solid = crate::primitives::make_box(&mut live, 2.0, 2.0, 2.0).unwrap();
        let pristine = live.clone();
        let face = remus_topology::explorer::solid_faces(&live, solid).unwrap()[0];
        let patch = crate::cap::bilinear_cap_patch(&[
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(2.0, 2.0, 0.0),
            Point3::new(0.0, 2.0, 0.0),
        ])
        .unwrap();
        live.face_mut(face)
            .unwrap()
            .set_surface(FaceSurface::Nurbs(patch));
        let guard = ConvexMaterialGuard {
            pristine,
            input: solid,
            chains: Vec::new(),
            reach: crate::blend_material::MIN_RESOLVED_REACH * 0.5,
        };
        let error = guard.check(&live, "fillet", solid).unwrap_err();
        assert!(matches!(
            error,
            OperationsError::Unsupported {
                operation: "fillet",
                ..
            }
        ));
        assert!(error.to_string().contains("material-check minimum"));
    }

    #[test]
    fn fillet_v2_rejects_all_failed_partial_result() {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();
        let v0 = topo.add_vertex(Vertex::new(Point3::new(10.0, 10.0, 10.0), 1e-7));
        let v1 = topo.add_vertex(Vertex::new(Point3::new(11.0, 10.0, 10.0), 1e-7));
        let unrelated_edge = topo.add_edge(Edge::new(v0, v1, EdgeCurve::Line));

        let result = fillet_v2(&mut topo, solid, &[unrelated_edge], 0.2);
        assert!(result.is_err());
        let Err(error) = result else { return };
        assert!(matches!(
            error,
            OperationsError::PartialResult {
                operation: "fillet",
                succeeded: 0,
                failed: 1,
            }
        ));
    }

    #[test]
    fn dedup_seed_edges_keeps_first_occurrence_order() {
        let mut topo = Topology::new();
        let v0 = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
        let v1 = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        let v2 = topo.add_vertex(Vertex::new(Point3::new(2.0, 0.0, 0.0), 1e-7));
        let a = topo.add_edge(Edge::new(v0, v1, EdgeCurve::Line));
        let b = topo.add_edge(Edge::new(v1, v2, EdgeCurve::Line));
        let c = topo.add_edge(Edge::new(v2, v0, EdgeCurve::Line));

        assert_eq!(dedup_seed_edges(&[c, a, b, a, c, b, c]), vec![c, a, b]);
    }

    #[test]
    fn fillet_v2_rejects_selection_larger_than_solid() {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();
        let mut edges = remus_topology::explorer::solid_edges(&topo, solid).unwrap();
        // One more distinct edge than the body owns: cannot name its geometry.
        let v0 = topo.add_vertex(Vertex::new(Point3::new(10.0, 10.0, 10.0), 1e-7));
        let v1 = topo.add_vertex(Vertex::new(Point3::new(11.0, 10.0, 10.0), 1e-7));
        edges.push(topo.add_edge(Edge::new(v0, v1, EdgeCurve::Line)));

        let result = fillet_v2(&mut topo, solid, &edges, 0.2);
        assert!(result.is_err_and(|error| error.to_string().contains("distinct edges")));
    }

    #[test]
    fn fillet_cascade_discloses_the_engine_that_ran() {
        // A planar box edge is routed to the rolling-ball rebuild first.
        let mut topo = Topology::new();
        let bx = crate::primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
        let edges = remus_topology::explorer::solid_edges(&topo, bx).unwrap();
        let result = fillet_cascade(&mut topo, bx, &edges[..1], 1.0).unwrap();
        assert_eq!(result.engine, BlendEngine::RollingBall);
        assert_ne!(result.solid, bx);

        // A cylinder rim is refused by the rolling-ball rebuild (closed
        // circular edges collapse, gh #967) and rounds on the walking engine.
        let mut topo = Topology::new();
        let cyl = crate::primitives::make_cylinder(&mut topo, 10.0, 20.0).unwrap();
        let edges = remus_topology::explorer::solid_edges(&topo, cyl).unwrap();
        let edges = crate::query::filter_filletable_edges(&topo, cyl, &edges).unwrap();
        let result = fillet_cascade(&mut topo, cyl, &edges, 0.5).unwrap();
        assert_eq!(result.engine, BlendEngine::Walking);
    }

    #[test]
    fn fillet_contact_setback_follows_the_dihedral() {
        // A planar face whose outward normal makes `theta` with +z.
        let face_at = |topo: &mut Topology, theta: f64| {
            let n = Vec3::new(theta.sin(), 0.0, theta.cos());
            let u = Vec3::new(0.0, 1.0, 0.0);
            let v = n.cross(u);
            let o = Point3::new(0.0, 0.0, 0.0);
            let wire =
                remus_topology::builder::make_polygon_wire(topo, &[o, o + u, o + v], 1e-7).unwrap();
            let face = remus_topology::builder::make_planar_face_from_wire(topo, wire).unwrap();
            let got = topo.face(face).unwrap().effective_plane_normal().unwrap();
            assert!((got - n).length() < 1e-12, "{got:?} vs {n:?}");
            face
        };
        let r = 2.0;
        let setback = |theta: f64| {
            let mut topo = Topology::new();
            let a = face_at(&mut topo, 0.0);
            let b = face_at(&mut topo, theta);
            fillet_contact_setback(&topo, &[a, b], r).unwrap()
        };
        let pi = std::f64::consts::PI;
        // Interior 90°: the radius itself.
        assert!((setback(pi / 2.0) - r).abs() < 1e-12);
        // Interior 60° (normals 120° apart): r / tan 30° = r·√3.
        assert!((setback(2.0 * pi / 3.0) - r * 3.0_f64.sqrt()).abs() < 1e-12);
        // Interior 120°: r / tan 60°, inside the radius.
        assert!((setback(pi / 3.0) - r / 3.0_f64.sqrt()).abs() < 1e-12);
        // Folded flat onto itself: no finite contact.
        assert!(setback(pi) > 1e12 * r);
        assert!(setback(pi - 1e-9) > 1e8 * r);
        // Flattened out: the contact runs into the edge.
        assert!(setback(0.0).abs() < 1e-12);
        assert!(setback(1e-9) < 1e-8);

        // A curved neighbour keeps the radius.
        let mut topo = Topology::new();
        let cyl = crate::primitives::make_cylinder(&mut topo, 1.0, 1.0).unwrap();
        let faces = remus_topology::explorer::solid_faces(&topo, cyl).unwrap();
        assert!((fillet_contact_setback(&topo, &faces[..2], r).unwrap() - r).abs() < 1e-12);
    }

    /// #1814: a result that regresses validation against a valid input is
    /// the engine's failure, `PostconditionFailed`, not `InvalidInput`. The
    /// "result" here is the input box with its top face dropped from the
    /// shell, so it is open where the input was closed.
    #[test]
    fn regressed_blend_result_is_a_postcondition_failure() {
        let mut topo = Topology::new();
        let input = crate::primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
        let mut baseline = BlendBaseline::new(&topo, input);
        validate_blend_solid_against_input(&mut baseline, "fillet", input).unwrap();
        assert!(baseline.magnitudes().unwrap().is_empty(), "input is valid");

        let faces = remus_topology::explorer::solid_faces(&topo, input).unwrap();
        let shell = topo.add_shell(remus_topology::shell::Shell::new(faces[..5].to_vec()).unwrap());
        let open = topo.add_solid(remus_topology::solid::Solid::new(shell, Vec::new()));
        let mut baseline = BlendBaseline::new(&topo, input);
        let error = validate_blend_solid_against_input(&mut baseline, "chamfer", open).unwrap_err();
        assert!(
            matches!(
                &error,
                OperationsError::PostconditionFailed {
                    operation: "chamfer",
                    error_count,
                    summary,
                } if *error_count > 0 && !summary.is_empty()
            ),
            "{error:?}"
        );
        if let OperationsError::PostconditionFailed {
            error_count,
            ref summary,
            ..
        } = error
        {
            assert_eq!(
                error.to_string(),
                format!(
                    "chamfer postcondition validation failed with {error_count} error(s): {summary}"
                )
            );
        }
        assert_eq!(blend_failure_code(&error), "postcondition-failed");
    }

    /// The re-categorised postcondition refusal still stands in `chamfer_v2`,
    /// as it did while it was `InvalidInput`: no tangent-chain probe.
    #[test]
    fn chamfer_postcondition_refusal_still_stands() {
        assert!(chamfer_refusal_stands(&OperationsError::InvalidInput {
            reason: "no edges specified".into(),
        }));
        assert!(chamfer_refusal_stands(
            &OperationsError::PostconditionFailed {
                operation: "chamfer",
                error_count: 1,
                summary: "shell has 4 free (boundary) edges".into(),
            }
        ));
        assert!(!chamfer_refusal_stands(&OperationsError::PartialResult {
            operation: "chamfer",
            succeeded: 1,
            failed: 1,
        }));
    }

    #[test]
    fn shared_segment_requires_exact_overlap_beyond_one_point() {
        let p = |x| Point3::new(x, x, -x);
        let line = [p(0.), p(2.)];
        assert!(share_line_segment(line, [p(2.), p(0.)]));
        assert!(share_line_segment(line, [p(3.), p(1.)]));
        assert!(!share_line_segment(line, [p(2.), p(3.)]));
        assert!(!share_line_segment(line, [p(0.), Point3::new(1., 1., 0.)]));
        assert!(!share_line_segment(line, [p(1.), p(1.)]));
        let offset = Vec3::new(0., 1e-12, 0.);
        assert!(!share_line_segment(line, [p(0.) + offset, p(2.) + offset]));
    }

    #[test]
    fn tangent_skip_cannot_hide_a_shared_chamfer_seed() {
        use remus_topology::builder::{make_face_from_wire, make_polygon_wire};

        // The right wall runs straight through (8, 8). A notch from the
        // left ends on the same upright, with a second pair of faces.
        let mut topo = Topology::new();
        let points = [
            (0., 0.),
            (8., 0.),
            (8., 8.),
            (8., 16.),
            (0., 16.),
            (0., 12.),
            (8., 8.),
            (0., 4.),
        ]
        .map(|(x, y)| Point3::new(x, y, 0.));
        let wire = make_polygon_wire(&mut topo, &points, 1e-7).unwrap();
        let face = make_face_from_wire(&mut topo, wire).unwrap();
        let solid =
            crate::extrude::extrude_preserving_curves(&mut topo, face, Vec3::new(0., 0., 1.), 8.)
                .unwrap();
        let separate = edge_at(&topo, solid, Point3::new(0., 0., 4.));
        let shared = remus_topology::explorer::solid_edges(&topo, solid)
            .unwrap()
            .into_iter()
            .filter(|&e| {
                matches!(SeedCarrier::of(&topo, e),
                    Some(SeedCarrier::Line(a, b)) if a + (b - a)*0.5 == Point3::new(8., 8., 4.)
                )
            })
            .collect::<Vec<_>>();
        assert_eq!(shared.len(), 2);
        let selection = crate::query::normalize_chamfer_selection_with_skips(
            &topo,
            solid,
            &[shared[0], shared[1], separate],
        )
        .unwrap();
        assert_eq!(selection.skipped.len(), 1);
        let (skip, kind) = &selection.skipped[0];
        assert!(matches!(kind, remus_blend::BlendSkip::Tangent));
        let before = remus_topology::topology::live_state(&topo);
        let result = chamfer_v2(&mut topo, solid, &[*skip, separate], 0.5, 0.5).map(|b| b.engine);
        assert!(
            matches!(result, Err(OperationsError::InvalidInput { ref reason })
            if reason.contains("four faces")),
            "{result:?}"
        );
        assert_eq!(remus_topology::topology::live_state(&topo), before);
        chamfer_v2(&mut topo, solid, &[separate], 0.5, 0.5).unwrap();
    }

    #[test]
    fn touching_prisms_refuse_only_the_shared_upright() {
        use remus_topology::builder::{make_face_from_wire, make_polygon_wire};

        // One closed walk visits (8, 8) twice. Its extrusion has two distinct
        // upright edges there, each apparently shared by just two faces.
        let mut topo = Topology::new();
        let points = [
            (0., 0.),
            (8., 0.),
            (8., 8.),
            (16., 8.),
            (16., 16.),
            (8., 16.),
            (8., 8.),
            (0., 8.),
        ]
        .map(|(x, y)| Point3::new(x, y, 0.));
        let wire = make_polygon_wire(&mut topo, &points, 1e-7).unwrap();
        let face = make_face_from_wire(&mut topo, wire).unwrap();
        let solid =
            crate::extrude::extrude_preserving_curves(&mut topo, face, Vec3::new(0., 0., 1.), 8.)
                .unwrap();
        let adjacency = topo.build_adjacency(solid).unwrap();
        let separate = edge_at(&topo, solid, Point3::new(0., 0., 4.));
        let shared: Vec<_> = remus_topology::explorer::solid_edges(&topo, solid)
            .unwrap()
            .into_iter()
            .filter(|&id| {
                matches!(
                    SeedCarrier::of(&topo, id),
                    Some(SeedCarrier::Line(a, b)) if a + (b - a) * 0.5 == Point3::new(8., 8., 4.)
                )
            })
            .collect();
        assert_eq!(shared.len(), 2);
        let faces: DetHashSet<_> = shared
            .iter()
            .flat_map(|&e| adjacency.faces_for_edge(e))
            .collect();
        assert_eq!(faces.len(), 4);
        for fillet in [true, false] {
            let blend = |t: &mut Topology, edges: &[EdgeId]| {
                if fillet {
                    fillet_cascade(t, solid, edges, 1.)
                } else {
                    chamfer_v2(t, solid, edges, 1., 1.)
                }
            };
            let mut t = topo.clone();
            let before = remus_topology::topology::live_state(&t);
            for edges in [&shared[..1], &shared[1..], &[separate, shared[0]]] {
                let result = blend(&mut t, edges).map(|b| b.engine);
                assert!(
                    matches!(result, Err(OperationsError::InvalidInput { ref reason }) if reason.contains("four faces")),
                    "fillet={fillet}, selection={edges:?}: {result:?}"
                );
                assert_eq!(remus_topology::topology::live_state(&t), before);
            }
            blend(&mut t, &[separate]).unwrap();
        }
    }

    #[test]
    fn fillet_cascade_refusal_leaves_the_arena_unchanged() {
        let mut topo = Topology::new();
        let bx = crate::primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
        let edges = remus_topology::explorer::solid_edges(&topo, bx).unwrap();
        let faces_before = topo.num_faces();
        let snapshot = topo.clone();

        // Larger than the box: no engine can build it, and the flat bevel is
        // no longer consulted for a fillet request.
        let result = fillet_cascade(&mut topo, bx, &edges[..1], 20.0);
        assert!(result.is_err());
        assert_eq!(topo.num_faces(), faces_before);
        assert_eq!(
            remus_topology::explorer::solid_edges(&topo, bx)
                .unwrap()
                .len(),
            remus_topology::explorer::solid_edges(&snapshot, bx)
                .unwrap()
                .len()
        );
    }
}

#[cfg(test)]
mod grouping_oracle_tests;

#[cfg(test)]
mod governed_fillet_tests;

#[cfg(test)]
mod merged_boss_tests;

#[cfg(test)]
mod rim_band_tests;
