// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Builder — splits faces and classifies sub-faces for boolean assembly.
//!
//! Takes the PaveFiller's output ([`GfaArena`] with pave blocks, face info,
//! and intersection curves) and produces classified sub-faces ready for
//! boolean operation selection.
//!
//! # Flow
//!
//! 1. **`fill_images`** — map original edges to their split images
//! 2. **`fill_images_faces`** — build sub-faces from face info
//! 3. **`same_domain`** — detect coplanar face pairs
//! 4. **`classify_sub_faces`** — classify each sub-face as IN/OUT
//!
//! [`GfaArena`]: crate::ds::GfaArena

pub mod assemble;
pub mod builder_solid;
pub mod classify_2d;
pub mod face_class;
pub mod face_splitter;
pub mod fill_images;
pub mod fill_images_faces;
pub mod pcurve_compute;
pub mod plane_frame;
mod rotation_system;
pub mod same_domain;
pub mod sphere_cap;
pub mod split_types;
pub mod wire_builder;

pub use face_class::FaceClass;

use remus_math::compact_sort::CompactSort;
use std::fmt::Write as _;

use remus_math::context::OperationContext;
use remus_math::det_hash::{DetHashMap, DetHashSet};
use remus_math::tolerance::Tolerance;

use remus_math::surfaces::CylindricalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::face::FaceId;
use remus_topology::shell::{Shell, ShellId};
use remus_topology::solid::SolidId;

use crate::bop::{self, BooleanOp};
use crate::classifier;
use crate::ds::{GfaArena, Rank};
use crate::error::AlgoError;

/// Provenance of result faces: for each face, the input source face it was
/// derived from, or `None` for a synthesised face. Face IDs are store-local.
pub type FaceProvenance = Vec<(FaceId, Option<FaceId>)>;

/// A sub-face produced by the Builder after splitting.
#[derive(Debug, Clone)]
pub struct SubFace {
    /// The face entity in topology (same as parent if no split occurred).
    pub face_id: FaceId,
    /// The original input face this sub-face was derived from. Provenance for
    /// shape evolution — every sub-face traces back to one input argument face.
    pub source_face: FaceId,
    /// Classification relative to the opposing solid.
    pub classification: FaceClass,
    /// Which boolean argument this face came from.
    pub rank: Rank,
    /// Pre-computed interior sample point for classification.
    /// When `Some`, the classifier uses this instead of sampling from face geometry.
    /// Set by the face splitter for split sub-faces.
    pub interior_point: Option<Point3>,
}

/// `BK_SUBFACE_BOX=x0,x1,y0,y1,z0,z1`: report every sub-face whose vertices
/// touch that box, with its surface kind, classification and selection.
///
/// The decisive probe for a missing result face: it separates "the splitter
/// never produced a sub-face here" from "it did, and selection dropped it".
/// Those need opposite fixes, so guessing between them wastes a whole dig.
/// `BK_SUBFACE_SRC=<n>`: total the sub-faces produced from ONE source face and
/// compare against the source's own area.
///
/// A boolean emits only trimmed patches of input surfaces, so a source face's
/// pieces must tile it. When they do not, a region of the result simply has no
/// face and the shell comes back open — which reads downstream as a selection
/// or classification bug and is neither.
fn log_source_face_partition(topo: &Topology, subs: &[SubFace], selected: &[bop::SelectedFace]) {
    let Ok(want) = std::env::var("BK_SUBFACE_SRC") else {
        return;
    };
    // `BK_SUBFACE_SRC=all` scans every source face instead of one, reporting
    // only those whose pieces fail to tile them — the cheap way to find a
    // missing result face without guessing which source it came from.
    if want.trim() == "all" {
        let chosen: DetHashSet<FaceId> = selected.iter().map(|s| s.face_id).collect();
        let mut by_src: DetHashMap<FaceId, (f64, usize, usize)> = DetHashMap::default();
        for sf in subs {
            let e = by_src.entry(sf.source_face).or_insert((0.0, 0, 0));
            e.0 += face_area_estimate(topo, sf.face_id);
            e.1 += 1;
            if chosen.contains(&sf.face_id) {
                e.2 += 1;
            }
        }
        let by_src2 = by_src.clone();
        let mut rows: Vec<_> = by_src
            .into_iter()
            .map(|(src, (tot, n, sel))| (face_area_estimate(topo, src) - tot, src, tot, n, sel))
            .filter(|(gap, _, _, _, _)| gap.abs() > 1e-6)
            .collect();
        rows.compact_sort_by(|a, b| b.0.abs().total_cmp(&a.0.abs()));
        // A source whose pieces TILE it but where NONE was selected leaves a
        // hole in the result boundary just as surely as an under-partition, and
        // an area-gap scan cannot see it — the pieces all exist.
        let mut dropped: Vec<_> = by_src2
            .iter()
            .filter(|(_, (_, _, sel))| *sel == 0)
            .map(|(src, (tot, n, _))| (*src, *tot, *n))
            .collect();
        dropped.compact_sort_by(|a, b| b.1.total_cmp(&a.1));
        log::debug!(
            "SRCPART scan: {} source faces do not tile, {} fully dropped (no piece selected)",
            rows.len(),
            dropped.len()
        );
        for (src, tot, n) in dropped.iter().take(12) {
            log::debug!("SRCPART fully-dropped src={src:?} pieces={n} area={tot:.6}");
        }
        for (gap, src, tot, n, sel) in rows.iter().take(12) {
            log::debug!(
                "SRCPART gap={gap:.6} src={src:?} pieces={n} selected={sel} pieceTotal={tot:.6}"
            );
        }
        return;
    }
    let Ok(want) = want.trim().parse::<usize>() else {
        return;
    };
    let chosen: DetHashSet<FaceId> = selected.iter().map(|s| s.face_id).collect();
    let mut total = 0.0;
    let mut n = 0;
    let mut src_id: Option<FaceId> = None;
    for sf in subs {
        if sf.source_face.index() != want {
            continue;
        }
        src_id = Some(sf.source_face);
        let a = face_area_estimate(topo, sf.face_id);
        total += a;
        n += 1;
        log::debug!(
            "SRCPART sub {:?} area={a:.6} class={:?} selected={}",
            sf.face_id,
            sf.classification,
            chosen.contains(&sf.face_id)
        );
    }
    let src_area = src_id.map_or(f64::NAN, |f| face_area_estimate(topo, f));
    log::debug!(
        "SRCPART source Id({want}) area={src_area:.6} pieces={n} pieceTotal={total:.6}          uncovered={:.6}",
        src_area - total
    );
}

/// Fan-triangulated area of a face's outer wire, minus its inner wires. Good
/// enough to compare a partition against its source; exact for planar faces.
fn face_area_estimate(topo: &Topology, fid: FaceId) -> f64 {
    let Ok(face) = topo.face(fid) else {
        return 0.0;
    };
    let ring = |wid| -> f64 {
        let Ok(w) = topo.wire(wid) else { return 0.0 };
        let mut pts: Vec<remus_math::vec::Point3> = Vec::new();
        for oe in w.edges() {
            let Ok(e) = topo.edge(oe.edge()) else {
                continue;
            };
            let vid = if oe.is_forward() { e.start() } else { e.end() };
            if let Ok(v) = topo.vertex(vid) {
                pts.push(v.point());
            }
        }
        if pts.len() < 3 {
            return 0.0;
        }
        let mut acc = remus_math::vec::Vec3::new(0.0, 0.0, 0.0);
        for i in 1..pts.len() - 1 {
            let u = pts[i] - pts[0];
            let v = pts[i + 1] - pts[0];
            acc += u.cross(v);
        }
        acc.length() * 0.5
    };
    let outer = ring(face.outer_wire());
    let inner: f64 = face.inner_wires().iter().map(|w| ring(*w)).sum();
    (outer - inner).max(0.0)
}

fn log_subfaces_in_box(
    topo: &Topology,
    subs: &[SubFace],
    selected: &[bop::SelectedFace],
) -> Result<(), AlgoError> {
    let Ok(spec) = std::env::var("BK_SUBFACE_BOX") else {
        return Ok(());
    };
    let v: Vec<f64> = spec
        .split(',')
        .filter_map(|t| t.trim().parse().ok())
        .collect();
    if v.len() != 6 {
        log::debug!("BK_SUBFACE_BOX needs x0,x1,y0,y1,z0,z1");
        return Ok(());
    }
    let (lo, hi) = ([v[0], v[2], v[4]], [v[1], v[3], v[5]]);
    let chosen: DetHashSet<FaceId> = selected.iter().map(|s| s.face_id).collect();
    for sf in subs {
        let Ok(f) = topo.face(sf.face_id) else {
            continue;
        };
        let mut touches = false;
        let mut flo = [f64::MAX; 3];
        let mut fhi = [f64::MIN; 3];
        for wid in std::iter::once(f.outer_wire()).chain(f.inner_wires().iter().copied()) {
            let Ok(w) = topo.wire(wid) else { continue };
            for oe in w.edges() {
                let Ok(e) = topo.edge(oe.edge()) else {
                    continue;
                };
                for vid in [e.start(), e.end()] {
                    let Ok(vtx) = topo.vertex(vid) else { continue };
                    let p = vtx.point();
                    let c = [p.x(), p.y(), p.z()];
                    for k in 0..3 {
                        flo[k] = flo[k].min(c[k]);
                        fhi[k] = fhi[k].max(c[k]);
                    }
                    if c.into_iter()
                        .enumerate()
                        .all(|(k, v)| v >= lo[k] && v <= hi[k])
                    {
                        touches = true;
                    }
                }
            }
        }
        if touches {
            log::debug!(
                "SUBFACE {:?} {} rev={} src={:?} class={:?} rank={:?} selected={} ip={} x[{:.3},{:.3}] y[{:.3},{:.3}] z[{:.3},{:.3}]",
                sf.face_id,
                f.surface().type_tag(),
                f.is_reversed(),
                sf.source_face,
                sf.classification,
                sf.rank,
                chosen.contains(&sf.face_id),
                sf.interior_point.map_or_else(
                    || "none".to_string(),
                    |p| format!("({:.3},{:.3},{:.3})", p.x(), p.y(), p.z())
                ),
                flo[0],
                fhi[0],
                flo[1],
                fhi[1],
                flo[2],
                fhi[2]
            );
            if std::env::var("BK_SUBFACE_VERTS").is_ok() {
                for wid in std::iter::once(f.outer_wire()).chain(f.inner_wires().iter().copied()) {
                    let Ok(w) = topo.wire(wid) else { continue };
                    let mut s = String::new();
                    for oe in w.edges() {
                        let Ok(e) = topo.edge(oe.edge()) else {
                            continue;
                        };
                        let (Ok(a), Ok(b)) = (topo.vertex(e.start()), topo.vertex(e.end())) else {
                            continue;
                        };
                        let (p, q) = (a.point(), b.point());
                        let (d0, d1) = e.strict_domain().map_err(|error| {
                            AlgoError::AssemblyFailed(format!(
                                "debug sub-face {:?} edge {:?} lacks authoritative parameter range: {error}",
                                sf.face_id,
                                oe.edge()
                            ))
                        })?;
                        let span =
                            if matches!(e.curve(), remus_topology::edge::EdgeCurve::Circle(_)) {
                                format!("{:.1}deg", (d1 - d0).to_degrees())
                            } else {
                                String::new()
                            };
                        let _ = write!(
                            s,
                            " [{:?}{} ({:.3},{:.3},{:.3})->({:.3},{:.3},{:.3}) {}{span}]",
                            oe.edge(),
                            if oe.is_forward() { "+" } else { "-" },
                            p.x(),
                            p.y(),
                            p.z(),
                            q.x(),
                            q.y(),
                            q.z(),
                            e.curve().type_tag()
                        );
                    }
                    log::debug!("   WIRE {wid:?}{s}");
                }
            }
        }
    }
    Ok(())
}

/// Builder — orchestrates face splitting and classification.
///
/// Owns both the `Topology` and `GfaArena`, mutating them as needed.
/// After `perform()`, call `build_result()` to extract the results.
pub struct Builder {
    // Only for a GFA candidate that carries a mandatory selection check
    // past export. Raw builder calls always check here.
    pub(crate) defer_cap_selection: bool,
    /// The topology containing both solids (owned, mutable).
    topo: Topology,
    /// GFA transient state from the PaveFiller (owned).
    arena: GfaArena,
    /// First boolean argument.
    solid_a: SolidId,
    /// Second boolean argument.
    solid_b: SolidId,
    /// Geometric tolerance.
    tol: Tolerance,
    /// Operation context (tolerance, work budgets, cancellation) threaded
    /// from the GFA entry point. The face splitter's provenance-preserving
    /// arrangement path consumes its budgets and cancellation polls.
    context: OperationContext,
    /// Sub-faces produced by splitting.
    sub_faces: Vec<SubFace>,
    /// Construction lineage recorded while materializing and assembling
    /// result edges (Issue 12).
    edge_lineage: split_types::EdgeLineageLog,
    /// Map from face ID to its argument rank.
    face_ranks: DetHashMap<FaceId, Rank>,
    /// Same-domain face pairs detected by `same_domain`.
    sd_pairs: Vec<same_domain::SameDomainPair>,
    /// Within-rank SD duplicates (boolean residue accumulated across
    /// sequential operations — issue #696). Excluded before classification.
    sd_within_rank_dups: Vec<same_domain::WithinRankDuplicate>,
}

/// A store-local boolean's prepared patch: the store topology, the patch
/// faces, and the store input face each derives from (`None` for a cap).
pub type PatchFaces = (Topology, Vec<FaceId>, Vec<Option<FaceId>>);

impl Builder {
    /// Create a Builder with custom tolerance.
    #[must_use]
    pub fn with_tolerance(
        topo: Topology,
        arena: GfaArena,
        solid_a: SolidId,
        solid_b: SolidId,
        tol: Tolerance,
    ) -> Self {
        Self::with_context(
            topo,
            arena,
            solid_a,
            solid_b,
            &OperationContext::new().with_tolerance(tol),
        )
    }

    /// Create a Builder with the full operation context.
    ///
    /// The context's tolerance drives the build; its budgets and
    /// cancellation token bound the face splitter's arrangement path.
    #[must_use]
    pub fn with_context(
        topo: Topology,
        arena: GfaArena,
        solid_a: SolidId,
        solid_b: SolidId,
        context: &OperationContext,
    ) -> Self {
        Self {
            defer_cap_selection: false,
            topo,
            arena,
            solid_a,
            solid_b,
            tol: context.tolerance,
            context: context.clone(),
            sub_faces: Vec::new(),
            edge_lineage: split_types::EdgeLineageLog::default(),
            face_ranks: DetHashMap::default(),
            sd_pairs: Vec::new(),
            sd_within_rank_dups: Vec::new(),
        }
    }

    /// Run the Builder pipeline: fill images, split faces, classify.
    ///
    /// # Errors
    ///
    /// Returns [`AlgoError`] if topology lookups or classification fails.
    pub fn perform(&mut self) -> Result<(), AlgoError> {
        let _phase = crate::perf::phase(crate::perf::PhaseKind::Build);
        self.build_face_ranks()?;
        self.fill_images()?;
        self.classify_sub_faces(None)?;
        if let Ok(v) = std::env::var("BK_CLS3")
            && let Ok(want) = v.parse::<usize>()
        {
            for (i, sf) in self.sub_faces.iter().enumerate() {
                if sf.source_face.index() == want {
                    log::debug!(
                        "CLS3 idx={i} face={:?} src={:?} rank={:?} class={:?} pt={:?}",
                        sf.face_id,
                        sf.source_face,
                        sf.rank,
                        sf.classification,
                        sf.interior_point
                    );
                }
            }
        }
        Ok(())
    }

    /// Build the common GFA arrangement for a solid (rank A) cut by a sheet
    /// carried through the rank-B traversal adapter.
    ///
    /// Unlike a boolean, an open sheet has no volumetric inside. Target
    /// sub-faces therefore remain unclassified here; only sheet pieces are
    /// classified against the real solid so assembly can retain the patches
    /// that lie inside it.
    pub(crate) fn perform_sheet_arrangement(&mut self) -> Result<(), AlgoError> {
        self.build_face_ranks()?;
        self.fill_images()?;

        let target_geoms = classifier::RayCastGeoms::new(&self.topo, self.solid_a).ok();
        for sf in &mut self.sub_faces {
            if sf.rank != Rank::B {
                continue;
            }
            let point = match sf.interior_point {
                Some(point) => point,
                None => sample_face_interior(&self.topo, sf.face_id, self.tol)?,
            };
            sf.classification = classifier::classify_point_cached_with_tolerance(
                &self.topo,
                self.solid_a,
                target_geoms.as_ref(),
                point,
                self.tol,
            )?;
        }
        Ok(())
    }

    /// Materialize the rank-B side of a sheet-by-solid arrangement as a
    /// first-class open shell. The sheet pieces are selected directly from
    /// their classification against the real rank-A solid; no boolean truth
    /// table or volumetric interpretation of the sheet is involved.
    pub(crate) fn build_sheet_trim(
        mut self,
        keep_inside: bool,
    ) -> Result<(Topology, ShellId), AlgoError> {
        if !self.sd_pairs.is_empty() {
            return Err(AlgoError::UnsupportedSheetTrim {
                reason: "coincident sheet/solid patches have no qualified keep-side rule".into(),
            });
        }
        let wanted = if keep_inside {
            FaceClass::Inside
        } else {
            FaceClass::Outside
        };
        let faces: Vec<FaceId> = self
            .sub_faces
            .iter()
            .filter(|sf| sf.rank == Rank::B && sf.classification == wanted)
            .map(|sf| sf.face_id)
            .collect();
        if faces.is_empty() {
            return Err(AlgoError::UnsupportedSheetTrim {
                reason: format!(
                    "keep-{} selection produced no sheet faces",
                    if keep_inside { "inside" } else { "outside" }
                ),
            });
        }
        if self.sub_faces.iter().any(|sf| {
            sf.rank == Rank::B
                && matches!(
                    sf.classification,
                    FaceClass::On | FaceClass::CoplanarSame | FaceClass::CoplanarOpposite
                )
        }) {
            return Err(AlgoError::UnsupportedSheetTrim {
                reason: "coincident sheet/solid patches have no qualified keep-side rule".into(),
            });
        }

        let shell = self.topo.add_shell(Shell::new(faces)?);
        self.topo
            .set_shell_body_class(shell, remus_topology::BodyClass::Sheet)?;
        Ok((self.topo, shell))
    }

    /// Build the common arrangement for two sheet face sets.
    ///
    /// Neither rank is classified as a volume. The caller supplies the
    /// oriented side-selection rule when materializing the two results.
    pub(crate) fn perform_sheet_sheet_arrangement(&mut self) -> Result<(), AlgoError> {
        self.build_face_ranks()?;
        self.fill_images()
    }

    /// Build the split arrangement for imprinting rank B onto rank A.
    ///
    /// Imprint has no volumetric selection step: every rank-A patch survives.
    pub(crate) fn perform_imprint_arrangement(&mut self) -> Result<(), AlgoError> {
        self.build_face_ranks()?;
        self.fill_images()
    }

    /// Assemble every rank-A patch as a new solid and retain exact face and
    /// edge construction lineage for journaling.
    pub(crate) fn build_imprint_result_with_origins(
        mut self,
    ) -> Result<
        (
            Topology,
            SolidId,
            FaceProvenance,
            split_types::EdgeLineageLog,
        ),
        AlgoError,
    > {
        if !self.sd_pairs.is_empty() || !self.sd_within_rank_dups.is_empty() {
            return Err(AlgoError::UnsupportedImprint {
                reason: "same-domain face overlap is outside the qualified imprint subset".into(),
            });
        }

        let mut pieces_by_source: DetHashMap<FaceId, usize> = DetHashMap::default();
        let selected: Vec<bop::SelectedFace> = self
            .sub_faces
            .iter()
            .filter(|sub_face| sub_face.rank == Rank::A)
            .map(|sub_face| {
                *pieces_by_source.entry(sub_face.source_face).or_default() += 1;
                bop::SelectedFace {
                    face_id: sub_face.face_id,
                    source_face: sub_face.source_face,
                    reversed: false,
                }
            })
            .collect();
        if !pieces_by_source.values().any(|&count| count > 1) {
            return Err(AlgoError::UnsupportedImprint {
                reason: "the tool did not divide any target face".into(),
            });
        }

        let (solid, origins) = assemble::assemble_solid_with_origins(
            &mut self.topo,
            &selected,
            &[],
            &mut self.edge_lineage,
        )?;
        Ok((self.topo, solid, origins, self.edge_lineage))
    }

    /// Select both sides of a transversal, single-plane sheet arrangement.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn build_planar_sheet_sheet_trim(
        mut self,
        normal_a: Vec3,
        d_a: f64,
        normal_b: Vec3,
        d_b: f64,
        keep_a_positive: bool,
        keep_b_positive: bool,
    ) -> Result<(Topology, ShellId, ShellId), AlgoError> {
        if !self.sd_pairs.is_empty() {
            return Err(AlgoError::UnsupportedSheetTrim {
                reason: "coincident sheet patches have no qualified side-selection rule".into(),
            });
        }
        let count_a = self
            .sub_faces
            .iter()
            .filter(|sub_face| sub_face.rank == Rank::A)
            .count();
        let count_b = self
            .sub_faces
            .iter()
            .filter(|sub_face| sub_face.rank == Rank::B)
            .count();
        if count_a < 2 || count_b < 2 {
            return Err(AlgoError::UnsupportedSheetTrim {
                reason: format!(
                    "qualified mutual trim requires both sheets to split; got {count_a} and {count_b} patches"
                ),
            });
        }

        let mut faces_a = Vec::new();
        let mut faces_b = Vec::new();
        for sub_face in &self.sub_faces {
            let point = match sub_face.interior_point {
                Some(point) => point,
                None => sample_face_interior(&self.topo, sub_face.face_id, self.tol)?,
            };
            let (normal, d, keep_positive, selected) = match sub_face.rank {
                Rank::A => (normal_b, d_b, keep_a_positive, &mut faces_a),
                Rank::B => (normal_a, d_a, keep_b_positive, &mut faces_b),
            };
            let signed = normal.dot(Vec3::new(point.x(), point.y(), point.z())) - d;
            if signed.abs() <= self.tol.linear {
                return Err(AlgoError::UnsupportedSheetTrim {
                    reason: "sheet patch side is ambiguous within tolerance".into(),
                });
            }
            if (keep_positive && signed > 0.0) || (!keep_positive && signed < 0.0) {
                selected.push(sub_face.face_id);
            }
        }
        if faces_a.is_empty() || faces_b.is_empty() {
            return Err(AlgoError::UnsupportedSheetTrim {
                reason: format!(
                    "mutual side selection produced {} and {} faces",
                    faces_a.len(),
                    faces_b.len()
                ),
            });
        }

        let sheet_a = self.topo.add_shell(Shell::new(faces_a)?);
        self.topo
            .set_shell_body_class(sheet_a, remus_topology::BodyClass::Sheet)?;
        let sheet_b = self.topo.add_shell(Shell::new(faces_b)?);
        self.topo
            .set_shell_body_class(sheet_b, remus_topology::BodyClass::Sheet)?;
        Ok((self.topo, sheet_a, sheet_b))
    }

    /// Select rank A on one oriented side of a planar rank-B tool sheet.
    pub(crate) fn build_planar_sheet_by_sheet_trim(
        mut self,
        normal_b: Vec3,
        d_b: f64,
        keep_a_positive: bool,
    ) -> Result<(Topology, ShellId), AlgoError> {
        if !self.sd_pairs.is_empty() {
            return Err(AlgoError::UnsupportedSheetTrim {
                reason: "coincident sheet patches have no qualified side-selection rule".into(),
            });
        }
        let count_a = self
            .sub_faces
            .iter()
            .filter(|sub_face| sub_face.rank == Rank::A)
            .count();
        if count_a < 2 {
            return Err(AlgoError::UnsupportedSheetTrim {
                reason: format!(
                    "qualified sheet-by-sheet trim requires the target to split; got {count_a} patch"
                ),
            });
        }

        let mut faces = Vec::new();
        for sub_face in self
            .sub_faces
            .iter()
            .filter(|sub_face| sub_face.rank == Rank::A)
        {
            let point = match sub_face.interior_point {
                Some(point) => point,
                None => sample_face_interior(&self.topo, sub_face.face_id, self.tol)?,
            };
            let signed = normal_b.dot(Vec3::new(point.x(), point.y(), point.z())) - d_b;
            if signed.abs() <= self.tol.linear {
                return Err(AlgoError::UnsupportedSheetTrim {
                    reason: "sheet patch side is ambiguous within tolerance".into(),
                });
            }
            if (keep_a_positive && signed > 0.0) || (!keep_a_positive && signed < 0.0) {
                faces.push(sub_face.face_id);
            }
        }
        if faces.is_empty() {
            return Err(AlgoError::UnsupportedSheetTrim {
                reason: "sheet-by-sheet side selection produced no target faces".into(),
            });
        }

        let sheet = self.topo.add_shell(Shell::new(faces)?);
        self.topo
            .set_shell_body_class(sheet, remus_topology::BodyClass::Sheet)?;
        Ok((self.topo, sheet))
    }

    /// Assemble both cells of the currently qualified cylindrical-sheet
    /// arrangement. Rank-B faces are used only as separators; they are never
    /// selected as ordinary boolean result faces.
    pub(crate) fn build_cylindrical_sheet_regions(
        mut self,
        cylinder: &CylindricalSurface,
    ) -> Result<(Topology, Vec<SolidId>), AlgoError> {
        let separator: Vec<SubFace> = self
            .sub_faces
            .iter()
            .filter(|sf| sf.rank == Rank::B && sf.classification == FaceClass::Inside)
            .cloned()
            .collect();
        if separator.is_empty() {
            return Err(AlgoError::UnsupportedSheetSplit {
                reason: "sheet does not contribute a face patch inside the solid".into(),
            });
        }

        let mut negative = Vec::new();
        let mut positive = Vec::new();
        for sf in self.sub_faces.iter().filter(|sf| sf.rank == Rank::A) {
            let point = match sf.interior_point {
                Some(point) => point,
                None => sample_face_interior(&self.topo, sf.face_id, self.tol)?,
            };
            let delta = point - cylinder.origin();
            let radial = delta - cylinder.axis() * cylinder.axis().dot(delta);
            let signed = radial.length() - cylinder.radius();
            if signed.abs() <= self.tol.linear {
                return Err(AlgoError::UnsupportedSheetSplit {
                    reason: format!(
                        "target sub-face {:?} has no stable side-of-sheet classification",
                        sf.face_id
                    ),
                });
            }
            if signed.is_sign_negative() {
                negative.push(sf.clone());
            } else {
                positive.push(sf.clone());
            }
        }
        if negative.is_empty() || positive.is_empty() {
            return Err(AlgoError::UnsupportedSheetSplit {
                reason: "sheet does not separate the solid into two non-empty cells".into(),
            });
        }

        let mut regions = Vec::with_capacity(2);
        for (target, positive_side) in [(negative, false), (positive, true)] {
            let mut selected: Vec<bop::SelectedFace> = target
                .into_iter()
                .map(|sf| bop::SelectedFace {
                    face_id: sf.face_id,
                    source_face: sf.source_face,
                    reversed: false,
                })
                .collect();
            for sf in &separator {
                let stored_reversed = self.topo.face(sf.face_id)?.is_reversed();
                selected.push(bop::SelectedFace {
                    face_id: sf.face_id,
                    source_face: sf.source_face,
                    // The cylinder carrier normal points from the negative
                    // radial side to the positive side. It is outward for the
                    // inner cell and inward for the outer cell.
                    reversed: if positive_side {
                        !stored_reversed
                    } else {
                        stored_reversed
                    },
                });
            }
            regions.push(assemble::assemble_solid(
                &mut self.topo,
                &selected,
                &[],
                &mut self.edge_lineage,
            )?);
        }

        Ok((self.topo, regions))
    }

    /// Select faces for the given boolean operation and assemble them
    /// into a solid.
    ///
    /// Consumes the Builder, returning the (potentially modified) topology
    /// and the result solid ID.
    ///
    /// # Errors
    ///
    /// Returns [`AlgoError`] if face selection produces no faces or
    /// assembly fails.
    pub fn build_result(self, op: BooleanOp) -> Result<(Topology, SolidId), AlgoError> {
        self.build_candidate(op, false)
    }

    pub(crate) fn build_candidate(
        mut self,
        op: BooleanOp,
        heal: bool,
    ) -> Result<(Topology, SolidId), AlgoError> {
        let _phase = crate::perf::phase(crate::perf::PhaseKind::Assemble);
        let selected = bop::select_faces(
            &self.sub_faces,
            op,
            &self.sd_pairs,
            &self.sd_within_rank_dups,
        );
        if op == BooleanOp::Fuse {
            orient_selected_fuse_analytic_holes(&mut self.topo, &self.sub_faces, &selected);
        }
        builder_solid::orient_revolved_face_wires(&mut self.topo, &selected)?;
        log_subfaces_in_box(&self.topo, &self.sub_faces, &selected)?;
        log_source_face_partition(&self.topo, &self.sub_faces, &selected);
        let cap_planes = self.partial_overlap_cap_planes(&selected);
        let solid_id = assemble::assemble_solid(
            &mut self.topo,
            &selected,
            &cap_planes,
            &mut self.edge_lineage,
        )?;
        if !self.defer_cap_selection {
            sphere_cap::verify_assembly(
                &self.topo,
                self.solid_a,
                self.solid_b,
                &[solid_id],
                op,
                self.tol,
            )?;
        }
        if !heal {
            let chord = sphere_cap::chord(&self.topo, self.solid_a, self.solid_b, self.tol);
            sphere_cap::verify(&self.topo, &[solid_id], chord, self.tol)?;
        }
        Ok((self.topo, solid_id))
    }

    /// Select and prepare the faces of a store-local boolean's patch.
    ///
    /// For a cut or fuse the patch is open (the blank's untouched faces
    /// close it): [`Builder::build_result`] runs up to assembly's cleanup
    /// passes, without forming shells. An intersect's patch is the whole
    /// result, so it runs full assembly, which also drops selected faces
    /// that close no shell, and returns the one shell's faces. Returns the
    /// store topology, the prepared faces and, parallel to them, the store
    /// input face each derives from (`None` for a cap).
    ///
    /// # Errors
    ///
    /// Returns [`AlgoError`] if orientation, a cleanup pass or assembly
    /// fails, no face survives, or an intersect assembles to anything but
    /// one solid with one shell.
    pub(crate) fn build_patch(mut self, op: BooleanOp) -> Result<PatchFaces, AlgoError> {
        let _phase = crate::perf::phase(crate::perf::PhaseKind::Assemble);
        let selected = bop::select_faces(
            &self.sub_faces,
            op,
            &self.sd_pairs,
            &self.sd_within_rank_dups,
        );
        if op == BooleanOp::Fuse {
            orient_selected_fuse_analytic_holes(&mut self.topo, &self.sub_faces, &selected);
        }
        builder_solid::orient_revolved_face_wires(&mut self.topo, &selected)?;
        let cap_planes = self.partial_overlap_cap_planes(&selected);
        if op == BooleanOp::Intersect {
            let (solids, origins) = builder_solid::build_solids_with_origins(
                &mut self.topo,
                &selected,
                &cap_planes,
                &mut self.edge_lineage,
            )?;
            let [solid] = solids[..] else {
                return Err(AlgoError::AssemblyFailed(format!(
                    "store-local intersect assembled {} solids",
                    solids.len()
                )));
            };
            let solid = self.topo.solid(solid)?;
            if !solid.inner_shells().is_empty() {
                return Err(AlgoError::AssemblyFailed(
                    "store-local intersect assembled a cavity".into(),
                ));
            }
            let faces = self.topo.shell(solid.outer_shell())?.faces().to_vec();
            let origin: DetHashMap<FaceId, Option<FaceId>> = origins.into_iter().collect();
            let sources = faces
                .iter()
                .map(|face| origin.get(face).copied().flatten())
                .collect();
            return Ok((self.topo, faces, sources));
        }
        let (faces, sources) = builder_solid::clean_selected_faces(
            &mut self.topo,
            &selected,
            &cap_planes,
            &mut self.edge_lineage,
        )?;
        Ok((self.topo, faces, sources))
    }

    /// Like [`Builder::build_result`], but also returns the provenance of each
    /// result face: `(result face, Some(input source face) | None)`. The source
    /// face IDs are in this builder's (store-local) topology — callers crossing
    /// the GFA shape-store boundary must translate them to caller IDs.
    pub fn build_result_with_origins(
        mut self,
        op: BooleanOp,
    ) -> Result<
        (
            Topology,
            SolidId,
            FaceProvenance,
            split_types::EdgeLineageLog,
        ),
        AlgoError,
    > {
        let selected = bop::select_faces(
            &self.sub_faces,
            op,
            &self.sd_pairs,
            &self.sd_within_rank_dups,
        );
        if op == BooleanOp::Fuse {
            orient_selected_fuse_analytic_holes(&mut self.topo, &self.sub_faces, &selected);
        }
        builder_solid::orient_revolved_face_wires(&mut self.topo, &selected)?;
        log_subfaces_in_box(&self.topo, &self.sub_faces, &selected)?;
        log_source_face_partition(&self.topo, &self.sub_faces, &selected);
        let cap_planes = self.partial_overlap_cap_planes(&selected);
        let chord = sphere_cap::chord(&self.topo, self.solid_a, self.solid_b, self.tol);
        let (solid_id, origins) = assemble::assemble_solid_with_origins(
            &mut self.topo,
            &selected,
            &cap_planes,
            &mut self.edge_lineage,
        )?;
        if !self.defer_cap_selection {
            sphere_cap::verify_assembly(
                &self.topo,
                self.solid_a,
                self.solid_b,
                &[solid_id],
                op,
                self.tol,
            )?;
        }
        sphere_cap::verify(&self.topo, &[solid_id], chord, self.tol)?;
        Ok((self.topo, solid_id, origins, self.edge_lineage))
    }

    /// Select faces for a boolean and keep each disconnected growth region as
    /// a separate solid, with provenance total over all returned regions.
    ///
    /// # Errors
    ///
    /// Returns [`AlgoError`] if selection, assembly, or deterministic cavity
    /// assignment fails.
    pub fn build_result_regions_with_origins(
        mut self,
        op: BooleanOp,
    ) -> Result<
        (
            Topology,
            Vec<SolidId>,
            FaceProvenance,
            split_types::EdgeLineageLog,
        ),
        AlgoError,
    > {
        let selected = bop::select_faces(
            &self.sub_faces,
            op,
            &self.sd_pairs,
            &self.sd_within_rank_dups,
        );
        if op == BooleanOp::Fuse {
            orient_selected_fuse_analytic_holes(&mut self.topo, &self.sub_faces, &selected);
        }
        builder_solid::orient_revolved_face_wires(&mut self.topo, &selected)?;
        log_subfaces_in_box(&self.topo, &self.sub_faces, &selected)?;
        log_source_face_partition(&self.topo, &self.sub_faces, &selected);
        let cap_planes = self.partial_overlap_cap_planes(&selected);
        let chord = sphere_cap::chord(&self.topo, self.solid_a, self.solid_b, self.tol);
        let (solids, origins) = assemble::assemble_solids_with_origins(
            &mut self.topo,
            &selected,
            &cap_planes,
            &mut self.edge_lineage,
        )?;
        if !self.defer_cap_selection {
            sphere_cap::verify_assembly(
                &self.topo,
                self.solid_a,
                self.solid_b,
                &solids,
                op,
                self.tol,
            )?;
        }
        sphere_cap::verify(&self.topo, &solids, chord, self.tol)?;
        Ok((self.topo, solids, origins, self.edge_lineage))
    }

    /// Candidate cap planes for partial coplanar same-domain overlaps.
    ///
    /// For each planar `geometric_overlap` SD pair whose two faces were BOTH
    /// discarded by `select_faces` (the partial-overlap signature: their
    /// coincident contact is interior, but the larger face's overhang remainder
    /// is exterior and left as free edges), record the larger face's plane so
    /// the assembler can synthesise the missing remainder cap. Coextensive pairs
    /// (one face kept) and non-planar pairs are excluded.
    fn partial_overlap_cap_planes(
        &self,
        selected: &[bop::SelectedFace],
    ) -> Vec<assemble::CapPlane> {
        use remus_topology::face::FaceSurface;
        let kept: DetHashSet<FaceId> = selected.iter().map(|s| s.face_id).collect();
        let mut planes = Vec::new();
        for pair in &self.sd_pairs {
            if !pair.geometric_overlap {
                continue;
            }
            let fa = self.sub_faces[pair.idx_a].face_id;
            let fb = self.sub_faces[pair.idx_b].face_id;
            // Only when both faces were discarded — a kept face already covers
            // the plane and capping would double it.
            if kept.contains(&fa) || kept.contains(&fb) {
                continue;
            }
            let larger = self.sub_faces[pair.representative].face_id;
            let Ok(face) = self.topo.face(larger) else {
                continue;
            };
            let FaceSurface::Plane { normal, d } = *face.surface() else {
                continue;
            };
            let Some(out_normal) = face.effective_plane_normal() else {
                continue;
            };
            planes.push(assemble::CapPlane {
                normal,
                d,
                out_normal,
            });
        }
        planes
    }

    /// Get the sub-faces, SD pairs, and topology for testing.
    #[cfg(test)]
    pub(crate) fn debug_info(&self) -> (&[SubFace], &[same_domain::SameDomainPair], &Topology) {
        (&self.sub_faces, &self.sd_pairs, &self.topo)
    }

    /// Build the face-to-rank mapping from both solids.
    fn build_face_ranks(&mut self) -> Result<(), AlgoError> {
        let faces_a = remus_topology::explorer::solid_faces(&self.topo, self.solid_a)?;
        for fid in faces_a {
            self.face_ranks.insert(fid, Rank::A);
        }

        let faces_b = remus_topology::explorer::solid_faces(&self.topo, self.solid_b)?;
        for fid in faces_b {
            self.face_ranks.insert(fid, Rank::B);
        }

        Ok(())
    }

    /// Phase 1: map edges to split images and build sub-faces.
    fn fill_images(&mut self) -> Result<(), AlgoError> {
        let edge_images = fill_images::fill_edge_images(&self.arena);
        log::debug!(
            "Builder: {} original edges mapped to split images",
            edge_images.len()
        );

        self.sub_faces = fill_images_faces::fill_images_faces(
            &mut self.topo,
            &self.arena,
            &edge_images,
            &self.face_ranks,
            self.tol,
            &self.context,
            &mut self.edge_lineage,
        )?;
        log::debug!("Builder: {} sub-faces created", self.sub_faces.len());

        // Step 3: same-domain detection (records pairs, does NOT set FaceClass)
        let face_shells = self.build_face_shell_map();
        let sd_result = same_domain::detect_same_domain_with_shells(
            &self.topo,
            &self.arena,
            &self.sub_faces,
            &self.face_ranks,
            self.tol,
            Some(&face_shells),
        );
        self.sd_pairs = sd_result.pairs;
        self.sd_within_rank_dups = sd_result.within_rank_dups;

        // Note: SD representative replacement (replacing B's face_id with
        // A's face_id) was attempted but produces degenerate 2-edge faces
        // because both sub-face entries then point to the same face entity,
        // and the BOP selector can't distinguish them. The correct approach
        // is to let BOP keep A's face and discard B's (which it already does),
        // then fix edge sharing at the BuilderSolid level via
        // merge_duplicate_edges.
        Ok(())
    }

    /// Map each input face to an ordinal unique per shell across both operand
    /// solids, so SD emission can tell a cross-shell structural coincidence
    /// (an internal void's face coplanar with an outer face) from within-shell
    /// boolean residue. A lookup failure just leaves faces unmapped, which
    /// keeps the historic dedup for them.
    fn build_face_shell_map(&self) -> DetHashMap<FaceId, usize> {
        let mut map = DetHashMap::default();
        let mut ordinal = 0usize;
        for sid in [self.solid_a, self.solid_b] {
            let Ok(solid) = self.topo.solid(sid) else {
                continue;
            };
            let shells =
                std::iter::once(solid.outer_shell()).chain(solid.inner_shells().iter().copied());
            for shell_id in shells {
                let Ok(shell) = self.topo.shell(shell_id) else {
                    continue;
                };
                for &fid in shell.faces() {
                    map.insert(fid, ordinal);
                }
                ordinal += 1;
            }
        }
        map
    }

    /// Phase 2: classify each sub-face as inside/outside the opposing solid.
    #[allow(clippy::too_many_lines)]
    /// [`Builder::perform`] for a store-local boolean whose rank A is a patch
    /// of the blank: rank-B sub-faces are classified against `full_a`, the
    /// whole blank in the caller's topology, by the same three tests the
    /// whole-operand path runs against its store copy.
    ///
    /// # Errors
    ///
    /// Returns [`AlgoError`] if topology lookups or classification fails.
    pub(crate) fn perform_against_full_a(
        &mut self,
        full_a: (&Topology, SolidId),
    ) -> Result<(), AlgoError> {
        let _phase = crate::perf::phase(crate::perf::PhaseKind::Build);
        self.build_face_ranks()?;
        self.fill_images()?;
        self.classify_sub_faces(Some(full_a))
    }

    /// Classify every sub-face against the opposing solid. Rank-B sub-faces
    /// read `full_a` instead of the store's rank-A solid when it is given.
    fn classify_sub_faces(
        &mut self,
        full_a: Option<(&Topology, SolidId)>,
    ) -> Result<(), AlgoError> {
        // SD faces are excluded from non-SD BOP selection, so their
        // classification doesn't affect the result. But the ray-cast
        // classifier is non-deterministic at coplanar boundaries,
        // which can produce non-manifold results for near-tangent
        // geometries. Mark SD faces deterministically to skip ray-cast.
        //
        // Skip SD index construction entirely when no SD pairs exist
        // (common case for non-overlapping solids).
        // Only the cross-rank SD pair indices and the within-rank duplicates
        // (NOT their representatives) should bypass ray-cast classification.
        // The representative still needs normal IN/OUT classification because
        // `select_faces` routes it through the standard truth table — adding
        // it to `sd_indices` would force it to "On" with no matching pair
        // record, so `apply_sd_selection` would never pick it up and the
        // face would silently drop out.
        let sd_indices: DetHashSet<usize> =
            if self.sd_pairs.is_empty() && self.sd_within_rank_dups.is_empty() {
                DetHashSet::default()
            } else {
                let cross = self.sd_pairs.iter().flat_map(|p| [p.idx_a, p.idx_b]);
                let within = self.sd_within_rank_dups.iter().map(|d| d.duplicate);
                cross.chain(within).collect()
            };

        // Collect ray-cast geometry for each argument solid ONCE. Each sub-face
        // is classified against the opposing solid; rebuilding the opposing
        // solid's face geometry per sub-face was O(faces) × O(sub-faces). A
        // collection failure leaves `None`, which falls back to the per-call
        // path (identical behaviour, just not memoised).
        let geoms_a = match full_a {
            Some((topo, solid)) => classifier::RayCastGeoms::new(topo, solid).ok(),
            None => classifier::RayCastGeoms::new(&self.topo, self.solid_a).ok(),
        };
        let geoms_b = classifier::RayCastGeoms::new(&self.topo, self.solid_b).ok();

        for (idx, sf) in self.sub_faces.iter_mut().enumerate() {
            if !sd_indices.is_empty() && sd_indices.contains(&idx) {
                // Same-domain faces are coincident by construction; the
                // ray-cast classifier is unstable at a coplanar boundary
                // (the interior sample sits on the opposing solid's face).
                // Force them "On" so `apply_sd_selection` keeps exactly one
                // representative per cross-rank pair. This includes disc
                // sub-faces (single closed-curve loops): when a disc is part
                // of an SD pair it is a flush, coincident cap on the result's
                // exterior — ray-casting it offsets the sample into the
                // opposing solid and wrongly drops the pair, leaving a hole in
                // the coincident face (e.g. a cylinder resting flush on a box
                // floor). Within-rank duplicates are dropped by `select_faces`
                // regardless of classification, so "On" is safe for them too.
                sf.classification = FaceClass::On;
                continue;
            }

            let (opposing_topo, opposing_solid) = match (sf.rank, full_a) {
                (Rank::A, _) => (&self.topo, self.solid_b),
                (Rank::B, Some((topo, solid))) => (topo, solid),
                (Rank::B, None) => (&self.topo, self.solid_a),
            };
            let opposing_geoms = match sf.rank {
                Rank::A => geoms_b.as_ref(),
                Rank::B => geoms_a.as_ref(),
            };

            let sample = if let Some(pt) = sf.interior_point {
                Ok(pt)
            } else if face_splitter::face_has_curved_lens_holes(&self.topo, sf.face_id) {
                // A curved-lens-hole wall (cylinder/cone with closed
                // Circle/Ellipse/NURBS holes) whose contained-interior search
                // failed: every generic interior sample risks landing inside the
                // removed lens, which would misclassify and drop the wall. Abort
                // the analytic split so the boolean falls back to mesh (correct)
                // rather than build a wrong B-rep.
                return Err(AlgoError::ClassificationFailed(format!(
                    "no contained interior for curved-lens wall {:?}; aborting analytic split",
                    sf.face_id
                )));
            } else {
                sample_face_interior(&self.topo, sf.face_id, self.tol)
            };

            match sample {
                Ok(point) => {
                    let point = sample_full_cylinder_away_from_plane_contacts(
                        &self.topo,
                        opposing_topo,
                        sf.face_id,
                        opposing_solid,
                        point,
                        self.tol,
                    )?
                    .unwrap_or(point);
                    let complete_torus = CompleteTorusAgainstPlanes::new(
                        &self.topo,
                        opposing_topo,
                        sf.face_id,
                        opposing_solid,
                    )?;
                    let point = complete_torus
                        .as_ref()
                        .and_then(|torus| torus.away_from_contacts(point, self.tol))
                        .unwrap_or(point);
                    // Coincident-coplanar fast path: a planar sub-face lying in
                    // a plane coincident with an opposing-solid face cannot be
                    // classified by ray-cast — its interior point sits on the
                    // opposing plane and cardinal rays graze the coincident cap
                    // (voting wrongly Inside). Classify by 2D containment in the
                    // opposing face's region instead.
                    let coincident = if let remus_topology::face::FaceSurface::Plane { normal, d } =
                        self.topo.face(sf.face_id)?.surface()
                    {
                        classifier::classify_coincident_coplanar(
                            &self.topo,
                            opposing_topo,
                            opposing_solid,
                            opposing_geoms,
                            sf.face_id,
                            *normal,
                            *d,
                            Some(point),
                            self.tol,
                        )?
                    } else {
                        None
                    };
                    sf.classification = match coincident {
                        Some(class) => class,
                        None => classifier::classify_point_cached_with_tolerance(
                            opposing_topo,
                            opposing_solid,
                            opposing_geoms,
                            planar_probe_on_its_plane(
                                &self.topo,
                                opposing_topo,
                                opposing_solid,
                                sf.face_id,
                                point,
                                self.tol,
                            )?,
                            self.tol,
                        )?,
                    };
                    // The whole torus takes one class only if it lies on one
                    // side of the opposing boundary. A probe on the other
                    // side means the boundary crosses it along a section no
                    // phase found: refuse rather than keep or drop it whole.
                    if let Some(torus) = &complete_torus
                        && matches!(sf.classification, FaceClass::Inside | FaceClass::Outside)
                    {
                        for probe in torus.support_probes(self.tol) {
                            let class = classifier::classify_point_cached_with_tolerance(
                                opposing_topo,
                                opposing_solid,
                                opposing_geoms,
                                probe,
                                self.tol,
                            )?;
                            if matches!(class, FaceClass::Inside | FaceClass::Outside)
                                && class != sf.classification
                            {
                                return Err(AlgoError::ClassificationFailed(format!(
                                    "complete torus face {:?} has points on both sides of the \
                                     opposing boundary but no section split it",
                                    sf.face_id
                                )));
                            }
                        }
                    }
                    log::trace!(
                        "classify_sub_faces: idx={idx} face={:?} rank={:?} pt={point:?} class={:?}",
                        sf.face_id,
                        sf.rank,
                        sf.classification
                    );
                    if std::env::var("BK_CLS2").is_ok()
                        && let Ok(face) = self.topo.face(sf.face_id)
                    {
                        let mut wires = vec![face.outer_wire()];
                        wires.extend(face.inner_wires().iter().copied());
                        let mut touches = false;
                        'w: for wid in wires {
                            let Ok(w) = self.topo.wire(wid) else { continue };
                            for oe in w.edges() {
                                let Ok(e) = self.topo.edge(oe.edge()) else {
                                    continue;
                                };
                                for vid in [e.start(), e.end()] {
                                    if let Ok(v) = self.topo.vertex(vid) {
                                        let q = v.point();
                                        if (37.9..38.11).contains(&q.x())
                                            && (-41.8..-40.0).contains(&q.y())
                                            && (31.4..34.9).contains(&q.z())
                                        {
                                            touches = true;
                                            break 'w;
                                        }
                                    }
                                }
                            }
                        }
                        if touches {
                            log::debug!(
                                "CLS2 face={:?} {} rank={:?} src={:?} pt=({:.3},{:.3},{:.3}) class={:?}",
                                sf.face_id,
                                self.topo.face(sf.face_id)?.surface().type_tag(),
                                sf.rank,
                                sf.source_face,
                                point.x(),
                                point.y(),
                                point.z(),
                                sf.classification
                            );
                        }
                    }
                    if std::env::var("BK_CLS").is_ok()
                        && (37.9..38.11).contains(&point.x())
                        && (-41.8..-40.0).contains(&point.y())
                        && (31.4..34.9).contains(&point.z())
                    {
                        let tag = self.topo.face(sf.face_id)?.surface().type_tag();
                        log::debug!(
                            "CLS face={:?} {tag} rank={:?} src={:?} pt=({:.3},{:.3},{:.3}) class={:?}",
                            sf.face_id,
                            sf.rank,
                            sf.source_face,
                            point.x(),
                            point.y(),
                            point.z(),
                            sf.classification
                        );
                    }
                }
                Err(e) => {
                    return Err(AlgoError::ClassificationFailed(format!(
                        "could not sample interior of face {:?}: {e}",
                        sf.face_id
                    )));
                }
            }
        }

        let unknown_count = self
            .sub_faces
            .iter()
            .filter(|sf| sf.classification == FaceClass::Unknown)
            .count();
        let total = self.sub_faces.len();
        log::debug!(
            "Builder: {}/{total} sub-faces classified",
            total - unknown_count
        );

        if unknown_count > 0 {
            return Err(AlgoError::ClassificationFailed(format!(
                "{unknown_count} sub-faces could not be classified"
            )));
        }

        Ok(())
    }
}

/// Build an N-way FUSE result from the shared arena of an N-way pave filler.
///
/// Reuses the two-solid Builder machinery, generalized to N sources:
///
/// - **Splitting** — sections are stored face-relative (`pcurve_a == pcurve_b`),
///   so the face splitter is rank-invariant; every face is split with a
///   constant `Rank::A`. A sub-face's *global* source is tracked separately via
///   `face_source` (original input face → source index).
/// - **Classification** — each sub-face is kept iff its interior sample is
///   OUTSIDE every OTHER source (the union boundary). One `RayCastGeoms` is
///   built per source and reused across all sub-faces of that source's rivals.
/// - **Assembly** — the kept faces feed the standard solid assembler.
///
/// This slice handles the interpenetrating case (no coincident faces). If a
/// sub-face classifies `On` against another source — the signature of a
/// coincident/flush contact that needs cross-source same-domain resolution —
/// the fuse bails with an error so the caller can fall back to the sequential
/// path. Coincident-face support is the next increment.
///
/// **Candidate pairs** — with `Some(pairs)` (the list given to
/// [`crate::pave_filler::run_pave_filler_n_with_pairs`]), a sub-face of
/// source `i` is classified only against the sources paired with `i`, in
/// ascending source order. Every omitted source is proven separated from
/// source `i` by conservative bounds, and the sample lies on a face of `i`,
/// so that source could only answer `Outside` — which the all-sources loop
/// skips anyway. The first decisive answer, and so the kept face set, is the
/// one the all-sources loop reaches. `None` classifies against every source.
///
/// # Errors
///
/// Returns [`AlgoError`] if a coincident contact is detected, a sub-face cannot
/// be sampled or classified, or assembly fails.
pub fn build_fuse_n(
    mut topo: Topology,
    arena: GfaArena,
    sources: &[SolidId],
    face_source: &DetHashMap<FaceId, usize>,
    candidate_pairs: Option<&[(usize, usize)]>,
    tol: Tolerance,
    context: &OperationContext,
) -> Result<(Topology, SolidId), AlgoError> {
    let _phase = crate::perf::phase(crate::perf::PhaseKind::BuildNway);
    let mut selection = select_fuse_n(
        &mut topo,
        &arena,
        sources,
        face_source,
        candidate_pairs,
        tol,
        context,
        UnknownClass::Outside,
    )?;
    let solid_id =
        assemble::assemble_solid(&mut topo, &selection.selected, &[], &mut selection.lineage)?;
    Ok((topo, solid_id))
}

/// How the N-way builder disposed of one source's sub-faces.
///
/// Every sub-face of a source lands in exactly one bucket, so the three
/// counts sum to the number of sub-faces the splitter made of that source.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct SourceFaceTally {
    /// Sub-faces selected into the union boundary.
    pub kept: usize,
    /// Sub-faces dropped because their interior sample classified strictly
    /// inside another source.
    pub inside: usize,
    /// Sub-faces dropped by coincident-face resolution: an interior interface
    /// between opposite-oriented coincident faces, or a same-oriented
    /// duplicate whose group is represented by another source's face.
    pub coincident: usize,
}

/// The N-way union kept as separate regions, with the records lineage export
/// needs. See [`build_fuse_n_regions`].
pub struct NwayFuseRegions {
    /// The store topology, now holding the regions.
    pub topo: Topology,
    /// One solid per disconnected growth region.
    pub regions: Vec<SolidId>,
    /// `(result face, input source face)` over every region, store-local.
    pub origins: FaceProvenance,
    /// Split and assembly edge records for chasing a result edge to its input.
    pub lineage: split_types::EdgeLineageLog,
    /// Per source, in `sources` order: what became of its sub-faces.
    pub tallies: Vec<SourceFaceTally>,
}

/// [`build_fuse_n`] for a caller that needs the result's lineage: the union is
/// returned as one solid per disconnected region with face provenance, the
/// edge lineage log and a per-source tally, and classification fails closed.
///
/// Where [`build_fuse_n`] counts a sample the classifier cannot place
/// (`Unknown`) as outside — its caller validates the single result and falls
/// back to the sequential fuse — this refuses it, as it refuses an unresolved
/// `On`: a kept or dropped face must be a decision, because the tally reports
/// a source with no kept face as lying within the others.
///
/// # Errors
///
/// Returns [`AlgoError::UnsupportedNaryFuse`] (cause
/// `ClassificationUnresolved`) for an `Unknown` or unresolved coincident
/// classification, and [`AlgoError`] if a sub-face cannot be sampled, or
/// splitting or assembly fails.
pub fn build_fuse_n_regions(
    mut topo: Topology,
    arena: GfaArena,
    sources: &[SolidId],
    face_source: &DetHashMap<FaceId, usize>,
    candidate_pairs: Option<&[(usize, usize)]>,
    tol: Tolerance,
    context: &OperationContext,
) -> Result<NwayFuseRegions, AlgoError> {
    let _phase = crate::perf::phase(crate::perf::PhaseKind::BuildNway);
    let mut selection = select_fuse_n(
        &mut topo,
        &arena,
        sources,
        face_source,
        candidate_pairs,
        tol,
        context,
        UnknownClass::Refuse,
    )?;
    let (regions, origins) = assemble::assemble_solids_with_origins(
        &mut topo,
        &selection.selected,
        &[],
        &mut selection.lineage,
    )?;
    Ok(NwayFuseRegions {
        topo,
        regions,
        origins,
        lineage: selection.lineage,
        tallies: selection.tallies,
    })
}

/// What an N-way classification does with a sample the classifier cannot
/// place, and with a coincidence the same-domain pass left unresolved.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum UnknownClass {
    /// `Unknown` counts as outside; an unresolved `On` is an assembly error
    /// for the caller's sequential fallback ([`build_fuse_n`]).
    Outside,
    /// Either is a classification failure ([`build_fuse_n_regions`]).
    Refuse,
}

/// The faces an N-way fuse keeps, before assembly.
struct NwaySelection {
    selected: Vec<bop::SelectedFace>,
    lineage: split_types::EdgeLineageLog,
    tallies: Vec<SourceFaceTally>,
}

/// Split every source face, resolve coincident faces and classify the rest:
/// the shared front half of [`build_fuse_n`] and [`build_fuse_n_regions`].
#[allow(clippy::too_many_lines, clippy::too_many_arguments)]
fn select_fuse_n(
    topo: &mut Topology,
    arena: &GfaArena,
    sources: &[SolidId],
    face_source: &DetHashMap<FaceId, usize>,
    candidate_pairs: Option<&[(usize, usize)]>,
    tol: Tolerance,
    context: &OperationContext,
    unknown: UnknownClass,
) -> Result<NwaySelection, AlgoError> {
    // Ascending rival sources of each source, when the caller pruned pairs.
    let rivals: Option<Vec<Vec<usize>>> = candidate_pairs.map(|pairs| {
        let mut rivals = vec![Vec::new(); sources.len()];
        for &(i, j) in pairs {
            if let (Some(_), Some(_)) = (rivals.get(i), rivals.get(j)) {
                rivals[i].push(j);
                rivals[j].push(i);
            }
        }
        for list in &mut rivals {
            list.compact_sort_unstable();
            list.dedup();
        }
        rivals
    });
    // Split every source face. Sections are face-relative, so a constant rank
    // is correct for all of them (see the doc comment).
    let edge_images = fill_images::fill_edge_images(arena);
    let all_a_ranks: DetHashMap<FaceId, Rank> = face_source.keys().map(|&f| (f, Rank::A)).collect();
    let mut nway_lineage = split_types::EdgeLineageLog::default();
    let sub_faces = fill_images_faces::fill_images_faces(
        topo,
        arena,
        &edge_images,
        &all_a_ranks,
        tol,
        context,
        &mut nway_lineage,
    )?;

    // The global source of each sub-face is its parent input face's source.
    let sub_source: Vec<usize> = sub_faces
        .iter()
        .map(|sf| {
            face_source.get(&sf.source_face).copied().ok_or_else(|| {
                AlgoError::AssemblyFailed(format!(
                    "sub-face parent {:?} has no source index",
                    sf.source_face
                ))
            })
        })
        .collect::<Result<_, _>>()?;

    // Resolve coincident faces across sources first: opposite-oriented groups
    // are interior interfaces (all dropped); same-oriented groups keep one
    // representative (still verified against sources outside the group). The
    // remaining sub-faces are classified by inside/outside as usual.
    let sd = same_domain::detect_same_domain_fuse_n(topo, arena, &sub_faces, &sub_source, tol)?;
    let keep_reprs: DetHashMap<usize, DetHashSet<usize>> = sd.keep_reprs.into_iter().collect();

    // One ray-cast geometry per source, reused across every rival sub-face.
    let geoms: Vec<Option<classifier::RayCastGeoms>> = sources
        .iter()
        .map(|&s| classifier::RayCastGeoms::new(topo, s).ok())
        .collect();

    // Keep a sub-face iff its interior sample is outside every source in
    // `others`. A coincident `On` against a non-coincident source means the
    // same-domain pass missed a coincidence — bail to the sequential fallback.
    let keep_if_outside = |topo: &Topology,
                           sample: Point3,
                           own: usize,
                           others: &dyn Fn(usize) -> bool|
     -> Result<bool, AlgoError> {
        let candidates: &mut dyn Iterator<Item = usize> = match &rivals {
            Some(rivals) => &mut rivals[own].iter().copied(),
            None => &mut (0..sources.len()),
        };
        for j in candidates {
            let other = sources[j];
            if j == own || !others(j) {
                continue;
            }
            match classifier::classify_point_cached_with_tolerance(
                topo,
                other,
                geoms[j].as_ref(),
                sample,
                tol,
            )? {
                FaceClass::Inside => return Ok(false),
                FaceClass::On | FaceClass::CoplanarSame | FaceClass::CoplanarOpposite => {
                    return Err(match unknown {
                        UnknownClass::Outside => AlgoError::AssemblyFailed(
                            "N-way fuse: unresolved coincident face; sequential fallback".into(),
                        ),
                        UnknownClass::Refuse => AlgoError::UnsupportedNaryFuse {
                            cause: crate::error::NaryFuseRefusal::ClassificationUnresolved,
                            reason: format!(
                                "a face of source {own} lies on source {j} outside any \
                                 resolved coincident group"
                            ),
                        },
                    });
                }
                FaceClass::Outside => {}
                FaceClass::Unknown => {
                    if unknown == UnknownClass::Refuse {
                        return Err(AlgoError::UnsupportedNaryFuse {
                            cause: crate::error::NaryFuseRefusal::ClassificationUnresolved,
                            reason: format!(
                                "a face of source {own} could not be classified against \
                                 source {j}"
                            ),
                        });
                    }
                }
            }
        }
        Ok(true)
    };

    let mut selected = Vec::new();
    let mut tallies = vec![SourceFaceTally::default(); sources.len()];
    for (idx, sf) in sub_faces.iter().enumerate() {
        let own = sub_source[idx];
        let sample = match sf.interior_point {
            Some(pt) => pt,
            None => sample_face_interior(topo, sf.face_id, tol)?,
        };

        let representative = keep_reprs.get(&idx);
        let grouped = sd.grouped.contains(&idx);
        let keep = if grouped {
            // A coincident face: kept only if it is this group's same-oriented
            // representative AND outside every source not in the group.
            match representative {
                Some(group_sources) => {
                    keep_if_outside(topo, sample, own, &|j| !group_sources.contains(&j))?
                }
                None => false,
            }
        } else {
            // A normal sub-face: kept iff outside every other source.
            keep_if_outside(topo, sample, own, &|_| true)?
        };

        if let Some(tally) = tallies.get_mut(own) {
            if keep {
                tally.kept += 1;
            } else if grouped && representative.is_none() {
                tally.coincident += 1;
            } else {
                tally.inside += 1;
            }
        }
        if keep {
            selected.push(bop::SelectedFace {
                face_id: sf.face_id,
                source_face: sf.source_face,
                reversed: false,
            });
        }
    }

    // As a pairwise fuse does: reversing every hole alike is right only where
    // the splitter wound them alike, and it can wind each of a frustum's
    // holes its own way.
    orient_selected_fuse_analytic_holes(topo, &sub_faces, &selected);
    builder_solid::orient_revolved_face_wires(topo, &selected)?;
    Ok(NwaySelection {
        selected,
        lineage: nway_lineage,
        tallies,
    })
}

// Restore the stored-CW hole convention on selected analytic fuse remainders.
///
/// The face splitter reverses internal loops into a generic hole orientation
/// before classification. That representation is required by cuts, but a
/// selected analytic fuse remainder needs the historical stored-CW winding at
/// assembly. Apply the correction only after selection so classification and
/// non-fuse operations remain unchanged.
fn orient_selected_fuse_analytic_holes(
    topo: &mut Topology,
    sub_faces: &[SubFace],
    selected: &[bop::SelectedFace],
) {
    let mut processed = DetHashSet::default();

    for selected_face in selected {
        if !processed.insert(selected_face.face_id) {
            continue;
        }
        let Some(sub_face) = sub_faces
            .iter()
            .find(|sub_face| sub_face.face_id == selected_face.face_id)
        else {
            continue;
        };
        if sub_face.face_id == sub_face.source_face {
            continue;
        }

        let Ok(face) = topo.face(selected_face.face_id) else {
            continue;
        };
        if face.is_reversed()
            || matches!(
                face.surface(),
                remus_topology::face::FaceSurface::Plane { .. }
            )
            || face.inner_wires().is_empty()
        {
            continue;
        }
        if builder_solid::torus_wire_wraps_tube(topo, face.outer_wire(), face.surface())
            && face
                .inner_wires()
                .iter()
                .all(|&wire| builder_solid::torus_wire_wraps_tube(topo, wire, face.surface()))
        {
            continue;
        }
        let inner_wires = face.inner_wires().to_vec();
        let outer_wire = face.outer_wire();
        let surface = face.surface().clone();
        let outer_ring = u_ring_progress(topo, outer_wire, &surface);
        let mut replacements = Vec::with_capacity(inner_wires.len());

        for wire_id in inner_wires {
            let Ok(wire) = topo.wire(wire_id) else {
                replacements.clear();
                break;
            };
            // Two loops that each wrap the surface's u period (a sphere band
            // between latitude circles) have no UV area to carry the stored
            // convention; the hole must simply wrap opposite to the outer
            // wire, and the splitter may already have it so.
            if let (Some(outer), Some(inner)) =
                (outer_ring, u_ring_progress(topo, wire_id, &surface))
                && (outer > 0.0) != (inner > 0.0)
            {
                replacements.push(wire_id);
                continue;
            }
            let edges: Vec<_> = wire
                .edges()
                .iter()
                .rev()
                .map(|edge| {
                    remus_topology::wire::OrientedEdge::new(edge.edge(), !edge.is_forward())
                })
                .collect();
            let Ok(wire) = remus_topology::wire::Wire::new(edges, wire.is_closed()) else {
                replacements.clear();
                break;
            };
            replacements.push(topo.add_wire(wire));
        }

        if !replacements.is_empty() {
            let _ = topo.set_face_boundary_wires(selected_face.face_id, outer_wire, replacements);
        }
    }
}

/// The u travel of a wire that wraps the surface's u period once (a ring in
/// UV), or `None` for a loop that encloses an area there.
fn u_ring_progress(
    topo: &Topology,
    wire_id: remus_topology::wire::WireId,
    surface: &remus_topology::face::FaceSurface,
) -> Option<f64> {
    use std::f64::consts::{PI, TAU};
    const SAMPLES: u32 = 8;
    let mut us: Vec<f64> = Vec::new();
    for oe in topo.wire(wire_id).ok()?.edges() {
        let edge = topo.edge(oe.edge()).ok()?;
        let start = topo.vertex(edge.start()).ok()?.point();
        let end = topo.vertex(edge.end()).ok()?.point();
        let (t0, t1) = edge.strict_domain().ok()?;
        let (t0, t1) = if oe.is_forward() { (t0, t1) } else { (t1, t0) };
        for k in 0..SAMPLES {
            let t = (t1 - t0).mul_add(f64::from(k) / f64::from(SAMPLES), t0);
            let (u, _) =
                surface.project_point(edge.curve().evaluate_with_endpoints(t, start, end))?;
            let u = match us.last() {
                Some(&prev) => u + ((prev - u) / TAU).round() * TAU,
                None => u,
            };
            us.push(u);
        }
    }
    let (&first, &last) = (us.first()?, us.last()?);
    let progress = last - first;
    // A ring's samples advance most of a turn and close by jumping back.
    (progress.abs() > 1.5 * PI).then_some(progress)
}

/// Where to classify a planar sub-face's probe: on the face's own plane
/// unless the opposing solid has a face coplanar with it.
///
/// Planar sub-face probes are pushed a fixed `1e-6` into their own solid
/// (`split_face_with_internal_loops`, `nest_internal_plane_regions`) so they
/// leave a coplanar face of the opposing solid. The push is absolute: when
/// the opposing boundary crosses the sub-face only a few tolerances deep (a
/// box face skimming a torus by 1e-6 at 1e-3 scale), the pushed probe lands
/// on that boundary and the sub-face is misclassified, so a cut kept the box
/// face whole and returned the box unchanged.
///
/// Without a coplanar opposing face the push resolves nothing, and the
/// probe's projection onto the face's own plane is the faithful sample. With
/// one, or for a non-planar face or a probe already on its plane, the probe
/// is returned unchanged.
fn planar_probe_on_its_plane(
    topo: &Topology,
    opposing_topo: &Topology,
    opposing_solid: SolidId,
    face_id: FaceId,
    probe: Point3,
    tol: Tolerance,
) -> Result<Point3, AlgoError> {
    let remus_topology::face::FaceSurface::Plane { normal, d } = topo.face(face_id)?.surface()
    else {
        return Ok(probe);
    };
    let Ok(unit) = normal.normalize() else {
        return Ok(probe);
    };
    let offset = unit.dot(Vec3::new(probe.x(), probe.y(), probe.z())) - *d / normal.length();
    if offset.abs() <= tol.linear
        || classifier::has_coplanar_plane_face(opposing_topo, opposing_solid, *normal, *d, tol)?
    {
        return Ok(probe);
    }
    Ok(probe - unit * offset)
}

/// Move a full cylindrical band's classification sample off isolated plane contacts.
/// Both complete rims and axial sides are required so angular resampling stays
/// inside the same unsplit face region.
fn sample_full_cylinder_away_from_plane_contacts(
    topo: &Topology,
    opposing_topo: &Topology,
    face_id: FaceId,
    opposing: SolidId,
    sample: Point3,
    tol: Tolerance,
) -> Result<Option<Point3>, AlgoError> {
    use remus_topology::edge::EdgeCurve;
    use remus_topology::face::FaceSurface;
    let face = topo.face(face_id)?;
    let FaceSurface::Cylinder(cylinder) = face.surface() else {
        return Ok(None);
    };
    if !face.inner_wires().is_empty() {
        return Ok(None);
    }
    let mut planes = Vec::new();
    for fid in remus_topology::explorer::solid_faces(opposing_topo, opposing)? {
        let FaceSurface::Plane { normal, d } = opposing_topo.face(fid)?.surface() else {
            return Ok(None);
        };
        planes.push((*normal, *d));
    }
    let clearance = |p: Point3| {
        planes
            .iter()
            .map(|(n, d)| (n.dot(p - Point3::new(0.0, 0.0, 0.0)) - d).abs())
            .fold(f64::INFINITY, f64::min)
    };
    if clearance(sample) > tol.linear {
        return Ok(None);
    }
    let mut rims: Vec<(f64, f64)> = Vec::new();
    for oe in topo.wire(face.outer_wire())?.edges() {
        let edge = topo.edge(oe.edge())?;
        match edge.curve() {
            EdgeCurve::Line => {
                let start = topo.vertex(edge.start())?.point();
                let end = topo.vertex(edge.end())?.point();
                if (end - start).cross(cylinder.axis()).length() > tol.linear {
                    return Ok(None);
                }
            }
            EdgeCurve::Circle(circle) => {
                if circle.normal().cross(cylinder.axis()).length() > tol.angular {
                    return Ok(None);
                }
                let delta = circle.center() - cylinder.origin();
                let level = delta.dot(cylinder.axis());
                if (delta - cylinder.axis() * level).length() > tol.linear
                    || (circle.radius() - cylinder.radius()).abs() > tol.linear
                {
                    return Ok(None);
                }

                let Some((lo, hi)) = edge.trim() else {
                    return Ok(None);
                };
                let winding = (hi - lo)
                    * circle.normal().dot(cylinder.axis()).signum()
                    * if oe.is_forward() { 1.0 } else { -1.0 };
                if let Some(rim) = rims
                    .iter_mut()
                    .find(|rim| (rim.0 - level).abs() <= tol.linear)
                {
                    rim.1 += winding;
                } else {
                    rims.push((level, winding));
                }
            }
            _ => return Ok(None),
        }
    }
    if rims.len() != 2
        || rims
            .iter()
            .any(|rim| (rim.1.abs() - std::f64::consts::TAU).abs() > tol.angular)
    {
        return Ok(None);
    }
    let (u, v) = cylinder.project_point(sample);
    if v <= rims[0].0.min(rims[1].0) + tol.linear || v >= rims[0].0.max(rims[1].0) - tol.linear {
        return Ok(None);
    }
    // A full band permits every angular sample at this axial height. Choose
    // clearance from opposing planes, avoiding an isolated tangent generator.
    let mut best = sample;
    let mut distance = clearance(sample);
    for index in 1..17 {
        let candidate = cylinder.evaluate(u + std::f64::consts::TAU * f64::from(index) / 17.0, v);
        let candidate_distance = clearance(candidate);
        if candidate_distance > distance {
            best = candidate;
            distance = candidate_distance;
        }
    }
    Ok((distance > tol.linear).then_some(best))
}

/// A complete torus face classified against a solid bounded only by planes.
///
/// A complete torus is one face whose outer wire is its fundamental polygon:
/// closed seam edges at one vertex, each run once each way (`a b a⁻¹ b⁻¹`),
/// and no holes. Every point of the torus is interior to the face, so its
/// classification sample may sit anywhere on it, and the face reaches
/// classification whole only when no section split it: it lies on one side
/// of the opposing boundary, which can at most touch it.
struct CompleteTorusAgainstPlanes {
    torus: remus_math::surfaces::ToroidalSurface,
    /// Each opposing face's plane: normal, offset and the normal's length.
    planes: Vec<(Vec3, f64, f64)>,
}

impl CompleteTorusAgainstPlanes {
    /// Grid steps per period when moving the sample; odd, so no grid line
    /// repeats a frame axis.
    const STEPS: u32 = 17;

    /// `None` unless `face_id` is a complete torus and every face of
    /// `opposing` is planar.
    fn new(
        topo: &Topology,
        opposing_topo: &Topology,
        face_id: FaceId,
        opposing: SolidId,
    ) -> Result<Option<Self>, AlgoError> {
        use remus_topology::face::FaceSurface;
        let face = topo.face(face_id)?;
        let FaceSurface::Torus(torus) = face.surface() else {
            return Ok(None);
        };
        if !face.inner_wires().is_empty() || !is_torus_fundamental_polygon(topo, face.outer_wire())?
        {
            return Ok(None);
        }
        let mut planes = Vec::new();
        // A triangulated solid can contribute many copies of a plane.
        // Only exact duplicates can share a clearance reading.
        let mut distinct = DetHashSet::default();
        for fid in remus_topology::explorer::solid_faces(opposing_topo, opposing)? {
            let FaceSurface::Plane { normal, d } = opposing_topo.face(fid)?.surface() else {
                return Ok(None);
            };
            let length = normal.length();
            if !length.is_finite() || length <= 0.0 {
                return Ok(None);
            }
            let sign = if normal
                .0
                .iter()
                .copied()
                .find(|x| *x != 0.)
                .is_some_and(f64::is_sign_negative)
            {
                -1.
            } else {
                1.
            };
            let key = |x: f64| if x == 0. { 0 } else { (sign * x).to_bits() };
            if distinct.insert((normal.0.map(key), key(*d))) {
                planes.push((*normal, *d, length));
            }
        }
        Ok(Some(Self {
            torus: torus.clone(),
            planes,
        }))
    }

    /// Distance from `p` to the nearest opposing plane.
    fn clearance(&self, p: Point3) -> f64 {
        self.planes
            .iter()
            .map(|(n, d, length)| ((n.dot(p - Point3::new(0.0, 0.0, 0.0)) - d) / length).abs())
            .fold(f64::INFINITY, f64::min)
    }

    /// The torus's generic sample is its seam vertex, the outermost point of
    /// the tube along the frame's `x` axis. A plane of the opposing solid
    /// touching the torus there (a slab face tangent to the outer equator)
    /// cuts no section, so the sample lies on the opposing boundary and the
    /// vote is a coin flip: the intersection kept the whole torus in one
    /// frame and selected no face in another. Move such a sample to the grid
    /// point farthest from every opposing plane; `None` keeps the caller's
    /// sample (already clear, or no grid point clear).
    fn away_from_contacts(&self, sample: Point3, tol: Tolerance) -> Option<Point3> {
        if self.clearance(sample) > tol.linear {
            return None;
        }
        let (u, v) = self.torus.project_point(sample);
        let mut best = sample;
        let mut distance = self.clearance(sample);
        for i in 0..Self::STEPS {
            for j in 0..Self::STEPS {
                if i == 0 && j == 0 {
                    continue;
                }
                let candidate = self.torus.evaluate(
                    u + std::f64::consts::TAU * f64::from(i) / f64::from(Self::STEPS),
                    v + std::f64::consts::TAU * f64::from(j) / f64::from(Self::STEPS),
                );
                let candidate_distance = self.clearance(candidate);
                if candidate_distance > distance {
                    best = candidate;
                    distance = candidate_distance;
                }
            }
        }
        (distance > tol.linear).then_some(best)
    }

    /// The torus's extreme points along both senses of every opposing
    /// plane's normal, those clear of every plane by more than the linear
    /// tolerance. The extreme point along `w` is `c + R·ê + r·w`, `ê` the
    /// unit part of `w` across the axis (any radial direction when `w` is the
    /// axis). A plane cutting a cap off the torus leaves the extreme point
    /// along its normal on the cap's side. This catches a section
    /// missed by the plane × torus scan when the whole face survived
    /// and the probe clears every plane. Already split faces stay on
    /// the ordinary classification path.
    ///
    /// Each probe must lie on the torus, so `ê` must be square to the axis:
    /// when `w` runs (nearly) along the axis its part across it is rounding
    /// noise of any direction, and the frame's `x` axis is used instead (a
    /// point of the extreme circle, or within `R·|ê|` of the extreme).
    fn support_probes(&self, tol: Tolerance) -> Vec<Point3> {
        /// Below this length the part of `w` across the axis is not trusted
        /// for a direction: its rounding (about `ε`) is a large part of it.
        const LEAST_ACROSS: f64 = 1e-6;
        let centre = self.torus.center();
        let axis = self.torus.z_axis();
        let (major, minor) = (self.torus.major_radius(), self.torus.minor_radius());
        let mut probes = Vec::new();
        for &(normal, _, length) in &self.planes {
            let unit = normal * (1.0 / length);
            for w in [unit, unit * -1.0] {
                let across = w - axis * w.dot(axis);
                let radial = if across.length() > LEAST_ACROSS {
                    // A second pass takes out what rounding left along the
                    // axis, so the probe stays on the torus at any size.
                    across
                        .normalize()
                        .and_then(|e| (e - axis * e.dot(axis)).normalize())
                        .unwrap_or_else(|_| self.torus.x_axis())
                } else {
                    self.torus.x_axis()
                };
                let probe = centre + radial * major + w * minor;
                if self.clearance(probe) > tol.linear {
                    probes.push(probe);
                }
            }
        }
        probes
    }
}

/// Whether a wire is a complete torus's fundamental polygon: every edge closed
/// on one shared vertex, and each edge run as often forward as reversed.
fn is_torus_fundamental_polygon(
    topo: &Topology,
    wire: remus_topology::wire::WireId,
) -> Result<bool, AlgoError> {
    let edges = topo.wire(wire)?.edges();
    let mut vertex = None;
    let mut balance: Vec<(remus_topology::edge::EdgeId, i32)> = Vec::new();
    for oe in edges {
        let edge = topo.edge(oe.edge())?;
        if edge.start() != edge.end() || vertex.is_some_and(|v| v != edge.start()) {
            return Ok(false);
        }
        vertex = Some(edge.start());
        let step = if oe.is_forward() { 1 } else { -1 };
        match balance.iter_mut().find(|(id, _)| *id == oe.edge()) {
            Some((_, count)) => *count += step,
            None => balance.push((oe.edge(), step)),
        }
    }
    Ok(vertex.is_some() && balance.iter().all(|(_, count)| *count == 0))
}

/// Sample a planar face whose outer boundary is built from closed curves.
///
/// Such a face (a disc bounded by one circular edge) has fewer boundary
/// vertices than it has corners, so the caller's vertex polygon degenerates.
/// Polygonise the curve itself and hand it to the shared interior-point
/// sampler, which prefers the ring's centroid — the point furthest from the
/// rim, and the only stable place to probe when the rim is shared with an
/// opposing solid's wall.
///
/// Returns `None` when the boundary still cannot be polygonised or the sampled
/// point does not verify as interior, leaving the caller's generic path in
/// charge.
fn sample_closed_boundary_interior(
    topo: &Topology,
    face_id: FaceId,
    normal: remus_math::vec::Vec3,
) -> Result<Option<Point3>, AlgoError> {
    /// Samples per boundary edge. A closed circle spans the whole ring, so
    /// this is the ring's resolution; the sampler only needs enough points for
    /// the centroid and the containment test to be meaningful.
    const RING_SAMPLES: usize = 32;

    let face = topo.face(face_id)?;
    let wire = topo.wire(face.outer_wire())?;
    let mut pts = Vec::new();
    for oe in wire.edges() {
        let e = topo.edge(oe.edge())?;
        let sp = topo.vertex(e.start())?.point();
        let ep = topo.vertex(e.end())?.point();
        let (t0, t1) = e.strict_domain().map_err(|error| {
            AlgoError::FaceSplitFailed(format!(
                "face {face_id:?} edge {:?} lacks authoritative parameter range: {error}",
                oe.edge()
            ))
        })?;
        let (from, to) = if oe.is_forward() { (t0, t1) } else { (t1, t0) };
        for index in 0..RING_SAMPLES {
            #[allow(clippy::cast_precision_loss)]
            let fraction = index as f64 / RING_SAMPLES as f64;
            pts.push(e.curve().evaluate_with_endpoints(
                (to - from).mul_add(fraction, from),
                sp,
                ep,
            ));
        }
    }
    if pts.len() < 3 {
        return Ok(None);
    }

    let frame = plane_frame::PlaneFrame::from_plane_face(normal, &pts);
    let poly: Vec<_> = pts.iter().map(|p| frame.project(*p)).collect();
    let interior = classify_2d::sample_interior_point(&poly);
    if !classify_2d::point_in_polygon_2d(interior, &poly) {
        return Ok(None);
    }
    Ok(Some(frame.evaluate(interior.x(), interior.y())))
}

fn sample_holed_face_interior(
    topo: &Topology,
    face_id: FaceId,
    normal: remus_math::vec::Vec3,
) -> Result<Option<Point3>, AlgoError> {
    const CURVE_SAMPLES: u32 = 16;

    let face = topo.face(face_id)?;
    let sample_wire = |wid: remus_topology::wire::WireId| -> Result<Vec<Point3>, AlgoError> {
        let wire = topo.wire(wid)?;
        let mut pts = Vec::new();
        for oe in wire.edges() {
            let e = topo.edge(oe.edge())?;
            let sp = topo.vertex(e.start())?.point();
            let ep = topo.vertex(e.end())?.point();
            pts.push(sp);
            if !matches!(e.curve(), remus_topology::edge::EdgeCurve::Line) {
                let (t0, t1) = e.strict_domain().map_err(|error| {
                    AlgoError::FaceSplitFailed(format!(
                        "face {face_id:?} edge {:?} lacks authoritative parameter range: {error}",
                        oe.edge()
                    ))
                })?;
                for k in 1..CURVE_SAMPLES {
                    let t = f64::from(k).mul_add((t1 - t0) / f64::from(CURVE_SAMPLES), t0);
                    pts.push(e.curve().evaluate_with_endpoints(t, sp, ep));
                }
            }
        }
        Ok(pts)
    };

    let outer_pts = sample_wire(face.outer_wire())?;
    let mut hole_polys = Vec::new();
    for &iw in face.inner_wires() {
        let pts = sample_wire(iw)?;
        if pts.len() >= 3 {
            hole_polys.push(pts);
        }
    }
    if outer_pts.len() < 3 || hole_polys.is_empty() {
        return Ok(None);
    }

    let frame = plane_frame::PlaneFrame::from_plane_face(normal, &outer_pts);
    let outer2d: Vec<_> = outer_pts.iter().map(|p| frame.project(*p)).collect();
    let holes2d: Vec<Vec<_>> = hole_polys
        .iter()
        .map(|h| h.iter().map(|p| frame.project(*p)).collect::<Vec<_>>())
        .collect();

    let mut candidates: Vec<remus_math::vec::Point2> = Vec::new();
    for &o in &outer2d {
        if let Some(nearest) = holes2d
            .iter()
            .flatten()
            .min_by(|a, b| {
                (**a - o)
                    .length()
                    .partial_cmp(&(**b - o).length())
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
            .copied()
        {
            candidates.push(remus_math::vec::Point2::new(
                f64::midpoint(o.x(), nearest.x()),
                f64::midpoint(o.y(), nearest.y()),
            ));
        }
    }
    #[allow(clippy::cast_precision_loss)]
    let inv = 1.0 / outer2d.len() as f64;
    candidates.push(remus_math::vec::Point2::new(
        outer2d.iter().map(|p| p.x()).sum::<f64>() * inv,
        outer2d.iter().map(|p| p.y()).sum::<f64>() * inv,
    ));

    let mut best: Option<(f64, remus_math::vec::Point2)> = None;
    for c in candidates {
        if !classify_2d::point_in_polygon_2d(c, &outer2d)
            || holes2d
                .iter()
                .any(|h| classify_2d::point_in_polygon_2d(c, h))
        {
            continue;
        }
        let clearance = std::iter::once(&outer2d)
            .chain(holes2d.iter())
            .map(|poly| classify_2d::distance_to_polygon_boundary(c, poly))
            .fold(f64::INFINITY, f64::min);
        if best.is_none_or(|(b, _)| clearance > b) {
            best = Some((clearance, c));
        }
    }

    Ok(best.map(|(_, c)| frame.evaluate(c.x(), c.y())))
}

/// A complete circular partition, qualified as a great circle within the
/// caller's linear tolerance, bounds the hemisphere on its
/// left when viewed from the sphere's outward normal. The native spans and
/// coedge directions decide that side; a centroid on the equator cannot.
///
/// Decline other spherical trims, holes and unresolved native intervals.
/// Face reversal changes the material normal, not this stored trim domain.
fn sample_complete_sphere_equator(
    topo: &Topology,
    face_id: FaceId,
    tol: Tolerance,
) -> Result<Option<Point3>, AlgoError> {
    use remus_topology::edge::EdgeCurve;
    use remus_topology::face::FaceSurface;
    use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, TAU};

    let face = topo.face(face_id)?;
    let FaceSurface::Sphere(sphere) = face.surface() else {
        return Ok(None);
    };
    if !face.inner_wires().is_empty() {
        return Ok(None);
    }
    let wire = topo.wire(face.outer_wire())?;
    if !wire.is_closed() {
        return Ok(None);
    }
    let edges = wire.edges();
    let Some(first) = edges.first() else {
        return Ok(None);
    };
    let EdgeCurve::Circle(reference) = topo.edge(first.edge())?.curve() else {
        return Ok(None);
    };
    let near = |a: Point3, b: Point3| {
        let distance = (a - b).length();
        distance.is_finite() && distance <= tol.linear
    };
    if edges.len() < 4
        || !near(reference.center(), sphere.center())
        || (reference.radius() - sphere.radius()).abs() > tol.linear
        || !reference.radius().is_finite()
        || reference.radius() <= tol.linear
        || !sphere.radius().is_finite()
        || sphere.radius() <= tol.linear
    {
        return Ok(None);
    }
    let mut turn = 0.0_f64;
    let mut first_start = None;
    let mut previous_end: Option<f64> = None;
    let mut previous_vertex = None;
    let mut initial_vertex = None;
    for oe in edges {
        let edge = topo.edge(oe.edge())?;
        let EdgeCurve::Circle(circle) = edge.curve() else {
            return Ok(None);
        };
        // Frame equality qualifies one stored partition; it does not merge
        // near-coincident carriers or introduce a geometric snap tolerance.
        if circle.center() != reference.center()
            || circle.normal() != reference.normal()
            || circle.u_axis() != reference.u_axis()
            || circle.v_axis() != reference.v_axis()
            || circle.radius().to_bits() != reference.radius().to_bits()
            || edge.trim().is_none()
        {
            return Ok(None);
        }
        let Ok((a, b)) = edge.strict_domain() else {
            return Ok(None);
        };
        let (start, end) = if oe.is_forward() { (a, b) } else { (b, a) };
        let delta = end - start;
        if ![start, end, delta].into_iter().all(f64::is_finite)
            || start.abs() > 64.0 * TAU
            || end.abs() > 64.0 * TAU
            || delta.abs() <= 1e-12
            || delta.abs() > FRAC_PI_2 + 1e-12
            || (turn != 0.0 && delta.is_sign_positive() != turn.is_sign_positive())
            || !near(
                circle.evaluate(start),
                topo.vertex(oe.oriented_start(edge))?.point(),
            )
            || !near(
                circle.evaluate(end),
                topo.vertex(oe.oriented_end(edge))?.point(),
            )
        {
            return Ok(None);
        }
        if let Some(previous) = previous_end {
            let gap = (start - previous).rem_euclid(TAU);
            if gap.min(TAU - gap) > 1e-12 || previous_vertex != Some(oe.oriented_start(edge)) {
                return Ok(None);
            }
        } else {
            first_start = Some(start);
            initial_vertex = Some(oe.oriented_start(edge));
        }
        previous_end = Some(end);
        previous_vertex = Some(oe.oriented_end(edge));
        turn += delta;
    }
    let Some(start) = first_start else {
        return Ok(None);
    };
    let Some(end) = previous_end else {
        return Ok(None);
    };
    let gap = (end - start).rem_euclid(TAU);
    if gap.min(TAU - gap) > 1e-12
        || previous_vertex != initial_vertex
        || (turn.abs() - TAU).abs() > 1e-12 * edges.len() as f64
    {
        return Ok(None);
    }

    // Stay clear of both the equator and the pole: the pole can touch an
    // opposing planar cap even though the hemisphere's interior is inside.
    let radial = (reference.evaluate(start) - reference.center()) * (1.0 / reference.radius());
    let side = reference.normal() * turn.signum();
    Ok(Some(
        sphere.center() + (radial + side) * (sphere.radius() * FRAC_1_SQRT_2),
    ))
}

/// Interior points of a curved edge of a planar face along its use in the
/// wire, after its oriented start vertex: circle arcs every few degrees
/// (chord sagitta at most a thousandth of the radius), other curves at a
/// fixed count. Lines add nothing.
fn push_planar_edge_samples(
    topo: &Topology,
    face_id: FaceId,
    oe: &remus_topology::wire::OrientedEdge,
    poly: &mut Vec<Point3>,
) -> Result<(), AlgoError> {
    use remus_topology::edge::EdgeCurve;
    /// Interior samples of a non-circular curved edge.
    const CURVE_SAMPLES: usize = 16;
    /// Most interior samples of one edge.
    const MAX_SAMPLES: usize = 256;
    let e = topo.edge(oe.edge())?;
    if matches!(e.curve(), EdgeCurve::Line) {
        return Ok(());
    }
    let (sp, ep) = (
        topo.vertex(e.start())?.point(),
        topo.vertex(e.end())?.point(),
    );
    let (t0, t1) = e.strict_domain().map_err(|error| {
        AlgoError::FaceSplitFailed(format!(
            "face {face_id:?} edge {:?} lacks authoritative parameter range: {error}",
            oe.edge()
        ))
    })?;
    let (from, to) = if oe.is_forward() { (t0, t1) } else { (t1, t0) };
    let count = if let EdgeCurve::Circle(_) = e.curve() {
        // 2 acos(1 - 1e-3): the step whose chord sags a thousandth of the
        // radius.
        let step = 2.0 * (1.0_f64 - 1e-3).acos();
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let spans = ((to - from).abs() / step).ceil() as usize;
        spans.saturating_sub(1).min(MAX_SAMPLES)
    } else {
        CURVE_SAMPLES
    };
    for k in 1..=count {
        #[allow(clippy::cast_precision_loss)]
        let f = k as f64 / (count + 1) as f64;
        poly.push(
            e.curve()
                .evaluate_with_endpoints((to - from).mul_add(f, from), sp, ep),
        );
    }
    Ok(())
}

/// `sample` on a cylinder face only once a containment check has decided
/// it lies on the face; any other face's sample is returned as it is.
///
/// A face bounded only by rulings and arcs across its axis
/// ([`crate::ruling_trim`]) is read exactly along a ruling: a boss wall
/// unified across a block's top steps round the block, and the
/// boundary-centroid heuristic can offset its sample off the face, into the
/// part of the cylinder the block fills. Any other cylinder face is read
/// twice ([`on_chart_trim`]): by the projection of its edges' model curves
/// ([`crate::chart_trim`], the classifier's model for a trimmed wall) and by
/// the p-curves its edges store on it, and a point is kept only when both
/// decide it on the face.
///
/// # Errors
///
/// [`AlgoError::ClassificationFailed`] when no check decides the sample or a
/// point of its own on the face, including a face neither model reads: a
/// sample no check put on the face is never returned.
fn on_ruling_trim(
    topo: &Topology,
    face_id: FaceId,
    sample: Point3,
    tol: Tolerance,
) -> Result<Point3, AlgoError> {
    let face = topo.face(face_id)?;
    let remus_topology::face::FaceSurface::Cylinder(surface) = face.surface() else {
        return Ok(sample);
    };
    let band = 10.0 * tol.linear;
    if let Some(trim) = crate::ruling_trim::RulingTrim::read(topo, face, tol) {
        if trim.contains(surface.project_point(sample), band) == Some(true) {
            return Ok(sample);
        }
        return trim.interior(surface, band).ok_or_else(|| {
            AlgoError::ClassificationFailed(
                "no interior sample decided on a ruling-and-arc cylinder face".into(),
            )
        });
    }
    on_chart_trim(topo, face_id, surface, sample, tol)
}

/// The check of [`on_ruling_trim`] for a cylinder face the ruling trim does
/// not read.
///
/// The band is ten linear tolerances or the largest tolerance a boundary
/// edge or vertex states, whichever is larger: a boundary entity may lie
/// anywhere within its tolerance of the curve an outline is read from, so a
/// point within it is no more on the face than off it. A face whose band is
/// over a sixteenth of the radius or of its outlines' extent in either
/// chart direction is refused outright: there the stored p-curves may run
/// on another part of the cylinder than the edges' model curves (both
/// within tolerance), and no point is decided.
///
/// Otherwise the sample, then the middle of either outer outline's chart
/// box, then candidates along a few chart columns
/// ([`crate::chart_trim::column_middles`]: the outer outline's middle on
/// each, then the middle of every stretch of the face between its loops),
/// is kept only when both
/// of these decide it on the face, inside the outer outline and outside
/// every hole:
///
/// - the projected outlines ([`crate::chart_trim::chart_loop`]), with a
///   clearance over the band plus twice their chord error; a point they
///   leave undecided is read again against outlines refined until every
///   chord is within a quarter of the sample's clearance from the coarse
///   outlines, and never below the band
///   ([`crate::chart_trim::exclusion_loop`]), a wire whose refinement runs
///   out of work keeping its coarse outline;
/// - the p-curve outlines ([`crate::chart_trim::pcurve_outline`]) of the
///   wires storing p-curves on the face, with a developed clearance over the
///   band plus twice their chord error, refined like the projected ones (a
///   wire storing none is the projection of its model curves, read above).
///
/// A face with a wire mixing edges that store p-curves on it and edges that
/// do not is refused: a model curve's projection into the chart has no
/// simple bound on its developed chord error, so it is never read as part
/// of a p-curve outline.
/// Chart columns [`on_chart_trim`] scans for a sample when the box middles
/// are off the face.
const SCAN_COLUMNS: usize = 8;

fn on_chart_trim(
    topo: &Topology,
    face_id: FaceId,
    surface: &remus_math::surfaces::CylindricalSurface,
    sample: Point3,
    tol: Tolerance,
) -> Result<Point3, AlgoError> {
    use crate::chart_trim::{
        ChartLoop, PcurveOutline, chart_loop, exclusion_loop, pcurve_outline, wire_has_pcurves,
    };
    let undecided = || {
        AlgoError::ClassificationFailed(
            "no interior sample decided on a trimmed cylinder face".into(),
        )
    };
    let face = topo.face(face_id)?;
    let wires: Vec<_> = std::iter::once(face.outer_wire())
        .chain(face.inner_wires().iter().copied())
        .collect();
    let mut near = 10.0 * tol.linear;
    for &wire in &wires {
        for oriented in topo.wire(wire)?.edges() {
            let edge = topo.edge(oriented.edge())?;
            let ends = topo
                .vertex(edge.start())?
                .tolerance()
                .max(topo.vertex(edge.end())?.tolerance());
            near = near.max(edge.effective_tolerance(ends)).max(ends);
        }
    }
    if !near.is_finite() {
        return Err(undecided());
    }
    let mut outlines = Vec::with_capacity(wires.len());
    let mut pcurves = Vec::with_capacity(wires.len());
    for &wire in &wires {
        outlines.push(chart_loop(topo, face.surface(), wire, tol).ok_or_else(undecided)?);
        pcurves.push(if wire_has_pcurves(topo, face_id, wire) {
            Some(
                pcurve_outline(topo, face_id, surface, wire, f64::INFINITY)
                    .ok_or_else(undecided)?,
            )
        } else {
            None
        });
    }
    let radius = surface.radius();
    let extent = |lo: remus_math::vec::Point2, hi: remus_math::vec::Point2| {
        (radius * (hi.x() - lo.x())).min(hi.y() - lo.y())
    };
    let small = pcurves[0]
        .as_ref()
        .map_or(f64::INFINITY, |outer| extent(outer.lo(), outer.hi()))
        .min(radius)
        .min(extent(outlines[0].lo, outlines[0].hi))
        / 16.0;
    if small.is_nan() || near > small {
        return Err(undecided());
    }
    // A wire storing no p-curve is the projection of its model curves, which
    // the projected outlines already read.
    let on_pcurves = |pcurves: &[Option<PcurveOutline>], uv: (f64, f64)| {
        pcurves
            .iter()
            .flatten()
            .all(|outline| outline.clearance(uv) > near + 2.0 * outline.sagitta())
            && pcurves[0].as_ref().is_none_or(|outer| outer.contains(uv))
            && !pcurves[1..].iter().flatten().any(|hole| hole.contains(uv))
    };
    let on_face = |outlines: &[ChartLoop], pcurves: &[Option<PcurveOutline>], point: Point3| {
        let clear = outlines
            .iter()
            .all(|outline| outline.distance(point) > near + 2.0 * outline.sagitta);
        let uv = surface.project_point(point);
        clear
            && outlines[0].contains(uv, false)
            && !outlines[1..].iter().any(|hole| hole.contains(uv, false))
            && on_pcurves(pcurves, uv)
    };
    if on_face(&outlines, &pcurves, sample) {
        return Ok(sample);
    }
    // Chords need only be finer than the sample's clearance: a quarter of
    // its distance from the coarse outlines, never below the band itself.
    let clearance = outlines
        .iter()
        .map(|outline| outline.distance(sample))
        .fold(f64::INFINITY, f64::min);
    let error = (0.25 * (clearance - near)).max(near);
    for (outline, &wire) in outlines.iter_mut().zip(&wires) {
        if outline.sagitta > error
            && let Some(refined) = exclusion_loop(topo, face.surface(), wire, error)
        {
            *outline = refined;
        }
    }
    for (outline, &wire) in pcurves.iter_mut().zip(&wires) {
        if let Some(stored) = outline
            && stored.sagitta() > error
        {
            *stored = pcurve_outline(topo, face_id, surface, wire, error).ok_or_else(undecided)?;
        }
    }
    if on_face(&outlines, &pcurves, sample) {
        return Ok(sample);
    }
    let boxes = std::iter::once((outlines[0].lo, outlines[0].hi))
        .chain(pcurves[0].as_ref().map(|outer| (outer.lo(), outer.hi())));
    for (lo, hi) in boxes {
        let middle = surface.evaluate(0.5 * (lo.x() + hi.x()), 0.5 * (lo.y() + hi.y()));
        if on_face(&outlines, &pcurves, middle) {
            return Ok(middle);
        }
    }
    // The box middle can lie off the face too: a boss wall whose lower part
    // on one side is notched out where a block meets it, the notch rising
    // past half the wall's height, holds the middle in the notch, and a hole
    // can hold it as well. Try a few chart columns, each candidate decided
    // like the sample: first the outer outline's middle on each, then the
    // middle of every stretch of the face (in its outer outline, out of its
    // holes), so a hole can add candidates but never take one away.
    for (u, v) in crate::chart_trim::column_middles(&outlines, SCAN_COLUMNS) {
        let point = surface.evaluate(u, v);
        if on_face(&outlines, &pcurves, point) {
            return Ok(point);
        }
    }
    Err(undecided())
}

fn sample_face_interior(
    topo: &Topology,
    face_id: FaceId,
    tol: Tolerance,
) -> Result<Point3, AlgoError> {
    use remus_math::vec::Vec3;

    let face = topo.face(face_id)?;
    let wire = topo.wire(face.outer_wire())?;
    let edges = wire.edges();

    if edges.is_empty() {
        return Err(AlgoError::FaceSplitFailed(format!(
            "face {face_id:?} has empty outer wire"
        )));
    }

    if let Some(point) = sample_complete_sphere_equator(topo, face_id, tol)? {
        return Ok(point);
    }

    if let Some(((u, du), (v, dv))) =
        crate::classifier::rectangular_torus_domain(topo, face_id, tol)
        && let Some(point) = face.surface().evaluate(u + du * 0.5, v + dv * 0.5)
    {
        return Ok(point);
    }

    // Periodic faces bounded by closed curves (e.g. an unsplit cylinder
    // lateral wall between two full boundary circles): the closed-edge
    // midpoint lies on a v-extreme of the face, and the tangent-cross-normal
    // offset direction is unreliable there. Sample at the closed edge's u
    // and the midpoint of the face's v-range instead — interior in v by
    // construction, interior in u because the boundary curve spans the
    // full period.
    if !face.surface().is_planar() {
        let mut closed_mid: Option<Point3> = None;
        let mut v_min = f64::MAX;
        let mut v_max = f64::MIN;
        for oe in edges {
            let e = topo.edge(oe.edge())?;
            let sp = topo.vertex(e.start())?.point();
            let ep = topo.vertex(e.end())?.point();
            let (t0, t1) = e.strict_domain().map_err(|error| {
                AlgoError::FaceSplitFailed(format!(
                    "face {face_id:?} edge {:?} lacks authoritative parameter range: {error}",
                    oe.edge()
                ))
            })?;
            let mid = e
                .curve()
                .evaluate_with_endpoints(0.5_f64.mul_add(t1 - t0, t0), sp, ep);
            if e.start() == e.end()
                && !matches!(e.curve(), remus_topology::edge::EdgeCurve::Line)
                && closed_mid.is_none()
            {
                closed_mid = Some(mid);
            }
            for p in [sp, ep, mid] {
                if let Some((_, v)) = face.surface().project_point(p) {
                    v_min = v_min.min(v);
                    v_max = v_max.max(v);
                }
            }
        }
        if let Some(mid) = closed_mid
            && v_max - v_min > tol.linear
            && let Some((u, _)) = face.surface().project_point(mid)
            && let Some(pt) = face.surface().evaluate(u, 0.5 * (v_min + v_max))
        {
            return on_ruling_trim(topo, face_id, pt, tol);
        }
    }

    let mut min_pt = Point3::new(f64::MAX, f64::MAX, f64::MAX);
    let mut max_pt = Point3::new(f64::MIN, f64::MIN, f64::MIN);
    let mut point_count = 0_usize;
    for oe in edges {
        let e = topo.edge(oe.edge())?;
        let sp = topo.vertex(e.start())?.point();
        let ep = topo.vertex(e.end())?.point();
        // Sample ALONG each curved edge, not just its endpoints. A wire that
        // is one closed circle (an annular cap's outer rim, a disc) has
        // start == end, so an endpoint-only box collapses to a single point
        // and `offset_scale` degenerates to the linear tolerance — placing
        // the sample ~1e-7 off its own boundary, right on top of any
        // coincident wall, where the ray cast is a coin flip.
        let mut pts = vec![sp, ep];
        if !matches!(e.curve(), remus_topology::edge::EdgeCurve::Line) {
            let (t0, t1) = e.strict_domain().map_err(|error| {
                AlgoError::FaceSplitFailed(format!(
                    "face {face_id:?} edge {:?} lacks authoritative parameter range: {error}",
                    oe.edge()
                ))
            })?;
            for k in 1..4 {
                let t = f64::from(k).mul_add((t1 - t0) / 4.0, t0);
                pts.push(e.curve().evaluate_with_endpoints(t, sp, ep));
            }
        }
        for p in pts {
            min_pt = Point3::new(
                min_pt.x().min(p.x()),
                min_pt.y().min(p.y()),
                min_pt.z().min(p.z()),
            );
            max_pt = Point3::new(
                max_pt.x().max(p.x()),
                max_pt.y().max(p.y()),
                max_pt.z().max(p.z()),
            );
            point_count += 1;
        }
    }
    if point_count == 0 {
        return Err(AlgoError::FaceSplitFailed(format!(
            "face {face_id:?}: could not compute bounding box (no valid edge vertices)"
        )));
    }
    let diag = (max_pt - min_pt).length();
    let offset_scale = (diag * 1e-4).max(tol.linear);

    // Take the longest boundary edge and evaluate at its midpoint. The
    // longest edge gives the most room for the inward offset, and its
    // midpoint is least likely to sit on a shared junction plane where
    // the axis-aligned classification rays graze adjacent faces.
    let mut first_oe = &edges[0];
    let mut best_len = 0.0_f64;
    for oe in edges {
        let e = topo.edge(oe.edge())?;
        let sp = topo.vertex(e.start())?.point();
        let ep = topo.vertex(e.end())?.point();
        let len = (ep - sp).length();
        if len > best_len {
            best_len = len;
            first_oe = oe;
        }
    }
    let edge = topo.edge(first_oe.edge())?;
    let start_pos = topo.vertex(edge.start())?.point();
    let end_pos = topo.vertex(edge.end())?.point();
    let (t0, t1) = edge.strict_domain().map_err(|error| {
        AlgoError::FaceSplitFailed(format!(
            "face {face_id:?} edge {:?} lacks authoritative parameter range: {error}",
            first_oe.edge()
        ))
    })?;
    let t_mid = 0.5_f64.mul_add(t1 - t0, t0);
    let mid_pt = edge
        .curve()
        .evaluate_with_endpoints(t_mid, start_pos, end_pos);

    let tangent = edge
        .curve()
        .tangent_with_endpoints(t_mid, start_pos, end_pos);
    let surface = face.surface();

    let face_normal = if let Some((u, v)) = surface.project_point(mid_pt) {
        surface.normal(u, v)
    } else {
        // Plane: normal is constant
        match surface {
            remus_topology::face::FaceSurface::Plane { normal, .. } => *normal,
            _ => Vec3::new(0.0, 0.0, 1.0),
        }
    };

    // Inward direction: tangent x face_normal points into the face interior
    // (assuming CCW winding when viewed from the face normal direction)
    let inward = tangent.cross(face_normal);
    let inward_len = inward.length();

    let base_offset = if inward_len > 1e-12 {
        inward * (offset_scale / inward_len)
    } else {
        // Degenerate — use a tiny offset along the face normal instead
        face_normal * offset_scale
    };

    // For a planar face, verify the sample lands strictly inside the
    // (possibly concave) boundary polygon. The tangent×normal sign is
    // unreliable on inner/notch edges and reversed winding, and a
    // boundary-vertex centroid can fall in a concavity — e.g. the notch of an
    // L-shaped face left by a corner cut — so a centroid-based flip points the
    // sample OUTSIDE the face and into the opposing solid, misclassifying a
    // thin sliver. Project the boundary, then pick the offset sign (shrinking
    // the magnitude for strips thinner than the offset) that lands inside.
    if let remus_topology::face::FaceSurface::Plane { normal, .. } = surface {
        // A face with holes needs a sample in the MATERIAL, well clear of both
        // rims. Offsetting inward from the outer boundary is not enough: on an
        // annular cap it lands a hair inside its own rim, and the opposing
        // solid's matching hole is polygonised as an inscribed polygon, so a
        // point that close to the true circle reads as outside the hole and
        // the face is classified against the wrong region.
        if !face.inner_wires().is_empty()
            && let Some(pt) = sample_holed_face_interior(topo, face_id, *normal)?
        {
            return Ok(pt);
        }
        let mut poly = Vec::with_capacity(edges.len());
        for oe in edges {
            let e = topo.edge(oe.edge())?;
            poly.push(topo.vertex(oe.oriented_start(e))?.point());
            // Points along a curved edge too: a face whose boundary arcs are
            // single edges (a crescent between a boss rim and a slightly
            // larger cutter rim) has a vertex polygon that crosses it, and a
            // sample admitted by that polygon can lie off the face entirely
            // (in the boss disc the crescent bounds).
            push_planar_edge_samples(topo, face_id, oe, &mut poly)?;
        }
        // A boundary made of closed curves contributes one VERTEX per edge, so
        // a disc bounded by a single circle yields a one-point "polygon" and
        // the containment ladder below has nothing to test against. Without a
        // polygon the fallback returns one inward offset from the rim — a hair
        // off the disc's own boundary. Where that boundary is shared with an
        // opposing solid (a plug dropped into a bore of its own radius, whose
        // wall is coincident over its whole area) the sample sits ON the shared
        // wall and the ray cast is a coin flip: on a 30x30x10 plate the plug's
        // two caps classified differently at most bore radii, one was dropped,
        // and the open shell sent the fuse to the mesh fallback. Polygonise the
        // closed curve instead and take a properly interior point of the ring —
        // for a disc, its centre.
        if edges.len() < 3
            && face.inner_wires().is_empty()
            && let Some(pt) = sample_closed_boundary_interior(topo, face_id, *normal)?
        {
            return Ok(pt);
        }
        // A boundary with >= 3 points forms a real polygon to test against.
        if inward_len > 1e-12 && poly.len() >= 3 {
            let frame = plane_frame::PlaneFrame::from_plane_face(*normal, &poly);
            let poly2d: Vec<_> = poly.iter().map(|p| frame.project(*p)).collect();
            let eps = classify_2d::boundary_eps(&poly2d);
            // Try LARGE offsets first, then shrink. The base offset is
            // diag·1e-4 — a sample that close to the boundary edge can hug a
            // coincident interface plane of the opposing solid (a frustum
            // wall's longest edge lies ON the coincident bottom cap), where
            // the ray-cast classifier turns unstable and mirror-image walls
            // classify differently. A deeper sample is strictly better
            // whenever the polygon containment check admits it; thin slivers
            // reject the large candidates and fall through to the fine
            // scales. 28 halvings from 64 reach scale ~2.4e-7 (min offset
            // ~diag·2.4e-11), below any physically meaningful strip width,
            // so the loop only exits to the fallback for a near-zero-area
            // (degenerate) face.
            let mut scale = 64.0_f64;
            for _ in 0..28 {
                for sign in [1.0_f64, -1.0] {
                    let cand = mid_pt + base_offset * (sign * scale);
                    let c2 = frame.project(cand);
                    if classify_2d::point_in_polygon_2d(c2, &poly2d)
                        && classify_2d::distance_to_polygon_boundary(c2, &poly2d) > eps
                    {
                        return Ok(cand);
                    }
                }
                scale *= 0.5;
            }
            // Near-zero-area face: try a robust interior point of the projected
            // boundary. Verify it before use — its last-resort path returns the
            // vertex centroid, which can fall outside a concave boundary. If
            // even that is exterior, fall back to the edge midpoint (on the
            // boundary, never exterior) rather than a known-bad sample.
            let ip = classify_2d::sample_interior_point(&poly2d);
            if classify_2d::point_in_polygon_2d(ip, &poly2d) {
                return Ok(frame.evaluate(ip.x(), ip.y()));
            }
            return Ok(mid_pt);
        }
    }

    // Non-planar surfaces: the tangent×normal direction assumes CCW winding;
    // reversed or CW-wound faces flip it, sending the sample outside the
    // face. Use the boundary vertex centroid to pick the side that points
    // into the face.
    let mut offset = base_offset;
    let centroid = {
        let mut sum = Vec3::new(0.0, 0.0, 0.0);
        let mut n = 0_usize;
        for oe in edges {
            let e = topo.edge(oe.edge())?;
            for vid in [e.start(), e.end()] {
                let p = topo.vertex(vid)?.point();
                sum += Vec3::new(p.x(), p.y(), p.z());
                n += 1;
            }
        }
        #[allow(clippy::cast_precision_loss)]
        Point3::new(sum.x() / n as f64, sum.y() / n as f64, sum.z() / n as f64)
    };
    if offset.dot(centroid - mid_pt) < 0.0 {
        offset = offset * -1.0;
    }

    let interior_pt = mid_pt + offset;

    // Project back onto the surface to ensure the point is on-surface
    if let Some((u, v)) = surface.project_point(interior_pt)
        && let Some(on_surface) = surface.evaluate(u, v)
    {
        return on_ruling_trim(topo, face_id, on_surface, tol);
    }

    // Planes have no UV projection, but the inward offset is already in-plane,
    // so the offset point itself is the on-surface sample. This reaches a
    // planar face only when its boundary has < 3 vertices (a single closed
    // circle/ellipse edge); the centroid above is the disc center, so the
    // flipped offset points into the disc.
    if matches!(surface, remus_topology::face::FaceSurface::Plane { .. }) && inward_len > 1e-12 {
        return Ok(interior_pt);
    }

    // Fallback: use the midpoint itself (it's on the boundary, not ideal
    // but better than a centroid that may be outside the face)
    Ok(mid_pt)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]
    use super::*;
    use remus_math::vec::Vec3;
    use remus_topology::builder::{make_face_from_wire, make_polygon_wire};

    fn equator_sample_fixture(
        scale: f64,
        parts: usize,
        north: bool,
        descending: bool,
        reversed: bool,
    ) -> (Topology, FaceId, remus_topology::edge::EdgeId, Vec3) {
        use remus_math::curves::Circle3D;
        use remus_math::surfaces::SphericalSurface;
        use remus_topology::edge::{Edge, EdgeCurve};
        use remus_topology::face::{Face, FaceSurface};
        use remus_topology::vertex::Vertex;
        use remus_topology::wire::{OrientedEdge, Wire};
        let mut topo = Topology::new();
        let center = Point3::new(7.0 * scale, -3.0 * scale, 2.0 * scale);
        let axis = Vec3::new(1.0, 2.0, 3.0).normalize().unwrap();
        let circle = Circle3D::new(center, axis, scale).unwrap();
        let vertices: Vec<_> = (0..parts)
            .map(|i| {
                topo.add_vertex(Vertex::new(
                    circle.evaluate(std::f64::consts::TAU * i as f64 / parts as f64),
                    1e-7,
                ))
            })
            .collect();
        let mut uses: Vec<_> = (0..parts)
            .map(|i| {
                let a = std::f64::consts::TAU * i as f64 / parts as f64;
                let b = std::f64::consts::TAU * (i + 1) as f64 / parts as f64;
                let (from, to, trim) = if descending {
                    (vertices[(i + 1) % parts], vertices[i], (b, a))
                } else {
                    (vertices[i], vertices[(i + 1) % parts], (a, b))
                };
                let mut edge = Edge::new(from, to, EdgeCurve::Circle(circle.clone()));
                edge.set_trim(Some(trim));
                OrientedEdge::new(topo.add_edge(edge), !descending)
            })
            .collect();
        let edge = uses[0].edge();
        if !north {
            uses.reverse();
            uses = uses
                .into_iter()
                .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward()))
                .collect();
        }
        uses.rotate_left(parts / 2);
        let wire = topo.add_wire(Wire::new(uses, true).unwrap());
        // Deliberately use another sphere UV pole: any great circle works.
        let mut face = Face::new(
            wire,
            vec![],
            FaceSurface::Sphere(SphericalSurface::new(center, scale).unwrap()),
        );
        face.set_reversed(reversed);
        let face = topo.add_face(face);
        (topo, face, edge, axis)
    }

    #[test]
    fn complete_equator_sample_respects_native_traversal_and_geometric_domain() {
        for scale in [0.001_f64, 1.0, 1000.0] {
            for parts in [4, 16, 32] {
                for north in [false, true] {
                    for descending in [false, true] {
                        for reversed in [false, true] {
                            let (topo, face, _, axis) =
                                equator_sample_fixture(scale, parts, north, descending, reversed);
                            let center = Point3::new(7.0 * scale, -3.0 * scale, 2.0 * scale);
                            let point =
                                sample_face_interior(&topo, face, Tolerance::default()).unwrap();
                            let radial = (point - center) * scale.recip();
                            assert!((radial.length() - 1.0).abs() < 1e-12);
                            let expected = if north {
                                std::f64::consts::FRAC_1_SQRT_2
                            } else {
                                -std::f64::consts::FRAC_1_SQRT_2
                            };
                            assert!((radial.dot(axis) - expected).abs() < 1e-12);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn complete_equator_sample_declines_unqualified_boundaries() {
        use remus_math::curves::Circle3D;
        use remus_math::surfaces::SphericalSurface;
        use remus_topology::edge::EdgeCurve;
        use remus_topology::face::Face;
        use remus_topology::face::FaceSurface;
        use remus_topology::wire::Wire;
        let (original, face, edge, _) = equator_sample_fixture(1.0, 16, true, false, false);
        for trim in [
            None,
            Some((0.0, f64::NAN)),
            Some((0.0, 1.0)),
            Some((0.0, 2.0 * std::f64::consts::TAU)),
        ] {
            let mut topo = original.clone();
            topo.edge_mut(edge).unwrap().set_trim(trim);
            assert!(
                sample_complete_sphere_equator(&topo, face, Tolerance::default())
                    .unwrap()
                    .is_none()
            );
        }
        for repeat in [false, true] {
            let mut topo = original.clone();
            let source = topo.face(face).unwrap().clone();
            let mut edges = topo.wire(source.outer_wire()).unwrap().edges().to_vec();
            if repeat {
                edges.extend(edges.clone());
            } else {
                edges.pop();
            }
            let wire = topo.add_wire(Wire::new(edges, true).unwrap());
            let face = topo.add_face(Face::new(wire, vec![], source.surface().clone()));
            assert!(
                sample_complete_sphere_equator(&topo, face, Tolerance::default())
                    .unwrap()
                    .is_none()
            );
        }
        for changed_surface in [
            SphericalSurface::new(Point3::new(7.0, -3.0, 2.001), 1.0).unwrap(),
            SphericalSurface::new(Point3::new(7.0, -3.0, 2.0), 1.001).unwrap(),
        ] {
            let mut topo = original.clone();
            let source = topo.face(face).unwrap().clone();
            let changed = topo.add_face(Face::new(
                source.outer_wire(),
                vec![],
                FaceSurface::Sphere(changed_surface),
            ));
            assert!(
                sample_complete_sphere_equator(&topo, changed, Tolerance::default())
                    .unwrap()
                    .is_none()
            );
        }
        let EdgeCurve::Circle(circle) = original.edge(edge).unwrap().curve() else {
            unreachable!()
        };
        for curve in [
            EdgeCurve::Line,
            EdgeCurve::Circle(
                Circle3D::new_with_ref(
                    circle.center(),
                    circle.normal(),
                    circle.radius(),
                    circle.v_axis(),
                )
                .unwrap(),
            ),
        ] {
            let mut topo = original.clone();
            topo.edge_mut(edge).unwrap().set_curve(curve);
            assert!(
                sample_complete_sphere_equator(&topo, face, Tolerance::default())
                    .unwrap()
                    .is_none()
            );
        }
        let mut topo = original;
        let source = topo.face(face).unwrap().clone();
        let face = topo.add_face(Face::new(
            source.outer_wire(),
            vec![source.outer_wire()],
            source.surface().clone(),
        ));
        assert!(
            sample_complete_sphere_equator(&topo, face, Tolerance::default())
                .unwrap()
                .is_none()
        );
    }

    #[test]
    fn torus_patch_sample_is_clear_of_its_trimmed_boundaries() {
        use remus_math::curves::Circle3D;
        use remus_math::surfaces::ToroidalSurface;
        use remus_topology::{
            edge::{Edge, EdgeCurve},
            face::{Face, FaceSurface},
            vertex::Vertex,
            wire::{OrientedEdge, Wire},
        };
        for scale in [0.01, 1.0, 100.0] {
            for (u0, u1, v0, v1) in [(0.0, 1.5, 0.0, 1.5), (5.8, 6.8, 5.9, 6.7)] {
                let mut topo = Topology::new();
                let torus = ToroidalSurface::with_axis(
                    Point3::new(2.0, -3.0, 4.0),
                    12.0 * scale,
                    3.0 * scale,
                    Vec3::new(1.0, 2.0, 3.0),
                )
                .unwrap();
                let surface = FaceSurface::Torus(torus.clone());
                let major = |v: f64| {
                    Circle3D::new_with_ref(
                        torus.center() + torus.z_axis() * (torus.minor_radius() * v.sin()),
                        torus.z_axis(),
                        torus.major_radius() + torus.minor_radius() * v.cos(),
                        torus.x_axis(),
                    )
                    .unwrap()
                };
                let minor = |u: f64| {
                    let radial = torus.x_axis() * u.cos() + torus.y_axis() * u.sin();
                    Circle3D::new_with_ref(
                        torus.center() + radial * torus.major_radius(),
                        radial.cross(torus.z_axis()),
                        torus.minor_radius(),
                        radial,
                    )
                    .unwrap()
                };
                let points = [(u0, v0), (u1, v0), (u1, v1), (u0, v1)]
                    .map(|(u, v)| surface.evaluate(u, v).unwrap());
                let vertices = points.map(|p| topo.add_vertex(Vertex::new(p, 1e-7)));
                let curves = [
                    (major(v0), (u0, u1)),
                    (minor(u1), (v0, v1)),
                    (major(v1), (u1, u0)),
                    (minor(u0), (v1, v0)),
                ];
                let edges: Vec<_> = curves
                    .into_iter()
                    .enumerate()
                    .map(|(i, (curve, trim))| {
                        let mut edge =
                            Edge::new(vertices[i], vertices[(i + 1) % 4], EdgeCurve::Circle(curve));
                        edge.set_trim(Some(trim));
                        OrientedEdge::new(topo.add_edge(edge), true)
                    })
                    .collect();
                let reverse: Vec<_> = edges
                    .iter()
                    .rev()
                    .map(|e| OrientedEdge::new(e.edge(), false))
                    .collect();
                for winding in [edges, reverse] {
                    let wire = topo.add_wire(Wire::new(winding, true).unwrap());
                    let face = topo.add_face(Face::new(wire, vec![], surface.clone()));
                    let holed = topo.add_face(Face::new(wire, vec![wire], surface.clone()));
                    assert!(
                        crate::classifier::rectangular_torus_domain(
                            &topo,
                            holed,
                            Tolerance::default()
                        )
                        .is_none()
                    );
                    let wrong_surface = FaceSurface::Torus(
                        ToroidalSurface::with_axis(
                            torus.center(),
                            torus.major_radius(),
                            torus.minor_radius() * 1.1,
                            torus.z_axis(),
                        )
                        .unwrap(),
                    );
                    let off_surface = topo.add_face(Face::new(wire, vec![], wrong_surface));
                    assert!(
                        crate::classifier::rectangular_torus_domain(
                            &topo,
                            off_surface,
                            Tolerance::default()
                        )
                        .is_none()
                    );
                    let expected = surface
                        .evaluate(f64::midpoint(u0, u1), f64::midpoint(v0, v1))
                        .unwrap();
                    let actual = sample_face_interior(&topo, face, Tolerance::default()).unwrap();
                    assert!(
                        (actual - expected).length() < 1e-7,
                        "{actual:?} != {expected:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn sample_face_interior_thin_l_frame_lands_in_strip() {
        // L-frame: a side-1.0001 square with a side-1.0 corner notch removed at
        // the origin, leaving a 0.0001-thin strip. The boundary-vertex centroid
        // (~0.667, ~0.667) falls inside the removed notch, so the old
        // centroid-based flip placed the sample outside the face. The sample
        // must instead land in the strip (one coordinate >= 1.0).
        let mut topo = Topology::new();
        let s = 1.0001;
        let n = 1.0;
        let pts = vec![
            Point3::new(n, 0.0, 0.0),
            Point3::new(s, 0.0, 0.0),
            Point3::new(s, s, 0.0),
            Point3::new(0.0, s, 0.0),
            Point3::new(0.0, n, 0.0),
            Point3::new(n, n, 0.0),
        ];
        let wire = make_polygon_wire(&mut topo, &pts, 1e-7).unwrap();
        let face = make_face_from_wire(&mut topo, wire).unwrap();

        let pt = sample_face_interior(&topo, face, Tolerance::default()).unwrap();
        // Strip check (not in the notch)...
        assert!(
            pt.x() >= n - 1e-9 || pt.y() >= n - 1e-9,
            "sample {pt:?} fell in the notch instead of the L-frame strip"
        );
        // ...and a direct interior-membership proof against the L-polygon.
        let frame = plane_frame::PlaneFrame::from_plane_face(Vec3::new(0.0, 0.0, 1.0), &pts);
        let poly2d: Vec<_> = pts.iter().map(|p| frame.project(*p)).collect();
        assert!(
            classify_2d::point_in_polygon_2d(frame.project(pt), &poly2d),
            "sample {pt:?} is not inside the L-frame polygon"
        );
    }

    /// A planar disc bounded by a single closed circle edge, radius `r`,
    /// centred on the origin in the z=0 plane.
    fn unit_disc(topo: &mut Topology, radius: f64) -> FaceId {
        use remus_topology::builder::make_circle_edge;
        use remus_topology::wire::{OrientedEdge, Wire};

        let edge = make_circle_edge(
            topo,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            radius,
            1e-7,
        )
        .unwrap();
        let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
        make_face_from_wire(topo, wire).unwrap()
    }

    #[test]
    fn sample_face_interior_planar_disc_lands_well_clear_of_the_rim() {
        // A planar disc bounded by a single closed circle edge has < 3 boundary
        // vertices, so the point-in-polygon path cannot apply.
        //
        // "Strictly inside" is not enough. This test used to allow anything
        // below r = 1 - 1e-9, which the old sample (one inward offset from the
        // rim, r ~ 1 - 1e-4) satisfied while sitting close enough to the
        // boundary to land ON a coincident opposing wall — where the ray cast
        // that classifies the face is a coin flip. That is exactly how the
        // through-hole plug fuse degenerated into a mesh boolean. Require the
        // sample to be robustly interior instead.
        let mut topo = Topology::new();
        let face = unit_disc(&mut topo, 1.0);

        let pt = sample_face_interior(&topo, face, Tolerance::default()).unwrap();
        let r = pt.x().hypot(pt.y());
        assert!(
            r < 0.5,
            "disc sample (r={r}) hugs the bounding circle; it must be well \
             clear of the rim to classify reliably against a coincident wall"
        );
        assert!(
            pt.z().abs() < 1e-12,
            "disc sample {pt:?} left the face's own plane"
        );
    }

    #[test]
    fn sample_face_interior_disc_clearance_scales_with_the_disc() {
        // The clearance must be a property of the disc, not an absolute
        // offset: a 0.05-radius cap in a matching bore needs the same relative
        // margin as a 50-radius one.
        for radius in [0.05_f64, 1.0, 50.0] {
            let mut topo = Topology::new();
            let face = unit_disc(&mut topo, radius);
            let pt = sample_face_interior(&topo, face, Tolerance::default()).unwrap();
            let r = pt.x().hypot(pt.y());
            assert!(
                r < 0.5 * radius,
                "disc of radius {radius}: sample at r={r} is not robustly interior"
            );
        }
    }

    /// A sample on the part of the cylinder a ruling-and-arc face leaves out
    /// moves into the face's own angular range; where the trim decides no
    /// point of the face (a band `1e-9` tall), the sample is refused, never
    /// returned undecided.
    #[test]
    fn a_ruling_trim_sample_moves_into_the_face_or_refuses() {
        use crate::ruling_trim::tests::chart_face;
        use remus_math::surfaces::CylindricalSurface;
        let surface =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0)
                .unwrap();
        let tol = Tolerance::new();
        let mut topo = Topology::new();
        let narrow = chart_face(
            &mut topo,
            &surface,
            &[&[
                ((0.0, 0.0), (1e-5, 0.0), true),
                ((1e-5, 0.0), (1e-5, 1.0), false),
                ((0.0, 1.0), (1e-5, 1.0), true),
                ((0.0, 1.0), (0.0, 0.0), false),
            ]],
        );
        let rejected = surface.evaluate(6.283_095_3, 0.5);
        let moved = on_ruling_trim(&topo, narrow, rejected, tol).unwrap();
        let (u, v) = surface.project_point(moved);
        assert!(u > 0.0 && u < 1e-5, "{u}");
        assert!((v - 0.5).abs() < 1e-9, "{v}");
        let thin = chart_face(
            &mut topo,
            &surface,
            &[&[
                ((0.0, 0.0), (1.0, 0.0), true),
                ((1.0, 0.0), (1.0, 1e-9), false),
                ((0.0, 1e-9), (1.0, 1e-9), true),
                ((0.0, 1e-9), (0.0, 0.0), false),
            ]],
        );
        let undecided = surface.evaluate(0.5, 5e-10);
        assert!(matches!(
            on_ruling_trim(&topo, thin, undecided, tol),
            Err(AlgoError::ClassificationFailed(_))
        ));
    }

    /// A wall `5e-7` wide, narrower than the ruling trim's slack, is not
    /// read by it, and its chart outlines leave no point clear of both
    /// rulings: the sample off the face is refused, never returned. A
    /// wider wall the ruling trim declines (a tilted rim) gets the sample
    /// decided by its chart outlines, refined when it lies within their
    /// coarse chord error, or the middle of their box.
    #[test]
    fn a_sample_no_trim_decides_is_refused() {
        use crate::ruling_trim::tests::chart_face;
        use remus_math::surfaces::CylindricalSurface;
        let surface =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0)
                .unwrap();
        let tol = Tolerance::new();
        let mut topo = Topology::new();
        let sliver = chart_face(
            &mut topo,
            &surface,
            &[&[
                ((0.0, 0.0), (5e-7, 0.0), true),
                ((5e-7, 0.0), (5e-7, 1.0), false),
                ((0.0, 1.0), (5e-7, 1.0), true),
                ((0.0, 1.0), (0.0, 0.0), false),
            ]],
        );
        let face = topo.face(sliver).unwrap();
        assert!(crate::ruling_trim::RulingTrim::read(&topo, face, tol).is_none());
        let outside = surface.evaluate(6.283_085_807_18, 0.5);
        let outcome = on_ruling_trim(&topo, sliver, outside, tol);
        assert!(
            matches!(outcome, Ok(_) | Err(AlgoError::ClassificationFailed(_))),
            "{outcome:?}"
        );
        if let Ok(point) = outcome {
            let (u, v) = surface.project_point(point);
            assert!(u > 0.0 && u < 5e-7 && v > 0.0 && v < 1.0, "{u} {v}");
        }
        let quarter = chart_face(
            &mut topo,
            &surface,
            &[&[
                ((0.0, 0.0), (1.0, 0.0), true),
                ((1.0, 0.0), (1.0, 1.0), false),
                ((0.0, 1.0), (1.0, 1.0), true),
                ((0.0, 1.0), (0.0, 0.0), false),
            ]],
        );
        let inside = surface.evaluate(0.3, 0.4);
        assert_eq!(
            on_chart_trim(&topo, quarter, &surface, inside, tol).unwrap(),
            inside
        );
        // `2e-4` from a ruling, inside the coarse outline's chord band (its
        // quarter arcs are sampled 24 times, `5e-4` of chord error): kept
        // once the outlines are refined, as main kept it, never refused.
        let beside = surface.evaluate(2e-4, 0.5);
        assert_eq!(
            on_chart_trim(&topo, quarter, &surface, beside, tol).unwrap(),
            beside
        );
        let moved =
            on_chart_trim(&topo, quarter, &surface, surface.evaluate(2.0, 0.5), tol).unwrap();
        let (u, v) = surface.project_point(moved);
        assert!((u - 0.5).abs() < 1e-9 && (v - 0.5).abs() < 1e-9, "{u} {v}");
    }

    /// The re-check's mixed-wire repro through the sample check: a face on
    /// the unit cylinder bounded by a model line from chart `(0, 0)` to
    /// `(0.4, 1)` with tolerance `0.02` and no p-curve, an arc chord and a
    /// ruling that store theirs. A sample well inside is refused, not
    /// decided against a p-curve outline that reads the line's projection
    /// with no bound; with the line storing its p-curve too it is kept.
    #[test]
    fn a_face_whose_wire_mixes_pcurves_and_model_curves_is_refused() {
        use crate::chart_trim::fixtures::{cylinder, pcurve_polygon, straight};
        let tol = Tolerance::new();
        let surface = cylinder();
        let corners = [(0.0, 0.0), (0.4, 1.0), (0.0, 1.0)];
        let sample = surface.evaluate(0.1, 0.7);
        for stored in [false, true] {
            let (mut topo, face, edges) = pcurve_polygon(
                &corners,
                vec![
                    stored.then(|| straight(corners[0], corners[1])),
                    Some(straight(corners[1], corners[2])),
                    Some(straight(corners[2], corners[0])),
                ],
            );
            for &edge in &edges[..2] {
                topo.edge_mut(edge)
                    .unwrap()
                    .set_tolerance(Some(0.02))
                    .unwrap();
            }
            assert!(
                crate::ruling_trim::RulingTrim::read(&topo, topo.face(face).unwrap(), tol)
                    .is_none()
            );
            let outcome = on_chart_trim(&topo, face, &surface, sample, tol);
            if stored {
                assert_eq!(outcome.unwrap(), sample);
            } else {
                assert!(
                    matches!(outcome, Err(AlgoError::ClassificationFailed(_))),
                    "{outcome:?}"
                );
            }
        }
    }

    /// A boss wall notched up one side where a block meets it, the notch
    /// rising past half the wall's height (a block's top face moved up past
    /// the wall's middle): chart `u` in `[0, 3]`, `v` in `[0, 10]`, less
    /// `u` in `[1, 3]` below `v = 7`. The sample and the middle of the
    /// outline's chart box both lie in the notch, off the face. A point of
    /// the face is still found and decided, never a refusal. The bottom rim
    /// is an equal-axis ellipse, which the ruling trim does not read (as a
    /// blend's spline edge is not), so the chart outlines decide.
    #[test]
    fn a_wall_notched_past_its_middle_still_finds_a_point_on_the_face() {
        use crate::ruling_trim::tests::chart_face;
        use remus_math::curves::Ellipse3D;
        use remus_math::surfaces::CylindricalSurface;
        use remus_topology::edge::EdgeCurve;
        let surface =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0)
                .unwrap();
        let tol = Tolerance::new();
        let mut topo = Topology::new();
        let wall = chart_face(
            &mut topo,
            &surface,
            &[&[
                ((0.0, 0.0), (1.0, 0.0), true),
                ((1.0, 0.0), (1.0, 7.0), false),
                ((1.0, 7.0), (3.0, 7.0), true),
                ((3.0, 7.0), (3.0, 10.0), false),
                ((0.0, 10.0), (3.0, 10.0), true),
                ((0.0, 10.0), (0.0, 0.0), false),
            ]],
        );
        let rim_edge = topo
            .wire(topo.face(wall).unwrap().outer_wire())
            .unwrap()
            .edges()[0]
            .edge();
        let rim = topo.edge_mut(rim_edge).unwrap();
        rim.set_curve(EdgeCurve::Ellipse(
            Ellipse3D::new_with_ref(
                surface.origin(),
                surface.axis(),
                surface.radius(),
                surface.radius(),
                surface.x_axis(),
            )
            .unwrap(),
        ));
        rim.set_trim(Some((0.0, 1.0)));
        assert!(
            crate::ruling_trim::RulingTrim::read(&topo, topo.face(wall).unwrap(), tol).is_none()
        );
        let on_wall = |(u, v): (f64, f64)| {
            u > 0.0 && v < 10.0 && ((u < 1.0 && v > 0.0) || (u < 3.0 && v > 7.0))
        };
        for sample in [surface.evaluate(2.0, 5.0), surface.evaluate(1.5, 5.0)] {
            assert!(!on_wall(surface.project_point(sample)));
            let point = on_ruling_trim(&topo, wall, sample, tol).unwrap();
            let (u, v) = surface.project_point(point);
            assert!(on_wall((u, v)), "{u} {v} is off the wall");
        }
        // A sample on the face is kept as it is.
        let inside = surface.evaluate(0.5, 3.0);
        assert_eq!(on_ruling_trim(&topo, wall, inside, tol).unwrap(), inside);
    }

    /// A hole across the middle of a wall: chart `u` in `[0, 3]`, `v` in
    /// `[0, 10]`, less the hole `[0.1, 2.9] × [4, 6]`. The sample, the chart
    /// box's middle and the middle of the outer outline along every column
    /// all lie in the hole; the stretches above and below it are the face.
    /// The bottom rim is an equal-axis ellipse, so the chart outlines decide.
    #[test]
    fn a_wall_holed_across_its_middle_still_finds_a_point_on_the_face() {
        use crate::ruling_trim::tests::chart_face;
        use remus_math::curves::Ellipse3D;
        use remus_math::surfaces::CylindricalSurface;
        use remus_topology::edge::EdgeCurve;
        let surface =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0)
                .unwrap();
        let tol = Tolerance::new();
        let mut topo = Topology::new();
        let wall = chart_face(
            &mut topo,
            &surface,
            &[
                &[
                    ((0.0, 0.0), (3.0, 0.0), true),
                    ((3.0, 0.0), (3.0, 10.0), false),
                    ((0.0, 10.0), (3.0, 10.0), true),
                    ((0.0, 10.0), (0.0, 0.0), false),
                ],
                &[
                    ((0.1, 4.0), (0.1, 6.0), false),
                    ((0.1, 6.0), (2.9, 6.0), true),
                    ((2.9, 6.0), (2.9, 4.0), false),
                    ((0.1, 4.0), (2.9, 4.0), true),
                ],
            ],
        );
        let rim_edge = topo
            .wire(topo.face(wall).unwrap().outer_wire())
            .unwrap()
            .edges()[0]
            .edge();
        let rim = topo.edge_mut(rim_edge).unwrap();
        rim.set_curve(EdgeCurve::Ellipse(
            Ellipse3D::new_with_ref(
                surface.origin(),
                surface.axis(),
                surface.radius(),
                surface.radius(),
                surface.x_axis(),
            )
            .unwrap(),
        ));
        rim.set_trim(Some((0.0, 3.0)));
        assert!(
            crate::ruling_trim::RulingTrim::read(&topo, topo.face(wall).unwrap(), tol).is_none()
        );
        let on_wall = |(u, v): (f64, f64)| {
            u > 0.0 && u < 3.0 && v > 0.0 && v < 10.0 && !(u > 0.1 && u < 2.9 && v > 4.0 && v < 6.0)
        };
        let sample = surface.evaluate(1.5, 5.0);
        assert!(!on_wall(surface.project_point(sample)));
        let point = on_ruling_trim(&topo, wall, sample, tol).unwrap();
        let (u, v) = surface.project_point(point);
        assert!(on_wall((u, v)), "{u} {v} is off the wall");
    }

    /// The hole-aware column scan only adds candidates after the outer-only
    /// ones; it never loses a point those decide. A radius-10 wall, chart
    /// `[0, 3] × [0, 10]`, every edge stated at tolerance `0.1`, holed by
    /// `[0.1, 2.9] × [0.15, 4]`, by `[1.45, 1.55] × [4.9, 5.1]` over the box
    /// middle, and beside each scan column `uₖ` by `[uₖ + 0.007, uₖ + 0.03] ×
    /// [6.9, 7.1]`. The outer outline's middle on each column, `(uₖ, 5)`, is
    /// on the face and clear of every loop. The face's own stretches on a
    /// column end at the first hole: their middles, `(uₖ, 0.075)` and
    /// `(uₖ, 7)`, lie within the tolerance of the rim and of the column's
    /// hole, so on their own they decide nothing.
    #[test]
    fn a_hole_aware_column_scan_keeps_the_outer_outline_middles() {
        use crate::ruling_trim::tests::chart_face;
        use remus_math::curves::Ellipse3D;
        use remus_math::surfaces::CylindricalSurface;
        use remus_topology::edge::EdgeCurve;
        let surface =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 10.0)
                .unwrap();
        let tol = Tolerance::new();
        let rectangle = |(a, b): (f64, f64), (c, d): (f64, f64)| {
            vec![
                ((a, c), (a, d), false),
                ((a, d), (b, d), true),
                ((b, d), (b, c), false),
                ((a, c), (b, c), true),
            ]
        };
        let outer = vec![
            ((0.0, 0.0), (3.0, 0.0), true),
            ((3.0, 0.0), (3.0, 10.0), false),
            ((0.0, 10.0), (3.0, 10.0), true),
            ((0.0, 10.0), (0.0, 0.0), false),
        ];
        #[allow(clippy::cast_precision_loss)]
        let columns: Vec<f64> = (0..SCAN_COLUMNS)
            .map(|k| 3.0 * (k as f64 + 0.5) / SCAN_COLUMNS as f64)
            .collect();
        let mut loops = vec![
            outer,
            rectangle((0.1, 2.9), (0.15, 4.0)),
            rectangle((1.45, 1.55), (4.9, 5.1)),
        ];
        loops.extend(
            columns
                .iter()
                .map(|&u| rectangle((u + 0.007, u + 0.03), (6.9, 7.1))),
        );
        let chains: Vec<&[_]> = loops.iter().map(Vec::as_slice).collect();
        let mut topo = Topology::new();
        let wall = chart_face(&mut topo, &surface, &chains);
        let face = topo.face(wall).unwrap().clone();
        let edges: Vec<_> = std::iter::once(face.outer_wire())
            .chain(face.inner_wires().iter().copied())
            .flat_map(|wire| {
                topo.wire(wire)
                    .unwrap()
                    .edges()
                    .iter()
                    .map(remus_topology::OrientedEdge::edge)
                    .collect::<Vec<_>>()
            })
            .collect();
        for &edge in &edges {
            topo.edge_mut(edge)
                .unwrap()
                .set_tolerance(Some(0.1))
                .unwrap();
        }
        let rim = topo.edge_mut(edges[0]).unwrap();
        rim.set_curve(EdgeCurve::Ellipse(
            Ellipse3D::new_with_ref(
                surface.origin(),
                surface.axis(),
                surface.radius(),
                surface.radius(),
                surface.x_axis(),
            )
            .unwrap(),
        ));
        rim.set_trim(Some((0.0, 3.0)));
        assert!(
            crate::ruling_trim::RulingTrim::read(&topo, topo.face(wall).unwrap(), tol).is_none()
        );
        let sample = surface.evaluate(1.5, 5.0);
        let point = on_ruling_trim(&topo, wall, sample, tol).unwrap();
        let (u, v) = surface.project_point(point);
        assert!(
            columns.iter().any(|&c| (u - c).abs() <= 1e-9) && (v - 5.0).abs() <= 1e-9,
            "{u} {v} is not an outer outline middle"
        );
    }

    /// A boundary ruling whose stated tolerance is `0.002001` (its p-curve
    /// may bow `0.002` into the face): a sample `0.001005` from it clears the
    /// chart outlines' own chord band but not the ruling's tolerance, so it
    /// is never decided on the face. The bottom rim is an equal-axis ellipse,
    /// which the ruling trim does not read, so the chart outlines decide.
    #[test]
    fn a_sample_within_a_boundary_tolerance_is_not_decided() {
        use crate::ruling_trim::tests::chart_face;
        use remus_math::curves::Ellipse3D;
        use remus_math::surfaces::CylindricalSurface;
        use remus_topology::edge::EdgeCurve;
        let surface =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0)
                .unwrap();
        let tol = Tolerance::new();
        let mut topo = Topology::new();
        let patch = chart_face(
            &mut topo,
            &surface,
            &[&[
                ((0.0, 0.0), (1.0, 0.0), true),
                ((1.0, 0.0), (1.0, 10.0), false),
                ((0.0, 10.0), (1.0, 10.0), true),
                ((0.0, 10.0), (0.0, 0.0), false),
            ]],
        );
        let edges: Vec<_> = topo
            .wire(topo.face(patch).unwrap().outer_wire())
            .unwrap()
            .edges()
            .iter()
            .map(remus_topology::wire::OrientedEdge::edge)
            .collect();
        let rim = topo.edge_mut(edges[0]).unwrap();
        rim.set_curve(EdgeCurve::Ellipse(
            Ellipse3D::new_with_ref(
                surface.origin(),
                surface.axis(),
                surface.radius(),
                surface.radius(),
                surface.x_axis(),
            )
            .unwrap(),
        ));
        rim.set_trim(Some((0.0, 1.0)));
        topo.edge_mut(edges[3])
            .unwrap()
            .set_tolerance(Some(0.002_001))
            .unwrap();
        let face = topo.face(patch).unwrap();
        assert!(crate::ruling_trim::RulingTrim::read(&topo, face, tol).is_none());
        let sample = surface.evaluate(0.001_005, 5.0);
        let outcome = on_ruling_trim(&topo, patch, sample, tol);
        assert!(
            matches!(outcome, Ok(_) | Err(AlgoError::ClassificationFailed(_))),
            "{outcome:?}"
        );
        if let Ok(point) = outcome {
            let (u, v) = surface.project_point(point);
            assert!(u > 0.002_001 && u < 1.0 && v > 0.0 && v < 10.0, "{u} {v}");
        }
    }

    /// The re-check's repro: a unit-cylinder patch between the rulings at
    /// `u = ±acos(0.1)`, whose rims are stored as straight chords at
    /// `x = 0.1` with p-curves running the other way round, through
    /// `u = π`, within their stated tolerance `1.101` (the chord lies `1.1`
    /// from that arc). The projected outline encloses the short side through
    /// `u = 0` and the p-curves the long side: no sample is decided on the
    /// face, and none on the short side is returned.
    #[test]
    fn a_sample_the_pcurves_exclude_is_never_returned() {
        use remus_math::curves2d::{Curve2D, Line2D};
        use remus_math::surfaces::CylindricalSurface;
        use remus_math::vec::{Point2, Vec2};
        use remus_topology::edge::{Edge, EdgeCurve};
        use remus_topology::face::{Face, FaceSurface};
        use remus_topology::pcurve::PCurve;
        use remus_topology::vertex::Vertex;
        use remus_topology::wire::{OrientedEdge, Wire};
        let surface =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0)
                .unwrap();
        let tol = Tolerance::new();
        let (ua, ub) = (0.1_f64.acos(), std::f64::consts::TAU - 0.1_f64.acos());
        let corners = [(ua, 0.0), (ub, 0.0), (ub, 10.0), (ua, 10.0)];
        let mut topo = Topology::new();
        let vertices: Vec<_> = corners
            .iter()
            .map(|&(u, v)| topo.add_vertex(Vertex::new(surface.evaluate(u, v), 1e-7)))
            .collect();
        let mut edges = Vec::new();
        for k in 0..4 {
            let mut edge = Edge::new(vertices[k], vertices[(k + 1) % 4], EdgeCurve::Line);
            if k % 2 == 0 {
                edge.set_tolerance(Some(1.101)).unwrap();
            }
            edges.push(topo.add_edge(edge));
        }
        let wire = topo.add_wire(
            Wire::new(
                edges.iter().map(|&e| OrientedEdge::new(e, true)).collect(),
                true,
            )
            .unwrap(),
        );
        let patch = topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Cylinder(surface.clone()),
        ));
        for k in 0..4 {
            let (a, b) = (corners[k], corners[(k + 1) % 4]);
            let (start, end) = (Point2::new(a.0, a.1), Point2::new(b.0, b.1));
            let line = Line2D::new(start, Vec2::new(b.0 - a.0, b.1 - a.1)).unwrap();
            let length = (end - start).length();
            topo.set_pcurve(
                edges[k],
                patch,
                PCurve::new(Curve2D::Line(line), 0.0, length),
            )
            .unwrap();
        }
        // The rims' chords: every point within the stated tolerance of the
        // p-curves' arc through `u = π`.
        for k in 0..=20 {
            let chord = surface.evaluate(ua, 0.0)
                + (surface.evaluate(ub, 0.0) - surface.evaluate(ua, 0.0)) * (f64::from(k) / 20.0);
            let arc = (0..=2000)
                .map(|j| {
                    (surface.evaluate((ub - ua).mul_add(f64::from(j) / 2000.0, ua), 0.0) - chord)
                        .length()
                })
                .fold(f64::INFINITY, f64::min);
            assert!(arc <= 1.101, "{arc}");
        }
        let face = topo.face(patch).unwrap();
        assert!(crate::ruling_trim::RulingTrim::read(&topo, face, tol).is_none());
        for sample in [
            surface.evaluate(0.0, 5.0),
            surface.evaluate(std::f64::consts::PI, 5.0),
        ] {
            let outcome = on_ruling_trim(&topo, patch, sample, tol);
            assert!(
                matches!(outcome, Err(AlgoError::ClassificationFailed(_))),
                "{outcome:?}"
            );
        }
        assert!(matches!(
            sample_face_interior(&topo, patch, tol),
            Err(AlgoError::ClassificationFailed(_))
        ));
        // With the rims' tolerances cleared (inconsistent data, below the
        // band's abstention), the p-curves alone still keep every point of
        // the short side off the face, and the projection every point of
        // the long side.
        topo.edge_mut(edges[0])
            .unwrap()
            .set_tolerance(None)
            .unwrap();
        topo.edge_mut(edges[2])
            .unwrap()
            .set_tolerance(None)
            .unwrap();
        for sample in [
            surface.evaluate(0.0, 5.0),
            surface.evaluate(std::f64::consts::PI, 5.0),
        ] {
            let outcome = on_ruling_trim(&topo, patch, sample, tol);
            assert!(
                matches!(outcome, Err(AlgoError::ClassificationFailed(_))),
                "{outcome:?}"
            );
        }
    }
}
