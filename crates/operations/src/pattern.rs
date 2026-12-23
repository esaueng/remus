// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Pattern operations: linear and circular arrays of solids.
//!
//! Creates multiple copies of a solid arranged in a pattern.

use remus_math::compact_sort::CompactSort;
use remus_math::mat::Mat4;
use remus_math::tolerance::Tolerance;
use remus_math::vec::Vec3;
use remus_topology::Topology;
use remus_topology::compound::{Compound, CompoundId};
use remus_topology::solid::SolidId;

use crate::copy::{CopiedSolidEntities, copy_solid_with_entity_map};
use crate::evolution::EvolutionMap;
use crate::transform::transform_solid;

/// Dimensionless floor below which an intersection is indistinguishable from
/// contact at the patterned pair's scale.
const MATERIAL_OVERLAP_RELATIVE_FLOOR: f64 = 1e-9;

#[cfg(test)]
thread_local! {
    static OVERLAP_SCRATCH_CLONES: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// Provenance bookkeeping shared by every pattern.
///
/// A pattern instance is a copy, so its faces map to the source body's faces by
/// construction — there is nothing to infer, and geometric matching could not
/// tell the instances apart anyway (they are congruent by definition).
///
/// The source solid is itself the first element of every pattern, so its faces
/// are recorded as modified into themselves; each copy's faces are new geometry
/// generated from the source face they were copied from.
///
/// Edges and vertices ride the same copy-time correspondence: the tracker's
/// `edge_copies` / `vertex_copies` pairs are `(source index, copy index)` by
/// construction, never by coordinate matching. The original instance's
/// boundary entities are accounted for as modified-into-themselves at journal
/// time, mirroring the face map, so no `Preserved` claim is fabricated for
/// moved copies and no face/edge/vertex index collides across kinds (each
/// journals under its own [`EntityKey`](remus_topology::journal::EntityKey)
/// kind).
struct PatternTracker {
    evo: EvolutionMap,
    source_edges: Vec<usize>,
    source_vertices: Vec<usize>,
    edge_copies: Vec<(usize, usize)>,
    vertex_copies: Vec<(usize, usize)>,
}

/// Full copy-time lineage for one pattern build: the legacy face map plus the
/// edge/vertex correspondence the journal needs for total history.
///
/// `source_edges` / `source_vertices` are the pre-build source indices (the
/// original instance, unchanged). `edge_copies` / `vertex_copies` are
/// `(source, copy)` pairs in sorted order, one per copied entity per instance.
#[derive(Debug, Clone, Default)]
pub(crate) struct PatternEntityHistory {
    /// Legacy face lineage: original faces modified-into-themselves, copies
    /// generated from their source face.
    pub map: EvolutionMap,
    /// Pre-build source edge indices (original instance).
    pub source_edges: Vec<usize>,
    /// Pre-build source vertex indices (original instance).
    pub source_vertices: Vec<usize>,
    /// `(source, copy)` edge pairs, sorted, by construction.
    pub edge_copies: Vec<(usize, usize)>,
    /// `(source, copy)` vertex pairs, sorted, by construction.
    pub vertex_copies: Vec<(usize, usize)>,
}

impl PatternTracker {
    fn new(topo: &Topology, solid: SolidId) -> Result<Self, crate::OperationsError> {
        let mut evo = EvolutionMap::exact();
        for fid in remus_topology::explorer::solid_faces(topo, solid)? {
            evo.add_modified(fid.index(), fid.index());
        }
        let mut source_edges: Vec<usize> = remus_topology::explorer::solid_edges(topo, solid)?
            .into_iter()
            .map(remus_topology::arena::Id::index)
            .collect();
        source_edges.compact_sort_unstable();
        let mut source_vertices: Vec<usize> =
            remus_topology::explorer::solid_vertices(topo, solid)?
                .into_iter()
                .map(remus_topology::arena::Id::index)
                .collect();
        source_vertices.compact_sort_unstable();
        Ok(Self {
            evo,
            source_edges,
            source_vertices,
            edge_copies: Vec::new(),
            vertex_copies: Vec::new(),
        })
    }

    fn record_instance(&mut self, copied: &CopiedSolidEntities) {
        let mut sources: Vec<usize> = copied.face_map.keys().copied().collect();
        sources.compact_sort_unstable();
        for src in sources {
            let dst = copied.face_map[&src].index();
            self.evo.add_generated(src, dst);
        }
        let mut edge_sources: Vec<usize> = copied.edge_map.keys().copied().collect();
        edge_sources.compact_sort_unstable();
        for src in edge_sources {
            self.edge_copies.push((src, copied.edge_map[&src].index()));
        }
        let mut vertex_sources: Vec<usize> = copied.vertex_map.keys().copied().collect();
        vertex_sources.compact_sort_unstable();
        for src in vertex_sources {
            self.vertex_copies
                .push((src, copied.vertex_map[&src].index()));
        }
    }

    fn into_history(self) -> PatternEntityHistory {
        PatternEntityHistory {
            map: self.evo,
            source_edges: self.source_edges,
            source_vertices: self.source_vertices,
            edge_copies: self.edge_copies,
            vertex_copies: self.vertex_copies,
        }
    }
}

/// Create a linear pattern of a solid.
///
/// Produces `count` copies of the solid, each offset from the previous
/// by `spacing` along `direction`. The original solid is included as
/// the first element.
///
/// Returns a compound containing all copies.
///
/// # Errors
///
/// Returns an error if `count < 1`, `spacing` is non-positive, the direction
/// is zero-length, copy/transform fails, or two instances have a material
/// overlap. Touching instances remain supported.
pub fn linear_pattern(
    topo: &mut Topology,
    solid: SolidId,
    direction: Vec3,
    spacing: f64,
    count: usize,
) -> Result<CompoundId, crate::OperationsError> {
    linear_pattern_with_evolution(topo, solid, direction, spacing, count).map(|(c, _)| c)
}

/// [`linear_pattern`], additionally reporting where every instance face came
/// from.
///
/// The map is [`EvolutionOrigin::Construction`](crate::evolution::EvolutionOrigin::Construction):
/// a copy knows its own correspondence, so nothing here is inferred.
///
/// # Errors
///
/// Same as [`linear_pattern`].
pub fn linear_pattern_with_evolution(
    topo: &mut Topology,
    solid: SolidId,
    direction: Vec3,
    spacing: f64,
    count: usize,
) -> Result<(CompoundId, EvolutionMap), crate::OperationsError> {
    linear_pattern_with_entity_history(topo, solid, direction, spacing, count)
        .map(|(compound, history)| (compound, history.map))
}

/// [`linear_pattern`] with total copy-time lineage: the legacy face map plus
/// the edge/vertex `(source, copy)` correspondence the journal needs.
///
/// `source_edges` / `source_vertices` are the pre-build source indices;
/// `edge_copies` / `vertex_copies` are sorted `(source, copy)` pairs by
/// construction, never by coordinate matching.
pub(crate) fn linear_pattern_with_entity_history(
    topo: &mut Topology,
    solid: SolidId,
    direction: Vec3,
    spacing: f64,
    count: usize,
) -> Result<(CompoundId, PatternEntityHistory), crate::OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        linear_pattern_full_impl(topo, solid, direction, spacing, count)
    })
}

fn linear_pattern_full_impl(
    topo: &mut Topology,
    solid: SolidId,
    direction: Vec3,
    spacing: f64,
    count: usize,
) -> Result<(CompoundId, PatternEntityHistory), crate::OperationsError> {
    let tol = Tolerance::new();

    if count < 1 {
        return Err(crate::OperationsError::InvalidInput {
            reason: "pattern count must be at least 1".into(),
        });
    }
    if !spacing.is_finite() || spacing <= tol.linear {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!("pattern spacing must be finite and positive, got {spacing}"),
        });
    }

    let dir = direction.normalize()?;

    let mut tracker = PatternTracker::new(topo, solid)?;
    let mut solids = Vec::with_capacity(count);
    solids.push(solid);

    for i in 1..count {
        let copied = copy_solid_with_entity_map(topo, solid)?;
        let copy = copied.solid;
        tracker.record_instance(&copied);
        #[allow(clippy::cast_precision_loss)]
        let offset = dir * (spacing * i as f64);
        let matrix = Mat4::translation(offset.x(), offset.y(), offset.z());
        transform_solid(topo, copy, &matrix)?;
        solids.push(copy);
    }

    finish_pattern(topo, solids, tracker)
}

/// Create a circular pattern of a solid.
///
/// Produces `count` copies arrayed around an axis, evenly spaced over
/// a full 360 degrees. The original solid is included as the first element.
///
/// Returns a compound containing all copies.
///
/// # Errors
///
/// Returns an error if `count < 2`, the axis is zero-length, copy/transform
/// fails, or two instances have a material overlap. Touching instances remain
/// supported.
pub fn circular_pattern(
    topo: &mut Topology,
    solid: SolidId,
    axis_direction: Vec3,
    count: usize,
) -> Result<CompoundId, crate::OperationsError> {
    circular_pattern_with_evolution(topo, solid, axis_direction, count).map(|(c, _)| c)
}

/// [`circular_pattern`], additionally reporting where every instance face came
/// from. Exact by construction; see [`linear_pattern_with_evolution`].
///
/// # Errors
///
/// Same as [`circular_pattern`].
pub fn circular_pattern_with_evolution(
    topo: &mut Topology,
    solid: SolidId,
    axis_direction: Vec3,
    count: usize,
) -> Result<(CompoundId, EvolutionMap), crate::OperationsError> {
    circular_pattern_with_entity_history(topo, solid, axis_direction, count)
        .map(|(compound, history)| (compound, history.map))
}

/// [`circular_pattern`] with total copy-time lineage: the legacy face map plus
/// the edge/vertex `(source, copy)` correspondence the journal needs.
///
/// `source_edges` / `source_vertices` are the pre-build source indices;
/// `edge_copies` / `vertex_copies` are sorted `(source, copy)` pairs by
/// construction, never by coordinate matching.
pub(crate) fn circular_pattern_with_entity_history(
    topo: &mut Topology,
    solid: SolidId,
    axis_direction: Vec3,
    count: usize,
) -> Result<(CompoundId, PatternEntityHistory), crate::OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        circular_pattern_full_impl(topo, solid, axis_direction, count)
    })
}

fn circular_pattern_full_impl(
    topo: &mut Topology,
    solid: SolidId,
    axis_direction: Vec3,
    count: usize,
) -> Result<(CompoundId, PatternEntityHistory), crate::OperationsError> {
    if count < 2 {
        return Err(crate::OperationsError::InvalidInput {
            reason: "circular pattern needs at least 2 copies".into(),
        });
    }

    let axis = axis_direction.normalize()?;

    let mut tracker = PatternTracker::new(topo, solid)?;
    let mut solids = Vec::with_capacity(count);
    solids.push(solid);

    #[allow(clippy::cast_precision_loss)]
    let angle_step = 2.0 * std::f64::consts::PI / (count as f64);

    for i in 1..count {
        let copied = copy_solid_with_entity_map(topo, solid)?;
        let copy = copied.solid;
        tracker.record_instance(&copied);
        #[allow(clippy::cast_precision_loss)]
        let angle = angle_step * (i as f64);

        let matrix = rotation_matrix(axis, angle);
        transform_solid(topo, copy, &matrix)?;
        solids.push(copy);
    }

    finish_pattern(topo, solids, tracker)
}

/// Create a 2D grid pattern of a solid.
///
/// Produces `count_x × count_y` copies arranged in a rectangular grid.
/// Each row is offset by `spacing_x` along `dir_x`, each column by
/// `spacing_y` along `dir_y`. The original solid occupies position (0, 0).
///
/// Returns a compound containing all copies.
///
/// # Errors
///
/// Returns an error if either count is less than 1, either spacing is
/// non-positive, either direction is zero-length, copy/transform fails, or
/// two instances have a material overlap. Touching instances remain supported.
#[allow(clippy::too_many_arguments)]
pub fn grid_pattern(
    topo: &mut Topology,
    solid: SolidId,
    dir_x: Vec3,
    dir_y: Vec3,
    spacing_x: f64,
    spacing_y: f64,
    count_x: usize,
    count_y: usize,
) -> Result<CompoundId, crate::OperationsError> {
    grid_pattern_with_evolution(
        topo, solid, dir_x, dir_y, spacing_x, spacing_y, count_x, count_y,
    )
    .map(|(c, _)| c)
}

/// [`grid_pattern`], additionally reporting where every instance face came
/// from. Exact by construction; see [`linear_pattern_with_evolution`].
///
/// # Errors
///
/// Same as [`grid_pattern`].
#[allow(clippy::too_many_arguments)]
pub fn grid_pattern_with_evolution(
    topo: &mut Topology,
    solid: SolidId,
    dir_x: Vec3,
    dir_y: Vec3,
    spacing_x: f64,
    spacing_y: f64,
    count_x: usize,
    count_y: usize,
) -> Result<(CompoundId, EvolutionMap), crate::OperationsError> {
    grid_pattern_with_entity_history(
        topo, solid, dir_x, dir_y, spacing_x, spacing_y, count_x, count_y,
    )
    .map(|(compound, history)| (compound, history.map))
}

/// [`grid_pattern`] with total copy-time lineage: the legacy face map plus
/// the edge/vertex `(source, copy)` correspondence the journal needs.
///
/// `source_edges` / `source_vertices` are the pre-build source indices;
/// `edge_copies` / `vertex_copies` are sorted `(source, copy)` pairs by
/// construction, never by coordinate matching.
#[allow(clippy::too_many_arguments)]
pub(crate) fn grid_pattern_with_entity_history(
    topo: &mut Topology,
    solid: SolidId,
    dir_x: Vec3,
    dir_y: Vec3,
    spacing_x: f64,
    spacing_y: f64,
    count_x: usize,
    count_y: usize,
) -> Result<(CompoundId, PatternEntityHistory), crate::OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        grid_pattern_full_impl(
            topo, solid, dir_x, dir_y, spacing_x, spacing_y, count_x, count_y,
        )
    })
}

#[allow(clippy::too_many_arguments)]
fn grid_pattern_full_impl(
    topo: &mut Topology,
    solid: SolidId,
    dir_x: Vec3,
    dir_y: Vec3,
    spacing_x: f64,
    spacing_y: f64,
    count_x: usize,
    count_y: usize,
) -> Result<(CompoundId, PatternEntityHistory), crate::OperationsError> {
    let tol = Tolerance::new();

    if count_x < 1 || count_y < 1 {
        return Err(crate::OperationsError::InvalidInput {
            reason: "grid pattern counts must be at least 1".into(),
        });
    }
    if !spacing_x.is_finite() || spacing_x <= tol.linear {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!("grid spacing_x must be finite and positive, got {spacing_x}"),
        });
    }
    if !spacing_y.is_finite() || spacing_y <= tol.linear {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!("grid spacing_y must be finite and positive, got {spacing_y}"),
        });
    }

    let dx = dir_x.normalize()?;
    let dy = dir_y.normalize()?;

    if dx.cross(dy).length() < tol.linear {
        return Err(crate::OperationsError::InvalidInput {
            reason: "dir_x and dir_y must not be parallel".into(),
        });
    }

    let mut tracker = PatternTracker::new(topo, solid)?;
    let mut solids = Vec::with_capacity(count_x * count_y);

    for iy in 0..count_y {
        for ix in 0..count_x {
            if ix == 0 && iy == 0 {
                solids.push(solid);
                continue;
            }

            let copied = copy_solid_with_entity_map(topo, solid)?;
            let copy = copied.solid;
            tracker.record_instance(&copied);

            #[allow(clippy::cast_precision_loss)]
            let offset = dx * (spacing_x * ix as f64) + dy * (spacing_y * iy as f64);

            let matrix = Mat4::translation(offset.x(), offset.y(), offset.z());
            transform_solid(topo, copy, &matrix)?;
            solids.push(copy);
        }
    }

    finish_pattern(topo, solids, tracker)
}

fn finish_pattern(
    topo: &mut Topology,
    solids: Vec<SolidId>,
    tracker: PatternTracker,
) -> Result<(CompoundId, PatternEntityHistory), crate::OperationsError> {
    refuse_material_overlap(topo, &solids)?;
    Ok((
        topo.add_compound(Compound::new(solids)),
        tracker.into_history(),
    ))
}

/// Refuse a pattern that would silently represent intersecting material as
/// independent compound members. The boolean runs on a scratch clone so the
/// overlap probe itself cannot leak topology or contaminate provenance.
fn refuse_material_overlap(
    topo: &Topology,
    solids: &[SolidId],
) -> Result<(), crate::OperationsError> {
    let tolerance = Tolerance::new();
    let boxes = solids
        .iter()
        .map(|&solid| crate::measure::conservative_solid_bounding_box(topo, solid))
        .collect::<Result<Vec<_>, _>>()?;
    let mut sweep_order = (0..solids.len()).collect::<Vec<_>>();
    sweep_order.compact_sort_by(|&left, &right| {
        boxes[left]
            .min
            .x()
            .total_cmp(&boxes[right].min.x())
            .then_with(|| left.cmp(&right))
    });
    // Disjoint and touching instances need only their conservative boxes.
    // Defer copying the document until a pair needs an exact material probe;
    // reuse that one scratch topology for every surviving pair.
    let mut scratch = None;
    let context = remus_math::context::OperationContext::new()
        .with_fallback(remus_math::context::FallbackPolicy::ExactOnly);

    for (sweep_position, &first) in sweep_order.iter().enumerate() {
        for &second in &sweep_order[(sweep_position + 1)..] {
            let a = boxes[first];
            let b = boxes[second];
            if b.min.x() - a.max.x() > tolerance.linear {
                break;
            }
            let overlap = [
                a.max.x().min(b.max.x()) - a.min.x().max(b.min.x()),
                a.max.y().min(b.max.y()) - a.min.y().max(b.min.y()),
                a.max.z().min(b.max.z()) - a.min.z().max(b.min.z()),
            ];
            if overlap.into_iter().any(|extent| extent <= tolerance.linear) {
                continue;
            }

            let scratch = scratch.get_or_insert_with(|| {
                #[cfg(test)]
                OVERLAP_SCRATCH_CLONES.with(|count| count.set(count.get() + 1));
                topo.clone()
            });
            let intersection = match crate::boolean::boolean_with_context(
                scratch,
                crate::boolean::BooleanOp::Intersect,
                solids[first],
                solids[second],
                &context,
            ) {
                Ok(outcome) => outcome.solid,
                Err(crate::OperationsError::EmptyResult { .. }) => continue,
                Err(error) => return Err(error),
            };
            let overlap_volume = crate::measure::solid_volume(scratch, intersection, 0.1)?;
            let pair_box = a.union(b);
            let diagonal = (pair_box.max - pair_box.min).length();
            let threshold = diagonal * diagonal * diagonal * MATERIAL_OVERLAP_RELATIVE_FLOOR;
            if overlap_volume > threshold {
                let (first, second) = if first < second {
                    (first, second)
                } else {
                    (second, first)
                };
                return Err(crate::OperationsError::PatternInstancesOverlap {
                    first,
                    second,
                    overlap_volume,
                    threshold,
                });
            }
        }
    }
    Ok(())
}

/// Build a rotation matrix for a given axis and angle (Rodrigues' formula).
pub(crate) fn rotation_matrix(axis: Vec3, angle: f64) -> Mat4 {
    let cos_a = angle.cos();
    let sin_a = angle.sin();
    let omc = 1.0 - cos_a;
    let ax = axis.x();
    let ay = axis.y();
    let az = axis.z();

    Mat4([
        [
            omc.mul_add(ax * ax, cos_a),
            ax.mul_add(ay * omc, -(sin_a * az)),
            ax.mul_add(az * omc, sin_a * ay),
            0.0,
        ],
        [
            ax.mul_add(ay * omc, sin_a * az),
            omc.mul_add(ay * ay, cos_a),
            ay.mul_add(az * omc, -(sin_a * ax)),
            0.0,
        ],
        [
            ax.mul_add(az * omc, -(sin_a * ay)),
            ay.mul_add(az * omc, sin_a * ax),
            omc.mul_add(az * az, cos_a),
            0.0,
        ],
        [0.0, 0.0, 0.0, 1.0],
    ])
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use remus_math::tolerance::Tolerance;
    use remus_math::vec::Vec3;
    use remus_topology::Topology;

    use super::*;

    fn live_counts(topo: &Topology) -> [usize; 8] {
        [
            topo.num_vertices(),
            topo.num_edges(),
            topo.num_wires(),
            topo.num_faces(),
            topo.num_shells(),
            topo.num_solids(),
            topo.num_compounds(),
            topo.num_compsolids(),
        ]
    }

    fn assert_near(actual: f64, expected: f64, tolerance: f64, label: &str) {
        assert!(
            (actual - expected).abs() <= tolerance,
            "{label}: expected {expected:e} +/- {tolerance:e}, got {actual:e}"
        );
    }

    #[test]
    fn linear_pattern_refuses_measured_overlap_and_rolls_back_across_scale() {
        for scale in [1e-3, 1.0, 1e3] {
            let mut topo = Topology::new();
            let side = 20.0 * scale;
            let solid = crate::primitives::make_box(&mut topo, side, side, side).unwrap();
            let counts_before = live_counts(&topo);
            OVERLAP_SCRATCH_CLONES.with(|count| count.set(0));

            let error = linear_pattern(&mut topo, solid, Vec3::new(1.0, 0.0, 0.0), 10.0 * scale, 2)
                .unwrap_err();

            assert_eq!(OVERLAP_SCRATCH_CLONES.with(std::cell::Cell::get), 1);

            match error {
                crate::OperationsError::PatternInstancesOverlap {
                    first,
                    second,
                    overlap_volume,
                    threshold,
                } => {
                    assert_eq!((first, second), (0, 1));
                    let oracle = 10.0 * 20.0 * 20.0 * scale.powi(3);
                    assert_near(overlap_volume, oracle, oracle * 1e-9, "intersection volume");
                    assert!(overlap_volume > threshold);
                }
                other => assert!(
                    matches!(
                        other,
                        crate::OperationsError::PatternInstancesOverlap { .. }
                    ),
                    "expected typed pattern-overlap refusal, got {other}"
                ),
            }

            assert_eq!(
                live_counts(&topo),
                counts_before,
                "a refused pattern must retire every staged copy"
            );
            assert!(
                topo.solid(solid).is_ok(),
                "the input handle must survive rollback"
            );
            let source_volume = crate::measure::solid_volume(&topo, solid, 0.1).unwrap();
            assert_near(
                source_volume,
                side.powi(3),
                side.powi(3) * 1e-9,
                "source volume",
            );
        }
    }

    #[test]
    fn linear_pattern_keeps_touching_and_disjoint_instances() {
        for scale in [1e-3, 1.0, 1e3] {
            for spacing_factor in [1.0, 1.5] {
                let mut topo = Topology::new();
                let side = 20.0 * scale;
                let solid = crate::primitives::make_box(&mut topo, side, side, side).unwrap();
                let compound = linear_pattern(
                    &mut topo,
                    solid,
                    Vec3::new(1.0, 0.0, 0.0),
                    side * spacing_factor,
                    2,
                )
                .unwrap();
                assert_eq!(topo.compound(compound).unwrap().solids().len(), 2);
            }
        }
    }

    #[test]
    fn pattern_without_material_candidates_never_copies_unrelated_topology() {
        for direction in [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        ] {
            for spacing in [1.0, 1.5] {
                let mut topo = Topology::new();
                for _ in 0..128 {
                    crate::primitives::make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();
                }
                let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
                OVERLAP_SCRATCH_CLONES.with(|count| count.set(0));

                let compound = linear_pattern(&mut topo, solid, direction, spacing, 10).unwrap();

                assert_eq!(topo.compound(compound).unwrap().solids().len(), 10);
                assert_eq!(
                    OVERLAP_SCRATCH_CLONES.with(std::cell::Cell::get),
                    0,
                    "box-rejected pairs must not copy unrelated topology"
                );
            }
        }
    }

    #[test]
    fn pattern_separated_parallel_boxes_share_one_isolated_probe() {
        let mut topo = Topology::new();
        let mut solids = Vec::new();
        // All three world bounds overlap. The short face normal proves
        // separation because sqrt(2) units exceed the half-unit width.
        for index in 0..3 {
            let solid = crate::primitives::make_box(&mut topo, 4.0, 0.5, 1.0).unwrap();
            let shift = f64::from(index);
            let matrix = Mat4::translation(-shift, shift, 0.0)
                * rotation_matrix(Vec3::new(0.0, 0.0, 1.0), std::f64::consts::FRAC_PI_4);
            crate::transform::transform_solid(&mut topo, solid, &matrix).unwrap();
            solids.push(solid);
        }
        let before = format!("{topo:?}");
        OVERLAP_SCRATCH_CLONES.with(|count| count.set(0));

        refuse_material_overlap(&topo, &solids).unwrap();
        assert_eq!(OVERLAP_SCRATCH_CLONES.with(std::cell::Cell::get), 1);
        assert_eq!(format!("{topo:?}"), before, "the probe must stay isolated");
    }

    fn crossed_rods(rise: f64) -> (Topology, Vec<SolidId>) {
        let mut topo = Topology::new();
        let mut solids = Vec::new();
        // Cross two rods at different heights. The square sections are
        // rolled 45 degrees. The separation axis is an edge cross product, not a face
        // normal. The final common tilt also hides it from the world bounds.
        let q = std::f64::consts::FRAC_PI_4;
        let turn =
            rotation_matrix(Vec3::new(1., 0., 0.), q) * rotation_matrix(Vec3::new(0., 1., 0.), q);
        for i in 0..2 {
            let rod = crate::primitives::make_box(&mut topo, 6., 0.5, 0.5).unwrap();
            let matrix = turn
                * Mat4::translation(0., 0., rise * f64::from(i))
                * rotation_matrix(Vec3::new(0., 0., 1.), f64::from(i) * 2. * q)
                * rotation_matrix(Vec3::new(1., 0., 0.), q)
                * Mat4::translation(-3., -0.25, -0.25);
            crate::transform::transform_solid(&mut topo, rod, &matrix).unwrap();
            solids.push(rod);
        }
        (topo, solids)
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn pattern_crossed_rods_with_clear_gap_share_one_isolated_probe() {
        let (topo, solids) = crossed_rods(1.);
        let before = format!("{topo:?}");
        OVERLAP_SCRATCH_CLONES.with(|count| count.set(0));
        refuse_material_overlap(&topo, &solids).unwrap();
        assert_eq!(OVERLAP_SCRATCH_CLONES.with(std::cell::Cell::get), 1);
        assert_eq!(format!("{topo:?}"), before, "the probe must stay isolated");
    }

    #[test]
    fn pattern_rods_a_hair_apart_are_certified_clear_in_isolation() {
        // The gap beyond the two circumradii, `5e-8`, is smaller than the
        // linear tolerance. The exact intersection once refused here; it is
        // now proven empty (the rods' interiors do not meet), so the
        // instances are clear, still through one isolated probe.
        let (topo, solids) = crossed_rods(std::f64::consts::FRAC_1_SQRT_2 + 5e-8);
        let before = format!("{topo:?}");
        OVERLAP_SCRATCH_CLONES.with(|count| count.set(0));

        refuse_material_overlap(&topo, &solids).unwrap();

        assert_eq!(OVERLAP_SCRATCH_CLONES.with(std::cell::Cell::get), 1);
        assert_eq!(format!("{topo:?}"), before, "the probe must stay isolated");
    }

    #[test]
    fn circular_and_grid_patterns_share_the_overlap_refusal() {
        let mut circular_topo = Topology::new();
        let cylinder = crate::primitives::make_cylinder(&mut circular_topo, 4.0, 10.0).unwrap();
        assert!(matches!(
            circular_pattern(&mut circular_topo, cylinder, Vec3::new(0.0, 0.0, 1.0), 2),
            Err(crate::OperationsError::PatternInstancesOverlap {
                first: 0,
                second: 1,
                ..
            })
        ));

        let mut grid_topo = Topology::new();
        let cube = crate::primitives::make_box(&mut grid_topo, 20.0, 20.0, 20.0).unwrap();
        assert!(matches!(
            grid_pattern(
                &mut grid_topo,
                cube,
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
                10.0,
                30.0,
                2,
                1,
            ),
            Err(crate::OperationsError::PatternInstancesOverlap {
                first: 0,
                second: 1,
                ..
            })
        ));
    }

    #[test]
    fn linear_pattern_3_boxes() {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();

        let compound = linear_pattern(&mut topo, solid, Vec3::new(1.0, 0.0, 0.0), 2.0, 3).unwrap();

        let comp = topo.compound(compound).unwrap();
        assert_eq!(comp.solids().len(), 3, "should have 3 copies");

        let tol = Tolerance::loose();
        for &sid in comp.solids() {
            let vol = crate::measure::solid_volume(&topo, sid, 0.1).unwrap();
            assert!(
                tol.approx_eq(vol, 1.0),
                "each copy should have volume ~1.0, got {vol}"
            );
        }
    }

    #[test]
    fn linear_pattern_spacing_shifts_bboxes() {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();

        let compound = linear_pattern(&mut topo, solid, Vec3::new(1.0, 0.0, 0.0), 3.0, 3).unwrap();

        let comp = topo.compound(compound).unwrap();
        let tol = Tolerance::loose();

        // First copy at x=0, second at x=3, third at x=6.
        let bbox0 = crate::measure::solid_bounding_box(&topo, comp.solids()[0]).unwrap();
        let bbox1 = crate::measure::solid_bounding_box(&topo, comp.solids()[1]).unwrap();
        let bbox2 = crate::measure::solid_bounding_box(&topo, comp.solids()[2]).unwrap();

        // Box goes from [0,1], copies shifted by 3 and 6 along x.
        assert!(
            tol.approx_eq(bbox0.min.x(), 0.0),
            "first copy min_x should be ~0.0, got {}",
            bbox0.min.x()
        );
        assert!(
            tol.approx_eq(bbox1.min.x(), 3.0),
            "second copy min_x should be ~3.0, got {}",
            bbox1.min.x()
        );
        assert!(
            tol.approx_eq(bbox2.min.x(), 6.0),
            "third copy min_x should be ~6.0, got {}",
            bbox2.min.x()
        );
    }

    #[test]
    fn linear_pattern_single_returns_original() {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();

        let compound = linear_pattern(&mut topo, solid, Vec3::new(1.0, 0.0, 0.0), 1.0, 1).unwrap();

        let comp = topo.compound(compound).unwrap();
        assert_eq!(comp.solids().len(), 1);
        assert_eq!(comp.solids()[0].index(), solid.index());
    }

    #[test]
    fn linear_pattern_zero_spacing_error() {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        assert!(linear_pattern(&mut topo, solid, Vec3::new(1.0, 0.0, 0.0), 0.0, 3).is_err());
    }

    #[test]
    fn circular_pattern_4_around_z() {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();

        // Move box to x=3 so rotations are visible.
        let matrix = Mat4::translation(3.0, 0.0, 0.0);
        transform_solid(&mut topo, solid, &matrix).unwrap();

        let compound = circular_pattern(&mut topo, solid, Vec3::new(0.0, 0.0, 1.0), 4).unwrap();

        let comp = topo.compound(compound).unwrap();
        assert_eq!(comp.solids().len(), 4, "should have 4 copies");

        let tol = Tolerance::loose();
        for &sid in comp.solids() {
            let vol = crate::measure::solid_volume(&topo, sid, 0.1).unwrap();
            assert!(
                tol.approx_eq(vol, 1.0),
                "each copy should have volume ~1.0, got {vol}"
            );
        }
    }

    #[test]
    fn circular_pattern_single_error() {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        assert!(circular_pattern(&mut topo, solid, Vec3::new(0.0, 0.0, 1.0), 1).is_err());
    }

    #[test]
    fn grid_pattern_3x2() {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();

        let compound = grid_pattern(
            &mut topo,
            solid,
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            2.0,
            3.0,
            3,
            2,
        )
        .unwrap();

        let comp = topo.compound(compound).unwrap();
        assert_eq!(comp.solids().len(), 6, "3×2 grid should have 6 copies");

        let tol = Tolerance::loose();
        for &sid in comp.solids() {
            let vol = crate::measure::solid_volume(&topo, sid, 0.1).unwrap();
            assert!(
                tol.approx_eq(vol, 1.0),
                "each copy should have volume ~1.0, got {vol}"
            );
        }
    }

    #[test]
    fn grid_pattern_positions() {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();

        let compound = grid_pattern(
            &mut topo,
            solid,
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            5.0,
            5.0,
            2,
            2,
        )
        .unwrap();

        let comp = topo.compound(compound).unwrap();
        let tol = Tolerance::loose();

        // (0,0), (5,0), (0,5), (5,5)
        let bbox00 = crate::measure::solid_bounding_box(&topo, comp.solids()[0]).unwrap();
        let bbox10 = crate::measure::solid_bounding_box(&topo, comp.solids()[1]).unwrap();
        let bbox01 = crate::measure::solid_bounding_box(&topo, comp.solids()[2]).unwrap();
        let bbox11 = crate::measure::solid_bounding_box(&topo, comp.solids()[3]).unwrap();

        assert!(tol.approx_eq(bbox00.min.x(), 0.0));
        assert!(tol.approx_eq(bbox00.min.y(), 0.0));
        assert!(tol.approx_eq(bbox10.min.x(), 5.0));
        assert!(tol.approx_eq(bbox10.min.y(), 0.0));
        assert!(tol.approx_eq(bbox01.min.x(), 0.0));
        assert!(tol.approx_eq(bbox01.min.y(), 5.0));
        assert!(tol.approx_eq(bbox11.min.x(), 5.0));
        assert!(tol.approx_eq(bbox11.min.y(), 5.0));
    }

    #[test]
    fn grid_pattern_1x1_returns_original() {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();

        let compound = grid_pattern(
            &mut topo,
            solid,
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            1.0,
            1.0,
            1,
            1,
        )
        .unwrap();

        let comp = topo.compound(compound).unwrap();
        assert_eq!(comp.solids().len(), 1);
        assert_eq!(comp.solids()[0].index(), solid.index());
    }

    #[test]
    fn grid_pattern_zero_count_error() {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        assert!(
            grid_pattern(
                &mut topo,
                solid,
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
                1.0,
                1.0,
                0,
                3
            )
            .is_err()
        );
    }

    #[test]
    fn grid_pattern_zero_spacing_error() {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        assert!(
            grid_pattern(
                &mut topo,
                solid,
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
                0.0,
                1.0,
                3,
                3
            )
            .is_err()
        );
    }

    #[test]
    fn grid_pattern_parallel_directions_error() {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        // Both directions along X — should fail.
        assert!(
            grid_pattern(
                &mut topo,
                solid,
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(2.0, 0.0, 0.0),
                1.0,
                1.0,
                3,
                3
            )
            .is_err()
        );
    }
}
