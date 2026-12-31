// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Domain-aligned binding modules.
//!
//! Each module adds `#[wasm_bindgen] impl RemusKernel { ... }` methods
//! for a specific domain. wasm-bindgen supports multiple impl blocks
//! across files.

// Both prepared-edit tables have a hard limit of 16 entries and normally
// contain one. Only the opaque handle is observable. Taking a value keeps
// the existing topology borrow and reinsert-on-error semantics without
// allocating tree nodes or instantiating a tree per edit type.
fn take_prepared<T>(live: &mut Vec<(u32, T)>, handle: u32) -> Option<T> {
    let index = live.iter().position(|(id, _)| *id == handle)?;
    Some(live.swap_remove(index).1)
}

pub mod arena;
pub mod assembly;
pub mod batch;
pub mod booleans;
pub mod checkpoint;
pub mod construction_detailed;
pub mod construction_imprint;
pub mod draft_analysis;
pub mod evolution;
pub mod feature_model;
pub mod fuse_regions;
pub mod gcs_sketch;
pub mod gear;
#[cfg(all(test, feature = "io"))]
mod gecko_edit_tests;
pub mod heal;
#[cfg(feature = "io")]
pub mod io;
pub mod lifecycle;
pub mod linked_sketch;
pub mod maximum_distance;
pub mod measure;
pub mod modifier_detailed;
pub mod move_faces_multi;
pub mod naming;
pub mod nurbs;
pub mod nurbs_reuse;
pub mod operations;
pub mod performance;
pub mod polygon2d;
pub mod prepared_group_edit;
pub mod prepared_move;
pub mod primitives;
pub mod project_curve;
pub mod query;
pub mod shapes;
pub mod sketch;
pub mod snapshot;
pub mod tessellate;
pub mod thread;
pub mod transform_detailed;
pub mod transforms;

#[cfg(test)]
mod ambiguous_rim_move_tests;
#[cfg(test)]
mod batch_optional_args_tests;
#[cfg(test)]
mod batch_plan_support;
#[cfg(test)]
mod blend_edge_coherence_tests;
#[cfg(test)]
mod blend_refusal_location_tests;
#[cfg(test)]
mod chamfer_freeform_tests;
#[cfg(test)]
mod curved_split_tests;
#[cfg(test)]
mod cylinder_cross_fuse_all_tests;
#[cfg(test)]
mod exact_sweep_tests;
#[cfg(test)]
mod face_digest_tests;
#[cfg(test)]
mod face_move_preview_tests;
#[cfg(test)]
mod face_normal_contract_tests;
#[cfg(test)]
mod fillet_fail_closed_tests;
#[cfg(test)]
mod flush_and_boss_move_tests;
#[cfg(test)]
mod gridfinity_tests;
#[cfg(test)]
mod growing_holder_volume_tests;
#[cfg(test)]
mod helical_coil_cap_tests;
#[cfg(test)]
mod holed_face_tests;
#[cfg(test)]
mod loft_guide_tests;
#[cfg(test)]
mod loft_sections_tests;
#[cfg(test)]
mod mixed_notch_tests;
#[cfg(test)]
mod oblique_circle_loft_tests;
#[cfg(test)]
mod post_foot_fillet_tests;
#[cfg(test)]
mod qualify_convex_hull_tests;
#[cfg(test)]
mod qualify_edge_relations_tests;
#[cfg(test)]
mod qualify_ops_tests;
#[cfg(test)]
mod qualify_primitives_tests;
#[cfg(test)]
mod qualify_section_split_tests;
#[cfg(test)]
mod revolve_options_tests;
#[cfg(test)]
mod seam_chamfer_move_tests;
#[cfg(test)]
mod seam_edge_lineage_tests;
#[cfg(test)]
mod sequential_fillet_tests;
#[cfg(test)]
mod sew_faces_default_tests;
#[cfg(test)]
mod sketch_validation_tests;
#[cfg(test)]
mod snapshot_tests;
#[cfg(test)]
mod sphere_boss_seam_fillet_tests;
#[cfg(test)]
mod sphere_plan_tests;
#[cfg(test)]
mod sphere_torus_orientation_tests;
#[cfg(test)]
mod store_local_switch_tests;
#[cfg(test)]
mod sweep_transaction_tests;
#[cfg(test)]
mod torus_plan_tests;
#[cfg(test)]
mod unified_boss_corner_tests;
#[cfg(test)]
mod wrap_tests;

#[cfg(test)]
mod transaction_tests;
#[cfg(test)]
mod wire_traversal_contract_tests;

#[cfg(test)]
mod profile_nesting_tests;
