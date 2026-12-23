// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Typed result structs for structured WASM returns.
//!
//! Types annotated with `Tsify` automatically generate TypeScript definitions
//! and can be serialized via `serde-wasm-bindgen` for zero-copy JS interop.

use crate::helpers::TryCollectVec;
use std::collections::HashSet;

use remus_math::compact_sort::CompactSort;
use remus_operations::evolution::{EvolutionMap, EvolutionOrigin};
use serde_json::{Map, Value};
use tsify::Tsify;

use crate::error::StructuredWasmError;

/// Optional controls for directional curve projection (P-Class 7.4 §8).
#[derive(Debug, Default, Clone, serde::Serialize, serde::Deserialize, Tsify)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct ProjectCurveOptions {
    #[serde(
        default,
        deserialize_with = "present_option",
        skip_serializing_if = "Option::is_none"
    )]
    pub allow_approximate: Option<bool>,
    #[serde(
        default,
        deserialize_with = "present_option",
        skip_serializing_if = "Option::is_none"
    )]
    pub approximation_tolerance: Option<f64>,
    #[serde(
        default,
        deserialize_with = "present_option",
        skip_serializing_if = "Option::is_none"
    )]
    pub max_control_points: Option<usize>,
    #[serde(
        default,
        deserialize_with = "present_option",
        skip_serializing_if = "Option::is_none"
    )]
    pub plane_frame: Option<SketchFrame>,
}

// Missing optional fields use `default`; a present field must have its declared
// type. In particular, null must not silently disable an approximation budget.
fn present_option<'de, D, T>(deserializer: D) -> Result<Option<T>, D::Error>
where
    D: serde::Deserializer<'de>,
    T: serde::Deserialize<'de>,
{
    T::deserialize(deserializer).map(Some)
}

/// Sketch plane coordinates; the y axis is normal × xAxis.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize, Tsify)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct SketchFrame {
    pub origin: [f64; 3],
    pub x_axis: [f64; 3],
    pub normal: [f64; 3],
}

/// Exact 2D curve returned in sketch-plane coordinates.
///
/// NURBS are restricted to the source's trimmed interval. Their knots retain
/// that interval rather than being normalized to [0, 1]. Explicit tStart/tEnd
/// preserve the original parameterization and signed traversal, including
/// descending source intervals; the control net is never reversed.
#[derive(Debug, serde::Serialize, serde::Deserialize, Tsify)]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase"
)]
pub enum PlaneCurve2d {
    Line {
        start: [f64; 2],
        end: [f64; 2],
    },
    Circle {
        center: [f64; 2],
        radius: f64,
        start_angle: f64,
        end_angle: f64,
    },
    Ellipse {
        center: [f64; 2],
        semi_major: f64,
        semi_minor: f64,
        rotation: f64,
        start_angle: f64,
        end_angle: f64,
    },
    Nurbs {
        t_start: f64,
        t_end: f64,
        degree: usize,
        knots: Vec<f64>,
        control_points: Vec<[f64; 2]>,
        weights: Vec<f64>,
    },
}

/// Disclosed projection quality; approximate deviation is a sampled maximum.
#[derive(Debug, serde::Serialize, serde::Deserialize, Tsify)]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase"
)]
pub enum ProjectionQuality {
    Exact,
    Approximate { max_deviation: f64 },
}

/// One projected edge and its source parameter interval.
#[derive(Debug, serde::Serialize, serde::Deserialize, Tsify)]
#[serde(rename_all = "camelCase")]
pub struct ProjectedEdge {
    pub edge: u32,
    pub face: u32,
    pub source_start: f64,
    pub source_end: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub plane_curve: Option<PlaneCurve2d>,
}

/// Projection of one source onto a trimmed face.
#[derive(Debug, serde::Serialize, serde::Deserialize, Tsify)]
pub struct ProjectedCurves {
    pub edges: Vec<ProjectedEdge>,
    pub face: u32,
    pub quality: ProjectionQuality,
    pub clipped: bool,
}

/// One source's first-hit projections onto a solid, in input order.
#[derive(Debug, serde::Serialize, serde::Deserialize, Tsify)]
pub struct SourceProjection {
    pub source: u32,
    pub edges: Vec<ProjectedEdge>,
    pub clipped: bool,
}

/// Atomic multi-source projection onto a solid.
#[derive(Debug, serde::Serialize, serde::Deserialize, Tsify)]
pub struct SolidProjection {
    pub sources: Vec<SourceProjection>,
    pub quality: ProjectionQuality,
}

/// Typed direct-method result for a mutating operation that returns a solid.
///
/// O4.7 adds these envelopes alongside the legacy throwing methods. A failure
/// carries the same native registry code as `executeBatchV2`'s `kernelCode`,
/// falling back to its stable wire code when no finer native code exists.
#[derive(Debug, serde::Serialize, Tsify)]
#[serde(tag = "status", rename_all = "camelCase")]
#[tsify(hashmap_as_object, missing_as_null)]
pub enum SolidOperationDetailedResult {
    /// The operation committed a solid result.
    Ok {
        /// No failure code is present on success.
        #[tsify(type = "null")]
        code: Option<String>,
        /// No failure category is present on success.
        #[tsify(type = "null")]
        category: Option<String>,
        /// Structured success context. Empty for the exact-only boolean
        /// family; the modifier family (`filletDetailed`, `chamferDetailed`,
        /// `shellDetailed`, `offsetDetailed`, and the blend-variant twins) and
        /// the construction family (`extrudeDetailed`, `revolveDetailed`)
        /// discloses the result's `quality` (`"exact"` or `"approximate"`)
        /// and what was approximated. The construction twins are exact-only
        /// by construction, so they always report `"exact"`. The face-move
        /// twin (`moveFacesDetailed`) is also exact-only and includes the
        /// signed source-relative `distance`; the multi-face twin
        /// (`moveFacesMultiDetailed`) includes its `distances` and the
        /// total `faceEvolution`.
        #[tsify(type = "Record<string, unknown>")]
        details: Map<String, Value>,
        /// Handle of the committed solid.
        value: u32,
    },
    /// The operation refused or failed without committing a result.
    Error {
        /// Stable native kernel code, or the stable batch-v2 wire code when
        /// the failure has no finer native registry entry.
        code: String,
        /// Kernel-wide failure category.
        #[tsify(
            type = "\"invalid_input\" | \"invalid_topology\" | \"unsupported\" | \"nonconvergence\" | \"resource_limit\" | \"tolerance_violation\" | \"quality_refused\" | \"cancelled\" | \"internal\""
        )]
        category: String,
        /// Structured context, including the human-readable `message`.
        #[tsify(type = "Record<string, unknown>")]
        details: Map<String, Value>,
        /// Always `null` on failure.
        #[tsify(type = "null")]
        value: Option<u32>,
    },
}

impl SolidOperationDetailedResult {
    pub(crate) fn success(value: u32) -> Self {
        Self::Ok {
            code: None,
            category: None,
            details: Map::new(),
            value,
        }
    }

    /// Success carrying disclosed structured context (quality and what was
    /// approximated) for operations whose result is not exact by contract.
    pub(crate) const fn success_with_details(value: u32, details: Map<String, Value>) -> Self {
        Self::Ok {
            code: None,
            category: None,
            details,
            value,
        }
    }

    pub(crate) fn error(error: StructuredWasmError) -> Self {
        let (code, category, details) = error.into_direct_parts();
        Self::Error {
            code,
            category: category.to_string(),
            details,
            value: None,
        }
    }
}

/// Typed result for `tessellateSolidGrouped`.
#[derive(serde::Serialize, Tsify)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct GroupedMeshResult {
    pub positions: Vec<f64>,
    pub normals: Vec<f64>,
    pub indices: Vec<u32>,
    pub face_offsets: Vec<u32>,
}

/// Typed result for `tessellateSolidUV`.
#[derive(serde::Serialize, Tsify)]
pub struct UvMeshResult {
    pub positions: Vec<f64>,
    pub normals: Vec<f64>,
    pub indices: Vec<u32>,
    pub uvs: Vec<f64>,
}

/// Typed result for `boundingBox`.
// Only referenced by the emitted TypeScript declaration, never constructed
// in Rust (the binding serializes to JSON directly).
#[allow(dead_code)]
#[derive(serde::Serialize, Tsify)]
pub struct BoundingBoxResult {
    pub min_x: f64,
    pub min_y: f64,
    pub min_z: f64,
    pub max_x: f64,
    pub max_y: f64,
    pub max_z: f64,
}

/// Typed result for `getFaceCurvature`.
///
/// Principal curvatures at `(u, v)` on a face's surface, sorted `k1 >= k2`,
/// signed positive for convex-outward relative to the face's effective
/// outward normal (flipping the face orientation flips `k1`, `k2`, `mean`;
/// `gaussian` is orientation-independent). `directions` is `null` at
/// umbilic points (sphere, plane, near-umbilic NURBS regions), where every
/// tangent direction is principal.
#[derive(serde::Serialize, Tsify)]
#[serde(rename_all = "camelCase")]
pub struct FaceCurvatureResult {
    /// Largest principal curvature (convex-outward positive).
    pub k1: f64,
    /// Smallest principal curvature.
    pub k2: f64,
    /// Gaussian curvature `K = k1·k2` (orientation-independent).
    pub gaussian: f64,
    /// Mean curvature `H = (k1 + k2)/2` (flips with face orientation).
    pub mean: f64,
    /// Unit principal direction of `k1` `[x, y, z]`, or `null` at an
    /// umbilic point.
    pub d1: Option<Vec<f64>>,
    /// Unit principal direction of `k2`, or `null` at an umbilic point.
    pub d2: Option<Vec<f64>>,
}

/// Current version of the WASM face-evolution payload.
pub const FACE_EVOLUTION_SCHEMA_VERSION: u32 = 1;

/// A solid and the complete set of face handles relevant to one side of an
/// evolution operation.
#[derive(Debug, Clone, PartialEq, Eq, serde::Deserialize, serde::Serialize, Tsify)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct EvolutionShapeV1 {
    pub solid: u32,
    pub faces: Vec<u32>,
}

/// One source face and the final-result faces related to it.
#[derive(Debug, Clone, PartialEq, Eq, serde::Deserialize, serde::Serialize, Tsify)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct EvolutionRelationV1 {
    pub source: u32,
    pub results: Vec<u32>,
}

/// A final-result face whose source could not be established.
#[derive(Debug, Clone, PartialEq, Eq, serde::Deserialize, serde::Serialize, Tsify)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct UnresolvedEvolutionResultV1 {
    pub result: u32,
    pub candidates: Vec<u32>,
}

/// Whether the payload contains construction history or an explicit refusal.
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Deserialize, serde::Serialize, Tsify)]
#[serde(rename_all = "camelCase")]
pub enum EvolutionProvenanceV1 {
    Construction,
    Unavailable,
}

/// Version 1 face-evolution claims.
#[derive(Debug, Clone, PartialEq, Eq, serde::Deserialize, serde::Serialize, Tsify)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct FaceEvolutionClaimsV1 {
    pub provenance: EvolutionProvenanceV1,
    pub modified: Vec<EvolutionRelationV1>,
    pub generated: Vec<EvolutionRelationV1>,
    pub deleted: Vec<u32>,
    pub unresolved_results: Vec<UnresolvedEvolutionResultV1>,
    pub unresolved_sources: Vec<u32>,
}

/// Stable, versioned WASM contract returned by fillet/chamfer evolution APIs.
///
/// `source.faces` and `result.faces` are the complete handle domains. A valid
/// payload accounts for every source as modified, deleted, or unresolved and
/// every result as modified, generated, or unresolved. The decoder rejects
/// handles outside those domains, duplicate pairs, overlaps between claim
/// kinds, and incomplete coverage.
#[derive(Debug, Clone, PartialEq, Eq, serde::Deserialize, serde::Serialize, Tsify)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct FaceEvolutionPayloadV1 {
    /// Contract version; currently always `1`.
    pub schema_version: u32,
    /// Input solid and its complete source-face handle set.
    pub source: EvolutionShapeV1,
    /// Final solid and its complete final-face handle set.
    pub result: EvolutionShapeV1,
    /// Validated evolution claims between the two handle domains.
    pub evolution: FaceEvolutionClaimsV1,
}

impl FaceEvolutionPayloadV1 {
    /// Build and validate a payload from a kernel evolution map.
    pub(crate) fn from_map(
        source_solid: u32,
        result_solid: u32,
        source_faces: Vec<u32>,
        result_faces: Vec<u32>,
        map: &EvolutionMap,
    ) -> Result<Self, String> {
        let mut source_faces = sorted_unique(source_faces);
        let mut result_faces = sorted_unique(result_faces);

        let evolution = if map.origin == EvolutionOrigin::Construction {
            let modified = relations(&map.modified)?;
            let generated = relations(&map.generated)?;
            let deleted = sorted_unique(
                map.deleted
                    .iter()
                    .copied()
                    .map(index_to_u32)
                    .try_collect_vec()?,
            );
            let mut unresolved_results: Vec<UnresolvedEvolutionResultV1> = map
                .unresolved
                .iter()
                .map(|(&result, candidates)| {
                    Ok(UnresolvedEvolutionResultV1 {
                        result: index_to_u32(result)?,
                        candidates: sorted_unique(
                            candidates
                                .iter()
                                .copied()
                                .map(index_to_u32)
                                .collect::<Result<Vec<_>, _>>()?,
                        ),
                    })
                })
                .collect::<Result<_, String>>()?;

            let claimed_results: HashSet<u32> = modified
                .iter()
                .chain(&generated)
                .flat_map(|claim| claim.results.iter().copied())
                .chain(unresolved_results.iter().map(|claim| claim.result))
                .collect();
            for &result in &result_faces {
                if !claimed_results.contains(&result) {
                    unresolved_results.push(UnresolvedEvolutionResultV1 {
                        result,
                        candidates: Vec::new(),
                    });
                }
            }
            unresolved_results.compact_sort_by_key(|claim| claim.result);

            let accounted_sources: HashSet<u32> = modified
                .iter()
                .map(|claim| claim.source)
                .chain(deleted.iter().copied())
                .collect();
            let unresolved_sources = source_faces
                .iter()
                .copied()
                .filter(|source| !accounted_sources.contains(source))
                .collect();

            FaceEvolutionClaimsV1 {
                provenance: EvolutionProvenanceV1::Construction,
                modified,
                generated,
                deleted,
                unresolved_results,
                unresolved_sources,
            }
        } else {
            // A geometric match is deliberately not promoted into the stable
            // contract. Proximity, traversal order and approximate surface
            // matching are not construction history, so expose uncertainty
            // explicitly while preserving the successful solid.
            FaceEvolutionClaimsV1 {
                provenance: EvolutionProvenanceV1::Unavailable,
                modified: Vec::new(),
                generated: Vec::new(),
                deleted: Vec::new(),
                unresolved_results: result_faces
                    .iter()
                    .copied()
                    .map(|result| UnresolvedEvolutionResultV1 {
                        result,
                        candidates: Vec::new(),
                    })
                    .collect(),
                unresolved_sources: source_faces.clone(),
            }
        };

        let payload = Self {
            schema_version: FACE_EVOLUTION_SCHEMA_VERSION,
            source: EvolutionShapeV1 {
                solid: source_solid,
                faces: std::mem::take(&mut source_faces),
            },
            result: EvolutionShapeV1 {
                solid: result_solid,
                faces: std::mem::take(&mut result_faces),
            },
            evolution,
        };
        payload.validate()?;
        Ok(payload)
    }

    /// Decode JSON and enforce every version-1 structural invariant.
    ///
    /// # Errors
    ///
    /// Returns an error for malformed JSON, unsupported schema versions, or
    /// any duplicate, contradictory, out-of-domain, or incomplete claim.
    pub fn decode(json: &str) -> Result<Self, String> {
        let payload: Self = serde_json::from_str(json)
            .map_err(|error| format!("malformed face evolution payload: {error}"))?;
        payload.validate()?;
        Ok(payload)
    }

    fn validate(&self) -> Result<(), String> {
        if self.schema_version != FACE_EVOLUTION_SCHEMA_VERSION {
            return Err(format!(
                "unsupported face evolution schema version {}",
                self.schema_version
            ));
        }

        let source_faces = unique_set("source.faces", &self.source.faces)?;
        let result_faces = unique_set("result.faces", &self.result.faces)?;
        let modified = validate_relations(
            "modified",
            &self.evolution.modified,
            &source_faces,
            &result_faces,
        )?;
        let generated = validate_relations(
            "generated",
            &self.evolution.generated,
            &source_faces,
            &result_faces,
        )?;
        let deleted = unique_set("deleted", &self.evolution.deleted)?;
        ensure_subset("deleted", &deleted, "source.faces", &source_faces)?;
        let unresolved_sources =
            unique_set("unresolvedSources", &self.evolution.unresolved_sources)?;
        ensure_subset(
            "unresolvedSources",
            &unresolved_sources,
            "source.faces",
            &source_faces,
        )?;

        let mut unresolved_results = HashSet::new();
        for claim in &self.evolution.unresolved_results {
            if !result_faces.contains(&claim.result) {
                return Err(format!(
                    "unresolved result {} is not in result.faces",
                    claim.result
                ));
            }
            if !unresolved_results.insert(claim.result) {
                return Err(format!(
                    "unresolved result {} is claimed more than once",
                    claim.result
                ));
            }
            let candidates = unique_set("unresolved result candidates", &claim.candidates)?;
            ensure_subset(
                "unresolved result candidates",
                &candidates,
                "source.faces",
                &source_faces,
            )?;
        }

        ensure_disjoint(
            "modified results",
            &modified.results,
            "generated results",
            &generated.results,
        )?;
        ensure_disjoint(
            "modified results",
            &modified.results,
            "unresolved results",
            &unresolved_results,
        )?;
        ensure_disjoint(
            "generated results",
            &generated.results,
            "unresolved results",
            &unresolved_results,
        )?;
        let claimed_results: HashSet<u32> = modified
            .results
            .union(&generated.results)
            .copied()
            .chain(unresolved_results.iter().copied())
            .collect();
        ensure_equal(
            "result claims",
            &claimed_results,
            "result.faces",
            &result_faces,
        )?;

        ensure_disjoint("modified sources", &modified.sources, "deleted", &deleted)?;
        ensure_disjoint(
            "modified sources",
            &modified.sources,
            "unresolvedSources",
            &unresolved_sources,
        )?;
        ensure_disjoint(
            "deleted",
            &deleted,
            "unresolvedSources",
            &unresolved_sources,
        )?;
        let accounted_sources: HashSet<u32> = modified
            .sources
            .union(&deleted)
            .copied()
            .chain(unresolved_sources.iter().copied())
            .collect();
        ensure_equal(
            "source claims",
            &accounted_sources,
            "source.faces",
            &source_faces,
        )?;

        if self.evolution.provenance == EvolutionProvenanceV1::Unavailable
            && (!self.evolution.modified.is_empty()
                || !self.evolution.generated.is_empty()
                || !self.evolution.deleted.is_empty())
        {
            return Err(
                "unavailable provenance cannot contain modified, generated, or deleted claims"
                    .into(),
            );
        }

        Ok(())
    }
}

struct RelationSets {
    sources: HashSet<u32>,
    results: HashSet<u32>,
}

fn relations(
    map: &std::collections::HashMap<usize, Vec<usize>>,
) -> Result<Vec<EvolutionRelationV1>, String> {
    let mut claims: Vec<EvolutionRelationV1> = map
        .iter()
        .map(|(&source, results)| {
            Ok(EvolutionRelationV1 {
                source: index_to_u32(source)?,
                results: sorted_unique(
                    results
                        .iter()
                        .copied()
                        .map(index_to_u32)
                        .collect::<Result<Vec<_>, _>>()?,
                ),
            })
        })
        .collect::<Result<_, String>>()?;
    claims.compact_sort_by_key(|claim| claim.source);
    Ok(claims)
}

fn validate_relations(
    label: &str,
    claims: &[EvolutionRelationV1],
    source_faces: &HashSet<u32>,
    result_faces: &HashSet<u32>,
) -> Result<RelationSets, String> {
    let mut sources = HashSet::new();
    let mut results = HashSet::new();
    let mut pairs = HashSet::new();
    for claim in claims {
        if !source_faces.contains(&claim.source) {
            return Err(format!(
                "{label} source {} is not in source.faces",
                claim.source
            ));
        }
        if !sources.insert(claim.source) {
            return Err(format!(
                "{label} source {} has more than one relation entry",
                claim.source
            ));
        }
        if claim.results.is_empty() {
            return Err(format!("{label} source {} has no results", claim.source));
        }
        let relation_results = unique_set(&format!("{label} results"), &claim.results)?;
        ensure_subset(
            &format!("{label} results"),
            &relation_results,
            "result.faces",
            result_faces,
        )?;
        for &result in &relation_results {
            if !pairs.insert((claim.source, result)) {
                return Err(format!(
                    "duplicate {label} claim {} -> {result}",
                    claim.source
                ));
            }
            results.insert(result);
        }
    }
    Ok(RelationSets { sources, results })
}

fn unique_set(label: &str, values: &[u32]) -> Result<HashSet<u32>, String> {
    let set: HashSet<u32> = values.iter().copied().collect();
    if set.len() != values.len() {
        return Err(format!("{label} contains duplicate handles"));
    }
    Ok(set)
}

fn ensure_subset(
    label: &str,
    values: &HashSet<u32>,
    domain_label: &str,
    domain: &HashSet<u32>,
) -> Result<(), String> {
    let mut outside: Vec<u32> = values.difference(domain).copied().collect();
    outside.compact_sort_unstable();
    if outside.is_empty() {
        Ok(())
    } else {
        Err(format!(
            "{label} contains handles outside {domain_label}: {outside:?}"
        ))
    }
}

fn ensure_disjoint(
    left_label: &str,
    left: &HashSet<u32>,
    right_label: &str,
    right: &HashSet<u32>,
) -> Result<(), String> {
    let mut overlap: Vec<u32> = left.intersection(right).copied().collect();
    overlap.compact_sort_unstable();
    if overlap.is_empty() {
        Ok(())
    } else {
        Err(format!(
            "{left_label} and {right_label} make contradictory claims for {overlap:?}"
        ))
    }
}

fn ensure_equal(
    left_label: &str,
    left: &HashSet<u32>,
    right_label: &str,
    right: &HashSet<u32>,
) -> Result<(), String> {
    let mut missing: Vec<u32> = right.difference(left).copied().collect();
    let mut extra: Vec<u32> = left.difference(right).copied().collect();
    missing.compact_sort_unstable();
    extra.compact_sort_unstable();
    if missing.is_empty() && extra.is_empty() {
        Ok(())
    } else {
        Err(format!(
            "{left_label} do not equal {right_label}: missing {missing:?}, extra {extra:?}"
        ))
    }
}

fn sorted_unique(mut values: Vec<u32>) -> Vec<u32> {
    values.compact_sort_unstable();
    values.dedup();
    values
}

fn index_to_u32(index: usize) -> Result<u32, String> {
    u32::try_from(index).map_err(|_| format!("face handle {index} exceeds the u32 range"))
}

#[cfg(test)]
mod evolution_payload_tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    fn valid_payload() -> serde_json::Value {
        serde_json::json!({
            "schemaVersion": 1,
            "source": { "solid": 1, "faces": [10, 11, 12] },
            "result": { "solid": 2, "faces": [20, 21] },
            "evolution": {
                "provenance": "construction",
                "modified": [{ "source": 10, "results": [20] }],
                "generated": [{ "source": 11, "results": [21] }],
                "deleted": [11],
                "unresolvedResults": [],
                "unresolvedSources": [12]
            }
        })
    }

    fn reject(mutator: impl FnOnce(&mut serde_json::Value)) {
        let mut value = valid_payload();
        mutator(&mut value);
        assert!(
            FaceEvolutionPayloadV1::decode(&value.to_string()).is_err(),
            "malformed payload was accepted: {value}"
        );
    }

    #[test]
    fn decoder_accepts_complete_modified_generated_deleted_payload() {
        let value = valid_payload();
        let payload = FaceEvolutionPayloadV1::decode(&value.to_string()).unwrap();
        assert_eq!(payload.schema_version, 1);
        assert_eq!(payload.evolution.deleted, vec![11]);
    }

    #[test]
    fn decoder_rejects_unknown_version_and_fields() {
        reject(|value| value["schemaVersion"] = 2.into());
        reject(|value| value["unexpected"] = true.into());
        reject(|value| value["evolution"]["unexpected"] = true.into());
    }

    #[test]
    fn decoder_rejects_duplicate_and_out_of_domain_handles() {
        reject(|value| value["source"]["faces"] = serde_json::json!([10, 10, 11, 12]));
        reject(|value| value["evolution"]["modified"][0]["results"] = serde_json::json!([20, 20]));
        reject(|value| {
            let duplicate = value["evolution"]["modified"][0].clone();
            value["evolution"]["modified"]
                .as_array_mut()
                .unwrap()
                .push(duplicate);
        });
        reject(|value| value["evolution"]["modified"][0]["results"] = serde_json::json!([99]));
        reject(|value| value["evolution"]["generated"][0]["source"] = 99.into());
    }

    #[test]
    fn decoder_rejects_contradictory_claims() {
        reject(|value| value["evolution"]["generated"][0]["results"] = serde_json::json!([20]));
        reject(|value| value["evolution"]["deleted"] = serde_json::json!([10, 11]));
        reject(|value| {
            value["evolution"]["unresolvedResults"] = serde_json::json!([
                { "result": 20, "candidates": [10] }
            ]);
        });
    }

    #[test]
    fn decoder_rejects_incomplete_source_and_result_coverage() {
        reject(|value| value["evolution"]["unresolvedSources"] = serde_json::json!([]));
        reject(|value| value["evolution"]["generated"] = serde_json::json!([]));
    }

    #[test]
    fn decoder_rejects_claims_disguised_as_unavailable_provenance() {
        reject(|value| value["evolution"]["provenance"] = "unavailable".into());
    }

    #[test]
    fn encoder_preserves_explicit_deletions_and_validates_itself() {
        let mut map = EvolutionMap::exact();
        map.add_modified(10, 20);
        map.add_generated(11, 21);
        map.add_deleted(11);
        let payload =
            FaceEvolutionPayloadV1::from_map(1, 2, vec![10, 11], vec![20, 21], &map).unwrap();
        assert_eq!(payload.evolution.deleted, vec![11]);
        assert!(payload.evolution.unresolved_sources.is_empty());
        assert!(payload.evolution.unresolved_results.is_empty());
    }

    #[test]
    fn encoder_refuses_to_promote_geometric_inference() {
        let mut inferred = EvolutionMap::new();
        inferred.add_modified(10, 20);
        let payload =
            FaceEvolutionPayloadV1::from_map(1, 2, vec![10], vec![20], &inferred).unwrap();

        assert_eq!(
            payload.evolution.provenance,
            EvolutionProvenanceV1::Unavailable
        );
        assert!(payload.evolution.modified.is_empty());
        assert_eq!(payload.evolution.unresolved_sources, vec![10]);
        assert_eq!(payload.evolution.unresolved_results[0].result, 20);
    }
}

/// Typed result for `massProperties`.
#[derive(serde::Serialize, Tsify)]
#[serde(rename_all = "camelCase")]
pub struct MassPropertiesResult {
    /// Solid volume (mass at unit density).
    pub volume: f64,
    /// Center of mass `[x, y, z]`.
    pub center_of_mass: Vec<f64>,
    /// Inertia tensor about the center of mass, global axes:
    /// `[Ixx, Iyy, Izz, Ixy, Ixz, Iyz]` (unit density).
    pub inertia: Vec<f64>,
    /// Principal moments of inertia, ascending.
    pub principal_moments: Vec<f64>,
    /// Principal axes as three unit vectors, row-major
    /// `[x0, y0, z0, x1, y1, z1, x2, y2, z2]`, matching `principalMoments`.
    pub principal_axes: Vec<f64>,
}

/// Typed result for `meshQuality`.
#[derive(serde::Serialize, Tsify)]
#[serde(rename_all = "camelCase")]
pub struct MeshQualityResult {
    /// Non-degenerate triangles retained after position welding. A value of
    /// zero is never watertight.
    pub triangle_count: u32,
    /// Edges used by exactly one triangle after position welding (0 for a
    /// watertight mesh).
    pub boundary_edges: u32,
    /// Edges used by more than two triangles after position welding.
    pub non_manifold_edges: u32,
    /// Euler characteristic `V - E + F` of the welded mesh (2 for a single
    /// closed genus-0 shell).
    pub euler_characteristic: i32,
    /// True when the welded mesh is non-empty and has no boundary or
    /// non-manifold edges.
    pub is_watertight: bool,
}

/// One issue reported by detailed solid validation.
#[derive(Debug, serde::Serialize, Tsify)]
#[serde(rename_all = "camelCase")]
pub struct ValidationIssueResult {
    /// Issue severity: `error` or `warning`.
    pub severity: String,
    /// Human-readable description supplied by the operations validator.
    pub description: String,
}

/// Typed result for `validateSolidDetailed` and
/// `validateSolidDetailedWithOptions`.
#[derive(Debug, serde::Serialize, Tsify)]
#[serde(rename_all = "camelCase")]
pub struct ValidationReportResult {
    /// Number of error-severity issues.
    pub error_count: u32,
    /// Number of warning-severity issues.
    pub warning_count: u32,
    /// All validation issues in validator order.
    pub issues: Vec<ValidationIssueResult>,
}

/// Typed result for `sketchSolve`.
// Only referenced by the emitted TypeScript declaration, never constructed
// in Rust (the binding serializes to JSON directly).
#[allow(dead_code)]
#[derive(serde::Serialize, Tsify)]
pub struct SketchSolveResult {
    pub converged: bool,
    pub points: Vec<f64>,
    pub residual: f64,
}

/// One counted healing repair category.
#[derive(Debug, serde::Serialize, Tsify)]
#[serde(rename_all = "camelCase")]
pub struct HealRepairDisclosure {
    /// Stable machine-readable repair kind.
    pub kind: String,
    /// Number of repairs of this kind.
    pub count: u32,
}

/// Per-step entry in a `HealPipelineResult`.
#[derive(Debug, serde::Serialize, Tsify)]
#[serde(rename_all = "camelCase")]
pub struct HealStepResult {
    /// Operator name that ran.
    pub step: String,
    /// Number of individual repair actions taken.
    pub actions_taken: u32,
    /// At least one fix was applied.
    pub done: bool,
    /// At least one fix could not be applied.
    pub failed: bool,
    /// Exact non-empty repair categories applied by this step.
    pub repairs: Vec<HealRepairDisclosure>,
}

/// Typed result for `fixShapeWithConfig`.
#[derive(Debug, serde::Serialize, Tsify)]
#[serde(rename_all = "camelCase")]
pub struct HealFixResult {
    /// Handle of the healed solid (may differ from the input).
    pub solid: u32,
    /// Number of individual repair actions taken.
    pub actions_taken: u32,
    /// At least one fix was applied.
    pub done: bool,
    /// At least one fix could not be applied.
    pub failed: bool,
    /// Exact non-empty repair categories applied.
    pub repairs: Vec<HealRepairDisclosure>,
    /// Both independent validators accepted the returned solid.
    pub verified: bool,
}

/// Typed result for `runHealPipeline`.
#[derive(Debug, serde::Serialize, Tsify)]
#[serde(rename_all = "camelCase")]
pub struct HealPipelineResult {
    /// Handle of the healed solid (may differ from the input).
    pub solid: u32,
    /// One entry per executed step, in order.
    pub steps: Vec<HealStepResult>,
    /// Both independent validators accepted the returned solid.
    pub verified: bool,
}

/// Typed result for `unifyFacesChecked`: the face merge plus the strict
/// validations `unifyFaces` performs on its input and its candidate, so a
/// caller gating a boolean result does not validate the same solid again.
#[derive(Debug, serde::Serialize, Tsify)]
#[serde(rename_all = "camelCase")]
pub struct UnifyFacesDetailedResult {
    /// Faces removed by unification (zero when nothing merged or reverted).
    pub faces_merged: u32,
    /// Strict validation error count of the solid before unification.
    pub input_errors: u32,
    /// Strict validation error count of the solid after the call: the merged
    /// candidate when kept, the unchanged input when reverted.
    pub result_errors: u32,
    /// The merge was rolled back because the candidate failed strict
    /// validation while the input had passed it.
    pub reverted: bool,
}

/// Typed result for `healSolidDetailed`.
#[derive(Debug, serde::Serialize, Tsify)]
#[serde(rename_all = "camelCase")]
pub struct HealDetailedResult {
    /// Handle of the healed solid.
    pub solid: u32,
    /// Exact non-empty repair categories applied.
    pub repairs: Vec<HealRepairDisclosure>,
    /// Total number of repairs applied.
    pub total_repairs: u32,
    /// Both independent validators accepted the returned solid.
    pub verified: bool,
}

/// Typed result for `repairSolidDetailed`.
#[derive(Debug, serde::Serialize, Tsify)]
#[serde(rename_all = "camelCase")]
pub struct RepairDetailedResult {
    /// Handle of the repaired solid.
    pub solid: u32,
    /// Error count before repair.
    pub errors_before: u32,
    /// Exact non-empty repair categories applied.
    pub repairs: Vec<HealRepairDisclosure>,
    /// Total number of repairs applied.
    pub total_repairs: u32,
    /// Error count after repair; always zero on success.
    pub errors_after: u32,
    /// Both independent validators accepted the returned solid.
    pub verified: bool,
}

/// Typed result for `gcsSolve`.
#[derive(Debug, serde::Serialize, Tsify)]
#[serde(rename_all = "camelCase")]
pub struct GcsSolveResult {
    /// Whether the solver converged within tolerance.
    pub converged: bool,
    /// Number of DogLeg iterations used.
    pub iterations: u32,
    /// Maximum absolute residual after solving.
    pub max_residual: f64,
}

/// Residual magnitude attributed to one constraint in a `gcsSolveDetailed`
/// report.
///
/// A large magnitude is evidence about *where* a system is unsatisfied, not
/// proof that this constraint is at fault — one bad constraint pushes error
/// into every constraint sharing its parameters.
#[derive(Debug, serde::Serialize, Tsify)]
#[serde(rename_all = "camelCase")]
pub struct GcsConstraintResidual {
    /// The `gcsAddConstraint` handle this magnitude belongs to.
    pub constraint: u32,
    /// Largest absolute residual across the constraint's equations, measured
    /// at the solver's final iterate — its best attempt, before any rollback.
    /// Constraints the system could satisfy read ~0 here, so a magnitude that
    /// survives marks where it could not.
    pub max_residual: f64,
}

/// Typed result for `gcsSolveDetailed`.
///
/// Kernel-internal constraints (an arc's centre–endpoint tie) carry no
/// `gcsAddConstraint` handle. They are excluded from `constraintResiduals`
/// entirely and summarised by `internalMaxResidual` instead, so no internal
/// equation is ever attributed to a caller's constraint.
#[derive(Debug, serde::Serialize, Tsify)]
#[serde(rename_all = "camelCase")]
pub struct GcsSolveDiagnostics {
    /// Whether the solver reached the requested tolerance.
    pub converged: bool,
    /// Number of DogLeg iterations used.
    pub iterations: u32,
    /// Maximum absolute residual at the solver's final iterate.
    pub max_residual: f64,
    /// Maximum absolute residual at the state now published in the sketch.
    /// Differs from `maxResidual` only when `rolledBack` is set.
    pub published_max_residual: f64,
    /// Degrees of freedom remaining (`numParams - rank`).
    pub dof: u32,
    /// Rank of the constraint Jacobian.
    pub rank: u32,
    /// Total free solver parameters.
    pub num_params: u32,
    /// Total residual equations, kernel-internal constraints included.
    pub num_equations: u32,
    /// Per-constraint residuals for caller-added constraints only.
    pub constraint_residuals: Vec<GcsConstraintResidual>,
    /// Largest residual over kernel-internal constraints alone.
    pub internal_max_residual: f64,
    /// Whether the attempt was discarded and the pre-solve geometry restored.
    /// A rejected solve never leaves partially moved geometry published.
    pub rolled_back: bool,
    /// Whether some equation is linearly dependent on the others
    /// (`rank < numEquations`). Reported independently of `classification`,
    /// which can only name one state.
    pub redundant: bool,
    /// One of `solved`, `underConstrained`, `redundant`, `unsatisfied`.
    ///
    /// `unsatisfied` means the solver did not converge — it does **not**
    /// identify a conflicting constraint. Non-convergence is equally
    /// consistent with contradictory constraints, a poor starting point, or
    /// too small an iteration budget.
    pub classification: String,
}

/// Typed result for `polygonUnion2d` and `polygonBoolean2d`.
///
/// Each loop is a flat `[x0, y0, x1, y1, ...]` array of 2D coordinates.
/// `outer` loops are counter-clockwise, `holes` are clockwise; a loop is
/// implicitly closed (the last point is not repeated). Keeping the two
/// lists separate is the whole point of this type — a downstream consumer
/// building a face with holes must know which loops bound material and
/// which remove it.
#[derive(Debug, Default, serde::Serialize, Tsify)]
pub struct PolygonBoolean2dResult {
    /// Counter-clockwise outer boundary loops, each a flat `[x, y, ...]` array.
    pub outer: Vec<Vec<f64>>,
    /// Clockwise hole loops, each a flat `[x, y, ...]` array.
    pub holes: Vec<Vec<f64>>,
}

/// Typed result for `gcsDof`.
#[derive(Debug, serde::Serialize, Tsify)]
#[serde(rename_all = "camelCase")]
pub struct GcsDofResult {
    /// Degrees of freedom remaining (under-constrained dimensions).
    pub dof: u32,
    /// Rank of the constraint Jacobian.
    pub rank: u32,
    /// Total solver parameters.
    pub num_params: u32,
    /// Total constraint equations.
    pub num_equations: u32,
}

/// Typed result for `booleanWithQuality`: a boolean result with its
/// disclosed quality, so a consumer can tell an exact result from a
/// mesh-fallback one instead of silently losing analytic surfaces.
#[derive(Debug, serde::Serialize, Tsify)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct BooleanQualityResult {
    /// Handle of the result solid.
    pub solid: u32,
    /// `"exact"` when the exact pipeline produced the result; `"approximate"`
    /// when the mesh (co-refinement) fallback ran and analytic surface types
    /// were lost.
    pub quality: String,
    /// Tessellation deflection the fallback ran at, in model units. Present
    /// only when `quality` is `"approximate"`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub deflection: Option<f64>,
}

/// Typed result for `shellWithQuality`: a shell result with its
/// disclosed quality, so a consumer can tell an exact inner skin from a
/// sampled-NURBS one instead of silently losing analytic surfaces.
#[derive(Debug, serde::Serialize, Tsify)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct ShellQualityResult {
    /// Handle of the result solid.
    pub solid: u32,
    /// `"exact"` when every inner face is the exact analytic offset of its
    /// source face; `"approximate"` when the sampled NURBS path built the
    /// inner skin for the named faces.
    pub quality: String,
    /// Model-unit sample spacing the NURBS refit ran at. Present only when
    /// `quality` is `"approximate"`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub deflection: Option<f64>,
    /// Source-face indices whose inner skin is sampled. Present only when
    /// `quality` is `"approximate"`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub sampled_faces: Option<Vec<u32>>,
}

/// Typed result for `offsetFaceWithQuality`: a face-offset result with its
/// disclosed quality, so a consumer can tell an exact analytic offset from
/// a sampled NURBS refit.
#[derive(Debug, serde::Serialize, Tsify)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct FaceOffsetQualityResult {
    /// Handle of the result face.
    pub face: u32,
    /// `"exact"` when the analytic rule of the face's surface family
    /// produced the result; `"approximate"` when the NURBS face was offset
    /// by sampling and refitting.
    pub quality: String,
    /// Grid resolution per parameter direction the refit ran at. Present
    /// only when `quality` is `"approximate"`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub samples: Option<u32>,
}

/// Terminal state of a cancellable operation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, Tsify)]
#[serde(rename_all = "camelCase")]
pub enum CancellableOperationStatus {
    /// The operation committed a result.
    Completed,
    /// The operation observed cancellation and rolled back.
    Cancelled,
}

/// Typed result for `booleanWithCancellation`.
///
/// Cancellation is returned as data rather than an unstructured JavaScript
/// exception, so callers can distinguish it without parsing prose. Other
/// operation failures still reject the call normally.
#[derive(Debug, serde::Serialize, Tsify)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct CancellableBooleanResult {
    /// Discriminates a committed result from a rolled-back cancellation.
    pub status: CancellableOperationStatus,
    /// Stable native cancellation code, present only when cancelled.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub code: Option<String>,
    /// Completed boolean result, absent when cancelled.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub result: Option<BooleanQualityResult>,
}

/// Per-edge convexity verdict for `edgeConvexity`.
///
/// The `relation` retires the consumer adapter's `radialSense` inference
/// and its `'convex'` fallback: it is the kernel's own quadrant-probe
/// verdict, and `unknown` never guesses. `dihedralAngle` is the signed angle
/// between the two effective outward normals in radians — positive for
/// convex, negative for concave, near zero for tangent — and `null` when
/// the relation is `unknown` or the angle is unavailable.
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, Tsify)]
#[serde(rename_all = "lowercase")]
pub enum EdgeConvexityRelation {
    /// The edge rounds off material.
    Convex,
    /// The edge is re-entrant.
    Concave,
    /// The faces meet with aligned outward normals.
    Tangent,
    /// Self-seam, non-manifold, degenerate, or over-probed: no verdict.
    Unknown,
}

/// Typed result for `edgeConvexity`.
#[derive(Debug, serde::Serialize, Tsify)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct EdgeConvexityResult {
    /// Convex, concave, tangent, or unknown (never a guess).
    pub relation: EdgeConvexityRelation,
    /// Signed normal angle in radians, or `null` for unknown edges.
    pub dihedral_angle: Option<f64>,
}

/// One row of `solidEdgeRelations`: the edge handle plus its convexity.
///
/// Ship the bulk binding and tell the consumer to use it: a per-edge loop
/// over `edgeConvexity` on a 2 000-edge import rebuilds adjacency per call
/// (the quadratic trap), while this call builds it once.
#[derive(Debug, serde::Serialize, Tsify)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct EdgeRelationRow {
    /// Edge handle (`u32` arena index).
    pub edge: u32,
    /// Convex, concave, tangent, or unknown (never a guess).
    pub relation: EdgeConvexityRelation,
    /// Signed normal angle in radians, or `null` for unknown edges.
    pub dihedral_angle: Option<f64>,
}

/// Material side for `faceMaterialSense`: `"outward"` (boss-like) or
/// `"inward"` (bore- or pocket-like).
///
/// A different question from edge convexity: a bore's top rim is convex
/// while its wall is inward. Report both; never collapse them.
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, Tsify)]
#[serde(rename_all = "lowercase")]
pub enum FaceMaterialSense {
    /// Boss-like wall: effective outward normal points away from the axis
    /// or centre.
    Outward,
    /// Bore- or pocket-like wall: effective outward normal points toward
    /// the axis or centre.
    Inward,
}

/// Signed local surface draft. Angles are radians; this is not a trim or undercut test.
#[derive(serde::Serialize, Tsify)]
#[serde(rename_all = "camelCase")]
pub struct DraftAngleResult {
    /// Signed angle relative to the pull direction.
    pub angle_radians: f64,
    /// Effective outward unit normal as `[x, y, z]`.
    pub outward_normal: Vec<f64>,
}

/// One constant-angle planar face in a solid draft report.
#[derive(serde::Serialize, Tsify)]
#[serde(rename_all = "camelCase")]
pub struct PlanarFaceDraftResult {
    /// Live source face handle.
    pub face: u32,
    /// Signed angle in radians.
    pub angle_radians: f64,
    /// Effective outward unit normal as `[x, y, z]`.
    pub outward_normal: Vec<f64>,
}
