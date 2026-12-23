// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Shared free functions and constants used across WASM binding modules.

#![allow(
    clippy::missing_errors_doc,
    clippy::cast_possible_truncation,
    clippy::cast_precision_loss
)]

use remus_math::mat::Mat4;
use remus_math::vec::{Point2, Point3, Vec3};
use remus_operations::boolean::BooleanOp;
use remus_operations::tessellate;
use remus_topology::Topology;
use wasm_bindgen::prelude::*;

use crate::error::{StructuredWasmError, WasmError, validate_all_finite};
use crate::handles::face_id_to_u32;
use crate::shapes::JsMesh;

/// Default tolerance for vertices created by the kernel.
pub const TOL: f64 = 1e-7;

/// The first object key a JSON text gives twice in one object, at any depth.
///
/// Reading the text into a [`serde_json::Value`] keeps the last value of such
/// a key and drops the others, so an unknown one would pass unseen.
#[derive(Default)]
pub struct RepeatedKey(pub Option<String>);

impl<'de> serde::Deserialize<'de> for RepeatedKey {
    fn deserialize<D: serde::Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        struct Scan;
        impl<'de> serde::de::Visitor<'de> for Scan {
            type Value = RepeatedKey;

            fn expecting(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
                formatter.write_str("a JSON value")
            }
            fn visit_bool<E>(self, _: bool) -> Result<RepeatedKey, E> {
                Ok(RepeatedKey::default())
            }
            fn visit_i64<E>(self, _: i64) -> Result<RepeatedKey, E> {
                Ok(RepeatedKey::default())
            }
            fn visit_u64<E>(self, _: u64) -> Result<RepeatedKey, E> {
                Ok(RepeatedKey::default())
            }
            fn visit_f64<E>(self, _: f64) -> Result<RepeatedKey, E> {
                Ok(RepeatedKey::default())
            }
            fn visit_str<E>(self, _: &str) -> Result<RepeatedKey, E> {
                Ok(RepeatedKey::default())
            }
            fn visit_unit<E>(self) -> Result<RepeatedKey, E> {
                Ok(RepeatedKey::default())
            }
            fn visit_seq<A: serde::de::SeqAccess<'de>>(
                self,
                mut items: A,
            ) -> Result<RepeatedKey, A::Error> {
                let mut found = None;
                while let Some(RepeatedKey(inner)) = items.next_element()? {
                    found = found.or(inner);
                }
                Ok(RepeatedKey(found))
            }
            fn visit_map<A: serde::de::MapAccess<'de>>(
                self,
                mut entries: A,
            ) -> Result<RepeatedKey, A::Error> {
                let mut keys = std::collections::BTreeSet::new();
                let mut found = None;
                while let Some(key) = entries.next_key::<String>()? {
                    let RepeatedKey(inner) = entries.next_value()?;
                    if keys.contains(&key) {
                        found = found.or(Some(key));
                    } else {
                        keys.insert(key);
                    }
                    found = found.or(inner);
                }
                Ok(RepeatedKey(found))
            }
        }
        deserializer.deserialize_any(Scan)
    }
}

/// Collect fallible items into a `Vec` without compiling the standard
/// library's `try_process` and `GenericShunt` adapters for each iterator. As
/// with `collect::<Result<Vec<_>, _>>()`, items are taken in order, the
/// iterator is not advanced past the first error, and that error is returned.
pub trait TryCollectVec<T, E>: Iterator<Item = Result<T, E>> + Sized {
    fn try_collect_vec(self) -> Result<Vec<T>, E> {
        // Grown as `collect` grows it: `GenericShunt` reports no lower bound,
        // so the standard collect also starts from empty.
        let mut items = Vec::new();
        for item in self {
            items.push(item?);
        }
        Ok(items)
    }
}

impl<T, E, I: Iterator<Item = Result<T, E>>> TryCollectVec<T, E> for I {}

/// [`TryCollectVec`] for optional items: `None` as soon as one item is
/// `None`, as with `collect::<Option<Vec<_>>>()`.
pub trait CollectSomeVec<T>: Iterator<Item = Option<T>> + Sized {
    fn collect_some_vec(self) -> Option<Vec<T>> {
        let mut items = Vec::new();
        for item in self {
            items.push(item?);
        }
        Some(items)
    }
}

impl<T, I: Iterator<Item = Option<T>>> CollectSomeVec<T> for I {}

/// The JSON shape of `projectSilhouettes`, shared by its direct and batch
/// forms: flat `[x, y, …]` polylines as `projectEdges` returns them, the
/// faces left out by handle and surface tag, and the handles of the NURBS
/// faces whose silhouettes were traced.
pub fn silhouettes_json(
    result: &remus_operations::projection::ProjectedSilhouettes,
) -> serde_json::Value {
    let flatten = |polys: &[Vec<Point2>]| -> Vec<Vec<f64>> {
        polys
            .iter()
            .map(|poly| poly.iter().flat_map(|p| [p.x(), p.y()]).collect())
            .collect()
    };
    let unsupported: Vec<serde_json::Value> = result
        .unsupported
        .iter()
        .map(|u| crate::json_out::json_object!({ "face": face_id_to_u32(u.face), "surface": u.surface }))
        .collect();
    let approximate: Vec<u32> = result
        .approximate
        .iter()
        .map(|&face| face_id_to_u32(face))
        .collect();
    crate::json_out::json_object!({
        "visible": flatten(&result.visible),
        "hidden": flatten(&result.hidden),
        "unsupported": unsupported,
        "approximate": approximate,
    })
}

/// Optional boolean argument: absent or `null` reads as `None`.
pub fn get_optional_bool(
    args: &serde_json::Value,
    name: &str,
) -> Result<Option<bool>, StructuredWasmError> {
    match args.get(name) {
        None | Some(serde_json::Value::Null) => Ok(None),
        Some(value) => value.as_bool().map(Some).ok_or_else(|| {
            StructuredWasmError::invalid_argument(
                format!("invalid '{name}': expected boolean"),
                Some(name),
            )
        }),
    }
}

/// Optional number argument: absent or `null` reads as `None`. Range checks
/// stay with the operation so direct and batch calls refuse identically.
pub fn get_optional_f64(
    args: &serde_json::Value,
    name: &str,
) -> Result<Option<f64>, StructuredWasmError> {
    match args.get(name) {
        None | Some(serde_json::Value::Null) => Ok(None),
        Some(value) => value.as_f64().map(Some).ok_or_else(|| {
            StructuredWasmError::invalid_argument(
                format!("invalid '{name}': expected number"),
                Some(name),
            )
        }),
    }
}

// ── Parsing helpers ───────────────────────────────────────────────

/// Parse flat `[x,y,z, ...]` coordinates into `Vec<Point3>`.
pub fn parse_points(coords: &[f64]) -> Result<Vec<Point3>, JsError> {
    Ok(parse_points_checked(coords)?)
}

/// [`parse_points`] returning a [`WasmError`] instead of a `JsError`.
///
/// `JsError` cannot be constructed on non-wasm targets, so parsing that must
/// stay reachable from native unit tests or from `executeBatch` dispatch has
/// to go through this form (the same split as
/// [`parse_polygon_2d_checked`]).
///
/// # Errors
///
/// Returns [`WasmError::InvalidInput`] if the length is not a multiple of
/// three, or if any coordinate is not finite.
pub fn parse_points_checked(coords: &[f64]) -> Result<Vec<Point3>, WasmError> {
    if !coords.len().is_multiple_of(3) {
        return Err(WasmError::InvalidInput {
            reason: format!(
                "coordinate array length must be a multiple of 3, got {}",
                coords.len()
            ),
        });
    }
    validate_all_finite(coords, "coordinate array")?;
    Ok(coords
        .chunks_exact(3)
        .map(|c| Point3::new(c[0], c[1], c[2]))
        .collect())
}

/// Parse flat coordinates into a 2D grid of points.
pub fn parse_point_grid(
    coords: &[f64],
    rows: usize,
    cols: usize,
) -> Result<Vec<Vec<Point3>>, JsError> {
    if rows == 0 || cols == 0 {
        return Err(WasmError::InvalidInput {
            reason: format!("rows and cols must be > 0, got {rows}x{cols}"),
        }
        .into());
    }
    let total = rows
        .checked_mul(cols)
        .ok_or_else(|| WasmError::InvalidInput {
            reason: format!("rows*cols overflow: {rows}*{cols}"),
        })?;
    let points = parse_points(coords)?;
    if points.len() != total {
        return Err(WasmError::InvalidInput {
            reason: format!(
                "expected {total} points ({rows}x{cols}), got {}",
                points.len()
            ),
        }
        .into());
    }
    Ok(points.chunks(cols).map(<[Point3]>::to_vec).collect())
}

/// Parse a flat 16-element array into a `Mat4` (row-major).
pub fn parse_mat4(elems: &[f64]) -> Result<Mat4, JsError> {
    if elems.len() != 16 {
        return Err(WasmError::InvalidInput {
            reason: format!("matrix requires 16 elements, got {}", elems.len()),
        }
        .into());
    }
    validate_all_finite(elems, "matrix")?;
    let rows = std::array::from_fn(|i| std::array::from_fn(|j| elems[i * 4 + j]));
    Ok(Mat4(rows))
}

/// Convert a `Mat4` to a flat 16-element f64 array for JSON (row-major).
pub fn mat4_to_array(mat: &Mat4) -> Vec<f64> {
    let mut out = Vec::with_capacity(16);
    for row in &mat.0 {
        for &v in row {
            out.push(v);
        }
    }
    out
}

/// Parse a boolean operation string to the enum.
pub fn parse_boolean_op(op: &str) -> Result<BooleanOp, JsError> {
    match op {
        "fuse" | "union" => Ok(BooleanOp::Fuse),
        "cut" | "difference" => Ok(BooleanOp::Cut),
        "intersect" | "intersection" => Ok(BooleanOp::Intersect),
        _ => Err(WasmError::InvalidInput {
            reason: format!("unknown boolean op: {op}"),
        }
        .into()),
    }
}

/// Extract a required `f64` value from a JSON object.
pub fn get_f64(args: &serde_json::Value, key: &str) -> Result<f64, StructuredWasmError> {
    args[key].as_f64().ok_or_else(|| {
        StructuredWasmError::invalid_argument(format!("missing or invalid '{key}'"), Some(key))
    })
}

/// Extract a required boolean value from a JSON object.
pub fn get_bool(args: &serde_json::Value, key: &str) -> Result<bool, StructuredWasmError> {
    args[key].as_bool().ok_or_else(|| {
        StructuredWasmError::invalid_argument(
            format!("missing or invalid '{key}' boolean"),
            Some(key),
        )
    })
}

/// Extract a required array of `f64` from a JSON object.
///
/// # Errors
///
/// Returns a message naming `key` if it is missing or not an array, or
/// naming the offending index if an element is not a number.
pub fn get_f64_array(args: &serde_json::Value, key: &str) -> Result<Vec<f64>, StructuredWasmError> {
    args[key]
        .as_array()
        .ok_or_else(|| {
            StructuredWasmError::invalid_argument(
                format!("missing or invalid '{key}' array"),
                Some(key),
            )
        })?
        .iter()
        .enumerate()
        .map(|(i, v)| {
            v.as_f64().ok_or_else(|| {
                let argument = format!("{key}[{i}]");
                StructuredWasmError::invalid_argument(
                    format!("{argument} is not a number"),
                    Some(&argument),
                )
            })
        })
        .collect()
}

/// Extract a required array of `u32` from a JSON object.
///
/// # Errors
///
/// Returns a message naming `key` if it is missing or not an array, or
/// naming the offending index if an element is not a `u32`.
pub fn get_u32_array(args: &serde_json::Value, key: &str) -> Result<Vec<u32>, StructuredWasmError> {
    args[key]
        .as_array()
        .ok_or_else(|| {
            StructuredWasmError::invalid_argument(
                format!("missing or invalid '{key}' array"),
                Some(key),
            )
        })?
        .iter()
        .enumerate()
        .map(|(i, v)| {
            v.as_u64()
                .and_then(|n| u32::try_from(n).ok())
                .ok_or_else(|| {
                    let argument = format!("{key}[{i}]");
                    StructuredWasmError::invalid_argument(
                        format!("{argument} is not a u32"),
                        Some(&argument),
                    )
                })
        })
        .collect()
}

/// Extract an OPTIONAL array of `u32` handles: absent or null yields an empty
/// list, but a array that IS present is parsed strictly.
///
/// The batch dispatch used to inline
/// `filter_map(|v| v.as_u64().map(|n| n as u32))` at twelve sites, which fails
/// open twice over. `filter_map` DROPS an element it cannot read, so
/// `edges: [0, "x", 1]` filleted two of the three edges asked for and reported
/// success; and `n as u32` truncates, so the handle `4294967296` wrapped to `0`
/// and filleted edge 0 instead of reporting an unknown handle — also as success.
/// Both are wrong answers a caller has no way to notice. The strict parse those
/// sites needed already existed in [`get_u32_array`]; only the missing-key case
/// differed, which is what this wrapper preserves.
///
/// # Errors
///
/// Returns a message naming `key` if it is present but not an array, or naming
/// the offending index if an element is not a `u32`.
pub fn get_u32_array_optional(
    args: &serde_json::Value,
    key: &str,
) -> Result<Vec<u32>, StructuredWasmError> {
    match args.get(key) {
        None | Some(serde_json::Value::Null) => Ok(Vec::new()),
        Some(_) => get_u32_array(args, key),
    }
}

/// Extract a required `u32` value from a JSON object.
pub fn get_u32(args: &serde_json::Value, key: &str) -> Result<u32, StructuredWasmError> {
    args[key]
        .as_u64()
        .ok_or_else(|| {
            StructuredWasmError::invalid_argument(format!("missing or invalid '{key}'"), Some(key))
        })
        .and_then(|value| {
            u32::try_from(value).map_err(|_| {
                StructuredWasmError::invalid_argument(
                    format!("'{key}' exceeds the u32 range"),
                    Some(key),
                )
            })
        })
}

/// Extract an index representable by the target's `usize` from a JSON value.
pub fn json_usize(val: &serde_json::Value, key: &str) -> Result<usize, WasmError> {
    val[key]
        .as_u64()
        .and_then(|value| usize::try_from(value).ok())
        .ok_or_else(|| WasmError::InvalidInput {
            reason: format!("missing or invalid '{key}' index"),
        })
}

/// Extract an `f64` from a JSON value.
pub fn json_f64(val: &serde_json::Value, key: &str) -> Result<f64, WasmError> {
    val[key].as_f64().ok_or_else(|| WasmError::InvalidInput {
        reason: format!("missing or invalid '{key}'"),
    })
}

// ── Edge/face helpers ─────────────────────────────────────────────

/// Attempt a fillet through the kernel's one cascade, validating output.
///
/// This is [`remus_operations::blend_ops::fillet_cascade`] (walking engine,
/// then the rolling-ball rebuild; no flat bevel) after dropping the tangent
/// and degenerate edges the selection may carry. Every candidate is validated
/// as a closed solid and every attempt is transactional, so a rejected
/// attempt never leaves the input partly filleted.
///
/// # Errors
///
/// When no engine produces a valid closed solid, returns the walking engine's
/// typed error (`UnsupportedVertexBlend`, `TrimmingFailure`, `RadiusTooLarge`,
/// …) rather than the historical silent input-handle no-op. The input solid is
/// always left in its untouched pre-attempt state on failure.
// The bindings reach the cascade through `fillet_whole_selection_result`;
// this plain-handle form remains for the helper tests below.
#[cfg_attr(not(test), allow(dead_code))]
pub fn try_fillet(
    topo: &mut remus_topology::Topology,
    solid_id: remus_topology::solid::SolidId,
    edge_ids: &[remus_topology::edge::EdgeId],
    radius: f64,
) -> Result<remus_topology::solid::SolidId, remus_operations::OperationsError> {
    try_fillet_with_origins(topo, solid_id, edge_ids, radius).map(|(solid, _)| solid)
}

/// [`try_fillet`], also returning whatever face provenance the engine that
/// succeeded recorded.
///
/// Only the walking builder keeps a record; the rolling-ball rebuilds re-mint
/// the faces they touch and return `None`, which the caller must report as an
/// inference rather than passing off as fact.
///
/// # Errors
///
/// Same as [`try_fillet`].
pub fn try_fillet_with_origins(
    topo: &mut remus_topology::Topology,
    solid_id: remus_topology::solid::SolidId,
    edge_ids: &[remus_topology::edge::EdgeId],
    radius: f64,
) -> Result<
    (
        remus_topology::solid::SolidId,
        Option<remus_operations::blend_ops::BlendFaceOrigins>,
    ),
    remus_operations::OperationsError,
> {
    try_fillet_result(topo, solid_id, edge_ids, radius)
        .map(|result| (result.solid, result.face_origins))
}

/// [`try_fillet`], returning the complete [`BlendResult`] of the cascade so a
/// caller can disclose which engine produced the solid.
///
/// [`BlendResult`]: remus_operations::blend_ops::BlendResult
///
/// # Errors
///
/// Same as [`try_fillet`].
pub fn try_fillet_result(
    topo: &mut remus_topology::Topology,
    solid_id: remus_topology::solid::SolidId,
    edge_ids: &[remus_topology::edge::EdgeId],
    radius: f64,
) -> Result<remus_operations::blend_ops::BlendResult, remus_operations::OperationsError> {
    // Drop tangent / degenerate edges (e.g. a fillet face's G1 contact line
    // with its planar neighbour). If none qualify there is nothing to blend,
    // which is a selection problem the caller must hear about — not a
    // success.
    let edges = remus_operations::query::filter_filletable_edges(topo, solid_id, edge_ids)?;
    if edges.is_empty() {
        return Err(remus_operations::OperationsError::InvalidInput {
            reason:
                "no filletable edges in the selection (tangent and degenerate edges are skipped)"
                    .into(),
        });
    }
    let edges = edges.as_slice();

    remus_operations::blend_ops::fillet_cascade(topo, solid_id, edges, radius)
}

/// [`try_fillet`], with the rule that the answer must cover every edge named.
///
/// The `fillet` binding used to retry on the PLANAR SUBSET of the selection
/// whenever the whole set failed, and return that subset's solid as if it were
/// the blend that was asked for. Nothing about the returned handle said
/// otherwise: a fresh, valid, watertight solid whose volume sat inside the
/// plausible envelope. A selection mixing a plate's top perimeter with its bore
/// rim came back byte-identical to the perimeter-only result, the rim silently
/// dropped — though that rim rounds perfectly when picked on its own. A caller
/// had no way to detect it.
///
/// A refused selection preserves the cascade's typed cause. Neither subset
/// is advertised as blendable without constructing and validating it.
///
/// # Errors
///
/// Returns the engine cascade's typed failure without inferring failed seeds
/// from their surface classes.
pub fn fillet_whole_selection(
    topo: &mut remus_topology::Topology,
    solid_id: remus_topology::solid::SolidId,
    edge_ids: &[remus_topology::edge::EdgeId],
    radius: f64,
) -> Result<remus_topology::solid::SolidId, remus_operations::OperationsError> {
    fillet_whole_selection_result(topo, solid_id, edge_ids, radius).map(|result| result.solid)
}

/// [`fillet_whole_selection`], returning the complete cascade
/// [`BlendResult`](remus_operations::blend_ops::BlendResult).
///
/// # Errors
///
/// Same as [`fillet_whole_selection`].
pub fn fillet_whole_selection_result(
    topo: &mut remus_topology::Topology,
    solid_id: remus_topology::solid::SolidId,
    edge_ids: &[remus_topology::edge::EdgeId],
    radius: f64,
) -> Result<remus_operations::blend_ops::BlendResult, remus_operations::OperationsError> {
    // Preserve the engine's actual diagnosis. Filtering planar seeds does not
    // test either subset and cannot establish which edges work separately.
    try_fillet_result(topo, solid_id, edge_ids, radius)
}

/// [`fillet_whole_selection_result`] under an operation context: the same
/// edge filter and cascade, bounded by the context's cancellation token and
/// blend walk-step budget, refusing typed and transactionally when either
/// trips.
///
/// # Errors
///
/// Same as [`fillet_whole_selection`], plus `Math(Cancelled)` and
/// `Math(ResourceLimitExceeded)`.
pub fn fillet_whole_selection_with_context(
    topo: &mut remus_topology::Topology,
    solid_id: remus_topology::solid::SolidId,
    edge_ids: &[remus_topology::edge::EdgeId],
    radius: f64,
    context: &remus_math::context::OperationContext,
) -> Result<remus_operations::blend_ops::GovernedBlend, remus_operations::OperationsError> {
    context.check_cancelled()?;
    let edges = remus_operations::query::filter_filletable_edges(topo, solid_id, edge_ids)?;
    if edges.is_empty() {
        return Err(remus_operations::OperationsError::InvalidInput {
            reason:
                "no filletable edges in the selection (tangent and degenerate edges are skipped)"
                    .into(),
        });
    }
    remus_operations::blend_ops::fillet_cascade_with_context(
        topo, solid_id, &edges, radius, context,
    )
}

/// Chamfer edges, falling back to the v2 walking engine when the v1 flat-bevel
/// engine cannot handle the geometry.
///
/// v1 is tried FIRST so every case it already handles keeps its exact current
/// behaviour — this is purely additive, turning errors into successes rather
/// than moving work between engines. v1 is planar-only and errors out on a
/// curved neighbour (a cylinder rim reports "cannot normalize zero vector"),
/// which is what left the OpenZCAD flange demo unable to chamfer its rim once
/// the booleans went analytic and started handing it real circles.
///
/// Note `blend_ops::chamfer_v2` itself routes planar-line edge sets back to the
/// same v1 code, so the fallback only ever adds the builder path.
///
/// # Errors
///
/// Returns the v2 engine's error if both engines fail. Unlike `try_fillet`,
/// failure is NOT reported by returning the input handle: a chamfer that
/// silently does nothing while reporting success is the no-op trap, and the
/// caller (and its user) is better served by the error.
pub fn try_chamfer(
    topo: &mut remus_topology::Topology,
    solid_id: remus_topology::solid::SolidId,
    edge_ids: &[remus_topology::edge::EdgeId],
    distance: f64,
) -> Result<remus_topology::solid::SolidId, remus_operations::OperationsError> {
    try_chamfer_with_origins(topo, solid_id, edge_ids, distance).map(|(solid, _)| solid)
}

/// [`try_chamfer`] with construction history from whichever production engine
/// succeeds.
pub fn try_chamfer_with_origins(
    topo: &mut remus_topology::Topology,
    solid_id: remus_topology::solid::SolidId,
    edge_ids: &[remus_topology::edge::EdgeId],
    distance: f64,
) -> Result<
    (
        remus_topology::solid::SolidId,
        Option<remus_operations::blend_ops::BlendFaceOrigins>,
    ),
    remus_operations::OperationsError,
> {
    try_chamfer_with_engine(topo, solid_id, edge_ids, distance)
        .map(|(solid, origins, _)| (solid, origins))
}

/// [`try_chamfer_with_origins`], also naming the engine that produced the
/// solid (`PlanarBevel` for the flat bevel, the walking builder's own
/// [`BlendEngine`](remus_operations::blend_ops::BlendEngine) otherwise).
///
/// # Errors
///
/// Same as [`try_chamfer`].
pub fn try_chamfer_with_engine(
    topo: &mut remus_topology::Topology,
    solid_id: remus_topology::solid::SolidId,
    edge_ids: &[remus_topology::edge::EdgeId],
    distance: f64,
) -> Result<
    (
        remus_topology::solid::SolidId,
        Option<remus_operations::blend_ops::BlendFaceOrigins>,
        remus_operations::blend_ops::BlendEngine,
    ),
    remus_operations::OperationsError,
> {
    let is_valid = |topo: &remus_topology::Topology, s: remus_topology::solid::SolidId| -> bool {
        topo.solid(s)
            .and_then(|sd| topo.shell(sd.outer_shell()))
            .map(|sh| remus_topology::validation::validate_shell_closed(sh, topo).is_ok())
            .unwrap_or(false)
    };

    // Both engines mutate the shared arena in place, so a rejected attempt
    // leaves the input partly chamfered. Snapshot once and roll back after a
    // rejected attempt so the next engine starts clean — the same discipline
    // `try_fillet` uses, and for the same reason (a "failed" blend otherwise
    // ships a corrupted body).
    let snapshot = topo.clone();

    if let Ok((s, origins)) =
        remus_operations::blend_ops::planar_chamfer_with_origins(topo, solid_id, edge_ids, distance)
        && is_valid(topo, s)
    {
        return Ok((
            s,
            Some(origins),
            remus_operations::blend_ops::BlendEngine::PlanarBevel,
        ));
    }
    topo.restore_preserving_handle_slots(&snapshot);

    match remus_operations::blend_ops::chamfer_v2(topo, solid_id, edge_ids, distance, distance) {
        Ok(r) if is_valid(topo, r.solid) => Ok((r.solid, r.face_origins, r.engine)),
        Ok(_) => {
            topo.restore_preserving_handle_slots(&snapshot);
            Err(remus_operations::OperationsError::InvalidInput {
                reason: "chamfer produced an open shell".into(),
            })
        }
        Err(e) => {
            topo.restore_preserving_handle_slots(&snapshot);
            Err(e)
        }
    }
}

/// Convert a fillet/chamfer failure into a `JsError` whose message starts
/// with the stable machine-readable code from
/// [`remus_operations::blend_ops::blend_failure_code`], e.g.
/// `unsupported-vertex-blend: blend: unsupported vertex blend at Id(16): 2
/// stripes meet`. Callers across the WASM boundary branch on the prefix.
pub fn fillet_failure_js_error(error: &remus_operations::OperationsError) -> JsError {
    JsError::new(&format!(
        "{}: {error}",
        remus_operations::blend_ops::blend_failure_code(error)
    ))
}

/// Extract a human-readable message from a `catch_unwind` panic payload.
pub fn panic_message(payload: &Box<dyn std::any::Any + Send>, operation: &str) -> String {
    if let Some(s) = payload.downcast_ref::<&str>() {
        format!("{operation} operation panicked: {s}")
    } else if let Some(s) = payload.downcast_ref::<String>() {
        format!("{operation} operation panicked: {s}")
    } else {
        format!("{operation} operation panicked (unknown cause)")
    }
}

/// Create a tiny degenerate polygon face at a point, matching the vertex
/// count of the first existing profile. Used for loft start/end points.
pub fn create_apex_face(
    topo: &mut Topology,
    point: Point3,
    existing_profiles: &[remus_topology::face::FaceId],
) -> Result<remus_topology::face::FaceId, WasmError> {
    // Determine target vertex count from the first profile.
    let n = if let Some(&fid) = existing_profiles.first() {
        let verts = remus_operations::boolean::face_polygon(topo, fid)?;
        verts.len().max(3)
    } else {
        3
    };

    // Create a tiny polygon at the apex point.
    let epsilon = 1e-6;
    let mut pts = Vec::with_capacity(n);
    for i in 0..n {
        let angle = 2.0 * std::f64::consts::PI * (i as f64) / (n as f64);
        pts.push(Point3::new(
            point.x() + epsilon * angle.cos(),
            point.y() + epsilon * angle.sin(),
            point.z(),
        ));
    }

    let wire_id = remus_topology::builder::make_polygon_wire(topo, &pts, TOL)?;
    let face_id = remus_topology::builder::make_face_from_wire(topo, wire_id)?;
    Ok(face_id)
}

// ── Mesh / tessellation helpers ───────────────────────────────────

/// Build a `TriangleMesh` from flat position/index arrays.
pub fn build_triangle_mesh(
    positions: &[f64],
    indices: &[u32],
) -> Result<tessellate::TriangleMesh, JsError> {
    Ok(build_triangle_mesh_checked(positions, indices)?)
}

/// [`build_triangle_mesh`] returning a [`WasmError`] instead of a `JsError`.
///
/// Indices come straight from JS and used to be copied through unchecked. The
/// mesh boolean indexes `positions` with them directly, so an out-of-range
/// value is not an error there — it is a slice panic, and a panic in wasm
/// ABORTS THE INSTANCE: the kernel is dead until the page reloads, which a
/// caller can neither catch nor recover from. Reproduced with three positions
/// and an index of 99:
///
/// ```text
/// index out of bounds: the len is 3 but the index is 99
///   at operations/src/mesh_boolean.rs:1704
/// ```
///
/// Rejecting here keeps it a returnable error. Split from the `JsError` form so
/// it is testable: `JsError` cannot be constructed on a non-wasm target.
///
/// # Errors
///
/// Returns [`WasmError::InvalidInput`] if `positions` is malformed, the index
/// count is not a multiple of three, or any index addresses a vertex that does
/// not exist.
pub fn build_triangle_mesh_checked(
    positions: &[f64],
    indices: &[u32],
) -> Result<tessellate::TriangleMesh, WasmError> {
    let pts = parse_points_checked(positions)?;

    if !indices.len().is_multiple_of(3) {
        return Err(WasmError::InvalidInput {
            reason: format!(
                "triangle index count must be a multiple of 3, got {}",
                indices.len()
            ),
        });
    }
    let vertex_count = pts.len();
    if let Some(bad) = indices.iter().find(|&&i| i as usize >= vertex_count) {
        return Err(WasmError::InvalidInput {
            reason: format!("triangle index {bad} is out of range for {vertex_count} vertices"),
        });
    }

    // Compute normals as zero vectors (mesh_boolean recomputes them)
    let normals = vec![Vec3::new(0.0, 0.0, 0.0); pts.len()];
    Ok(tessellate::TriangleMesh {
        positions: pts,
        normals,
        indices: indices.to_vec(),
    })
}

/// Convert a `TriangleMesh` to `JsMesh`.
pub fn triangle_mesh_to_js(mesh: &tessellate::TriangleMesh) -> JsMesh {
    JsMesh::from(mesh.clone())
}

// ── Classification / serialization ────────────────────────────────

/// Convert a `PointClassification` to a string.
pub fn classify_to_string(c: remus_operations::classify::PointClassification) -> String {
    match c {
        remus_operations::classify::PointClassification::Inside => "inside".into(),
        remus_operations::classify::PointClassification::Outside => "outside".into(),
        remus_operations::classify::PointClassification::OnBoundary => "boundary".into(),
    }
}

/// Serialize a `Feature` enum to JSON.
pub fn serialize_feature(f: &remus_operations::feature_recognition::Feature) -> serde_json::Value {
    use remus_operations::feature_recognition::Feature;
    match f {
        Feature::Hole {
            faces,
            diameter,
            through,
        } => crate::json_out::json_object!({
            "type": "hole",
            "faces": faces.iter().map(|f| face_id_to_u32(*f)).collect::<Vec<_>>(),
            "diameter": diameter,
            "through": through,
        }),
        Feature::Chamfer {
            face,
            adjacent,
            angle,
        } => crate::json_out::json_object!({
            "type": "chamfer",
            "face": face_id_to_u32(*face),
            "adjacent": [face_id_to_u32(adjacent.0), face_id_to_u32(adjacent.1)],
            "angle": angle,
        }),
        Feature::FilletLike { face, area } => crate::json_out::json_object!({
            "type": "filletLike",
            "face": face_id_to_u32(*face),
            "area": area,
        }),
        Feature::Pocket { floor, walls } => crate::json_out::json_object!({
            "type": "pocket",
            "floor": face_id_to_u32(*floor),
            "walls": walls.iter().map(|f| face_id_to_u32(*f)).collect::<Vec<_>>(),
        }),
        Feature::Pattern {
            feature_indices,
            pattern_type,
            count,
            spacing,
        } => crate::json_out::json_object!({
            "type": "pattern",
            "featureIndices": feature_indices,
            "patternType": format!("{pattern_type:?}").to_lowercase(),
            "count": count,
            "spacing": spacing,
        }),
        _ => crate::json_out::json_object!({ "type": "unknown" }),
    }
}

#[cfg(test)]
mod feature_serialization_tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    #[test]
    fn hole_serialization_includes_through_classification() {
        let mut topo = remus_topology::Topology::new();
        let solid = remus_operations::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        let face = remus_topology::explorer::solid_faces(&topo, solid).unwrap()[0];
        let feature = remus_operations::feature_recognition::Feature::Hole {
            faces: vec![face],
            diameter: Some(2.0),
            through: true,
        };

        let json = serialize_feature(&feature);
        assert_eq!(json["type"], "hole");
        assert_eq!(json["through"], true);
        assert_eq!(json["diameter"], 2.0);
    }
}

// ── Sketch constraint parsing ─────────────────────────────────────

/// Parse a sketch constraint from a JSON value.
pub fn parse_sketch_constraint(
    val: &serde_json::Value,
) -> Result<remus_operations::sketch::Constraint, WasmError> {
    use remus_operations::sketch::Constraint;
    let ty = val["type"].as_str().unwrap_or("");
    match ty {
        "coincident" => {
            let p1 = json_usize(val, "p1")?;
            let p2 = json_usize(val, "p2")?;
            Ok(Constraint::Coincident(p1, p2))
        }
        "distance" => {
            let p1 = json_usize(val, "p1")?;
            let p2 = json_usize(val, "p2")?;
            let v = json_f64(val, "value")?;
            Ok(Constraint::Distance(p1, p2, v))
        }
        "fixX" => {
            let p = json_usize(val, "point")?;
            let v = json_f64(val, "value")?;
            Ok(Constraint::FixX(p, v))
        }
        "fixY" => {
            let p = json_usize(val, "point")?;
            let v = json_f64(val, "value")?;
            Ok(Constraint::FixY(p, v))
        }
        "vertical" => {
            let p1 = json_usize(val, "p1")?;
            let p2 = json_usize(val, "p2")?;
            Ok(Constraint::Vertical(p1, p2))
        }
        "horizontal" => {
            let p1 = json_usize(val, "p1")?;
            let p2 = json_usize(val, "p2")?;
            Ok(Constraint::Horizontal(p1, p2))
        }
        "angle" => {
            let p1 = json_usize(val, "p1")?;
            let p2 = json_usize(val, "p2")?;
            // Backward compat: old API was (p1, p2, value) for single-line angle.
            // New API is (p1, p2, p3, p4, value) for angle between two lines.
            // When p3 and p4 are both absent, they default to p1/p2 (zero angle
            // between same line). A present index is parsed strictly, and a
            // lone p3 or p4 is refused rather than completed from line one.
            let present = |key: &str| !matches!(val.get(key), None | Some(serde_json::Value::Null));
            let (p3, p4) = match (present("p3"), present("p4")) {
                (false, false) => (p1, p2),
                (true, true) => (json_usize(val, "p3")?, json_usize(val, "p4")?),
                _ => {
                    return Err(WasmError::InvalidInput {
                        reason: "angle constraint needs both 'p3' and 'p4', or neither".into(),
                    });
                }
            };
            let v = json_f64(val, "value")?;
            Ok(Constraint::Angle(p1, p2, p3, p4, v))
        }
        "perpendicular" => {
            let p1 = json_usize(val, "p1")?;
            let p2 = json_usize(val, "p2")?;
            let p3 = json_usize(val, "p3")?;
            let p4 = json_usize(val, "p4")?;
            Ok(Constraint::Perpendicular(p1, p2, p3, p4))
        }
        "parallel" => {
            let p1 = json_usize(val, "p1")?;
            let p2 = json_usize(val, "p2")?;
            let p3 = json_usize(val, "p3")?;
            let p4 = json_usize(val, "p4")?;
            Ok(Constraint::Parallel(p1, p2, p3, p4))
        }
        _ => Err(WasmError::InvalidInput {
            reason: format!("unknown constraint type: {ty}"),
        }),
    }
}

// ── 2D polygon helpers ────────────────────────────────────────────

/// Parse flat `[x,y, ...]` coordinates into `Vec<Point2>`.
pub fn parse_polygon_2d(coords: &[f64]) -> Result<Vec<Point2>, JsError> {
    Ok(parse_polygon_2d_checked(coords, "polygon")?)
}

/// [`parse_polygon_2d`] returning a [`WasmError`] instead of a `JsError`.
///
/// `JsError` cannot be constructed on non-wasm targets, so any parsing that
/// must stay reachable from native unit tests or from `executeBatch`
/// dispatch has to go through this form. `name` is used in the message so a
/// two-operand call can say which operand was malformed.
///
/// # Errors
///
/// Returns [`WasmError::InvalidInput`] if the length is odd, fewer than
/// three points are supplied, or any coordinate is not finite.
pub fn parse_polygon_2d_checked(coords: &[f64], name: &str) -> Result<Vec<Point2>, WasmError> {
    if !coords.len().is_multiple_of(2) || coords.len() < 6 {
        return Err(WasmError::InvalidInput {
            reason: format!("{name} needs at least 3 points (6 coordinates)"),
        });
    }
    if let Some(pos) = coords.iter().position(|v| !v.is_finite()) {
        return Err(WasmError::InvalidInput {
            reason: format!("{name} coordinate at index {pos} is not finite"),
        });
    }
    Ok(coords
        .chunks_exact(2)
        .map(|c| Point2::new(c[0], c[1]))
        .collect())
}

/// Check if two 2D polygons overlap using vertex containment + edge crossing.
pub fn polygons_overlap_2d(a: &[Point2], b: &[Point2]) -> bool {
    use remus_math::predicates::point_in_polygon;

    // Check if any vertex of A is inside B or vice versa.
    for p in a {
        if point_in_polygon(*p, b) {
            return true;
        }
    }
    for p in b {
        if point_in_polygon(*p, a) {
            return true;
        }
    }

    // Check edge crossings.
    for i in 0..a.len() {
        let a1 = a[i];
        let a2 = a[(i + 1) % a.len()];
        for j in 0..b.len() {
            let b1 = b[j];
            let b2 = b[(j + 1) % b.len()];
            if segments_intersect_2d(a1, a2, b1, b2) {
                return true;
            }
        }
    }
    false
}

/// Test if two 2D line segments intersect (proper crossing).
pub fn segments_intersect_2d(a1: Point2, a2: Point2, b1: Point2, b2: Point2) -> bool {
    use remus_math::polygon2d::cross_2d;
    let d1 = cross_2d(b1, b2, a1);
    let d2 = cross_2d(b1, b2, a2);
    let d3 = cross_2d(a1, a2, b1);
    let d4 = cross_2d(a1, a2, b2);

    ((d1 > 0.0 && d2 < 0.0) || (d1 < 0.0 && d2 > 0.0))
        && ((d3 > 0.0 && d4 < 0.0) || (d3 < 0.0 && d4 > 0.0))
}

#[cfg(test)]
mod parsing_tests {
    use super::get_u32;

    /// `meshBoolean` indexes the position array with caller-supplied indices, so
    /// an out-of-range value is not an error downstream — it is a slice panic,
    /// and a panic in wasm ABORTS THE INSTANCE (the kernel is dead until the
    /// page reloads, uncatchable by the caller). Reproduced before the fix with
    /// three positions and an index of 99:
    /// "index out of bounds: the len is 3 but the index is 99"
    /// at operations/src/mesh_boolean.rs:1704.
    #[test]
    fn build_triangle_mesh_rejects_out_of_range_indices() {
        let positions = vec![0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0];

        // A well-formed triangle still builds.
        assert!(super::build_triangle_mesh_checked(&positions, &[0, 1, 2]).is_ok());

        // 99 addresses a vertex that does not exist.
        assert!(
            super::build_triangle_mesh_checked(&positions, &[0, 1, 99]).is_err(),
            "an index past the last vertex must be rejected here, where it is \
             still a returnable error rather than a wasm abort"
        );

        // An index count that is not a whole number of triangles.
        assert!(super::build_triangle_mesh_checked(&positions, &[0, 1]).is_err());
    }

    #[test]
    fn get_u32_rejects_values_outside_the_handle_range() {
        let args = serde_json::json!({ "solid": u64::from(u32::MAX) + 1 });

        assert!(matches!(
            get_u32(&args, "solid"),
            Err(error) if error.message().contains("exceeds the u32 range")
        ));
    }
}

#[cfg(test)]
mod fillet_tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use std::collections::HashSet;

    use remus_topology::Topology;
    use remus_topology::edge::EdgeId;
    use remus_topology::solid::SolidId;

    use super::try_fillet;

    fn solid_edge_ids(topo: &Topology, solid_id: SolidId) -> Vec<EdgeId> {
        let solid = topo.solid(solid_id).expect("solid");
        let shell = topo.shell(solid.outer_shell()).expect("shell");
        let mut seen = HashSet::new();
        let mut edges = Vec::new();
        for &fid in shell.faces() {
            let face = topo.face(fid).expect("face");
            let wire = topo.wire(face.outer_wire()).expect("wire");
            for oe in wire.edges() {
                if seen.insert(oe.edge().index()) {
                    edges.push(oe.edge());
                }
            }
        }
        edges
    }

    // A rejected fillet must be a typed error AND a true no-op on the input.
    // Every engine mutates the arena in place, so a partly-applied attempt
    // used to leave the INPUT solid rounded at some corners and
    // split-but-unclosed at others; and when failure was signalled by
    // returning the input handle, callers could not distinguish "radius too
    // large" from "unsupported topology" (the OpenZCAD plate misdiagnosis,
    // docs/qa 2026-08-01 in that repo).
    // A radius far too large for the box guarantees every engine fails.
    #[test]
    fn try_fillet_failure_leaves_the_input_untouched() {
        let mut topo = Topology::new();
        let cube = remus_operations::primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
        let edges = solid_edge_ids(&topo, cube);
        let before =
            remus_topology::explorer::solid_entity_counts(&topo, cube).expect("counts before");
        let vol_before = remus_operations::measure::solid_volume(&topo, cube, 0.01).unwrap();

        // r = 20 on a 10³ box: no engine can produce a valid solid.
        let error = try_fillet(&mut topo, cube, &edges, 20.0)
            .expect_err("an all-engine failure must be a typed error, not a silent no-op");
        assert!(
            !remus_operations::blend_ops::blend_failure_code(&error).is_empty(),
            "every failure maps to a machine-readable code"
        );

        let after =
            remus_topology::explorer::solid_entity_counts(&topo, cube).expect("counts after");
        assert_eq!(before, after, "failed fillet mutated the input topology");
        let vol_after = remus_operations::measure::solid_volume(&topo, cube, 0.01).unwrap();
        assert!(
            (vol_before - vol_after).abs() < 1e-9,
            "failed fillet changed the input volume: {vol_before} -> {vol_after}"
        );
        let shell = topo.shell(topo.solid(cube).unwrap().outer_shell()).unwrap();
        remus_topology::validation::validate_shell_closed(shell, &topo)
            .expect("input must still be watertight after a failed fillet");
    }

    // The OpenZCAD demo bracket: an L-blank (base plate + wall seated 0.5 mm
    // into it) with a boss, a bore, and two mount holes; the demo's Rev C
    // fillets the four vertical base-plate corners at r=3. The kernel used to
    // report "Fillet could not be created on 4 selected edges" — the
    // rolling-ball engine left an open shell and the walking engine failed to
    // trim, so `try_fillet` returned the input unchanged (the silent no-op).
    // The walking builder now handles it, so the consumer path must round the
    // corners: ≈60 mm³ removed, watertight, more faces than it started with.
    #[test]
    fn try_fillet_openzcad_bracket_corners() {
        use remus_math::mat::Mat4;
        use remus_operations::boolean::{BooleanOp, boolean};
        use remus_operations::primitives::{make_box, make_cylinder};
        use remus_operations::transform::transform_solid;

        let rot_x90_at = |tx: f64, ty: f64, tz: f64| {
            Mat4::translation(tx, ty, tz) * Mat4::rotation_x(std::f64::consts::FRAC_PI_2)
        };

        let mut topo = Topology::new();
        let base = make_box(&mut topo, 80.0, 40.0, 8.0).unwrap();
        let wall = make_box(&mut topo, 80.0, 8.0, 32.0).unwrap();
        transform_solid(&mut topo, wall, &Mat4::translation(0.0, 32.0, 7.5)).unwrap();
        let l_blank = boolean(&mut topo, BooleanOp::Fuse, base, wall).unwrap();

        let boss = make_cylinder(&mut topo, 10.0, 12.0).unwrap();
        transform_solid(&mut topo, boss, &rot_x90_at(40.0, 34.0, 24.0)).unwrap();
        let with_boss = boolean(&mut topo, BooleanOp::Fuse, l_blank, boss).unwrap();

        let bore = make_cylinder(&mut topo, 4.0, 48.0).unwrap();
        transform_solid(&mut topo, bore, &rot_x90_at(40.0, 48.0, 24.0)).unwrap();
        let bored = boolean(&mut topo, BooleanOp::Cut, with_boss, bore).unwrap();

        let mount_a = make_cylinder(&mut topo, 3.0, 12.0).unwrap();
        transform_solid(&mut topo, mount_a, &Mat4::translation(16.0, 20.0, -2.0)).unwrap();
        let cut_a = boolean(&mut topo, BooleanOp::Cut, bored, mount_a).unwrap();
        let mount_b = make_cylinder(&mut topo, 3.0, 12.0).unwrap();
        transform_solid(&mut topo, mount_b, &Mat4::translation(64.0, 20.0, -2.0)).unwrap();
        let bracket = boolean(&mut topo, BooleanOp::Cut, cut_a, mount_b).unwrap();

        // The four z-spanning corner edges of the base plate.
        let near = |a: f64, b: f64| (a - b).abs() < 0.1;
        let corners: Vec<EdgeId> = solid_edge_ids(&topo, bracket)
            .into_iter()
            .filter(|&eid| {
                let e = topo.edge(eid).expect("edge");
                let a = topo.vertex(e.start()).expect("v").point();
                let b = topo.vertex(e.end()).expect("v").point();
                let at_corner = |x: f64, y: f64| {
                    (near(x, 0.0) || near(x, 80.0)) && (near(y, 0.0) || near(y, 40.0))
                };
                at_corner(a.x(), a.y())
                    && at_corner(b.x(), b.y())
                    && (-0.1..=8.1).contains(&a.z())
                    && (-0.1..=8.1).contains(&b.z())
                    && (a.z() - b.z()).abs() >= 4.0
            })
            .collect();
        assert_eq!(corners.len(), 4, "expected 4 base-plate corner edges");

        let before_faces = topo
            .shell(topo.solid(bracket).unwrap().outer_shell())
            .unwrap()
            .faces()
            .len();
        let vol_before = remus_operations::measure::solid_volume(&topo, bracket, 0.1).unwrap();

        let result = try_fillet(&mut topo, bracket, &corners, 3.0).expect("bracket corner fillet");
        assert_ne!(result, bracket, "try_fillet returned the input unchanged");

        let vol_after = remus_operations::measure::solid_volume(&topo, result, 0.1).unwrap();
        let removed = vol_before - vol_after;
        assert!(
            (50.0..=70.0).contains(&removed),
            "expected ≈60 mm³ removed by the 4 corner fillets, got {removed:.3}"
        );

        let shell = topo
            .shell(topo.solid(result).unwrap().outer_shell())
            .unwrap();
        assert!(
            shell.faces().len() > before_faces,
            "fillet must add blend faces"
        );
        remus_topology::validation::validate_shell_closed(shell, &topo)
            .expect("filleted bracket must be watertight");
    }

    // The wasm `fillet` binding (and its batch sibling) route through
    // `try_fillet`. Filleting all 12 box edges must remove only the rounded
    // slivers (volume ≈ 975.6 for a 10³ box at r=1), not excise whole corner
    // octants. This guards the consumer path against regressing to the
    // over-removing walking engine.
    #[test]
    fn try_fillet_all_box_edges_no_corner_over_removal() {
        let mut topo = Topology::new();
        let cube = remus_operations::primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
        let edges = solid_edge_ids(&topo, cube);
        assert_eq!(edges.len(), 12, "box should have 12 edges");

        let result = try_fillet(&mut topo, cube, &edges, 1.0).expect("all-edges fillet");
        let vol = remus_operations::measure::solid_volume(&topo, result, 0.01).unwrap();
        assert!(
            vol > 970.0 && vol < 1000.0,
            "filleted box volume should be ≈975.6, got {vol}"
        );
    }

    // gh #967: filleting a plain cylinder's circular rim used to remove ~37% of
    // the volume (the rolling-ball engine collapses closed circular edges). The
    // rim now rounds into an exact quarter-torus: the rolling-ball degenerate
    // result is rejected, `try_fillet` falls through to the walking engine, and
    // the watertight rounded solid (≈6275.7, a ~0.12% rim round) is accepted —
    // never the corrupt ~3978.
    #[test]
    fn try_fillet_cylinder_rim_rounds_not_corrupts() {
        use remus_topology::face::FaceSurface;

        let mut topo = Topology::new();
        let cyl = remus_operations::primitives::make_cylinder(&mut topo, 10.0, 20.0).unwrap();
        let raw = remus_operations::measure::solid_volume(&topo, cyl, 0.01).unwrap();
        let edges = solid_edge_ids(&topo, cyl);

        let result = try_fillet(&mut topo, cyl, &edges, 0.5).expect("rim fillet");
        let vol = remus_operations::measure::solid_volume(&topo, result, 0.01).unwrap();

        // A tiny rim round — well under 1% removed, never the −37% corruption.
        assert!(
            vol < raw && vol > raw * 0.99,
            "cylinder rim fillet should round (~{:.0}), got {vol} vs raw {raw}",
            raw * 0.999
        );
        let sh = topo
            .shell(topo.solid(result).unwrap().outer_shell())
            .unwrap();
        let torus_count = sh
            .faces()
            .iter()
            .filter(|&&fid| matches!(topo.face(fid).unwrap().surface(), FaceSurface::Torus(_)))
            .count();
        assert_eq!(torus_count, 2, "both rims round into toroidal bands");
        assert!(
            remus_operations::validate::validate_solid(&topo, result)
                .unwrap()
                .is_valid(),
            "rounded rim solid must be watertight"
        );
    }

    #[test]
    fn try_fillet_second_pass_does_not_break_solid() {
        use remus_topology::face::FaceSurface;

        // #813: a second fillet whose target edge borders the first fillet's
        // NURBS blend face must not produce a self-intersecting solid — the
        // volume grew past the base to 1000.30 before the fix; such edges are
        // now skipped. Checked over *every* result edge so the guard doesn't
        // rely on a particular edge ordering.
        let mut topo = Topology::new();
        let cube = remus_operations::primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
        let edges = solid_edge_ids(&topo, cube);
        let first = try_fillet(&mut topo, cube, &[edges[0], edges[1]], 1.0).expect("first fillet");
        let v1 = remus_operations::measure::solid_volume(&topo, first, 0.05).unwrap();

        // The scenario under test only exists if the first fillet produced blend
        // faces for the later edges to border. It used to name NURBS
        // specifically: this corner is now built entirely from exact analytic
        // surfaces — two cylindrical bands, the ball octant, and the ledge — so
        // the precondition is "a curved blend face exists", which is the
        // property #813 is actually about.
        let sd = topo.solid(first).expect("solid");
        let sh = topo.shell(sd.outer_shell()).expect("shell");
        let has_blend = sh.faces().iter().any(|&fid| {
            topo.face(fid).is_ok_and(|f| {
                matches!(
                    f.surface(),
                    FaceSurface::Nurbs(_) | FaceSurface::Cylinder(_) | FaceSurface::Sphere(_)
                )
            })
        });
        assert!(has_blend, "first fillet should create blend faces");

        // Filleting any single result edge must stay a manifold solid and must
        // not self-intersect/inflate past the original box volume (the #813 bug
        // grew it to 1000.30). A blend-adjacent *concave* end-cap edge validly
        // *fills* (volume rises toward — but never beyond — the box), so the
        // guard is the box volume, not the pre-fillet volume.
        let _ = v1;
        let r_edges = solid_edge_ids(&topo, first);
        for &e in &r_edges {
            let mut t = topo.clone();
            // Tangent/degenerate selections (the blend's G1 contact lines)
            // are a typed refusal now, not a silent no-op; the refusal must
            // leave the input solid intact.
            let Ok(s) = try_fillet(&mut t, first, &[e], 0.5) else {
                let ssd = t.solid(first).expect("input solid");
                let ssh = t.shell(ssd.outer_shell()).expect("shell");
                remus_topology::validation::validate_shell_manifold(ssh, &t)
                    .expect("a refused second fillet must leave a manifold solid");
                continue;
            };
            let v2 = remus_operations::measure::solid_volume(&t, s, 0.05).unwrap();
            assert!(
                v2 <= 1000.0 + 0.1,
                "second fillet on edge {} inflated past the box: second={v2:.2}",
                e.index()
            );
            let ssd = t.solid(s).expect("result solid");
            let ssh = t.shell(ssd.outer_shell()).expect("shell");
            remus_topology::validation::validate_shell_manifold(ssh, &t)
                .expect("second fillet result must remain a manifold solid");
        }
    }

    #[test]
    fn try_fillet_blend_neighbor_is_watertight() {
        use std::collections::HashMap;

        use remus_topology::face::FaceSurface;
        use remus_topology::validation::{validate_shell_closed, validate_shell_manifold};

        // #834 via the consumer path: a single fillet creates a blend face
        // (an exact cylinder — a constant radius along a straight edge between
        // two planes is one); `try_fillet` on a non-tangent edge bordering it
        // must never SKIP it silently. Today no engine can round it validly
        // (the walking trimmer refuses, and the rolling-ball's closed-but-
        // non-orientable answer is no longer accepted), so the pinned contract
        // is the typed refusal with the input untouched; if the trimmer is
        // completed (bridge item B4), the success branch's oracles take over.
        let mut topo = Topology::new();
        let cube = remus_operations::primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
        let edges = solid_edge_ids(&topo, cube);
        let first = try_fillet(&mut topo, cube, &[edges[0]], 1.0).expect("first fillet");
        {
            let sh = topo
                .shell(topo.solid(first).unwrap().outer_shell())
                .unwrap();
            validate_shell_closed(sh, &topo).expect("first fillet should be watertight");
        }

        // A box has no curved face of its own, so every cylinder here is the
        // blend.
        let blend: HashSet<usize> = {
            let sh = topo
                .shell(topo.solid(first).unwrap().outer_shell())
                .unwrap();
            sh.faces()
                .iter()
                .filter(|&&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Cylinder(_)))
                .map(|f| f.index())
                .collect()
        };
        assert!(!blend.is_empty(), "first fillet must create a blend face");

        let mut ef: HashMap<usize, HashSet<usize>> = HashMap::new();
        {
            let sh = topo
                .shell(topo.solid(first).unwrap().outer_shell())
                .unwrap();
            for &fid in sh.faces() {
                for oe in topo
                    .wire(topo.face(fid).unwrap().outer_wire())
                    .unwrap()
                    .edges()
                {
                    ef.entry(oe.edge().index()).or_default().insert(fid.index());
                }
            }
        }

        let r_edges = solid_edge_ids(&topo, first);
        let filletable: HashSet<usize> =
            remus_operations::query::filter_filletable_edges(&topo, first, &r_edges)
                .unwrap()
                .iter()
                .map(|e| e.index())
                .collect();
        let target = r_edges
            .iter()
            .copied()
            .find(|e| {
                filletable.contains(&e.index())
                    && ef
                        .get(&e.index())
                        .is_some_and(|fs| fs.iter().any(|f| blend.contains(f)))
            })
            .expect("a filletable edge bordering the blend face");

        // Fail-closed contract on the blend-adjacent second pass. The walking
        // builder refuses this target (`TrimmingFailure`), and the rolling-ball
        // fallback's historical answer — accepted here under the closed-shell
        // gate — carried orientation-inconsistent shared edges (closed and
        // manifold, but non-orientable: damaged goods). The chain must now
        // either return a fully valid, genuinely changed solid or refuse with
        // a typed error that leaves the input byte-identical. Pinning today's
        // refusal; the un-refused capability is the walking trimmer's (bridge
        // item B4, `docs/kernel-maturity/roadmap.md`).
        let before_counts = remus_topology::explorer::solid_entity_counts(&topo, first).unwrap();
        let before_volume = remus_operations::measure::solid_volume(&topo, first, 0.05).unwrap();
        match try_fillet(&mut topo, first, &[target], 0.5) {
            Ok(result) => {
                assert_ne!(
                    result, first,
                    "the blend-adjacent edge should be filleted, not skipped"
                );
                let report = remus_check::validate::validate_solid(
                    &topo,
                    result,
                    &remus_check::validate::ValidateOptions::default(),
                )
                .unwrap();
                assert!(
                    report.is_valid(),
                    "an accepted second fillet must be fully valid: {:#?}",
                    report.issues
                );
                let sh = topo
                    .shell(topo.solid(result).unwrap().outer_shell())
                    .unwrap();
                validate_shell_manifold(sh, &topo).expect("second fillet must be manifold");
                validate_shell_closed(sh, &topo)
                    .expect("second fillet on a blend-adjacent edge must be watertight");
            }
            Err(error) => {
                assert!(
                    !remus_operations::blend_ops::blend_failure_code(&error).is_empty(),
                    "the refusal must carry a machine-readable code, got {error}"
                );
                assert_eq!(
                    remus_topology::explorer::solid_entity_counts(&topo, first).unwrap(),
                    before_counts,
                    "a refused second fillet must leave the input's counts unchanged"
                );
                let after_volume =
                    remus_operations::measure::solid_volume(&topo, first, 0.05).unwrap();
                assert!(
                    (before_volume - after_volume).abs() < 1e-9,
                    "a refused second fillet must not move the input volume: \
                     {before_volume} -> {after_volume}"
                );
                let sh = topo
                    .shell(topo.solid(first).unwrap().outer_shell())
                    .unwrap();
                validate_shell_closed(sh, &topo)
                    .expect("input must stay watertight across a refused second fillet");
            }
        }
    }

    // The OpenZCAD plate (80 x 60 x 6 with a bored hole). Corner chains and
    // hole rims used to fail in every engine; they now succeed, so this pins
    // both halves of that: the cases that work, and — for one that still
    // cannot work — that the caller receives a typed diagnosis rather than a
    // silent no-op, with the input rolled back untouched.
    #[test]
    fn try_fillet_failure_reports_the_walking_engine_diagnosis() {
        use remus_math::mat::Mat4;
        use remus_operations::blend_ops::{BlendError, blend_failure_code};
        use remus_operations::boolean::{BooleanOp, boolean};
        use remus_operations::primitives::{make_box, make_cylinder};
        use remus_operations::transform::transform_solid;

        let mut topo = Topology::new();
        let plate = make_box(&mut topo, 80.0, 60.0, 6.0).unwrap();
        let hole = make_cylinder(&mut topo, 2.25, 6.0).unwrap();
        transform_solid(&mut topo, hole, &Mat4::translation(10.0, 10.0, 0.0)).unwrap();
        let solid = boolean(&mut topo, BooleanOp::Cut, plate, hole).unwrap();

        let on_top = |topo: &Topology, eid: EdgeId| {
            let e = topo.edge(eid).unwrap();
            (topo.vertex(e.start()).unwrap().point().z() - 6.0).abs() < 1e-9
                && (topo.vertex(e.end()).unwrap().point().z() - 6.0).abs() < 1e-9
        };
        let edge_len = |topo: &Topology, eid: EdgeId| {
            let e = topo.edge(eid).unwrap();
            let a = topo.vertex(e.start()).unwrap().point();
            let b = topo.vertex(e.end()).unwrap().point();
            (a - b).length()
        };
        let edges = solid_edge_ids(&topo, solid);
        let long = *edges
            .iter()
            .find(|&&e| on_top(&topo, e) && (edge_len(&topo, e) - 80.0).abs() < 1e-6)
            .unwrap();
        let short = *edges
            .iter()
            .find(|&&e| on_top(&topo, e) && (edge_len(&topo, e) - 60.0).abs() < 1e-6)
            .unwrap();
        let rim = *edges
            .iter()
            .find(|&&e| {
                on_top(&topo, e)
                    && matches!(
                        topo.edge(e).unwrap().curve(),
                        remus_topology::edge::EdgeCurve::Circle(_)
                    )
            })
            .unwrap();

        let before =
            remus_topology::explorer::solid_entity_counts(&topo, solid).expect("counts before");

        // A radius half again the plate's own thickness cannot be seated: the
        // contact would hang below the bottom face. This is the case that must
        // still refuse, and it is the one that carries the typed-diagnosis
        // contract this test exists for.
        let too_large = try_fillet(&mut topo, solid, &[long], 9.0)
            .expect_err("a radius larger than the plate is thick must fail typed");
        assert!(
            matches!(
                too_large,
                remus_operations::OperationsError::Blend(BlendError::CliffEncountered { .. })
            ),
            "expected CliffEncountered, got: {too_large}"
        );
        assert_eq!(blend_failure_code(&too_large), "cliff-encountered");

        let after =
            remus_topology::explorer::solid_entity_counts(&topo, solid).expect("counts after");
        assert_eq!(before, after, "a failed fillet mutated the input topology");

        // Both of these used to be the failures this test asserted. They are
        // the point of the blend work, so pin them as successes at the wasm
        // boundary rather than dropping the coverage.
        let corner = try_fillet(&mut topo, solid, &[long, short], 2.0)
            .expect("a corner chain on a drilled plate now blends");
        let corner_shell = topo
            .shell(topo.solid(corner).expect("corner solid").outer_shell())
            .expect("corner shell");
        remus_topology::validation::validate_shell_closed(corner_shell, &topo)
            .expect("the corner-chain result must be watertight");

        let rim_solid = try_fillet(&mut topo, solid, &[rim], 1.0)
            .expect("a hole rim on a drilled plate now blends");
        let rim_shell = topo
            .shell(topo.solid(rim_solid).expect("rim solid").outer_shell())
            .expect("rim shell");
        remus_topology::validation::validate_shell_closed(rim_shell, &topo)
            .expect("the hole-rim result must be watertight");
    }

    // ── The blend must cover every edge named ──
    //
    // `fillet` used to retry on the PLANAR SUBSET of a failing selection and
    // return that subset's solid as the answer. A plate's top perimeter picked
    // together with its bore rim therefore came back byte-identical to the
    // perimeter-only result: fresh valid handle, volume inside the plausible
    // envelope, no error, no warning — and the rim, which rounds perfectly when
    // picked alone, simply missing. Nothing the caller could inspect said so.

    const PLATE_W: f64 = 80.0;
    const PLATE_D: f64 = 60.0;
    const PLATE_T: f64 = 20.0;
    const BORE_R: f64 = 8.0;

    /// A plate with one bore straight through, its four top perimeter edges,
    /// and its top bore rim.
    fn bored_plate(
        topo: &mut Topology,
    ) -> (
        remus_topology::solid::SolidId,
        Vec<remus_topology::edge::EdgeId>,
        remus_topology::edge::EdgeId,
    ) {
        use remus_math::mat::Mat4;
        use remus_operations::boolean::{BooleanOp, boolean};
        use remus_operations::primitives::{make_box, make_cylinder};
        use remus_operations::transform::transform_solid;
        use remus_topology::edge::EdgeCurve;

        let blank = make_box(topo, PLATE_W, PLATE_D, PLATE_T).unwrap();
        let drill = make_cylinder(topo, BORE_R, PLATE_T + 4.0).unwrap();
        transform_solid(
            topo,
            drill,
            &Mat4::translation(PLATE_W / 2.0, PLATE_D / 2.0, -2.0),
        )
        .unwrap();
        let body = boolean(topo, BooleanOp::Cut, blank, drill).unwrap();

        let mut edges: Vec<remus_topology::edge::EdgeId> = Vec::new();
        for fid in remus_topology::explorer::solid_faces(topo, body).unwrap() {
            let f = topo.face(fid).unwrap();
            for wid in std::iter::once(f.outer_wire()).chain(f.inner_wires().iter().copied()) {
                for oe in topo.wire(wid).unwrap().edges() {
                    if !edges.contains(&oe.edge()) {
                        edges.push(oe.edge());
                    }
                }
            }
        }
        let mut perimeter = Vec::new();
        let mut rim = None;
        for e in edges {
            let ed = topo.edge(e).unwrap();
            if ed.start() == ed.end() {
                if let EdgeCurve::Circle(c) = ed.curve()
                    && (c.center().z() - PLATE_T).abs() < 1e-9
                {
                    rim = Some(e);
                }
                continue;
            }
            let a = topo.vertex(ed.start()).unwrap().point();
            let b = topo.vertex(ed.end()).unwrap().point();
            if (a.z() - PLATE_T).abs() < 1e-9 && (b.z() - PLATE_T).abs() < 1e-9 {
                perimeter.push(e);
            }
        }
        assert_eq!(perimeter.len(), 4, "the top face has four perimeter edges");
        (body, perimeter, rim.expect("top bore rim"))
    }

    #[test]
    fn fillet_whole_selection_never_returns_the_planar_subset() {
        let radius = 1.0;

        // Both halves of the selection round on their own, so neither is at
        // fault: only the combination was.
        let mut topo = Topology::new();
        let (body, perimeter, rim) = bored_plate(&mut topo);
        let blank = remus_operations::measure::solid_volume(&topo, body, 0.001).unwrap();

        let perimeter_only = {
            let mut t = topo.clone();
            let s = super::fillet_whole_selection(&mut t, body, &perimeter, radius)
                .expect("the perimeter alone must round");
            remus_operations::measure::solid_volume(&t, s, 0.001).unwrap()
        };
        assert!(
            perimeter_only < blank,
            "the perimeter fillet must remove material"
        );
        let rim_only = {
            let mut t = topo.clone();
            let s = super::fillet_whole_selection(&mut t, body, &[rim], radius)
                .expect("the bore rim alone must round");
            remus_operations::measure::solid_volume(&t, s, 0.001).unwrap()
        };
        assert!(rim_only < blank, "the rim fillet must remove material");

        let mut mixed = perimeter;
        mixed.push(rim);
        match super::fillet_whole_selection(&mut topo, body, &mixed, radius) {
            Ok(s) => {
                // Blending everything is the ideal answer; blending only the
                // perimeter and calling it done is the defect.
                let volume = remus_operations::measure::solid_volume(&topo, s, 0.001).unwrap();
                let both = blank - (blank - perimeter_only) - (blank - rim_only);
                assert!(
                    (volume - both).abs() < 0.02 * (blank - both),
                    "the mixed selection returned {volume}; the perimeter alone \
                     gives {perimeter_only} and blending both gives {both}. A \
                     figure matching the perimeter means the rim was dropped."
                );
            }
            Err(e) => {
                assert_eq!(
                    remus_operations::blend_ops::blend_failure_code(&e),
                    "edges-not-blended",
                    "the refusal must say the selection was not fully blended: {e}"
                );
                let msg = format!("{e}");
                assert!(
                    msg.contains(&format!("{rim:?}")),
                    "the refusal must name the edge it could not blend, got: {msg}"
                );
                let after = remus_operations::measure::solid_volume(&topo, body, 0.001).unwrap();
                assert!(
                    (after - blank).abs() < 1e-9,
                    "a refused fillet must leave the input untouched ({blank} -> {after})"
                );
            }
        }
    }
}

/// Pack a `[curvature, tangent…, principal normal…]` result from a curve's
/// first and second derivatives.
///
/// The principal normal is the component of `d2` orthogonal to the unit
/// tangent, renormalized — the true Frenet normal, not the direction to a
/// centre point (which coincides with it only for a circle). Degenerate
/// cases (zero speed, or `d2` parallel to the tangent, i.e. an inflection)
/// fall back to a fixed axis, matching the other arms' convention.
#[must_use]
pub fn frenet_from_derivatives(curvature: f64, d1: Vec3, d2: Vec3) -> Vec<f64> {
    let tangent = d1.normalize().unwrap_or(Vec3::new(1.0, 0.0, 0.0));
    let normal = (d2 - tangent * d2.dot(tangent))
        .normalize()
        .unwrap_or(Vec3::new(0.0, 1.0, 0.0));
    vec![
        curvature,
        tangent.x(),
        tangent.y(),
        tangent.z(),
        normal.x(),
        normal.y(),
        normal.z(),
    ]
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
mod tests {
    use super::*;

    /// A `Float64Array` from JS carries NaN and infinity verbatim — unlike the
    /// `executeBatch` JSON path, where they cannot be encoded at all. NaN
    /// compares false against every tolerance in the kernel, so a poisoned
    /// coordinate that gets past this parser is never caught downstream: it
    /// builds geometry that measures, validates, and exports as if sound.
    #[test]
    fn parse_points_rejects_nonfinite_coordinates() {
        for poison in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            for slot in 0..3 {
                let mut coords = vec![0.0, 1.0, 2.0];
                coords[slot] = poison;
                let err = parse_points_checked(&coords)
                    .expect_err("non-finite coordinate must be refused");
                let WasmError::InvalidInput { reason } = err else {
                    panic!("expected InvalidInput, got {err:?}");
                };
                assert!(
                    reason.contains(&format!("[{slot}]")),
                    "message should name the offending index: {reason}"
                );
            }
        }
    }

    #[test]
    fn parse_points_accepts_finite_coordinates() {
        let points = parse_points_checked(&[0.0, 1.0, 2.0, -3.0, 4.5, f64::MAX])
            .expect("finite coordinates parse");
        assert_eq!(points.len(), 2);
    }

    #[test]
    fn parse_points_still_rejects_a_ragged_array() {
        assert!(matches!(
            parse_points_checked(&[0.0, 1.0]),
            Err(WasmError::InvalidInput { .. })
        ));
    }

    #[test]
    fn parse_mat4_rejects_nonfinite_elements() {
        let mut m = vec![0.0; 16];
        m[7] = f64::NAN;
        assert!(validate_all_finite(&m, "matrix").is_err());
    }
}

pub mod brep_import {
    //! Bounded JSON decoding for the legacy `fromBREP` representation.
    //!
    //! Count every JSON value, including nested references, NURBS arrays and
    //! unknown fields, before allocating it. Top-level entity counts alone do not
    //! bound this representation. serde_json retains its normal nesting limit.
    use serde::de::{DeserializeSeed, MapAccess, SeqAccess, Visitor};
    use serde_json::{Map, Number, Value};

    use crate::error::WasmError;

    pub fn parse(json: &str) -> Result<Value, WasmError> {
        let limits = remus_io::ImportLimits::default();
        parse_with_limits(json, limits.max_input_bytes, limits.max_model_entities)
    }

    fn parse_with_limits(
        json: &str,
        max_bytes: usize,
        mut remaining: usize,
    ) -> Result<Value, WasmError> {
        let invalid = |reason| WasmError::InvalidInput { reason };
        if json.len() > max_bytes {
            return Err(invalid(format!(
                "BREP JSON exceeds the {max_bytes} byte import limit"
            )));
        }
        let mut deserializer = serde_json::Deserializer::from_str(json);
        let value = BoundedValue(&mut remaining)
            .deserialize(&mut deserializer)
            .map_err(|error| invalid(format!("invalid BREP JSON: {error}")))?;
        deserializer
            .end()
            .map_err(|error| invalid(format!("invalid BREP JSON: {error}")))?;
        Ok(value)
    }

    struct BoundedValue<'a>(&'a mut usize);

    impl<'de> DeserializeSeed<'de> for BoundedValue<'_> {
        type Value = Value;

        fn deserialize<D: serde::Deserializer<'de>>(
            self,
            deserializer: D,
        ) -> Result<Value, D::Error> {
            if *self.0 == 0 {
                return Err(serde::de::Error::custom(
                    "BREP JSON value import limit exceeded",
                ));
            }
            *self.0 -= 1;
            deserializer.deserialize_any(self)
        }
    }

    impl<'de> Visitor<'de> for BoundedValue<'_> {
        type Value = Value;

        fn expecting(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
            formatter.write_str("bounded BREP JSON")
        }

        fn visit_bool<E: serde::de::Error>(self, value: bool) -> Result<Value, E> {
            Ok(Value::Bool(value))
        }
        fn visit_i64<E: serde::de::Error>(self, value: i64) -> Result<Value, E> {
            Ok(Value::Number(value.into()))
        }
        fn visit_u64<E: serde::de::Error>(self, value: u64) -> Result<Value, E> {
            Ok(Value::Number(value.into()))
        }
        fn visit_f64<E: serde::de::Error>(self, value: f64) -> Result<Value, E> {
            Number::from_f64(value)
                .map(Value::Number)
                .ok_or_else(|| E::custom("non-finite BREP number"))
        }
        fn visit_str<E: serde::de::Error>(self, value: &str) -> Result<Value, E> {
            Ok(Value::String(value.to_owned()))
        }
        fn visit_string<E: serde::de::Error>(self, value: String) -> Result<Value, E> {
            Ok(Value::String(value))
        }
        fn visit_unit<E: serde::de::Error>(self) -> Result<Value, E> {
            Ok(Value::Null)
        }

        fn visit_seq<A: SeqAccess<'de>>(self, mut sequence: A) -> Result<Value, A::Error> {
            let mut values = Vec::new();
            while let Some(value) = sequence.next_element_seed(BoundedValue(self.0))? {
                values.push(value);
            }
            Ok(Value::Array(values))
        }

        fn visit_map<A: MapAccess<'de>>(self, mut map: A) -> Result<Value, A::Error> {
            let mut values = Map::new();
            while let Some(key) = map.next_key::<String>()? {
                let value = map.next_value_seed(BoundedValue(self.0))?;
                values.insert(key, value);
            }
            Ok(Value::Object(values))
        }
    }

    #[cfg(test)]
    mod tests {
        #![allow(clippy::unwrap_used)]
        use super::*;

        #[test]
        fn from_brep_limits_precede_parsing_and_cover_nested_and_duplicate_values() {
            assert!(
                parse_with_limits("not JSON", 2, 10)
                    .unwrap_err()
                    .to_string()
                    .contains("byte import limit")
            );
            for json in [
                r#"{"vertices":[[0,1,2]]}"#,
                r#"{"unknown":{"weights":[0,1,2]}}"#,
                r#"{"x":0,"x":1,"x":2,"x":3,"x":4}"#,
            ] {
                assert!(
                    parse_with_limits(json, 100, 5)
                        .unwrap_err()
                        .to_string()
                        .contains("value import limit")
                );
            }
            assert_eq!(
                parse_with_limits("[0,1,2]", 7, 4).unwrap(),
                serde_json::json!([0, 1, 2])
            );
            assert!(parse_with_limits("[0,1,2]", 7, 3).is_err());
        }

        #[test]
        fn from_brep_preserves_json_number_string_and_refusal_semantics() {
            let json =
                r#"{"s":"a\u0062","i":4294967295,"negative":-1,"f":1e200,"b":true,"n":null}"#;
            assert_eq!(
                parse(json).unwrap(),
                serde_json::from_str::<Value>(json).unwrap()
            );
            for json in ["NaN", "Infinity", "1e999", "{} {}"] {
                assert!(parse(json).is_err());
            }
            let nested = format!("{}0{}", "[".repeat(130), "]".repeat(130));
            assert!(parse(&nested).is_err());
        }
    }
}
