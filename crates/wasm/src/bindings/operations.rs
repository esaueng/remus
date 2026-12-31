// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Modeling operation bindings (extrude, revolve, sweep, loft, fillet, etc.).

#![allow(
    clippy::missing_errors_doc,
    clippy::too_many_arguments,
    clippy::too_many_lines
)]

use crate::helpers::CollectSomeVec;
use crate::helpers::TryCollectVec;
use wasm_bindgen::prelude::*;

use remus_math::nurbs::curve::NurbsCurve;
use remus_math::vec::{Point3, Vec3};
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceSurface};

use crate::error::{
    StructuredWasmError, WasmError, validate_finite, validate_move_faces_work, validate_positive,
    validate_work_count, validate_work_product,
};
use crate::handles::{
    compound_id_to_u32, edge_id_to_u32, face_id_to_u32, shell_id_to_u32, solid_id_to_u32,
    wire_id_to_u32,
};
use remus_geometry::extrema::point_to_nurbs_surface;

use crate::helpers::{
    RepeatedKey, TOL, classify_to_string, create_apex_face, fillet_failure_js_error, panic_message,
    parse_points, silhouettes_json, try_chamfer_with_origins, try_fillet_with_origins,
};
use crate::kernel::RemusKernel;
use crate::types::FaceEvolutionPayloadV1;
use tsify::Tsify as _;

use remus_operations::extrude::extrude;
use remus_operations::offset_wire::JoinType;
use remus_operations::push_pull::{move_faces, push_pull_face, resize_cylindrical_face};
use remus_operations::resize_blend::{blend_region, resize_blend, resize_blend_failure_code};
use remus_operations::revolve::{AxisCorners, RevolveOptions, revolve_with_options};
use remus_operations::sweep::{sweep, sweep_wire};
use remus_topology::transaction::run_transacted;

fn optional_fillet_number(spec: &serde_json::Value, field: &str) -> Result<Option<f64>, WasmError> {
    match spec.get(field) {
        None | Some(serde_json::Value::Null) => Ok(None),
        Some(value) => value
            .as_f64()
            .map(Some)
            .ok_or_else(|| WasmError::InvalidInput {
                reason: format!("'{field}' in fillet spec must be a number"),
            }),
    }
}

/// Apply a spec's optional `stations` to a parsed linear or S-curve law.
///
/// `stations` lists interior control radii as `[{"at": t, "radius": r}]`,
/// `t` strictly inside `(0, 1)` of the edge's own direction and increasing.
/// The law's `start`/`end` stay the radii at the two ends, and the law's
/// shape runs between every pair of neighbouring stations. Stations under a
/// constant law are refused: a constant radius has no stations to pass.
fn with_interior_stations(
    spec: &serde_json::Value,
    law: remus_operations::fillet::FilletRadiusLaw,
) -> Result<remus_operations::fillet::FilletRadiusLaw, WasmError> {
    use remus_operations::fillet::FilletRadiusLaw;
    let invalid = |reason: &str| WasmError::InvalidInput {
        reason: reason.into(),
    };
    let entries = match spec.get("stations") {
        None | Some(serde_json::Value::Null) => return Ok(law),
        Some(serde_json::Value::Array(entries)) => entries,
        Some(_) => return Err(invalid("'stations' in fillet spec must be an array")),
    };
    if entries.is_empty() {
        return Ok(law);
    }
    let (blend, start, end) = match law {
        FilletRadiusLaw::Linear { start, end } => (
            remus_operations::fillet::FilletStationBlend::Linear,
            start,
            end,
        ),
        FilletRadiusLaw::SCurve { start, end } => (
            remus_operations::fillet::FilletStationBlend::SCurve,
            start,
            end,
        ),
        _ => {
            return Err(invalid(
                "'stations' in fillet spec need a linear or scurve law",
            ));
        }
    };
    let mut stations = Vec::with_capacity(entries.len() + 2);
    stations.push((0.0, start));
    for entry in entries {
        let at = optional_fillet_number(entry, "at")?
            .ok_or_else(|| invalid("each fillet station needs a numeric 'at'"))?;
        let radius = optional_fillet_number(entry, "radius")?
            .ok_or_else(|| invalid("each fillet station needs a numeric 'radius'"))?;
        if at.is_nan() || at <= 0.0 || at >= 1.0 {
            return Err(invalid(
                "each fillet station's 'at' must lie strictly between 0 and 1",
            ));
        }
        stations.push((at, radius));
    }
    stations.push((1.0, end));
    Ok(FilletRadiusLaw::Stations { blend, stations })
}

/// The corner mode a `filletVariable` spec list asks for: tangent-ball
/// corners when any spec says `"ballCorners": true`, declared setbacks
/// otherwise. A non-boolean `ballCorners` is refused.
pub(super) fn variable_fillet_corners(
    specs: &[serde_json::Value],
) -> Result<remus_operations::fillet::VariableCorners, WasmError> {
    let mut ball = false;
    for spec in specs {
        match spec.get("ballCorners") {
            None | Some(serde_json::Value::Null) => {}
            Some(serde_json::Value::Bool(value)) => ball |= *value,
            Some(_) => {
                return Err(WasmError::InvalidInput {
                    reason: "'ballCorners' in fillet spec must be a boolean".into(),
                });
            }
        }
    }
    Ok(if ball {
        remus_operations::fillet::VariableCorners::TangentBall
    } else {
        remus_operations::fillet::VariableCorners::Declared
    })
}

pub(super) fn parse_variable_fillet_specs(
    kernel: &RemusKernel,
    specs: &[serde_json::Value],
) -> Result<Vec<remus_operations::fillet::FilletEdgeSetback>, WasmError> {
    let mut edge_specs = Vec::with_capacity(specs.len());
    for spec in specs {
        let edge_handle = spec["edge"]
            .as_u64()
            .ok_or_else(|| WasmError::InvalidInput {
                reason: "missing 'edge' in fillet spec".into(),
            })?;
        let edge_handle = u32::try_from(edge_handle).map_err(|_| WasmError::InvalidInput {
            reason: "'edge' in fillet spec exceeds the u32 range".into(),
        })?;
        let edge_id = kernel.resolve_edge(edge_handle)?;
        // Validate supplied aliases even when a primary field takes precedence.
        let start_val =
            optional_fillet_number(spec, "start")?.or(optional_fillet_number(spec, "startRadius")?);
        let end_val =
            optional_fillet_number(spec, "end")?.or(optional_fillet_number(spec, "endRadius")?);
        let radius = optional_fillet_number(spec, "radius")?;
        let law_str = match spec.get("law") {
            None => match (start_val, end_val) {
                (Some(start), Some(end)) if (start - end).abs() > f64::EPSILON => "linear",
                _ => "constant",
            },
            Some(value) => value.as_str().ok_or_else(|| WasmError::InvalidInput {
                reason: "'law' in fillet spec must be constant, linear, or scurve".into(),
            })?,
        };
        let law = match law_str {
            "linear" => remus_operations::fillet::FilletRadiusLaw::Linear {
                start: start_val.unwrap_or(1.0),
                end: end_val.unwrap_or(1.0),
            },
            "scurve" => remus_operations::fillet::FilletRadiusLaw::SCurve {
                start: start_val.unwrap_or(1.0),
                end: end_val.unwrap_or(1.0),
            },
            "constant" => remus_operations::fillet::FilletRadiusLaw::Constant(
                radius.or(start_val).unwrap_or(1.0),
            ),
            _ => {
                return Err(WasmError::InvalidInput {
                    reason: "'law' in fillet spec must be constant, linear, or scurve".into(),
                });
            }
        };
        let law = with_interior_stations(spec, law)?;
        edge_specs.push(remus_operations::fillet::FilletEdgeSetback {
            edge: edge_id,
            law,
            start_setback: optional_fillet_number(spec, "startSetback")?.unwrap_or(0.0),
            end_setback: optional_fillet_number(spec, "endSetback")?.unwrap_or(0.0),
        });
    }
    Ok(edge_specs)
}

pub fn validate_move_faces_topology_work(
    topo: &remus_topology::Topology,
    solid: remus_topology::solid::SolidId,
    faces: &[remus_topology::face::FaceId],
) -> Result<(), WasmError> {
    let (face_count, edge_count, vertex_count) =
        remus_topology::explorer::solid_entity_counts(topo, solid)?;
    let mut incident_edges = std::collections::HashSet::new();
    for &face in faces {
        incident_edges.extend(remus_topology::explorer::face_edges(topo, face)?);
    }
    validate_move_faces_work(
        face_count
            .saturating_add(edge_count)
            .saturating_add(vertex_count),
        incident_edges.len(),
    )
}

pub(super) fn validate_defeature_face_count(count: usize) -> Result<(), WasmError> {
    validate_work_count(u32::try_from(count).unwrap_or(u32::MAX), "faces")?;
    Ok(())
}

pub(super) fn validate_offset_sample_grid(samples: u32, name: &str) -> Result<usize, WasmError> {
    validate_work_count(samples, name)?;
    validate_work_product(samples.max(4), samples.max(4), "sample grid")?;
    Ok(samples as usize)
}

fn parse_offset_approximation_samples(samples: f64) -> Result<usize, WasmError> {
    if !samples.is_finite() || samples.fract() != 0.0 || samples <= 0.0 {
        return Err(WasmError::InvalidInput {
            reason: "approximation_samples must be a positive integer".into(),
        });
    }
    // Check the numeric range before narrowing: saturation or a subsequent
    // u32 truncation must not hide the requested work.
    let count = crate::error::validate_iteration_budget(samples, "approximation_samples")?;
    validate_offset_sample_grid(
        u32::try_from(count).unwrap_or(u32::MAX),
        "approximation_samples",
    )
}

fn wasm_blend_evolution(
    topo: &remus_topology::Topology,
    result: remus_topology::solid::SolidId,
    origins: Option<&remus_operations::blend_ops::BlendFaceOrigins>,
) -> Result<remus_operations::evolution::EvolutionMap, remus_operations::OperationsError> {
    let Some(origins) = origins else {
        // The stable WASM contract never runs the legacy normal/centroid
        // matcher. An engine without construction history is an explicit
        // refusal, which the payload expands to complete unresolved domains.
        return Ok(remus_operations::evolution::EvolutionMap::new());
    };
    remus_operations::blend_ops::evolution_from_blend_origins(topo, result, Some(origins), &[])
}

/// Parse a draft angle in degrees into radians.
///
/// All shipped draft entry points (`draft`, batch `draft`, `draftJournaled`,
/// batch `draftJournaled`) take degrees; the kernel takes radians. Sharing one
/// parser keeps the units identical by construction instead of by convention.
///
/// # Errors
///
/// Returns [`WasmError::InvalidInput`] if `angle_degrees` is not finite.
pub fn parse_draft_angle_radians(angle_degrees: f64) -> Result<f64, WasmError> {
    validate_finite(angle_degrees, "angle_degrees")?;
    Ok(angle_degrees.to_radians())
}

/// Parse a join type string into a [`JoinType`] enum value.
///
/// Used by both the direct WASM binding and the batch dispatcher.
pub fn parse_join_type_str(s: &str) -> Result<JoinType, WasmError> {
    match s {
        "intersection" => Ok(JoinType::Intersection),
        "arc" => Ok(JoinType::Arc),
        "chamfer" => Ok(JoinType::Chamfer),
        _ => Err(WasmError::InvalidInput {
            reason: format!(
                "unknown join type '{s}', expected 'intersection', 'arc', or 'chamfer'"
            ),
        }),
    }
}

/// Shared implementation for the direct and batch `loftWithOptions` entry
/// points.
pub(super) fn loft_with_options_impl(
    topo: &mut remus_topology::Topology,
    mut face_ids: Vec<remus_topology::face::FaceId>,
    options: &serde_json::Value,
) -> Result<remus_topology::solid::SolidId, WasmError> {
    // `guide`: one NURBS curve through a corner of every section, which the
    // loft follows exactly (M04). The guide fixes each section's connection
    // corner, so it is not combined with `connections` or an apex point.
    if let Some(guide) = options.get("guide") {
        let invalid = |reason: String| {
            WasmError::from(remus_operations::OperationsError::InvalidInput { reason })
        };
        if options.get("connections").is_some() {
            return Err(invalid(
                "a loft guide sets each section's connection corner: it cannot be combined \
                 with loft connections"
                    .to_owned(),
            ));
        }
        if options.get("startPoint").is_some() || options.get("endPoint").is_some() {
            return Err(invalid(
                "a loft guide cannot be combined with an apex point".to_owned(),
            ));
        }
        let curve = parse_loft_guide(guide).map_err(invalid)?;
        let ruled = options
            .get("ruled")
            .and_then(serde_json::Value::as_bool)
            .unwrap_or(true);
        return Ok(remus_operations::loft::loft_with_guide(
            topo, &face_ids, &curve, !ruled,
        )?);
    }
    // `connections`: one [x, y, z] vertex per section, where each section's
    // correspondence starts (M04). Not combined with an apex point.
    if let Some(connections) = options.get("connections") {
        let invalid = |reason: String| {
            WasmError::from(remus_operations::OperationsError::InvalidInput { reason })
        };
        if options.get("startPoint").is_some() || options.get("endPoint").is_some() {
            return Err(invalid(
                "loft connections cannot be combined with an apex point".to_owned(),
            ));
        }
        let points = connections
            .as_array()
            .ok_or_else(|| invalid("loft connections must be an array of points".to_owned()))?
            .iter()
            .map(|point| {
                let xyz: Option<Vec<f64>> = point
                    .as_array()
                    .filter(|xyz| xyz.len() == 3)
                    .map(|xyz| xyz.iter().filter_map(serde_json::Value::as_f64).collect());
                match xyz {
                    Some(xyz) if xyz.len() == 3 && xyz.iter().all(|c| c.is_finite()) => {
                        Ok(Point3::new(xyz[0], xyz[1], xyz[2]))
                    }
                    _ => Err(invalid(format!(
                        "a loft connection must be a finite [x, y, z] point, got {point}"
                    ))),
                }
            })
            .try_collect_vec()?;
        let ruled = options
            .get("ruled")
            .and_then(serde_json::Value::as_bool)
            .unwrap_or(true);
        return Ok(remus_operations::loft::loft_with_connections(
            topo, &face_ids, &points, !ruled,
        )?);
    }
    if let Some(sp) = options.get("startPoint").and_then(|value| value.as_array())
        && sp.len() >= 3
    {
        let point = Point3::new(
            sp[0].as_f64().unwrap_or(0.0),
            sp[1].as_f64().unwrap_or(0.0),
            sp[2].as_f64().unwrap_or(0.0),
        );
        let apex_face = create_apex_face(topo, point, &face_ids)?;
        face_ids.insert(0, apex_face);
    }

    if let Some(ep) = options.get("endPoint").and_then(|value| value.as_array())
        && ep.len() >= 3
    {
        let point = Point3::new(
            ep[0].as_f64().unwrap_or(0.0),
            ep[1].as_f64().unwrap_or(0.0),
            ep[2].as_f64().unwrap_or(0.0),
        );
        let apex_face = create_apex_face(topo, point, &face_ids)?;
        face_ids.push(apex_face);
    }

    let ruled = options
        .get("ruled")
        .and_then(serde_json::Value::as_bool)
        .unwrap_or(true);
    if ruled {
        Ok(remus_operations::loft::loft(topo, &face_ids)?)
    } else {
        Ok(remus_operations::loft::loft_smooth(topo, &face_ids)?)
    }
}

/// Parse the `loftWithOptions` options string. An empty string or `null`
/// means no options; anything else must be a JSON object, so a malformed
/// string (an out-of-range number, say) is refused instead of silently
/// building the default loft.
///
/// # Errors
///
/// Unparsable JSON, or JSON that is not an object.
pub(super) fn parse_loft_options(options: &str) -> Result<serde_json::Value, WasmError> {
    let invalid = |reason: String| {
        WasmError::from(remus_operations::OperationsError::InvalidInput { reason })
    };
    if options.trim().is_empty() {
        return Ok(serde_json::Value::Null);
    }
    let value: serde_json::Value = serde_json::from_str(options)
        .map_err(|error| invalid(format!("loftWithOptions: options: {error}")))?;
    if value.is_object() || value.is_null() {
        Ok(value)
    } else {
        Err(invalid(format!(
            "loftWithOptions: options must be a JSON object, got {value}"
        )))
    }
}

/// Parse a `loftWithOptions` guide: `{degree, knots, controlPoints:
/// [[x, y, z], …], weights?}`, with every weight one when `weights` is absent.
///
/// # Errors
///
/// A missing or non-numeric field, or a curve that is not a valid NURBS.
fn parse_loft_guide(guide: &serde_json::Value) -> Result<remus_math::nurbs::NurbsCurve, String> {
    let numbers = |key: &str| -> Result<Vec<f64>, String> {
        guide
            .get(key)
            .and_then(serde_json::Value::as_array)
            .and_then(|values| {
                values
                    .iter()
                    .map(serde_json::Value::as_f64)
                    .collect_some_vec()
            })
            .ok_or_else(|| format!("a loft guide's \"{key}\" must be an array of numbers"))
    };
    let degree = guide
        .get("degree")
        .and_then(serde_json::Value::as_u64)
        .and_then(|degree| usize::try_from(degree).ok())
        .ok_or_else(|| "a loft guide's \"degree\" must be a positive integer".to_owned())?;
    let knots = numbers("knots")?;
    let control_points = guide
        .get("controlPoints")
        .and_then(serde_json::Value::as_array)
        .ok_or_else(|| "a loft guide's \"controlPoints\" must be an array of points".to_owned())?
        .iter()
        .map(|point| {
            let xyz: Option<Vec<f64>> = point
                .as_array()
                .filter(|xyz| xyz.len() == 3)
                .and_then(|xyz| xyz.iter().map(serde_json::Value::as_f64).collect());
            match xyz {
                Some(xyz) if xyz.iter().all(|c| c.is_finite()) => {
                    Ok(Point3::new(xyz[0], xyz[1], xyz[2]))
                }
                _ => Err(format!(
                    "a loft guide control point must be a finite [x, y, z] point, got {point}"
                )),
            }
        })
        .try_collect_vec()?;
    let weights = if guide.get("weights").is_some() {
        numbers("weights")?
    } else {
        vec![1.0; control_points.len()]
    };
    remus_math::nurbs::NurbsCurve::new(degree, knots, control_points, weights)
        .map_err(|error| format!("the loft guide is not a valid NURBS curve: {error}"))
}

/// The refusal of a `revolveWithOptions` call that gives `key` twice.
pub(super) fn repeated_revolve_key(key: &str) -> StructuredWasmError {
    StructuredWasmError::invalid_argument(
        format!("revolveWithOptions: \"{key}\" is given twice"),
        Some(key),
    )
}

/// Parse the options object of `revolveWithOptions` (direct and batch). The
/// caller refuses repeated keys, which a parsed object no longer shows.
///
/// # Errors
///
/// A non-object, an unknown key, or a value the key does not take.
pub(super) fn parse_revolve_options(options: &serde_json::Value) -> Result<RevolveOptions, String> {
    let object = options
        .as_object()
        .ok_or_else(|| "revolveWithOptions: options must be an object".to_owned())?;
    let mut parsed = RevolveOptions::new();
    for (key, value) in object {
        if key != "axisCorners" {
            return Err(format!(
                "revolveWithOptions: unknown option \"{key}\" (this kernel builds \"axisCorners\")"
            ));
        }
        let corners = value.as_str().and_then(AxisCorners::from_code);
        let corners = corners.ok_or_else(|| {
            format!(
                "revolveWithOptions: option \"axisCorners\" must be \"perRing\" or \"shared\", \
                 got {value}"
            )
        })?;
        parsed = parsed.with_axis_corners(corners);
    }
    Ok(parsed)
}

/// Parse the options object of `sweepExactWithOptions` (direct and batch).
///
/// # Errors
///
/// A non-object, an unknown key, or a value that is not a number.
pub(super) fn parse_exact_sweep_options(
    options: &serde_json::Value,
) -> Result<remus_operations::exact_sweep::ExactSweepOptions, String> {
    use remus_operations::exact_sweep::{
        ExactSweepCorner, ExactSweepOrientation, ExactSweepPosition,
    };

    let object = options
        .as_object()
        .ok_or_else(|| "sweepExactWithOptions: options must be an object".to_owned())?;
    let mut parsed = remus_operations::exact_sweep::ExactSweepOptions::default();
    let (mut round, mut radius) = (false, None);
    for (key, value) in object {
        let number = || {
            value
                .as_f64()
                .ok_or_else(|| format!("sweepExactWithOptions: option \"{key}\" must be a number"))
        };
        match key.as_str() {
            "twist" => parsed.twist = number()?,
            "endScale" => parsed.end_scale = number()?,
            "corner" => match value.as_str() {
                Some("mitre") => parsed.corner = ExactSweepCorner::Mitre,
                Some("round") => round = true,
                _ => {
                    return Err(format!(
                        "sweepExactWithOptions: option \"corner\" must be \"mitre\" or \
                         \"round\", got {value}"
                    ));
                }
            },
            "cornerRadius" => radius = Some(number()?),
            "position" => {
                parsed.position = Some(match value.as_str() {
                    Some("auto") => ExactSweepPosition::Auto,
                    Some("intersection") => ExactSweepPosition::PathIntersection,
                    Some("closestPoint") => ExactSweepPosition::ClosestPoint,
                    Some("closestEndpoint") => ExactSweepPosition::ClosestEndpoint,
                    _ => {
                        return Err(format!(
                            "sweepExactWithOptions: option \"position\" must be \"auto\", \
                             \"intersection\", \"closestPoint\" or \"closestEndpoint\", got \
                             {value}"
                        ));
                    }
                });
            }
            "orientation" => {
                parsed.orientation = match value.as_str() {
                    Some("normal") => ExactSweepOrientation::FollowPath,
                    Some("parallel") => ExactSweepOrientation::KeepProfile,
                    _ => {
                        return Err(format!(
                            "sweepExactWithOptions: option \"orientation\" must be \"normal\" \
                             or \"parallel\", got {value}"
                        ));
                    }
                };
            }
            _ => {
                return Err(format!(
                    "sweepExactWithOptions: unknown option \"{key}\" (this kernel builds \
                     \"twist\", \"endScale\", \"orientation\", \"corner\", \
                     \"cornerRadius\" and \"position\")"
                ));
            }
        }
    }
    match (round, radius) {
        (true, Some(radius)) => parsed.corner = ExactSweepCorner::Round { radius },
        (true, None) => {
            return Err(
                "sweepExactWithOptions: a \"round\" corner needs \"cornerRadius\"".to_owned(),
            );
        }
        (false, Some(_)) => {
            return Err(
                "sweepExactWithOptions: \"cornerRadius\" needs \"corner\": \"round\"".to_owned(),
            );
        }
        (false, None) => {}
    }
    Ok(parsed)
}

/// Parse the options shared by direct and batch `sweepWithOptions` calls.
pub(super) fn parse_sweep_options(
    contact_mode: &str,
    scale_values: Vec<f64>,
    segments: u32,
    corner_mode: &str,
) -> Result<remus_operations::sweep::SweepOptions, String> {
    use remus_operations::sweep::{SweepContactMode, SweepCornerMode, SweepOptions};

    let contact_mode = if contact_mode == "fixed" {
        SweepContactMode::Fixed
    } else if let Some(rest) = contact_mode.strip_prefix("constantNormal:") {
        let parts: Vec<f64> = rest
            .split(',')
            .filter_map(|part| part.trim().parse().ok())
            .collect();
        if parts.len() >= 3 {
            SweepContactMode::ConstantNormal(Vec3::new(parts[0], parts[1], parts[2]))
        } else {
            SweepContactMode::RotationMinimizing
        }
    } else {
        SweepContactMode::RotationMinimizing
    };

    if !scale_values.is_empty() {
        if scale_values.len() < 4 || !scale_values.len().is_multiple_of(2) {
            return Err(
                "sweep scaleValues must contain at least two [parameter, scale] pairs".into(),
            );
        }
        let mut previous = None;
        for pair in scale_values.chunks_exact(2) {
            let (parameter, scale) = (pair[0], pair[1]);
            if !parameter.is_finite() || !scale.is_finite() || scale <= 0.0 {
                return Err(
                    "sweep scaleValues need finite parameters and finite positive scales".into(),
                );
            }
            if previous.is_some_and(|last| parameter <= last) {
                return Err("sweep scaleValues parameters must be strictly increasing".into());
            }
            if previous.is_some_and(|last| !(parameter - last).is_finite()) {
                return Err("sweep scaleValues parameter spans must be finite".into());
            }
            previous = Some(parameter);
        }
    }

    let scale_law: Option<Box<dyn Fn(f64) -> f64 + Send + Sync>> = if scale_values.is_empty() {
        None
    } else {
        let pairs: Vec<(f64, f64)> = scale_values
            .chunks_exact(2)
            .map(|pair| (pair[0], pair[1]))
            .collect();
        Some(Box::new(move |t: f64| -> f64 {
            if t <= pairs[0].0 {
                return pairs[0].1;
            }
            if t >= pairs[pairs.len() - 1].0 {
                return pairs[pairs.len() - 1].1;
            }
            for window in pairs.windows(2) {
                if t >= window[0].0 && t <= window[1].0 {
                    let fraction = (t - window[0].0) / (window[1].0 - window[0].0);
                    return window[0].1 + fraction * (window[1].1 - window[0].1);
                }
            }
            1.0
        }))
    };

    let corner_mode = if corner_mode == "miter" {
        SweepCornerMode::Miter
    } else if let Some(rest) = corner_mode.strip_prefix("round:") {
        let radius = rest.trim().parse::<f64>().map_err(|_| {
            format!("corner mode \"{corner_mode}\": expected a corner radius, as in \"round:2.5\"")
        })?;
        SweepCornerMode::Round { radius }
    } else if corner_mode == "round" {
        return Err("corner mode \"round\" needs a corner radius, as in \"round:2.5\"".into());
    } else {
        SweepCornerMode::Smooth
    };

    let segments = validate_work_count(segments, "segments").map_err(|error| error.to_string())?;
    Ok(SweepOptions {
        contact_mode,
        corner_mode,
        scale_law,
        segments,
        aux_spine: None,
    })
}

#[wasm_bindgen]
impl RemusKernel {
    // ── Section ───────────────────────────────────────────────────

    /// Section a solid with a plane, returning cross-section face handles.
    ///
    /// Returns an array of face handles (`u32[]`).
    ///
    /// # Errors
    ///
    /// Returns an error if the solid handle is invalid or the plane doesn't
    /// intersect the solid.
    #[wasm_bindgen(js_name = "section")]
    #[allow(clippy::too_many_arguments)]
    pub fn section_solid(
        &mut self,
        solid: u32,
        px: f64,
        py: f64,
        pz: f64,
        nx: f64,
        ny: f64,
        nz: f64,
    ) -> Result<Vec<u32>, JsError> {
        validate_finite(px, "px")?;
        validate_finite(py, "py")?;
        validate_finite(pz, "pz")?;
        validate_finite(nx, "nx")?;
        validate_finite(ny, "ny")?;
        validate_finite(nz, "nz")?;
        let solid_id = self.resolve_solid(solid)?;
        let result = remus_operations::section::section(
            self.topo_mut(),
            solid_id,
            Point3::new(px, py, pz),
            Vec3::new(nx, ny, nz),
        )?;
        #[allow(clippy::cast_possible_truncation)]
        Ok(result.faces.iter().map(|f| f.index() as u32).collect())
    }

    // ── Loft ──────────────────────────────────────────────────────

    /// Loft two or more profile faces into a solid.
    ///
    /// Takes an array of face handles. Returns a solid handle (`u32`). Where
    /// each outline starts and which way it runs make no difference, and
    /// profiles may have different numbers of vertices: each keeps all of its
    /// own. `loftWithOptions` takes connections to turn a loft on purpose.
    ///
    /// # Errors
    ///
    /// Returns an error if fewer than 2 faces are given or the result is not
    /// a valid solid.
    #[wasm_bindgen(js_name = "loft")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn loft_faces(&mut self, faces: Vec<u32>) -> Result<u32, JsError> {
        let face_ids: Vec<remus_topology::face::FaceId> = self.resolve_faces(&faces)?;
        let solid_id =
            self.with_topology_transaction(|topo| remus_operations::loft::loft(topo, &face_ids))?;
        Ok(solid_id_to_u32(solid_id))
    }

    /// Loft profiles with smooth NURBS interpolation.
    ///
    /// Like `loft()`, but produces smooth NURBS side surfaces for 3+
    /// profiles instead of piecewise-planar quads. The surfaces
    /// interpolate through all intermediate profiles with C1+ continuity.
    /// Profiles are joined as `loft()` joins them.
    ///
    /// Returns a solid handle (`u32`).
    ///
    /// # Errors
    ///
    /// Returns an error if fewer than 2 profiles are given or surface fitting
    /// fails.
    #[wasm_bindgen(js_name = "loftSmooth")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn loft_smooth_faces(&mut self, faces: Vec<u32>) -> Result<u32, JsError> {
        let face_ids: Vec<remus_topology::face::FaceId> = self.resolve_faces(&faces)?;
        let solid_id = self.with_topology_transaction(|topo| {
            remus_operations::loft::loft_smooth(topo, &face_ids)
        })?;
        Ok(solid_id_to_u32(solid_id))
    }

    /// Loft profiles with options for start/end points and ruled mode.
    ///
    /// `options` is a JSON string with optional fields:
    /// - `startPoint: [x, y, z]` — apex point before first profile
    /// - `endPoint: [x, y, z]` — apex point after last profile
    /// - `ruled: bool` — true for ruled (linear) surfaces (default), false for smooth
    /// - `connections: [[x, y, z], …]` — one vertex per section where its
    ///   correspondence starts: vertex k of each section connects to vertex k
    ///   of the next, counted from there. Not combined with an apex point; a
    ///   point that is not a section vertex is refused.
    /// - `guide: {degree, knots, controlPoints: [[x, y, z], …], weights?}` — a
    ///   clamped NURBS curve (rational allowed) through one corner of every
    ///   straight-edged section, first to last, that the loft follows
    ///   exactly; that corner is the section's connection start. `ruled`
    ///   (default true) varies the sections' offsets from the guide linearly
    ///   between sections, `false` smoothly. Not combined with `connections`
    ///   or an apex point; curved sections and unequal corner counts are
    ///   refused as unsupported.
    #[wasm_bindgen(js_name = "loftWithOptions")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn loft_with_options(&mut self, faces: Vec<u32>, options: &str) -> Result<u32, JsError> {
        let opts = parse_loft_options(options)?;

        let face_ids: Vec<remus_topology::face::FaceId> = self.resolve_faces(&faces)?;
        let solid_id = loft_with_options_impl(self.topo_mut(), face_ids, &opts)?;
        Ok(solid_id_to_u32(solid_id))
    }

    // ── Shell ─────────────────────────────────────────────────────

    /// Hollow a solid with uniform wall thickness.
    ///
    /// `open_faces` is an array of face handles to remove (creating openings).
    /// Returns a solid handle (`u32`).
    ///
    /// # Errors
    ///
    /// Returns an error if thickness is non-positive or the solid is invalid.
    #[wasm_bindgen(js_name = "shell")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn shell_solid(
        &mut self,
        solid: u32,
        thickness: f64,
        open_faces: Vec<u32>,
    ) -> Result<u32, JsError> {
        validate_positive(thickness, "thickness")?;
        let solid_id = self.resolve_solid(solid)?;
        let open_face_ids: Vec<remus_topology::face::FaceId> = self.resolve_faces(&open_faces)?;
        let result = self.with_topology_transaction(|topo| {
            remus_operations::shell_op::shell(topo, solid_id, thickness, &open_face_ids)
        })?;
        Ok(solid_id_to_u32(result))
    }

    /// Hollow a solid with disclosed inner-skin quality.
    ///
    /// The plain [`shell`](Self::shell_solid) binding is exact-only: a solid
    /// whose kept faces include a NURBS face fails with a typed
    /// `unsupported` refusal instead of degrading to a sampled refit. This
    /// binding accepts an explicit opt-in to approximation —
    /// `approximation_spacing` is a model-unit sample spacing (a positive
    /// finite number), or omitted/`null` for the exact-only policy — and
    /// reports whether the sampled NURBS path ran (`quality:
    /// "approximate"`, with the spacing and the sampled source-face
    /// indices).
    ///
    /// # Errors
    ///
    /// Returns an error if a handle is invalid, thickness is non-positive,
    /// the spacing is present but not finite and positive, or (under the
    /// exact-only policy) a kept face has no exact offset.
    #[wasm_bindgen(js_name = "shellWithQuality")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn shell_with_quality(
        &mut self,
        solid: u32,
        thickness: f64,
        open_faces: Vec<u32>,
        approximation_spacing: Option<f64>,
    ) -> Result<tsify::Ts<crate::types::ShellQualityResult>, JsError> {
        Ok(self
            .shell_with_quality_impl(solid, thickness, open_faces, approximation_spacing)?
            .into_ts()?)
    }

    // ── Chamfer ───────────────────────────────────────────────────

    /// Chamfer edges of a solid.
    ///
    /// `edge_handles` is an array of edge handles. Returns a solid handle.
    ///
    /// # Errors
    ///
    /// Returns an error if distance is non-positive or edges are invalid.
    #[wasm_bindgen(js_name = "chamfer")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn chamfer_solid(
        &mut self,
        solid: u32,
        edge_handles: Vec<u32>,
        distance: f64,
    ) -> Result<u32, JsError> {
        validate_positive(distance, "distance")?;
        let solid_id = self.resolve_solid(solid)?;
        let edge_ids: Vec<remus_topology::edge::EdgeId> = self.resolve_edges(&edge_handles)?;
        let result = crate::helpers::try_chamfer(self.topo_mut(), solid_id, &edge_ids, distance)?;
        Ok(solid_id_to_u32(result))
    }

    /// Chamfer edges and return versioned face-evolution tracking data.
    ///
    /// This runs the same production engine cascade as [`chamfer`](Self::chamfer_solid):
    /// the established planar bevel first, then the walking builder for
    /// supported curved topology. The returned solid is therefore the same
    /// exact B-Rep the non-evolution entry point produces.
    ///
    /// Generated bevel/corner faces name the input faces the builder used to
    /// construct them. If an engine cannot provide construction history, the
    /// payload reports explicit unresolved source/result sets instead of
    /// inferring lineage geometrically.
    ///
    /// # Errors
    ///
    /// Returns an error if a handle is invalid, the distance is non-positive,
    /// or the chamfer fails.
    #[wasm_bindgen(js_name = "chamferWithEvolution")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn chamfer_with_evolution(
        &mut self,
        solid: u32,
        edge_handles: Vec<u32>,
        distance: f64,
    ) -> Result<tsify::Ts<FaceEvolutionPayloadV1>, JsError> {
        Ok(self
            .chamfer_with_evolution_impl(solid, edge_handles, distance)?
            .into_ts()?)
    }

    // ── Fillet ────────────────────────────────────────────────────

    /// Build fillets and chamfers for display only (off by default).
    ///
    /// For a live preview that rebuilds a blend on every step of a drag. On
    /// a body with curved faces nearly all of a blend's time goes to two
    /// postconditions, not to the blend: a fine whole-solid volume
    /// measurement and a material check that classifies thousands of sample
    /// points. With this on, every blend skips both. The structural checks
    /// still run: every named edge is blended, the outer shell is closed and
    /// the result carries no validation error the input did not.
    ///
    /// Face moves and cylinder resizes (`moveFaces*`, prepared moves
    /// included, and `resizeCylindricalFace*`) follow the same switch: they
    /// keep their analytic refusals (swept-region and clearance bounds,
    /// unchanged entity counts) and a closed-shell check, and skip strict
    /// validation, their volume oracles and the whole-body mesh closure. A
    /// cylinder resize through a blend group re-fillets it as a preview
    /// frame does (`previewPreparedGroupEdit`).
    ///
    /// A result built this way is for display only. Turn the switch off and
    /// rebuild before keeping a result: a band those checks would refuse can
    /// look plausible on screen.
    ///
    /// The setting is per thread, like `setStoreLocalCuts`: it applies to
    /// every kernel in this module instance (one browser worker), not only
    /// to this one.
    #[wasm_bindgen(js_name = "setDisplayOnlyBlends")]
    #[allow(clippy::unused_self)] // instance method so JS finds it on the kernel
    pub fn set_display_only_blends(&self, enabled: bool) {
        remus_operations::blend_ops::set_display_only_blends(enabled);
    }

    /// Whether blends are built for display only (see
    /// `setDisplayOnlyBlends`).
    #[wasm_bindgen(js_name = "displayOnlyBlendsEnabled")]
    #[must_use]
    #[allow(clippy::unused_self)] // instance method so JS finds it on the kernel
    pub fn display_only_blends_enabled(&self) -> bool {
        remus_operations::blend_ops::display_only_blends()
    }

    /// Fillet (round) edges of a solid.
    ///
    /// `edge_handles` is an array of edge handles. Returns a solid handle.
    ///
    /// # Errors
    ///
    /// Returns an error if radius is non-positive or edges are invalid.
    #[wasm_bindgen(js_name = "fillet")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn fillet_solid(
        &mut self,
        solid: u32,
        edge_handles: Vec<u32>,
        radius: f64,
    ) -> Result<u32, JsError> {
        if self.poisoned {
            return Err(JsError::new(
                "Kernel poisoned after panic. Create a new RemusKernel instance.",
            ));
        }
        validate_positive(radius, "radius")?;
        let solid_id = self.resolve_solid(solid)?;
        let edge_ids: Vec<remus_topology::edge::EdgeId> = self.resolve_edges(&edge_handles)?;
        // `fillet_whole_selection` runs the engine chain and enforces the rule
        // that the answer covers every edge named (see its doc comment for what
        // used to happen instead). The catch_unwind helps on native targets
        // only: wasm32 is panic=abort, where the hook in `panics.rs` records
        // the message and the instance is unrecoverable. On native, a caught
        // unwind leaves a half-mutated topology, so poison the kernel exactly
        // as `compoundCut` does instead of serving further calls from it.
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            crate::helpers::fillet_whole_selection(self.topo_mut(), solid_id, &edge_ids, radius)
        }));
        match result {
            Ok(Ok(solid)) => Ok(solid_id_to_u32(solid)),
            Ok(Err(e)) => Err(fillet_failure_js_error(&e)),
            Err(panic_info) => {
                self.poisoned = true;
                let msg = panic_message(&panic_info, "Fillet");
                Err(JsError::new(&msg))
            }
        }
    }

    /// Apply a constant-radius fillet and return face-evolution tracking data.
    ///
    /// Returns a validated [`FaceEvolutionPayloadV1`] object. Blend faces
    /// appear under `generated` and surviving faces under `modified`.
    ///
    /// A blend band is listed under **both** faces its rounded edge separated.
    /// It was built between them, so both are its origin; `generated` is an
    /// adjacency record, not an identity, and naming two sources for one new
    /// face is the normal case. A band is never listed under `modified` — it is
    /// not any input face cut back, and a selection stored against one of those
    /// faces must not acquire it.
    ///
    /// The payload exposes construction history only. If an engine cannot
    /// report history, every source/result is explicit under the unresolved
    /// sets with `provenance: "unavailable"`; the binding never infers lineage
    /// from proximity, traversal order, or approximate surface matching.
    ///
    /// # Errors
    ///
    /// Returns an error if a handle is invalid, the radius is non-positive, or
    /// the fillet fails.
    #[wasm_bindgen(js_name = "filletWithEvolution")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn fillet_with_evolution(
        &mut self,
        solid: u32,
        edge_handles: Vec<u32>,
        radius: f64,
    ) -> Result<tsify::Ts<FaceEvolutionPayloadV1>, JsError> {
        Ok(self
            .fillet_with_evolution_impl(solid, edge_handles, radius)?
            .into_ts()?)
    }
}

/// Natively-testable evolution bodies (`Ts` cannot be inspected off-wasm).
impl RemusKernel {
    pub(crate) fn chamfer_with_evolution_impl(
        &mut self,
        solid: u32,
        edge_handles: Vec<u32>,
        distance: f64,
    ) -> Result<FaceEvolutionPayloadV1, JsError> {
        validate_positive(distance, "distance")?;
        let solid_id = self.resolve_solid(solid)?;
        let edge_ids: Vec<remus_topology::edge::EdgeId> = self.resolve_edges(&edge_handles)?;
        let source_faces: Vec<u32> = remus_topology::explorer::solid_faces(&self.topo, solid_id)?
            .into_iter()
            .map(face_id_to_u32)
            .collect();
        let (result, origins) =
            try_chamfer_with_origins(self.topo_mut(), solid_id, &edge_ids, distance)
                .map_err(|e| fillet_failure_js_error(&e))?;
        let evolution = wasm_blend_evolution(&self.topo, result, origins.as_ref())?;
        let result_faces: Vec<u32> = remus_topology::explorer::solid_faces(&self.topo, result)?
            .into_iter()
            .map(face_id_to_u32)
            .collect();
        FaceEvolutionPayloadV1::from_map(
            solid,
            solid_id_to_u32(result),
            source_faces,
            result_faces,
            &evolution,
        )
        .map_err(|error| JsError::new(&error))
    }

    #[allow(clippy::needless_pass_by_value)]
    pub(crate) fn fillet_with_evolution_impl(
        &mut self,
        solid: u32,
        edge_handles: Vec<u32>,
        radius: f64,
    ) -> Result<FaceEvolutionPayloadV1, JsError> {
        if self.poisoned {
            return Err(JsError::new(
                "Kernel poisoned after panic. Create a new RemusKernel instance.",
            ));
        }
        validate_positive(radius, "radius")?;
        let solid_id = self.resolve_solid(solid)?;
        let edge_ids: Vec<remus_topology::edge::EdgeId> = self.resolve_edges(&edge_handles)?;

        // catch_unwind like `fillet` does. As there, it only helps on native
        // targets (wasm32 is panic=abort); a caught unwind leaves a
        // half-mutated topology, so the panic arm below poisons the kernel.
        let source_faces: Vec<u32> = remus_topology::explorer::solid_faces(&self.topo, solid_id)?
            .into_iter()
            .map(face_id_to_u32)
            .collect();
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(
            || -> Result<FaceEvolutionPayloadV1, JsError> {
                let (result, origins) =
                    try_fillet_with_origins(self.topo_mut(), solid_id, &edge_ids, radius)
                        .map_err(|e| fillet_failure_js_error(&e))?;
                let evo = wasm_blend_evolution(&self.topo, result, origins.as_ref())?;
                let result_faces: Vec<u32> =
                    remus_topology::explorer::solid_faces(&self.topo, result)?
                        .into_iter()
                        .map(face_id_to_u32)
                        .collect();
                FaceEvolutionPayloadV1::from_map(
                    solid,
                    solid_id_to_u32(result),
                    source_faces.clone(),
                    result_faces,
                    &evo,
                )
                .map_err(|error| JsError::new(&error))
            },
        ));
        match result {
            Ok(inner) => inner,
            Err(panic_info) => {
                self.poisoned = true;
                Err(JsError::new(&panic_message(&panic_info, "Fillet")))
            }
        }
    }
}

#[wasm_bindgen]
impl RemusKernel {
    // ── Operations ─────────────────────────────────────────────────

    /// Move a planar face of a solid along its outward normal.
    ///
    /// A positive `distance` adds material, a negative one removes it.
    /// Returns a new solid handle (`u32`).
    ///
    /// # Errors
    ///
    /// Returns an error if the handles are invalid, the face is not planar or
    /// not part of the solid, or the edit does not produce a valid solid.
    #[wasm_bindgen(js_name = "pushPullFace")]
    pub fn push_pull_face_binding(
        &mut self,
        solid: u32,
        face: u32,
        distance: f64,
    ) -> Result<u32, JsError> {
        validate_finite(distance, "distance")?;
        let solid_id = self.resolve_solid(solid)?;
        let face_id = self.resolve_face(face)?;
        let result = self
            .with_topology_transaction(|topo| push_pull_face(topo, solid_id, face_id, distance))?;
        Ok(solid_id_to_u32(result))
    }

    /// Move a supported face selection through exact neighbor re-limitation.
    ///
    /// The qualified domain includes coherent planar groups, holed planar
    /// supports with incident analytic fillet bands, bore walls and full-turn
    /// boss walls (moved radially along their outward normal), and one planar
    /// face moved until it is flush with the face it reaches, which then
    /// become one. Returns a new solid handle (`u32`).
    ///
    /// # Errors
    ///
    /// Returns an error if any handle is invalid, the faces cannot move as a
    /// coherent group, or the edit does not produce a valid solid.
    #[wasm_bindgen(js_name = "moveFaces")]
    pub fn move_faces_binding(
        &mut self,
        solid: u32,
        faces: Vec<u32>,
        distance: f64,
    ) -> Result<u32, JsError> {
        validate_finite(distance, "distance")?;
        let face_count = u32::try_from(faces.len()).unwrap_or(u32::MAX);
        validate_work_count(face_count, "faces")?;
        let solid_id = self.resolve_solid(solid)?;
        let face_ids = self.resolve_faces(&faces)?;
        validate_move_faces_topology_work(&self.topo, solid_id, &face_ids)?;
        // `move_faces` owns its native rollback transaction. Avoid taking a
        // second full arena snapshot at the WASM boundary; the operation
        // restores the exact pre-call topology on every failure.
        let result = move_faces(self.topo_mut(), solid_id, &face_ids, distance)?;
        Ok(solid_id_to_u32(result))
    }

    /// Change the radius of a cylindrical face of a solid.
    ///
    /// Handles both bores and bosses. Returns a new solid handle (`u32`).
    ///
    /// # Errors
    ///
    /// Returns an error if the handles are invalid, the face is not
    /// cylindrical or not part of the solid, `new_radius` is not positive, or
    /// the edit does not produce a valid solid.
    #[wasm_bindgen(js_name = "resizeCylindricalFace")]
    pub fn resize_cylindrical_face_binding(
        &mut self,
        solid: u32,
        face: u32,
        new_radius: f64,
    ) -> Result<u32, JsError> {
        validate_positive(new_radius, "new_radius")?;
        let solid_id = self.resolve_solid(solid)?;
        let face_id = self.resolve_face(face)?;
        let result = self.with_topology_transaction(|topo| {
            resize_cylindrical_face(topo, solid_id, face_id, new_radius)
        })?;
        Ok(solid_id_to_u32(result))
    }

    /// Return the exact tangency-connected constant-radius blend region.
    ///
    /// The JSON result is `{ "faces": number[], "radius": number }`, with
    /// faces sorted by deterministic arena handle. Cylinder, torus and spherical
    /// corner faces of the same rolling-ball radius are grouped together.
    ///
    /// # Errors
    ///
    /// Returns a typed refusal when `face` is not a proven analytic blend
    /// region of `solid`.
    #[wasm_bindgen(js_name = "getBlendRegion")]
    pub fn get_blend_region(&self, solid: u32, face: u32) -> Result<String, JsError> {
        let solid_id = self.resolve_solid(solid)?;
        let face_id = self.resolve_face(face)?;
        let region = blend_region(self.topo(), solid_id, face_id)?;
        serde_json::to_string(&crate::json_out::json_object!({
            "faces": region.faces.into_iter().map(face_id_to_u32).collect::<Vec<_>>(),
            "radius": region.radius,
        }))
        .map_err(|error| JsError::new(&format!("failed to encode blend region: {error}")))
    }

    /// Resize or remove an exact constant-radius analytic blend band.
    ///
    /// `face` is only a seed: the kernel re-derives the complete band, its
    /// supports, and its current radius. `expected_radius` must match that
    /// exact measurement. `new_radius == 0` restores the sharp support
    /// intersection; positive values rebuild the band. Returns a new solid
    /// handle (`u32`).
    ///
    /// # Errors
    ///
    /// Returns a stable-code-prefixed refusal if the band is ambiguous,
    /// freeform, stale, unsupported, or cannot be rebuilt exactly. Failure is
    /// transactional and leaves all pre-existing handles valid.
    #[wasm_bindgen(js_name = "resizeBlend")]
    pub fn resize_blend_binding(
        &mut self,
        solid: u32,
        face: u32,
        expected_radius: f64,
        new_radius: f64,
    ) -> Result<u32, JsError> {
        validate_positive(expected_radius, "expected_radius")?;
        validate_finite(new_radius, "new_radius")?;
        if new_radius < 0.0 {
            return Err(JsError::new("new_radius must be non-negative"));
        }
        let solid_id = self.resolve_solid(solid)?;
        let face_id = self.resolve_face(face)?;
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            resize_blend(
                self.topo_mut(),
                solid_id,
                face_id,
                expected_radius,
                new_radius,
            )
        }));
        match result {
            Ok(Ok(result)) => Ok(solid_id_to_u32(result.solid)),
            Ok(Err(error)) => Err(JsError::new(&format!(
                "{}: {error}",
                resize_blend_failure_code(&error)
            ))),
            Err(panic_info) => Err(JsError::new(&panic_message(&panic_info, "Resize blend"))),
        }
    }

    /// [`Self::resize_blend_binding`] with versioned face evolution.
    ///
    /// The payload uses the existing [`FaceEvolutionPayloadV1`] schema. New
    /// band faces are `generated` from both recovered support faces; removed
    /// input band faces are `deleted`.
    ///
    /// # Errors
    ///
    /// Returns the same stable-code-prefixed refusals as `resizeBlend`, or a
    /// payload validation error if the construction record is incomplete.
    #[wasm_bindgen(js_name = "resizeBlendWithEvolution")]
    pub fn resize_blend_with_evolution_binding(
        &mut self,
        solid: u32,
        face: u32,
        expected_radius: f64,
        new_radius: f64,
    ) -> Result<tsify::Ts<FaceEvolutionPayloadV1>, JsError> {
        Ok(self
            .resize_blend_with_evolution_impl(solid, face, expected_radius, new_radius)?
            .into_ts()?)
    }
}

/// Natively-testable resize-blend evolution body.
impl RemusKernel {
    pub(crate) fn resize_blend_with_evolution_impl(
        &mut self,
        solid: u32,
        face: u32,
        expected_radius: f64,
        new_radius: f64,
    ) -> Result<FaceEvolutionPayloadV1, JsError> {
        validate_positive(expected_radius, "expected_radius")?;
        validate_finite(new_radius, "new_radius")?;
        if new_radius < 0.0 {
            return Err(JsError::new("new_radius must be non-negative"));
        }
        let solid_id = self.resolve_solid(solid)?;
        let face_id = self.resolve_face(face)?;
        let source_faces: Vec<u32> = remus_topology::explorer::solid_faces(&self.topo, solid_id)?
            .into_iter()
            .map(face_id_to_u32)
            .collect();
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(
            || -> Result<FaceEvolutionPayloadV1, JsError> {
                let result = resize_blend(
                    self.topo_mut(),
                    solid_id,
                    face_id,
                    expected_radius,
                    new_radius,
                )
                .map_err(|error| {
                    JsError::new(&format!("{}: {error}", resize_blend_failure_code(&error)))
                })?;
                let result_faces: Vec<u32> =
                    remus_topology::explorer::solid_faces(&self.topo, result.solid)?
                        .into_iter()
                        .map(face_id_to_u32)
                        .collect();
                FaceEvolutionPayloadV1::from_map(
                    solid,
                    solid_id_to_u32(result.solid),
                    source_faces.clone(),
                    result_faces,
                    &result.evolution,
                )
                .map_err(|error| JsError::new(&error))
            },
        ));
        match result {
            Ok(inner) => inner,
            Err(panic_info) => Err(JsError::new(&panic_message(&panic_info, "Resize blend"))),
        }
    }
}

#[wasm_bindgen]
impl RemusKernel {
    /// Extrude a planar face along a direction vector to create a solid.
    ///
    /// Returns a solid handle (`u32`).
    ///
    /// # Errors
    ///
    /// Returns an error if the face handle is invalid or the extrusion fails.
    #[wasm_bindgen(js_name = "extrude")]
    pub fn extrude_face(
        &mut self,
        face: u32,
        dir_x: f64,
        dir_y: f64,
        dir_z: f64,
        distance: f64,
    ) -> Result<u32, JsError> {
        validate_finite(dir_x, "dir_x")?;
        validate_finite(dir_y, "dir_y")?;
        validate_finite(dir_z, "dir_z")?;
        validate_finite(distance, "distance")?;

        let face_id = self.resolve_face(face)?;
        let direction = Vec3::new(dir_x, dir_y, dir_z);
        // `extrude` owns its native rollback transaction. Taking another
        // snapshot here duplicates the full topology clone on every call.
        let solid_id = extrude(self.topo_mut(), face_id, direction, distance)?;

        Ok(solid_id_to_u32(solid_id))
    }

    /// Revolve a planar face around an axis to create a solid of revolution.
    ///
    /// The axis is defined by an origin point `(ox, oy, oz)` and a direction
    /// `(dx, dy, dz)`. The angle is in degrees and must be in (0, 360].
    ///
    /// Returns a solid handle (`u32`).
    ///
    /// # Errors
    ///
    /// Returns an error if any input is non-finite, the face handle is
    /// invalid, or the revolve operation fails.
    #[wasm_bindgen(js_name = "revolve")]
    #[allow(clippy::too_many_arguments)]
    pub fn revolve_face(
        &mut self,
        face: u32,
        ox: f64,
        oy: f64,
        oz: f64,
        dx: f64,
        dy: f64,
        dz: f64,
        angle_degrees: f64,
    ) -> Result<u32, JsError> {
        Ok(self.revolve_with_options_impl(
            face,
            [ox, oy, oz],
            [dx, dy, dz],
            angle_degrees,
            RevolveOptions::new(),
        )?)
    }

    /// `revolve` with options, as a JSON object; every key is optional and
    /// an unknown key or value is refused (an older kernel never ignores an
    /// option it cannot build):
    ///
    /// - `axisCorners`: what a turn of less than 360 degrees makes of a
    ///   profile corner on the axis. `"perRing"` (default) is what `revolve`
    ///   builds: one vertex per ring, joined by arcs of no length, with
    ///   bands of no area along a profile edge on the axis. `"shared"` keeps
    ///   each such corner one vertex, and each edge along the axis one edge
    ///   that the two end caps share. The solid is the same; its faces,
    ///   edges and vertices are not, so a caller that finds them again by
    ///   what they measure keeps one choice for the life of a feature. With
    ///   `"shared"` a conical wall whose profile edge starts on the axis also
    ///   faces out; `"perRing"` can leave it turned inside out, as `revolve`
    ///   does, and the solid then measures wrong.
    ///
    /// Returns a solid handle (`u32`).
    ///
    /// # Errors
    ///
    /// As `revolve`; an options text that is not a JSON object, or that gives
    /// a key twice. The message starts with the code `executeBatchV2` gives
    /// (its `kernelCode` where it has one), as `invalid_argument: `. The
    /// session is left unchanged.
    #[wasm_bindgen(js_name = "revolveWithOptions")]
    #[allow(clippy::too_many_arguments)]
    pub fn revolve_with_options(
        &mut self,
        face: u32,
        ox: f64,
        oy: f64,
        oz: f64,
        dx: f64,
        dy: f64,
        dz: f64,
        angle_degrees: f64,
        options: &str,
    ) -> Result<u32, JsError> {
        self.revolve_with_options_text(face, [ox, oy, oz], [dx, dy, dz], angle_degrees, options)
            .map_err(super::feature_model::structured_to_js)
    }

    /// [`Self::revolve_with_options`] before its refusal becomes a `JsError`,
    /// which only a wasm target can make.
    pub(super) fn revolve_with_options_text(
        &mut self,
        face: u32,
        origin: [f64; 3],
        direction: [f64; 3],
        angle_degrees: f64,
        options: &str,
    ) -> Result<u32, StructuredWasmError> {
        let invalid = |error: serde_json::Error| StructuredWasmError::invalid_json(&error);
        let repeated: RepeatedKey = serde_json::from_str(options).map_err(invalid)?;
        if let Some(key) = repeated.0 {
            return Err(repeated_revolve_key(&key));
        }
        let options = parse_revolve_options(&serde_json::from_str(options).map_err(invalid)?)?;
        Ok(self.revolve_with_options_impl(face, origin, direction, angle_degrees, options)?)
    }

    fn revolve_with_options_impl(
        &mut self,
        face: u32,
        origin: [f64; 3],
        direction: [f64; 3],
        angle_degrees: f64,
        options: RevolveOptions,
    ) -> Result<u32, WasmError> {
        for (value, name) in origin
            .into_iter()
            .zip(["ox", "oy", "oz"])
            .chain(direction.into_iter().zip(["dx", "dy", "dz"]))
        {
            validate_finite(value, name)?;
        }
        validate_finite(angle_degrees, "angle_degrees")?;
        if angle_degrees <= 0.0 || angle_degrees > 360.0 {
            return Err(WasmError::InvalidInput {
                reason: format!("angle_degrees must be in (0, 360], got {angle_degrees}"),
            });
        }

        let face_id = self.resolve_face(face)?;
        let [ox, oy, oz] = origin;
        let [dx, dy, dz] = direction;
        let solid_id = self.with_topology_transaction(|topo| {
            revolve_with_options(
                topo,
                face_id,
                Point3::new(ox, oy, oz),
                Vec3::new(dx, dy, dz),
                angle_degrees.to_radians(),
                options,
            )
        })?;

        Ok(solid_id_to_u32(solid_id))
    }

    /// Sweep a planar face along a NURBS curve path to create a solid.
    ///
    /// The path is specified as flat arrays for JS interop:
    /// - `path_degree` — polynomial degree of the path curve
    /// - `path_knots` — knot vector
    /// - `path_control_points` — flat `[x,y,z, ...]` control point coordinates
    /// - `path_weights` — per-control-point weights
    ///
    /// Returns a solid handle (`u32`).
    ///
    /// # Errors
    ///
    /// Returns an error if the face handle is invalid, the NURBS arrays have
    /// inconsistent lengths, or the sweep operation fails.
    #[wasm_bindgen(js_name = "sweep")]
    #[allow(clippy::needless_pass_by_value)] // wasm-bindgen requires owned Vec
    pub fn sweep_face(
        &mut self,
        face: u32,
        path_degree: u32,
        path_knots: Vec<f64>,
        path_control_points: Vec<f64>,
        path_weights: Vec<f64>,
    ) -> Result<u32, JsError> {
        // Validate coordinate array length.
        if !path_control_points.len().is_multiple_of(3) {
            return Err(WasmError::InvalidInput {
                reason: format!(
                    "path_control_points length must be a multiple of 3, got {}",
                    path_control_points.len()
                ),
            }
            .into());
        }
        let num_pts = path_control_points.len() / 3;

        if path_weights.len() != num_pts {
            return Err(WasmError::InvalidInput {
                reason: format!(
                    "path_weights length ({}) must match number of control points ({num_pts})",
                    path_weights.len()
                ),
            }
            .into());
        }

        // Validate all values are finite.
        if let Some(pos) = path_knots.iter().position(|v| !v.is_finite()) {
            return Err(WasmError::InvalidInput {
                reason: format!("path_knots[{pos}] is not finite"),
            }
            .into());
        }
        if let Some(pos) = path_control_points.iter().position(|v| !v.is_finite()) {
            return Err(WasmError::InvalidInput {
                reason: format!("path_control_points[{pos}] is not finite"),
            }
            .into());
        }
        if let Some(pos) = path_weights.iter().position(|v| !v.is_finite()) {
            return Err(WasmError::InvalidInput {
                reason: format!("path_weights[{pos}] is not finite"),
            }
            .into());
        }

        let face_id = self.resolve_face(face)?;

        let control_points: Vec<Point3> = path_control_points
            .chunks_exact(3)
            .map(|c| Point3::new(c[0], c[1], c[2]))
            .collect();

        let path_curve = NurbsCurve::new(
            path_degree as usize,
            path_knots,
            control_points,
            path_weights,
        )?;

        let solid_id = self.with_sweep_rollback(|kernel| {
            kernel.with_topology_transaction(|topo| sweep(topo, face_id, &path_curve))
        })?;

        Ok(solid_id_to_u32(solid_id))
    }

    /// Sweep a closed planar first-class wire profile along an edge path.
    ///
    /// The input wire remains an independent body. Open and non-planar wire
    /// profiles are refused until sheet-result sweep assembly is qualified.
    /// Returns a solid handle (`u32`).
    ///
    /// # Errors
    ///
    /// Returns an error if either handle is invalid, the profile is not a
    /// qualified wire body, or the sweep operation fails.
    #[wasm_bindgen(js_name = "sweepWire")]
    pub fn sweep_wire(&mut self, profile: u32, path_edge: u32) -> Result<u32, JsError> {
        let wire_id = self.resolve_wire(profile)?;
        let path_curve = self.extract_nurbs_curve(path_edge)?;
        let solid_id = self.with_sweep_rollback(|kernel| {
            kernel.with_topology_transaction(|topo| sweep_wire(topo, wire_id, &path_curve))
        })?;
        Ok(solid_id_to_u32(solid_id))
    }

    /// Sweep through multiple section profiles along a spine, lofting the
    /// rotation-minimizing-frame-placed profiles.
    ///
    /// `face_handles` and `params` are parallel arrays: each planar profile and
    /// its parameter in `[0, 1]` along the spine (given as raw NURBS data).
    /// `ruled` selects ruled (planar bands) vs smooth (NURBS) lofted sides.
    ///
    /// Returns a solid handle (`u32`).
    ///
    /// # Errors
    ///
    /// Returns an error for fewer than two sections, mismatched array lengths, a
    /// non-finite or out-of-range value, a non-planar profile, or loft failure.
    #[wasm_bindgen(js_name = "multiSectionSweep")]
    #[allow(clippy::needless_pass_by_value, clippy::too_many_arguments)]
    pub fn multi_section_sweep(
        &mut self,
        face_handles: Vec<u32>,
        params: Vec<f64>,
        spine_degree: u32,
        spine_knots: Vec<f64>,
        spine_control_points: Vec<f64>,
        spine_weights: Vec<f64>,
        ruled: bool,
    ) -> Result<u32, JsError> {
        Ok(self.multi_section_sweep_impl(
            &face_handles,
            &params,
            spine_degree,
            spine_knots,
            &spine_control_points,
            spine_weights,
            ruled,
        )?)
    }

    /// Sweep a face along a path with smooth NURBS side surfaces.
    ///
    /// Like `sweep()`, but produces a single NURBS surface per edge strip
    /// instead of multiple flat quads, giving smooth geometry that
    /// tessellates to arbitrary quality.
    ///
    /// Returns a solid handle (`u32`).
    ///
    /// # Errors
    ///
    /// Returns an error if the face or path is invalid, or surface fitting fails.
    #[wasm_bindgen(js_name = "sweepSmooth")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn sweep_smooth_face(
        &mut self,
        face: u32,
        path_degree: u32,
        path_knots: Vec<f64>,
        path_control_points: Vec<f64>,
        path_weights: Vec<f64>,
    ) -> Result<u32, JsError> {
        if !path_control_points.len().is_multiple_of(3) {
            return Err(WasmError::InvalidInput {
                reason: format!(
                    "path_control_points length must be a multiple of 3, got {}",
                    path_control_points.len()
                ),
            }
            .into());
        }

        let face_id = self.resolve_face(face)?;
        let n_cp = path_control_points.len() / 3;
        let control_points: Vec<Point3> = (0..n_cp)
            .map(|i| {
                Point3::new(
                    path_control_points[i * 3],
                    path_control_points[i * 3 + 1],
                    path_control_points[i * 3 + 2],
                )
            })
            .collect();

        let weights = if path_weights.is_empty() {
            vec![1.0; n_cp]
        } else {
            path_weights
        };

        #[allow(clippy::cast_possible_truncation)]
        let path_curve = remus_math::nurbs::curve::NurbsCurve::new(
            path_degree as usize,
            path_knots,
            control_points,
            weights,
        )?;

        let solid_id = self.with_sweep_rollback(|kernel| {
            kernel.with_topology_transaction(|topo| {
                remus_operations::sweep::sweep_smooth(topo, face_id, &path_curve)
            })
        })?;
        Ok(solid_id_to_u32(solid_id))
    }

    // ── Offset Face ──────────────────────────────────────────────

    /// Offset a face by a distance along its surface normal.
    ///
    /// Returns the new offset face handle.
    ///
    /// # Errors
    ///
    /// Returns an error if the face handle is invalid or the operation fails.
    #[wasm_bindgen(js_name = "offsetFace")]
    pub fn offset_face(&mut self, face: u32, distance: f64, samples: u32) -> Result<u32, JsError> {
        validate_finite(distance, "distance")?;
        let _ = validate_work_product(samples, samples, "sample grid")?;
        let samples = validate_work_count(samples, "samples")?;
        let face_id = self.resolve_face(face)?;
        #[allow(deprecated)]
        let result = remus_operations::offset_face::offset_face(
            self.topo_mut(),
            face_id,
            distance,
            samples,
        )?;
        Ok(face_id_to_u32(result))
    }

    /// Offset a face with disclosed result quality.
    ///
    /// The plain [`offsetFace`](Self::offset_face) binding carries a
    /// caller-chosen `samples` discretization knob that contradicts the
    /// exact-kernel contract. This binding takes an explicit opt-in to
    /// approximation instead — `approximation_samples` is a grid resolution
    /// (a positive integer within the public work budget), or
    /// omitted/`null` for the exact-only policy under which a NURBS face
    /// fails with a typed `unsupported` refusal — and reports whether the
    /// sampled NURBS refit ran (`quality: "approximate"`, with the count),
    /// mirroring [`booleanWithQuality`](Self::boolean_with_quality).
    ///
    /// # Errors
    ///
    /// Returns an error if a handle is invalid, the distance is not finite,
    /// the sample count is present but out of budget, or (under the
    /// exact-only policy) the face has no exact offset.
    #[wasm_bindgen(js_name = "offsetFaceWithQuality")]
    pub fn offset_face_with_quality(
        &mut self,
        face: u32,
        distance: f64,
        approximation_samples: Option<f64>,
    ) -> Result<tsify::Ts<crate::types::FaceOffsetQualityResult>, JsError> {
        Ok(self
            .offset_face_with_quality_impl(face, distance, approximation_samples)?
            .into_ts()?)
    }

    // ── Helical Sweep ───────────────────────────────────────────

    /// Create a helical sweep of a profile face.
    ///
    /// Sweeps the profile along a helix defined by axis, radius, pitch,
    /// and number of turns. Used for generating thread geometry.
    ///
    /// # Errors
    ///
    /// Returns an error if parameters are invalid or the sweep fails.
    #[wasm_bindgen(js_name = "helicalSweep")]
    #[allow(clippy::too_many_arguments)]
    pub fn helical_sweep(
        &mut self,
        profile: u32,
        axis_origin_x: f64,
        axis_origin_y: f64,
        axis_origin_z: f64,
        axis_dir_x: f64,
        axis_dir_y: f64,
        axis_dir_z: f64,
        radius: f64,
        pitch: f64,
        turns: f64,
    ) -> Result<u32, JsError> {
        Ok(self.helical_sweep_impl(
            profile,
            [axis_origin_x, axis_origin_y, axis_origin_z],
            [axis_dir_x, axis_dir_y, axis_dir_z],
            radius,
            pitch,
            turns,
        )?)
    }

    /// Sweep a planar profile face by a screw motion about an axis line,
    /// starting where the profile sits (no radius: the coil radius is the
    /// profile's distance from the axis).
    ///
    /// The side faces are exact rational NURBS in the profile direction and
    /// exactly round about the axis; only the axial rise along each rational
    /// arc span is approximated, within `1e-6·|pitch|`. A positive `pitch`
    /// climbs along the axis direction, a negative one against it.
    ///
    /// # Errors
    ///
    /// Returns an error for non-finite inputs, a zero axis or pitch,
    /// non-positive or too many turns, a non-planar profile, a profile that
    /// touches, straddles or encircles the axis, or coils that would overlap.
    #[wasm_bindgen(js_name = "helicalSweepInPlace")]
    #[allow(clippy::too_many_arguments)]
    pub fn helical_sweep_in_place(
        &mut self,
        profile: u32,
        axis_origin_x: f64,
        axis_origin_y: f64,
        axis_origin_z: f64,
        axis_dir_x: f64,
        axis_dir_y: f64,
        axis_dir_z: f64,
        pitch: f64,
        turns: f64,
    ) -> Result<u32, JsError> {
        Ok(self.helical_sweep_in_place_impl(
            profile,
            [axis_origin_x, axis_origin_y, axis_origin_z],
            [axis_dir_x, axis_dir_y, axis_dir_z],
            pitch,
            turns,
        )?)
    }

    // ── Split ─────────────────────────────────────────────────────

    /// Split a solid into two halves along a plane.
    ///
    /// Returns `[positive_solid_handle, negative_solid_handle]`. Cuts across
    /// curved edges, non-planar faces or a face's holes are built by the exact
    /// half-space booleans; the halves are exact either way.
    ///
    /// # Errors
    ///
    /// Returns an error if the plane doesn't cross the solid's interior, or
    /// if neither the planar trimmer nor the exact booleans can build the
    /// halves (for example a cavity shell, or an elliptical section).
    #[wasm_bindgen(js_name = "split")]
    #[allow(clippy::too_many_arguments)]
    pub fn split_solid(
        &mut self,
        solid: u32,
        px: f64,
        py: f64,
        pz: f64,
        nx: f64,
        ny: f64,
        nz: f64,
    ) -> Result<Vec<u32>, JsError> {
        validate_finite(px, "px")?;
        validate_finite(py, "py")?;
        validate_finite(pz, "pz")?;
        validate_finite(nx, "nx")?;
        validate_finite(ny, "ny")?;
        validate_finite(nz, "nz")?;
        let solid_id = self.resolve_solid(solid)?;
        let result = remus_operations::split::split(
            self.topo_mut(),
            solid_id,
            Point3::new(px, py, pz),
            Vec3::new(nx, ny, nz),
        )?;
        Ok(vec![
            solid_id_to_u32(result.positive),
            solid_id_to_u32(result.negative),
        ])
    }

    /// Split a solid into cells using a first-class sheet body.
    ///
    /// Returns a compound handle whose solids are in deterministic cell order.
    /// The qualified exact subset is currently one cylindrical sheet face.
    ///
    /// # Errors
    ///
    /// Returns a typed unsupported error for other sheet configurations and
    /// rolls back if intersection, cell validation, or volume conservation
    /// fails.
    #[wasm_bindgen(js_name = "splitBySheet")]
    pub fn split_by_sheet_body(&mut self, solid: u32, sheet: u32) -> Result<u32, JsError> {
        let solid_id = self.resolve_solid(solid)?;
        let sheet_id = self.resolve_shell(sheet)?;
        let result = remus_operations::split::split_by_sheet(self.topo_mut(), solid_id, sheet_id)?;
        Ok(compound_id_to_u32(result))
    }

    /// Trim a first-class sheet body by a solid and retain one classified side.
    ///
    /// `keep_inside = true` retains sheet patches inside the solid; `false`
    /// retains the outside remainder. Returns a new sheet-body shell handle.
    ///
    /// # Errors
    ///
    /// Returns a typed unsupported error for empty, coincident, or empty-result
    /// configurations, and rolls back if the retained sheet fails validation.
    #[wasm_bindgen(js_name = "trimSheetBySolid")]
    pub fn trim_sheet_by_solid_body(
        &mut self,
        sheet: u32,
        solid: u32,
        keep_inside: bool,
    ) -> Result<u32, JsError> {
        let sheet_id = self.resolve_shell(sheet)?;
        let solid_id = self.resolve_solid(solid)?;
        let mode = if keep_inside {
            remus_operations::boolean::SheetTrimMode::KeepInside
        } else {
            remus_operations::boolean::SheetTrimMode::KeepOutside
        };
        let result = remus_operations::boolean::trim_sheet_by_solid(
            self.topo_mut(),
            sheet_id,
            solid_id,
            mode,
        )?;
        Ok(shell_id_to_u32(result))
    }

    /// Trim one planar sheet by one oriented side of another planar sheet.
    #[wasm_bindgen(js_name = "trimSheetBySheet")]
    pub fn trim_sheet_by_sheet_body(
        &mut self,
        target: u32,
        tool: u32,
        keep_positive: bool,
    ) -> Result<u32, JsError> {
        let target_id = self.resolve_shell(target)?;
        let tool_id = self.resolve_shell(tool)?;
        let side = if keep_positive {
            remus_operations::boolean::SheetSide::Positive
        } else {
            remus_operations::boolean::SheetSide::Negative
        };
        let result = remus_operations::boolean::trim_sheet_by_sheet(
            self.topo_mut(),
            target_id,
            tool_id,
            side,
        )?;
        Ok(shell_id_to_u32(result))
    }

    /// Mutually trim two transversal planar sheets by their oriented sides.
    ///
    /// Returns `[trimmedA, trimmedB]` in input order.
    #[wasm_bindgen(js_name = "mutualTrimSheets")]
    pub fn mutual_trim_sheets_body(
        &mut self,
        sheet_a: u32,
        sheet_b: u32,
        keep_a_positive: bool,
        keep_b_positive: bool,
    ) -> Result<Vec<u32>, JsError> {
        let sheet_a_id = self.resolve_shell(sheet_a)?;
        let sheet_b_id = self.resolve_shell(sheet_b)?;
        let side_a = if keep_a_positive {
            remus_operations::boolean::SheetSide::Positive
        } else {
            remus_operations::boolean::SheetSide::Negative
        };
        let side_b = if keep_b_positive {
            remus_operations::boolean::SheetSide::Positive
        } else {
            remus_operations::boolean::SheetSide::Negative
        };
        let result = remus_operations::boolean::mutual_trim_sheets(
            self.topo_mut(),
            sheet_a_id,
            sheet_b_id,
            side_a,
            side_b,
        )?;
        Ok(vec![
            shell_id_to_u32(result.sheet_a),
            shell_id_to_u32(result.sheet_b),
        ])
    }

    // ── Draft ─────────────────────────────────────────────────────

    /// Apply draft angle to faces of a solid.
    ///
    /// `face_handles` is an array of face handles to draft.
    /// `angle_degrees` is in degrees, matching the batch `draft` op.
    /// Returns a solid handle.
    ///
    /// # Errors
    ///
    /// Returns an error if angle is zero or faces are invalid.
    #[wasm_bindgen(js_name = "draft")]
    #[allow(clippy::too_many_arguments, clippy::needless_pass_by_value)]
    pub fn draft_solid(
        &mut self,
        solid: u32,
        face_handles: Vec<u32>,
        pull_x: f64,
        pull_y: f64,
        pull_z: f64,
        neutral_x: f64,
        neutral_y: f64,
        neutral_z: f64,
        angle_degrees: f64,
    ) -> Result<u32, JsError> {
        for (name, value) in [
            ("pull_x", pull_x),
            ("pull_y", pull_y),
            ("pull_z", pull_z),
            ("neutral_x", neutral_x),
            ("neutral_y", neutral_y),
            ("neutral_z", neutral_z),
        ] {
            validate_finite(value, name)?;
        }
        let angle_radians = parse_draft_angle_radians(angle_degrees)?;
        for (value, name) in [
            (pull_x, "pull_x"),
            (pull_y, "pull_y"),
            (pull_z, "pull_z"),
            (neutral_x, "neutral_x"),
            (neutral_y, "neutral_y"),
            (neutral_z, "neutral_z"),
        ] {
            validate_finite(value, name)?;
        }
        let solid_id = self.resolve_solid(solid)?;
        let face_ids: Vec<remus_topology::face::FaceId> = self.resolve_faces(&face_handles)?;
        let result = remus_operations::draft::draft(
            self.topo_mut(),
            solid_id,
            &face_ids,
            Vec3::new(pull_x, pull_y, pull_z),
            Point3::new(neutral_x, neutral_y, neutral_z),
            angle_radians,
        )?;
        Ok(solid_id_to_u32(result))
    }

    // ── Pipe ──────────────────────────────────────────────────────

    /// Pipe sweep: sweep a profile along a NURBS path (no guide).
    ///
    /// Returns a solid handle.
    ///
    /// # Errors
    ///
    /// Returns an error if the face or path is invalid.
    #[wasm_bindgen(js_name = "pipe")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn pipe_solid(
        &mut self,
        face: u32,
        path_degree: u32,
        path_knots: Vec<f64>,
        path_control_points: Vec<f64>,
        path_weights: Vec<f64>,
    ) -> Result<u32, JsError> {
        if !path_control_points.len().is_multiple_of(3) {
            return Err(WasmError::InvalidInput {
                reason: format!(
                    "path_control_points length must be a multiple of 3, got {}",
                    path_control_points.len()
                ),
            }
            .into());
        }

        let face_id = self.resolve_face(face)?;
        let control_points: Vec<Point3> = path_control_points
            .chunks_exact(3)
            .map(|c| Point3::new(c[0], c[1], c[2]))
            .collect();

        let path_curve = NurbsCurve::new(
            path_degree as usize,
            path_knots,
            control_points,
            path_weights,
        )?;

        let solid_id = self.with_topology_transaction(|topo| {
            remus_operations::pipe::pipe(topo, face_id, &path_curve, None)
        })?;
        Ok(solid_id_to_u32(solid_id))
    }

    // ── Exact Sweep ───────────────────────────────────────────────

    /// Sweep a planar face exactly along a chain of line and circular-arc
    /// edges, tangent-continuous except at corners between two straight runs,
    /// which are mitred.
    ///
    /// The profile stays where it is and is carried by the path's rigid
    /// motions (a line translates it, an arc turns it about the arc's axis),
    /// starting from the chain end nearer the profile's plane. Every face is
    /// an exact plane, cylinder, cone, torus or rational NURBS surface;
    /// nothing is sampled. A closed chain builds a capless ring.
    ///
    /// Returns a solid handle (`u32`).
    ///
    /// # Errors
    ///
    /// Returns an error for an empty or broken chain, a path edge that is not
    /// a line or circular arc, a corner next to an arc, a corner within about
    /// 0.1° of turning straight back, a non-planar profile, a profile the
    /// motion does not cross transversally (it touches an arc's axis or lies
    /// along the path), a run too short for its mitres, or a swept body that
    /// could meet itself. The session is left unchanged.
    #[wasm_bindgen(js_name = "sweepExact")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn sweep_exact(&mut self, face: u32, edge_handles: Vec<u32>) -> Result<u32, JsError> {
        Ok(self.sweep_exact_impl(face, &edge_handles)?)
    }

    pub(crate) fn sweep_exact_impl(
        &mut self,
        face: u32,
        edge_handles: &[u32],
    ) -> Result<u32, WasmError> {
        let face_id = self.resolve_face(face)?;
        let edges = self.resolve_edges(edge_handles)?;
        let solid_id =
            remus_operations::exact_sweep::sweep_exact(self.topo_mut(), face_id, &edges)?;
        Ok(solid_id_to_u32(solid_id))
    }

    /// `sweepExact` with options, as a JSON object; every key is optional
    /// and an unknown key is refused (an older kernel never ignores an
    /// option it cannot build):
    ///
    /// - `twist`: total turn of the profile about the path, in radians,
    ///   right-handed about the direction of travel (default `0`);
    /// - `endScale`: scale of the profile at the far end, about the point
    ///   where the path crosses it (default `1`);
    /// - `orientation`: `"normal"` (default) turns the profile with the path,
    ///   `"parallel"` translates it along the path unturned, exactly along
    ///   any path curve and through corners;
    /// - `corner`: `"mitre"` (default) or `"round"` with `cornerRadius`, the
    ///   radius of the arc tangent to both runs that replaces each corner;
    /// - `position`: where on the path the profile stands, `"auto"`,
    ///   `"intersection"`, `"closestPoint"` or `"closestEndpoint"`; from a
    ///   point inside the path the sweep runs both ways. Absent starts from
    ///   the path end nearer the profile's plane.
    ///
    /// Both are linear in the distance travelled, and need a straight path
    /// with the profile square to it. With neither set this is `sweepExact`.
    ///
    /// Returns a solid handle (`u32`).
    ///
    /// # Errors
    ///
    /// As `sweepExact`; a malformed options object; a non-finite twist or a
    /// non-positive end scale; a twist or scale along a path that bends or
    /// closes, or with a profile not square to the path; a profile curve the
    /// construction cannot carry. The session is left unchanged.
    #[wasm_bindgen(js_name = "sweepExactWithOptions")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn sweep_exact_with_options(
        &mut self,
        face: u32,
        edge_handles: Vec<u32>,
        options: &str,
    ) -> Result<u32, JsError> {
        let options: serde_json::Value = serde_json::from_str(options)
            .map_err(|error| JsError::new(&format!("sweepExactWithOptions: options: {error}")))?;
        let options = parse_exact_sweep_options(&options).map_err(|error| JsError::new(&error))?;
        Ok(self.sweep_exact_with_options_impl(face, &edge_handles, &options)?)
    }

    pub(crate) fn sweep_exact_with_options_impl(
        &mut self,
        face: u32,
        edge_handles: &[u32],
        options: &remus_operations::exact_sweep::ExactSweepOptions,
    ) -> Result<u32, WasmError> {
        let face_id = self.resolve_face(face)?;
        let edges = self.resolve_edges(edge_handles)?;
        let solid_id = remus_operations::exact_sweep::sweep_exact_with_options(
            self.topo_mut(),
            face_id,
            &edges,
            options,
        )?;
        Ok(solid_id_to_u32(solid_id))
    }

    // ── Cylinder Wrap ─────────────────────────────────────────────

    /// Wrap a planar face onto a cylinder, preserving arc length, as the
    /// solid between `inner` and `outer` radii.
    ///
    /// The face lies in a plane parallel to the axis through
    /// `(origin_*)` along `(axis_*)`; arc length runs along
    /// `axis × normal` (the face's own direction across the axis), from
    /// `origin`'s foot, and lands round the axis from the angle of
    /// `(ref_*)`, measured at `radius`.
    /// Inner and outer faces are exact cylinders, walls along or across the
    /// axis exact planes; other walls are exact ruled surfaces between
    /// certified fits of the wrapped edges.
    ///
    /// Returns a solid handle (`u32`).
    ///
    /// # Errors
    ///
    /// Returns an error for a degenerate frame or radius range, a face not
    /// parallel to the axis, a profile spanning a full turn, or a profile
    /// curve that is not a line, circle, ellipse or non-rational spline. The
    /// session is left unchanged.
    #[wasm_bindgen(js_name = "wrapProfileOnCylinder")]
    #[allow(clippy::too_many_arguments)]
    pub fn wrap_profile_on_cylinder(
        &mut self,
        face: u32,
        origin_x: f64,
        origin_y: f64,
        origin_z: f64,
        axis_x: f64,
        axis_y: f64,
        axis_z: f64,
        ref_x: f64,
        ref_y: f64,
        ref_z: f64,
        radius: f64,
        inner: f64,
        outer: f64,
    ) -> Result<u32, JsError> {
        Ok(self.wrap_profile_on_cylinder_impl(
            face,
            [origin_x, origin_y, origin_z],
            [axis_x, axis_y, axis_z],
            [ref_x, ref_y, ref_z],
            [radius, inner, outer],
        )?)
    }

    pub(crate) fn wrap_profile_on_cylinder_impl(
        &mut self,
        face: u32,
        origin: [f64; 3],
        axis: [f64; 3],
        reference: [f64; 3],
        [radius, inner, outer]: [f64; 3],
    ) -> Result<u32, WasmError> {
        for (name, value) in [
            ("origin", origin),
            ("axis", axis),
            ("reference", reference),
            ("radii", [radius, inner, outer]),
        ] {
            for v in value {
                validate_finite(v, name)?;
            }
        }
        let face_id = self.resolve_face(face)?;
        let cylinder = remus_operations::wrap::WrapCylinder {
            origin: Point3::new(origin[0], origin[1], origin[2]),
            axis: Vec3::new(axis[0], axis[1], axis[2]),
            reference: Vec3::new(reference[0], reference[1], reference[2]),
            radius,
        };
        let solid_id = remus_operations::wrap::wrap_profile_solid(
            self.topo_mut(),
            face_id,
            &cylinder,
            inner,
            outer,
        )?;
        Ok(solid_id_to_u32(solid_id))
    }

    // ── Cone Wrap ─────────────────────────────────────────────────

    /// Wrap a planar face onto a cone, preserving arc length, as the solid
    /// between normal offsets `inner` and `outer` from the cone (negative is
    /// inside it).
    ///
    /// The cone has its apex at `(apex_*)`, axis `(axis_*)` into the cone
    /// and remus half-angle `half_angle` (from the radial plane to a
    /// generator). The face lies in a plane parallel to the axis and is read
    /// in the cone's development: arc length runs along `axis × normal`,
    /// length along the generator along the axis, from `(origin_*)` on the
    /// axis, whose circle is the profile's zero; angle zero is at
    /// `(ref_*)`. Inner and outer faces are exact cones; walls are exact
    /// ruled surfaces between certified fits of the wrapped edges.
    ///
    /// Returns a solid handle (`u32`).
    ///
    /// # Errors
    ///
    /// Returns an error for a degenerate cone or offset range, an origin
    /// not beyond the apex, a face not parallel to the axis, a profile that
    /// reaches the apex or spans a full turn, an offset past an apex, or a
    /// profile curve that is not a line, circle, ellipse or non-rational
    /// spline. The session is left unchanged.
    #[wasm_bindgen(js_name = "wrapProfileOnCone")]
    #[allow(clippy::too_many_arguments)]
    pub fn wrap_profile_on_cone(
        &mut self,
        face: u32,
        apex_x: f64,
        apex_y: f64,
        apex_z: f64,
        axis_x: f64,
        axis_y: f64,
        axis_z: f64,
        ref_x: f64,
        ref_y: f64,
        ref_z: f64,
        origin_x: f64,
        origin_y: f64,
        origin_z: f64,
        half_angle: f64,
        inner: f64,
        outer: f64,
    ) -> Result<u32, JsError> {
        Ok(self.wrap_profile_on_cone_impl(
            face,
            [apex_x, apex_y, apex_z],
            [axis_x, axis_y, axis_z],
            [ref_x, ref_y, ref_z],
            [origin_x, origin_y, origin_z],
            [half_angle, inner, outer],
        )?)
    }

    pub(crate) fn wrap_profile_on_cone_impl(
        &mut self,
        face: u32,
        apex: [f64; 3],
        axis: [f64; 3],
        reference: [f64; 3],
        origin: [f64; 3],
        [half_angle, inner, outer]: [f64; 3],
    ) -> Result<u32, WasmError> {
        for (name, value) in [
            ("apex", apex),
            ("axis", axis),
            ("reference", reference),
            ("origin", origin),
            ("angle and offsets", [half_angle, inner, outer]),
        ] {
            for v in value {
                validate_finite(v, name)?;
            }
        }
        let face_id = self.resolve_face(face)?;
        let cone = remus_operations::wrap::WrapCone {
            apex: Point3::new(apex[0], apex[1], apex[2]),
            axis: Vec3::new(axis[0], axis[1], axis[2]),
            reference: Vec3::new(reference[0], reference[1], reference[2]),
            half_angle,
            origin: Point3::new(origin[0], origin[1], origin[2]),
        };
        let solid_id = remus_operations::wrap::wrap_profile_on_cone(
            self.topo_mut(),
            face_id,
            &cone,
            inner,
            outer,
        )?;
        Ok(solid_id_to_u32(solid_id))
    }

    // ── Sweep Along Edges ─────────────────────────────────────────

    /// Sweep a face along a path defined by a chain of edges.
    ///
    /// Collects points from the edges, fits an interpolating NURBS curve,
    /// then sweeps the profile along that curve.
    ///
    /// Returns a solid handle (`u32`).
    ///
    /// # Errors
    ///
    /// Returns an error if fewer than 2 edges or the fit fails.
    #[wasm_bindgen(js_name = "sweepAlongEdges")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn sweep_along_edges(&mut self, face: u32, edge_handles: Vec<u32>) -> Result<u32, JsError> {
        if edge_handles.is_empty() {
            return Err(WasmError::InvalidInput {
                reason: "sweepAlongEdges requires at least one edge".into(),
            }
            .into());
        }

        // Collect ordered points from the edge chain.
        let mut points = Vec::new();
        for &eh in &edge_handles {
            let eid = self.resolve_edge(eh)?;
            let edge_data = self.topo.edge(eid)?;
            let start = self.topo.vertex(edge_data.start())?.point();

            // Only push start if it's not a duplicate of the last point.
            if points
                .last()
                .is_none_or(|p: &Point3| (*p - start).length() > TOL)
            {
                points.push(start);
            }

            // For non-line edges, sample interior points for better fidelity.
            match edge_data.curve() {
                EdgeCurve::NurbsCurve(curve) => {
                    let (u0, u1) = curve.domain();
                    let n_samples = 4;
                    for i in 1..n_samples {
                        #[allow(clippy::cast_precision_loss)]
                        let frac = i as f64 / n_samples as f64;
                        let u = u0 + frac * (u1 - u0);
                        points.push(curve.evaluate(u));
                    }
                }
                EdgeCurve::Circle(circle) => {
                    let t_start = circle.project(start);
                    let end_pt = self.topo.vertex(edge_data.end())?.point();
                    let mut t_end = circle.project(end_pt);
                    // Ensure forward traversal (handle wrap-around)
                    if t_end <= t_start {
                        t_end += std::f64::consts::TAU;
                    }
                    let n_samples = 8;
                    for i in 1..n_samples {
                        #[allow(clippy::cast_precision_loss)]
                        let t = t_start + (t_end - t_start) * (i as f64) / (n_samples as f64);
                        points.push(circle.evaluate(t));
                    }
                }
                EdgeCurve::Ellipse(ellipse) => {
                    let t_start = ellipse.project(start);
                    let end_pt = self.topo.vertex(edge_data.end())?.point();
                    let mut t_end = ellipse.project(end_pt);
                    if t_end <= t_start {
                        t_end += std::f64::consts::TAU;
                    }
                    let n_samples = 8;
                    for i in 1..n_samples {
                        #[allow(clippy::cast_precision_loss)]
                        let t = t_start + (t_end - t_start) * (i as f64) / (n_samples as f64);
                        points.push(ellipse.evaluate(t));
                    }
                }
                // Unbounded branches: `project` inverts the parameterization
                // exactly, so the sampled span is the arc between the edge's
                // two vertices — no periodic wrap correction.
                EdgeCurve::Hyperbola(h) => {
                    let end_pt = self.topo.vertex(edge_data.end())?.point();
                    let (t_start, t_end) = (h.project(start), h.project(end_pt));
                    let n_samples = 8;
                    for i in 1..n_samples {
                        #[allow(clippy::cast_precision_loss)]
                        let t = t_start + (t_end - t_start) * (i as f64) / (n_samples as f64);
                        points.push(h.evaluate(t));
                    }
                }
                EdgeCurve::Parabola(pb) => {
                    let end_pt = self.topo.vertex(edge_data.end())?.point();
                    let (t_start, t_end) = (pb.project(start), pb.project(end_pt));
                    let n_samples = 8;
                    for i in 1..n_samples {
                        #[allow(clippy::cast_precision_loss)]
                        let t = t_start + (t_end - t_start) * (i as f64) / (n_samples as f64);
                        points.push(pb.evaluate(t));
                    }
                }
                EdgeCurve::Line => {}
            }

            let end = self.topo.vertex(edge_data.end())?.point();
            points.push(end);
        }

        if points.len() < 2 {
            return Err(WasmError::InvalidInput {
                reason: "sweepAlongEdges: need at least 2 distinct points".into(),
            }
            .into());
        }

        // Densify long, sparsely-sampled spans (e.g. long straight spine edges
        // sampled only at endpoints) so the global interpolating fit below does
        // not overshoot at adjacent high-curvature corners (e.g. non-square
        // rounded-rect spines).
        let points = remus_operations::sweep::densify_path_points(&points);

        // Fit an interpolating NURBS curve through the points.
        let degree = std::cmp::min(3, points.len() - 1);
        let path_curve = remus_math::nurbs::fitting::interpolate(&points, degree)?;

        let face_id = self.resolve_face(face)?;
        let solid_id = self.with_sweep_rollback(|kernel| {
            kernel.with_topology_transaction(|topo| sweep(topo, face_id, &path_curve))
        })?;
        Ok(solid_id_to_u32(solid_id))
    }

    // ── Offset Solid ──────────────────────────────────────────────

    /// Offset (shell) a solid by a distance.
    ///
    /// Returns a new solid handle.
    ///
    /// # Errors
    ///
    /// Returns an error if the distance is zero or the solid is invalid.
    #[wasm_bindgen(js_name = "offsetSolid")]
    pub fn offset_solid(&mut self, solid: u32, distance: f64) -> Result<u32, JsError> {
        Ok(self.offset_solid_impl(solid, distance)?)
    }

    /// Offset all faces of a solid outward or inward (V2 pipeline).
    ///
    /// Uses the new `remus-offset` engine with intersection-based joints.
    ///
    /// # Errors
    ///
    /// Returns an error if the distance is not finite or the solid is invalid.
    #[wasm_bindgen(js_name = "offsetSolidV2")]
    pub fn offset_solid_v2(&mut self, solid: u32, distance: f64) -> Result<u32, JsError> {
        Ok(self.offset_solid_impl(solid, distance)?)
    }

    /// Thicken a face into a solid by offsetting it by the given distance.
    ///
    /// Grows the face along its own outward normal (the surface normal,
    /// negated on a reversed face) by `thickness`: positive values grow
    /// outward, negative inward. A planar face extrudes; a cylinder, cone,
    /// sphere or torus face becomes the shell between it and its exact
    /// offset.
    ///
    /// # Errors
    ///
    /// Returns an error if the face handle is invalid, thickness is zero or
    /// not finite, or the face has no exact offset (a curved NURBS face, a
    /// boundary edge other than a ruling or a circle whose offset is a
    /// circle, or an offset that collapses the surface).
    #[wasm_bindgen(js_name = "thicken")]
    pub fn thicken_face(&mut self, face: u32, thickness: f64) -> Result<u32, JsError> {
        validate_finite(thickness, "thickness")?;
        let face_id = self.resolve_face(face)?;
        let result = self.with_topology_transaction(|topo| {
            remus_operations::thicken::thicken(topo, face_id, thickness)
        })?;
        Ok(solid_id_to_u32(result))
    }

    // ── Variable Fillet ───────────────────────────────────────────

    /// Apply variable-radius fillets to edges.
    ///
    /// `json` is a JSON string: `[{"edge": u32, "law": "constant"|"linear"|"scurve", "start": f64, "end": f64, "startSetback": f64, "endSetback": f64, "stations": [{"at": f64, "radius": f64}]}]`
    ///
    /// `stations` are optional interior control radii at normalized positions
    /// strictly inside `(0, 1)` along the edge's own direction, increasing;
    /// the law (linear or scurve) then runs between every pair of
    /// neighbouring stations. Variable radii are built exactly only on a
    /// straight edge between two planar faces; any other selected edge is
    /// refused with `unsupported-variable-support`, and two or more selected
    /// edges meeting at a corner without qualified setbacks with
    /// `unsupported-vertex-blend`. `"ballCorners": true` on any spec closes
    /// every corner of three or more selected edges with the exact ball
    /// tangent to their supports, setting each stripe back to it; give no
    /// `startSetback`/`endSetback` with it.
    ///
    /// Also accepts brepjs-style fields: `startRadius`/`endRadius` as aliases for `start`/`end`.
    /// When `law` is omitted and `startRadius` != `endRadius`, the law auto-detects as `"linear"`.
    /// Missing or `null` numeric fields retain their defaults. Every other supplied
    /// numeric field must be a number, including aliases shadowed by `start`/`end`.
    /// A supplied `law` must be `"constant"`, `"linear"`, or `"scurve"`.
    ///
    /// Returns a new solid handle.
    ///
    /// The call is transactional and validated: every named edge must carry a
    /// blend, the result must validate against the input, and any failure
    /// leaves the topology untouched — the error message carries the stable
    /// machine-readable prefix from `blend_failure_code` (e.g.
    /// `edges-not-blended: …`).
    #[wasm_bindgen(js_name = "filletVariable")]
    pub fn fillet_variable(&mut self, solid: u32, json: &str) -> Result<u32, JsError> {
        let solid_id = self.resolve_solid(solid)?;
        let specs: Vec<serde_json::Value> =
            serde_json::from_str(json).map_err(|e| WasmError::InvalidInput {
                reason: format!("invalid JSON: {e}"),
            })?;
        let edge_specs = parse_variable_fillet_specs(self, &specs)?;
        let corners = variable_fillet_corners(&specs)?;
        let result = remus_operations::fillet::fillet_variable_with_corners(
            self.topo_mut(),
            solid_id,
            &edge_specs,
            corners,
        )
        .map_err(|e| fillet_failure_js_error(&e))?;
        Ok(solid_id_to_u32(result))
    }

    /// Sweep a face along a NURBS path with advanced options.
    ///
    /// `contact_mode`: "rmf" (default), "fixed", or "constantNormal:x,y,z"
    /// `scale_values`: flat `[t0,s0,t1,s1,...]` pairs for piecewise-linear scale law.
    /// The law is evaluated at normalized path progress in `[0,1]`, independently
    /// of the NURBS path's native parameter domain.
    /// Parameters must be finite and strictly increasing, their adjacent spans
    /// finite, and scales finite and positive. Empty pairs select unit scale.
    /// Qualified linear tapers use XY straight-edge profiles, including holes,
    /// +Z straight paths and fixed contact. Intermediate law breakpoints must
    /// coincide with section rings. General initial roll/profile placement
    /// remains unqualified.
    /// `corner_mode`: "smooth" (default), "miter", or "round:&lt;radius&gt;"
    ///   (e.g. `"round:2.5"` — rounding a corner needs a radius).
    /// Returns a solid handle.
    #[wasm_bindgen(js_name = "sweepWithOptions")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn sweep_with_options(
        &mut self,
        profile: u32,
        path_edge: u32,
        contact_mode: &str,
        scale_values: Vec<f64>,
        segments: u32,
        corner_mode: &str,
    ) -> Result<u32, JsError> {
        let face_id = self.resolve_face(profile)?;
        let path_curve = self.extract_nurbs_curve(path_edge)?;
        let options = parse_sweep_options(contact_mode, scale_values, segments, corner_mode)
            .map_err(|error| JsError::new(&error))?;

        let result = self.with_sweep_rollback(|kernel| {
            kernel.with_topology_transaction(|topo| {
                remus_operations::sweep::sweep_with_options(topo, face_id, &path_curve, &options)
            })
        })?;
        Ok(solid_id_to_u32(result))
    }

    /// Guided (two-rail) sweep: sweep `face` along a spine, orienting the
    /// profile so its up-vector tracks an auxiliary spine.
    ///
    /// The spine and auxiliary spine are each passed as raw NURBS data
    /// (`degree`, `knots`, flat `control_points`, `weights`). Their original
    /// native domains must match exactly; both curves are sampled at the same
    /// normalized progress across that domain. Returns a solid handle (`u32`).
    ///
    /// # Errors
    ///
    /// Returns an error for a non-finite or malformed curve, a non-planar
    /// profile, or a degenerate path.
    #[wasm_bindgen(js_name = "guidedSweep")]
    #[allow(clippy::needless_pass_by_value, clippy::too_many_arguments)]
    pub fn guided_sweep(
        &mut self,
        face: u32,
        spine_degree: u32,
        spine_knots: Vec<f64>,
        spine_control_points: Vec<f64>,
        spine_weights: Vec<f64>,
        aux_degree: u32,
        aux_knots: Vec<f64>,
        aux_control_points: Vec<f64>,
        aux_weights: Vec<f64>,
    ) -> Result<u32, JsError> {
        Ok(self.guided_sweep_impl(
            face,
            (
                spine_degree,
                spine_knots,
                &spine_control_points,
                spine_weights,
            ),
            (aux_degree, aux_knots, &aux_control_points, aux_weights),
        )?)
    }

    /// Convex Minkowski sum of two solids (`A ⊕ B`).
    ///
    /// Returns the convex hull of all pairwise vertex sums — exact for convex
    /// polytopes (boxes, or a tessellated-sphere rolling tool), a convex
    /// over-approximation otherwise. Returns a solid handle (`u32`).
    ///
    /// # Errors
    ///
    /// Returns an error if either handle is invalid, either solid is empty, or
    /// the summed points are degenerate so no hull can be built.
    #[wasm_bindgen(js_name = "minkowskiSum")]
    pub fn minkowski_sum(&mut self, solid_a: u32, solid_b: u32) -> Result<u32, JsError> {
        let a = self.resolve_solid(solid_a)?;
        let b = self.resolve_solid(solid_b)?;
        let result = remus_operations::primitives::make_minkowski_sum(self.topo_mut(), a, b)?;
        Ok(solid_id_to_u32(result))
    }

    /// Project a solid's edges onto a view plane with hidden-line removal.
    ///
    /// Viewed along `dir` (orthographic) through `origin`, with in-plane x-axis
    /// `x_axis`. Returns a JSON string `{"visible": [[x,y,…]], "hidden": [[…]]}`
    /// — flat 2D polylines in view coordinates. `hidden_lines = false` drops the
    /// hidden set. Visibility is sampled along the edges using solid and
    /// cylindrical-wall occlusion tests.
    ///
    /// # Errors
    ///
    /// Returns an error for an invalid handle, a non-positive `deflection`, or a
    /// degenerate `dir`/`x_axis`.
    #[wasm_bindgen(js_name = "projectEdges")]
    #[allow(clippy::too_many_arguments)]
    pub fn project_edges(
        &self,
        solid: u32,
        origin_x: f64,
        origin_y: f64,
        origin_z: f64,
        dir_x: f64,
        dir_y: f64,
        dir_z: f64,
        x_axis_x: f64,
        x_axis_y: f64,
        x_axis_z: f64,
        hidden_lines: bool,
        deflection: f64,
    ) -> Result<JsValue, JsError> {
        for (name, value) in [
            ("origin_x", origin_x),
            ("origin_y", origin_y),
            ("origin_z", origin_z),
            ("dir_x", dir_x),
            ("dir_y", dir_y),
            ("dir_z", dir_z),
            ("x_axis_x", x_axis_x),
            ("x_axis_y", x_axis_y),
            ("x_axis_z", x_axis_z),
        ] {
            validate_finite(value, name)?;
        }
        validate_positive(deflection, "deflection")?;
        let solid_id = self.resolve_solid(solid)?;
        let result = remus_operations::projection::project_edges(
            &self.topo,
            solid_id,
            Point3::new(origin_x, origin_y, origin_z),
            Vec3::new(dir_x, dir_y, dir_z),
            Vec3::new(x_axis_x, x_axis_y, x_axis_z),
            hidden_lines,
            deflection,
        )?;
        let flatten = |polys: &[Vec<remus_math::vec::Point2>]| -> Vec<Vec<f64>> {
            polys
                .iter()
                .map(|poly| poly.iter().flat_map(|p| [p.x(), p.y()]).collect())
                .collect()
        };
        let json = crate::json_out::json_object!({
            "visible": flatten(&result.visible),
            "hidden": flatten(&result.hidden),
        });
        Ok(JsValue::from_str(&json.to_string()))
    }

    /// Project the silhouettes of a solid's curved faces onto a view plane
    /// with hidden-line removal: the outline a drawing shows at the side of a
    /// cylinder, cone, sphere or torus, which no edge carries.
    ///
    /// The view arguments and `hidden_lines` match `projectEdges`, and the two
    /// results together make the outline drawing. Returns a JSON string
    /// `{"visible": [[x,y,…]], "hidden": [[…]], "unsupported": [{"face": id,
    /// "surface": tag}], "approximate": [id]}`: cylinder, cone, sphere and
    /// torus outlines are exact curves clipped to the face; NURBS outlines
    /// are traced on a grid of the face's parameters with every vertex on
    /// the silhouette, and every NURBS face but a certified flat one is
    /// listed in `approximate`, even where no contour was found.
    /// `unsupported` is empty today: every surface type is handled.
    ///
    /// # Errors
    ///
    /// Returns an error for an invalid handle, a non-finite argument, a
    /// non-positive `deflection`, a degenerate `dir`/`x_axis`, or sampling
    /// over the projection work limit.
    #[wasm_bindgen(js_name = "projectSilhouettes")]
    #[allow(clippy::too_many_arguments)]
    pub fn project_silhouettes(
        &self,
        solid: u32,
        origin_x: f64,
        origin_y: f64,
        origin_z: f64,
        dir_x: f64,
        dir_y: f64,
        dir_z: f64,
        x_axis_x: f64,
        x_axis_y: f64,
        x_axis_z: f64,
        hidden_lines: bool,
        deflection: f64,
    ) -> Result<JsValue, JsError> {
        for (name, value) in [
            ("origin_x", origin_x),
            ("origin_y", origin_y),
            ("origin_z", origin_z),
            ("dir_x", dir_x),
            ("dir_y", dir_y),
            ("dir_z", dir_z),
            ("x_axis_x", x_axis_x),
            ("x_axis_y", x_axis_y),
            ("x_axis_z", x_axis_z),
        ] {
            validate_finite(value, name)?;
        }
        validate_positive(deflection, "deflection")?;
        let solid_id = self.resolve_solid(solid)?;
        let result = remus_operations::projection::project_silhouettes(
            &self.topo,
            solid_id,
            Point3::new(origin_x, origin_y, origin_z),
            Vec3::new(dir_x, dir_y, dir_z),
            Vec3::new(x_axis_x, x_axis_y, x_axis_z),
            hidden_lines,
            deflection,
        )?;
        Ok(JsValue::from_str(&silhouettes_json(&result).to_string()))
    }

    // ── Point Classification ──────────────────────────────────────

    /// Classify a point relative to a solid using generalized winding numbers.
    ///
    /// Uses a mesh with deflection 0.1. Near curved walls the mesh can
    /// disagree with the solid. Use `classifyPoint` or `classifyPointRobust`
    /// for points close to the boundary.
    ///
    /// Returns "inside", "outside", or "boundary".
    #[wasm_bindgen(js_name = "classifyPointWinding")]
    pub fn classify_point_winding(
        &self,
        solid: u32,
        x: f64,
        y: f64,
        z: f64,
        tolerance: f64,
    ) -> Result<String, JsError> {
        for (name, value) in [("x", x), ("y", y), ("z", z), ("tolerance", tolerance)] {
            validate_finite(value, name)?;
        }
        let solid_id = self.resolve_solid(solid)?;
        let point = Point3::new(x, y, z);
        let result = remus_operations::classify::classify_point_winding(
            &self.topo, solid_id, point, 0.1, tolerance,
        )?;
        Ok(classify_to_string(result))
    }

    /// Classify a point using robust dual-method (winding + ray casting).
    ///
    /// Uses analytic ray casting within 0.2 of the mesh (twice its deflection)
    /// and whenever the mesh winding number is ambiguous. Within 2e-12 of
    /// the solid a ray can skip its first crossing. Use nearby trimmed
    /// analytic faces when their sides agree. Otherwise keep the winding
    /// decision. The boundary test uses the caller's tolerance.
    ///
    /// Returns "inside", "outside", or "boundary".
    #[wasm_bindgen(js_name = "classifyPointRobust")]
    pub fn classify_point_robust(
        &self,
        solid: u32,
        x: f64,
        y: f64,
        z: f64,
        tolerance: f64,
    ) -> Result<String, JsError> {
        for (name, value) in [("x", x), ("y", y), ("z", z), ("tolerance", tolerance)] {
            validate_finite(value, name)?;
        }
        let solid_id = self.resolve_solid(solid)?;
        let point = Point3::new(x, y, z);
        let result = remus_operations::classify::classify_point_robust(
            &self.topo, solid_id, point, 0.1, tolerance,
        )?;
        Ok(classify_to_string(result))
    }

    // ── Fill / Untrim / Offset Wire ───────────────────────────────

    /// Fill a 4-sided boundary with a Coons patch surface.
    ///
    /// `boundary_coords` is flat `[x,y,z, ...]` for all 4 curves concatenated.
    /// `curve_lengths` is `[n0, n1, n2, n3]` — number of points per curve.
    /// Returns a face handle.
    #[wasm_bindgen(js_name = "fillCoonsPatch")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn fill_coons_patch(
        &mut self,
        boundary_coords: Vec<f64>,
        curve_lengths: Vec<u32>,
    ) -> Result<u32, JsError> {
        if curve_lengths.len() != 4 {
            return Err(WasmError::InvalidInput {
                reason: format!(
                    "Coons patch requires exactly 4 boundary curves, got {}",
                    curve_lengths.len()
                ),
            }
            .into());
        }
        let points = parse_points(&boundary_coords)?;
        let mut curves: Vec<Vec<Point3>> = Vec::with_capacity(4);
        let mut offset = 0usize;
        for &len in &curve_lengths {
            let l = len as usize;
            if offset + l > points.len() {
                return Err(WasmError::InvalidInput {
                    reason: "curve_lengths exceed total coordinate count".into(),
                }
                .into());
            }
            curves.push(points[offset..offset + l].to_vec());
            offset += l;
        }
        let face_id = remus_operations::fill_face::fill_coons_patch(self.topo_mut(), &curves)?;
        Ok(face_id_to_u32(face_id))
    }

    /// Untrim a NURBS face by fitting a new surface to the trimmed region.
    ///
    /// Returns a new face handle.
    #[wasm_bindgen(js_name = "untrimFace")]
    pub fn untrim_face(
        &mut self,
        face: u32,
        samples_per_curve: u32,
        interior_samples: u32,
    ) -> Result<u32, JsError> {
        let samples_per_curve = validate_work_count(samples_per_curve, "samples_per_curve")?;
        validate_work_count(interior_samples, "interior_samples")?;
        let _ = validate_work_product(interior_samples, interior_samples, "interior sample grid")?;
        let interior_samples = interior_samples as usize;
        let face_id = self.resolve_face(face)?;
        let face_data = self.topo.face(face_id)?;
        let surface = match face_data.surface() {
            FaceSurface::Nurbs(s) => s.clone(),
            _ => {
                return Err(WasmError::InvalidInput {
                    reason: "untrim only works on NURBS faces".into(),
                }
                .into());
            }
        };
        // Build trim curves from wire edges projected to UV space
        let wire_id = face_data.outer_wire();
        let wire = self.topo.wire(wire_id)?;
        let mut trim_curves = Vec::new();
        for oe in wire.edges() {
            let edge = self.topo.edge(oe.edge())?;
            let v_start = self.topo.vertex(edge.start())?;
            let v_end = self.topo.vertex(edge.end())?;
            // Project endpoints to UV
            let proj_start = point_to_nurbs_surface(v_start.point(), &surface);
            let uv_start = remus_math::vec::Point2::new(proj_start.u, proj_start.v);
            let proj_end = point_to_nurbs_surface(v_end.point(), &surface);
            let uv_end = remus_math::vec::Point2::new(proj_end.u, proj_end.v);
            trim_curves.push(remus_operations::untrim::TrimCurve {
                curve: vec![uv_start, uv_end],
            });
        }
        let new_surface = remus_operations::untrim::untrim_face(
            &surface,
            &trim_curves,
            samples_per_curve,
            interior_samples,
        )?;
        Ok(face_id_to_u32(self.nurbs_surface_to_face(new_surface)?))
    }

    /// Offset a wire on a planar face.
    ///
    /// Returns a new wire handle.
    #[wasm_bindgen(js_name = "offsetWire")]
    pub fn offset_wire(&mut self, face: u32, distance: f64) -> Result<u32, JsError> {
        validate_finite(distance, "distance")?;
        let face_id = self.resolve_face(face)?;
        let wire_id =
            remus_operations::offset_wire::offset_wire(self.topo_mut(), face_id, distance)?;
        Ok(wire_id_to_u32(wire_id))
    }

    /// Offset a wire on a planar face with a specific join type.
    ///
    /// `join_type` must be one of `"intersection"`, `"arc"`, or `"chamfer"`.
    /// Returns a new wire handle.
    ///
    /// # Errors
    ///
    /// Returns an error if the face handle is invalid, the join type string
    /// is unrecognized, or the offset operation fails.
    #[wasm_bindgen(js_name = "offsetWireWithJoinType")]
    pub fn offset_wire_with_join_type(
        &mut self,
        face: u32,
        distance: f64,
        join_type: &str,
    ) -> Result<u32, JsError> {
        validate_finite(distance, "distance")?;
        let face_id = self.resolve_face(face)?;
        let jt = parse_join_type_str(join_type)?;
        let wire_id = remus_operations::offset_wire::offset_wire_with_join(
            self.topo_mut(),
            face_id,
            distance,
            jt,
        )?;
        Ok(wire_id_to_u32(wire_id))
    }

    /// Offset a planar wire directly by a distance with a specific join type.
    ///
    /// Builds a planar face from the wire internally, then offsets it with
    /// the requested corner join. This is the wire-based counterpart to
    /// [`offset_wire_with_join_type`](Self::offset_wire_with_join_type),
    /// which requires a face handle. Consumers that only hold a wire (such
    /// as 2D sketch offsets) can route a join type through this entry point
    /// without first constructing a face.
    ///
    /// `join_type` must be one of `"intersection"`, `"arc"`, or `"chamfer"`.
    /// Returns a new wire handle.
    ///
    /// # Errors
    ///
    /// Returns an error if the wire handle is invalid, the wire is not
    /// planar, the join type string is unrecognized, or the offset
    /// operation fails.
    #[wasm_bindgen(js_name = "offsetWire2DWithJoin")]
    pub fn offset_wire_2d_with_join(
        &mut self,
        wire: u32,
        distance: f64,
        join_type: &str,
    ) -> Result<u32, JsError> {
        validate_finite(distance, "distance")?;
        let wire_id = self.resolve_wire(wire)?;
        let jt = parse_join_type_str(join_type)?;
        let face_id =
            remus_topology::builder::make_planar_face_from_wire(self.topo_mut(), wire_id)?;
        let result = remus_operations::offset_wire::offset_wire_with_join(
            self.topo_mut(),
            face_id,
            distance,
            jt,
        )?;
        Ok(wire_id_to_u32(result))
    }

    // ── Orientation ───────────────────────────────────────────────

    /// Get the orientation of a shape.
    ///
    /// Returns `"forward"` for all faces (remus faces don't have an
    /// independent orientation flag; the normal direction is canonical).
    #[allow(clippy::unused_self)]
    #[must_use]
    #[wasm_bindgen(js_name = "getShapeOrientation")]
    pub fn get_shape_orientation(&self, _id: u32) -> String {
        // In remus, face normals are always canonical (outward-pointing).
        // There is no separate orientation flag.
        "forward".to_string()
    }

    /// Reverse the orientation of a face or edge.
    ///
    /// For faces: creates a new face with negated plane normal.
    /// For edges: creates a new edge with swapped start/end vertices.
    /// Returns the handle of the new reversed shape.
    ///
    /// # Errors
    ///
    /// Returns an error if the handle is neither a valid face nor edge.
    #[wasm_bindgen(js_name = "reverseShape")]
    pub fn reverse_shape(&mut self, id: u32) -> Result<u32, JsError> {
        // Try as face
        if let Ok(face_id) = self.resolve_face(id) {
            let face = self.topo.face(face_id)?;
            let outer_wire = face.outer_wire();
            let inner_wires: Vec<_> = face.inner_wires().to_vec();
            let new_surface = match face.surface() {
                FaceSurface::Plane { normal, d } => FaceSurface::Plane {
                    normal: -*normal,
                    d: -*d,
                },
                other => other.clone(),
            };
            let new_face = Face::new(outer_wire, inner_wires, new_surface);
            let new_fid = self.topo_mut().add_face(new_face);
            return Ok(face_id_to_u32(new_fid));
        }
        // Try as edge
        if let Ok(edge_id) = self.resolve_edge(id) {
            let edge = self.topo.edge(edge_id)?;
            let start = edge.end();
            let end = edge.start();
            let curve = edge.curve().clone();
            let tolerance = edge.tolerance();
            let trim = if matches!(curve, EdgeCurve::Line) {
                None
            } else {
                let (t0, t1) = edge
                    .strict_domain()
                    .map_err(|error| WasmError::InvalidInput {
                        reason: format!("cannot reverse edge without authoritative trim: {error}"),
                    })?;
                let start_point = self.topo.vertex(start)?.point();
                let end_point = self.topo.vertex(end)?.point();
                let vertex_tolerance = self
                    .topo
                    .vertex(start)?
                    .tolerance()
                    .max(self.topo.vertex(end)?.tolerance());
                Self::certify_curve_trim(
                    &curve,
                    (t1, t0),
                    start_point,
                    end_point,
                    start == end,
                    tolerance.unwrap_or(vertex_tolerance),
                )?;
                Some((t1, t0))
            };
            let mut new_edge = Edge::with_tolerance(start, end, curve, tolerance);
            new_edge.set_trim(trim);
            let new_eid = self.topo_mut().add_edge(new_edge);
            return Ok(edge_id_to_u32(new_eid));
        }
        Err(WasmError::InvalidInput {
            reason: "reverseShape requires a face or edge handle".into(),
        }
        .into())
    }

    // ── Blend V2 (walking engine) ────────────────────────────────

    /// Fillet edges using the v2 walking-based blend engine.
    ///
    /// Returns a new solid handle. The engine runs transactionally and the
    /// result is validated before commit; failures carry the stable
    /// machine-readable code prefix from `blend_failure_code`. The current
    /// overflow policy stops at a support-face cliff with
    /// `cliff-encountered`; rollover onto the next face is not yet supported.
    ///
    /// # Errors
    ///
    /// Returns an error if the solid or edge handles are invalid, or the
    /// blend computation fails.
    #[wasm_bindgen(js_name = "filletV2")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn fillet_v2(
        &mut self,
        solid: u32,
        edge_handles: Vec<u32>,
        radius: f64,
    ) -> Result<u32, JsError> {
        validate_positive(radius, "radius")?;
        // The bound on a selection is the solid's own edge count, enforced once
        // in `blend_ops::fillet_v2` rather than duplicated as a constant here:
        // "fillet every edge" of a real part is ordinary work.
        let solid_id = self.resolve_solid(solid)?;
        let edge_ids: Vec<_> = self.resolve_edges(&edge_handles)?;
        let result =
            remus_operations::blend_ops::fillet_v2(self.topo_mut(), solid_id, &edge_ids, radius)
                .map_err(|e| fillet_failure_js_error(&e))?;
        Ok(solid_id_to_u32(result.solid))
    }

    /// Build an exact standalone blend sheet between two disjoint planar faces.
    #[wasm_bindgen(js_name = "faceFaceBlend")]
    pub fn face_face_blend(
        &mut self,
        first_face: u32,
        second_face: u32,
        radius: f64,
    ) -> Result<u32, JsError> {
        validate_positive(radius, "radius")?;
        let first = self.resolve_face(first_face)?;
        let second = self.resolve_face(second_face)?;
        let result = remus_operations::face_face_blend::face_face_blend(
            self.topo_mut(),
            &[first],
            &[second],
            radius,
            None,
        )
        .map_err(|error| fillet_failure_js_error(&error))?;
        Ok(shell_id_to_u32(result.sheet))
    }

    /// Build a face-face blend sheet and verify one prescribed contact line.
    #[wasm_bindgen(js_name = "faceFaceBlendWithHoldLine")]
    pub fn face_face_blend_with_hold_line(
        &mut self,
        first_face: u32,
        second_face: u32,
        radius: f64,
        hold_face: u32,
        start_x: f64,
        start_y: f64,
        start_z: f64,
        end_x: f64,
        end_y: f64,
        end_z: f64,
    ) -> Result<u32, JsError> {
        validate_positive(radius, "radius")?;
        for (value, name) in [
            (start_x, "startX"),
            (start_y, "startY"),
            (start_z, "startZ"),
            (end_x, "endX"),
            (end_y, "endY"),
            (end_z, "endZ"),
        ] {
            validate_finite(value, name)?;
        }
        let first = self.resolve_face(first_face)?;
        let second = self.resolve_face(second_face)?;
        let hold = remus_operations::face_face_blend::FaceFaceHoldLine {
            support: self.resolve_face(hold_face)?,
            start: Point3::new(start_x, start_y, start_z),
            end: Point3::new(end_x, end_y, end_z),
        };
        let result = remus_operations::face_face_blend::face_face_blend(
            self.topo_mut(),
            &[first],
            &[second],
            radius,
            Some(hold),
        )
        .map_err(|error| fillet_failure_js_error(&error))?;
        Ok(shell_id_to_u32(result.sheet))
    }

    /// Chamfer edges with two distances using the v2 blend engine.
    ///
    /// Returns a new solid handle.
    ///
    /// # Errors
    ///
    /// Returns an error if the solid or edge handles are invalid, or the
    /// blend computation fails.
    #[wasm_bindgen(js_name = "chamferV2")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn chamfer_v2(
        &mut self,
        solid: u32,
        edge_handles: Vec<u32>,
        d1: f64,
        d2: f64,
    ) -> Result<u32, JsError> {
        validate_positive(d1, "d1")?;
        validate_positive(d2, "d2")?;
        let solid_id = self.resolve_solid(solid)?;
        let edge_ids: Vec<_> = self.resolve_edges(&edge_handles)?;
        let result =
            remus_operations::blend_ops::chamfer_v2(self.topo_mut(), solid_id, &edge_ids, d1, d2)
                .map_err(|e| fillet_failure_js_error(&e))?;
        Ok(solid_id_to_u32(result.solid))
    }

    /// Chamfer edges with distance and angle using the v2 blend engine.
    ///
    /// Returns a new solid handle.
    ///
    /// # Errors
    ///
    /// Returns an error if the solid or edge handles are invalid, or the
    /// blend computation fails.
    #[wasm_bindgen(js_name = "chamferDistanceAngle")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn chamfer_distance_angle(
        &mut self,
        solid: u32,
        edge_handles: Vec<u32>,
        distance: f64,
        angle: f64,
    ) -> Result<u32, JsError> {
        validate_positive(distance, "distance")?;
        validate_positive(angle, "angle")?;
        if angle >= std::f64::consts::FRAC_PI_2 {
            return Err(JsError::new("angle must be less than π/2"));
        }
        let solid_id = self.resolve_solid(solid)?;
        let edge_ids: Vec<_> = self.resolve_edges(&edge_handles)?;
        let result = remus_operations::blend_ops::chamfer_distance_angle(
            self.topo_mut(),
            solid_id,
            &edge_ids,
            distance,
            angle,
        )
        .map_err(|e| fillet_failure_js_error(&e))?;
        Ok(solid_id_to_u32(result.solid))
    }

    /// Distance-angle chamfer with versioned face-evolution tracking data.
    ///
    /// Runs the same engine routing as
    /// [`chamferDistanceAngle`](Self::chamfer_distance_angle) — the planar
    /// bevel for planar-line selections, the walking builder otherwise — so
    /// the returned solid is the same exact B-Rep the non-evolution entry
    /// point produces. Both engines report construction history; when one
    /// cannot, the payload carries explicit unresolved source/result sets
    /// instead of inferring lineage geometrically.
    ///
    /// # Errors
    ///
    /// Returns an error if a handle is invalid, the distance is non-positive,
    /// the angle is outside `(0, π/2)`, or the chamfer fails.
    #[wasm_bindgen(js_name = "chamferDistanceAngleWithEvolution")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn chamfer_distance_angle_with_evolution(
        &mut self,
        solid: u32,
        edge_handles: Vec<u32>,
        distance: f64,
        angle: f64,
    ) -> Result<tsify::Ts<FaceEvolutionPayloadV1>, JsError> {
        Ok(self
            .chamfer_distance_angle_with_evolution_impl(solid, edge_handles, distance, angle)?
            .into_ts()?)
    }
}

/// Natively-testable distance-angle chamfer evolution body.
impl RemusKernel {
    #[allow(clippy::needless_pass_by_value)]
    pub(crate) fn chamfer_distance_angle_with_evolution_impl(
        &mut self,
        solid: u32,
        edge_handles: Vec<u32>,
        distance: f64,
        angle: f64,
    ) -> Result<FaceEvolutionPayloadV1, JsError> {
        validate_positive(distance, "distance")?;
        validate_positive(angle, "angle")?;
        if angle >= std::f64::consts::FRAC_PI_2 {
            return Err(JsError::new("angle must be less than π/2"));
        }
        let solid_id = self.resolve_solid(solid)?;
        let edge_ids: Vec<remus_topology::edge::EdgeId> = self.resolve_edges(&edge_handles)?;
        let source_faces: Vec<u32> = remus_topology::explorer::solid_faces(&self.topo, solid_id)?
            .into_iter()
            .map(face_id_to_u32)
            .collect();
        let result = remus_operations::blend_ops::chamfer_distance_angle(
            self.topo_mut(),
            solid_id,
            &edge_ids,
            distance,
            angle,
        )
        .map_err(|e| fillet_failure_js_error(&e))?;
        let evolution =
            wasm_blend_evolution(&self.topo, result.solid, result.face_origins.as_ref())?;
        let result_faces: Vec<u32> =
            remus_topology::explorer::solid_faces(&self.topo, result.solid)?
                .into_iter()
                .map(face_id_to_u32)
                .collect();
        FaceEvolutionPayloadV1::from_map(
            solid,
            solid_id_to_u32(result.solid),
            source_faces,
            result_faces,
            &evolution,
        )
        .map_err(|error| JsError::new(&error))
    }
}

impl RemusKernel {
    pub(crate) fn shell_with_quality_impl(
        &mut self,
        solid: u32,
        thickness: f64,
        open_faces: Vec<u32>,
        approximation_spacing: Option<f64>,
    ) -> Result<crate::types::ShellQualityResult, JsError> {
        use remus_operations::shell_op::{ShellQuality, shell_outcome_with_evolution};

        crate::error::validate_positive(thickness, "thickness")?;
        if let Some(spacing) = approximation_spacing {
            crate::error::validate_positive(spacing, "approximation_spacing")?;
        }
        let solid_id = self.resolve_solid(solid)?;
        let open_face_ids: Vec<remus_topology::face::FaceId> = self.resolve_faces(&open_faces)?;
        let outcome = shell_outcome_with_evolution(
            self.topo_mut(),
            solid_id,
            thickness,
            &open_face_ids,
            approximation_spacing,
        )?;
        let (quality, deflection, sampled_faces) = match outcome.outcome.quality {
            ShellQuality::Exact => ("exact".to_string(), None, None),
            ShellQuality::Approximate {
                deflection,
                sampled_faces,
            } => (
                "approximate".to_string(),
                Some(deflection),
                Some(sampled_faces.into_iter().map(|i| i as u32).collect()),
            ),
        };
        Ok(crate::types::ShellQualityResult {
            solid: solid_id_to_u32(outcome.outcome.solid),
            quality,
            deflection,
            sampled_faces,
        })
    }

    pub(crate) fn offset_face_with_quality_impl(
        &mut self,
        face: u32,
        distance: f64,
        approximation_samples: Option<f64>,
    ) -> Result<crate::types::FaceOffsetQualityResult, JsError> {
        use remus_operations::offset_face::{FaceOffsetQuality, offset_face_with_quality};

        crate::error::validate_finite(distance, "distance")?;
        let approximation = approximation_samples
            .map(parse_offset_approximation_samples)
            .transpose()?;
        let face_id = self.resolve_face(face)?;
        let outcome = offset_face_with_quality(self.topo_mut(), face_id, distance, approximation)?;
        let (quality, samples) = match outcome.quality {
            FaceOffsetQuality::Exact => ("exact".to_string(), None),
            FaceOffsetQuality::Approximate { samples } => (
                "approximate".to_string(),
                Some(u32::try_from(samples).unwrap_or(u32::MAX)),
            ),
        };
        Ok(crate::types::FaceOffsetQualityResult {
            face: face_id_to_u32(outcome.face),
            quality,
            samples,
        })
    }

    /// Shared fallible implementation for both direct solid-offset exports.
    pub(crate) fn offset_solid_impl(
        &mut self,
        solid: u32,
        distance: f64,
    ) -> Result<u32, WasmError> {
        validate_finite(distance, "distance")?;
        let solid_id = self.resolve_solid(solid)?;
        let result = self.with_topology_transaction(|topology| {
            remus_operations::offset_v2::offset_solid_v2(topology, solid_id, distance)
        })?;
        Ok(solid_id_to_u32(result))
    }
}

/// Raw NURBS curve data as the sweep bindings receive it: degree, knots, flat
/// `[x, y, z, ...]` control points and weights.
type RawNurbs<'a> = (u32, Vec<f64>, &'a [f64], Vec<f64>);

/// Natively testable bodies of the sweep bindings. Each runs its operation
/// inside `run_transacted`, so a refusal after the operation has allocated
/// (placed profile copies, side faces) leaves the session unchanged.
impl RemusKernel {
    /// Sweep callbacks only change topology and publish their result handle
    /// after success. If a checkpoint already shares the entry document, keep
    /// that exact owner on refusal as well as its geometry/history. Otherwise
    /// retain the existing mutation-local rollback and private-slot high-water
    /// behavior. No extra COW copy is introduced on the unshared fast path or
    /// on a successful checkpoint-backed call.
    ///
    /// Callers must not change session stores or expose private handles on Err.
    /// Each callback retains its existing Exact/Restored transaction policy.
    pub(crate) fn with_sweep_rollback<T, E>(
        &mut self,
        operation: impl FnOnce(&mut Self) -> Result<T, E>,
    ) -> Result<T, E> {
        let shared =
            (std::rc::Rc::strong_count(&self.topo) > 1).then(|| std::rc::Rc::clone(&self.topo));
        let result = operation(self);
        if result.is_err()
            && let Some(original) = shared
        {
            self.topo = original;
        }
        result
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn multi_section_sweep_impl(
        &mut self,
        face_handles: &[u32],
        params: &[f64],
        spine_degree: u32,
        spine_knots: Vec<f64>,
        spine_control_points: &[f64],
        spine_weights: Vec<f64>,
        ruled: bool,
    ) -> Result<u32, WasmError> {
        if face_handles.len() != params.len() {
            return Err(WasmError::InvalidInput {
                reason: format!(
                    "face_handles ({}) and params ({}) must have equal length",
                    face_handles.len(),
                    params.len()
                ),
            });
        }
        for p in params {
            validate_finite(*p, "param")?;
        }
        let spine = raw_nurbs_curve(
            (
                spine_degree,
                spine_knots,
                spine_control_points,
                spine_weights,
            ),
            "spine",
        )?;
        let sections: Vec<(remus_topology::face::FaceId, f64)> = face_handles
            .iter()
            .zip(params.iter())
            .map(|(&h, &p)| self.resolve_face(h).map(|f| (f, p)))
            .try_collect_vec()?;
        let solid_id = self.with_sweep_rollback(|kernel| {
            run_transacted(kernel.topo_mut(), |topo| {
                remus_operations::sweep::multi_section_sweep(topo, &spine, &sections, ruled)
            })
        })?;
        Ok(solid_id_to_u32(solid_id))
    }

    pub(crate) fn helical_sweep_impl(
        &mut self,
        profile: u32,
        axis_origin: [f64; 3],
        axis_dir: [f64; 3],
        radius: f64,
        pitch: f64,
        turns: f64,
    ) -> Result<u32, WasmError> {
        for (name, value) in [
            ("axis_origin_x", axis_origin[0]),
            ("axis_origin_y", axis_origin[1]),
            ("axis_origin_z", axis_origin[2]),
            ("axis_dir_x", axis_dir[0]),
            ("axis_dir_y", axis_dir[1]),
            ("axis_dir_z", axis_dir[2]),
            ("turns", turns),
        ] {
            validate_finite(value, name)?;
        }
        validate_positive(radius, "radius")?;
        validate_positive(pitch, "pitch")?;
        let face_id = self.resolve_face(profile)?;
        let origin = Point3::new(axis_origin[0], axis_origin[1], axis_origin[2]);
        let axis_dir = Vec3::new(axis_dir[0], axis_dir[1], axis_dir[2]);
        let solid_id = run_transacted(self.topo_mut(), |topo| {
            remus_operations::helix::helical_sweep(
                topo, face_id, origin, axis_dir, radius, pitch, turns, 8,
            )
        })?;
        Ok(solid_id_to_u32(solid_id))
    }

    pub(crate) fn helical_sweep_in_place_impl(
        &mut self,
        profile: u32,
        axis_origin: [f64; 3],
        axis_dir: [f64; 3],
        pitch: f64,
        turns: f64,
    ) -> Result<u32, WasmError> {
        for (name, value) in [
            ("axis_origin_x", axis_origin[0]),
            ("axis_origin_y", axis_origin[1]),
            ("axis_origin_z", axis_origin[2]),
            ("axis_dir_x", axis_dir[0]),
            ("axis_dir_y", axis_dir[1]),
            ("axis_dir_z", axis_dir[2]),
            ("pitch", pitch),
        ] {
            validate_finite(value, name)?;
        }
        validate_positive(turns, "turns")?;
        let face_id = self.resolve_face(profile)?;
        let origin = Point3::new(axis_origin[0], axis_origin[1], axis_origin[2]);
        let axis_dir = Vec3::new(axis_dir[0], axis_dir[1], axis_dir[2]);
        let solid_id = remus_operations::helix::helical_sweep_in_place(
            self.topo_mut(),
            face_id,
            origin,
            axis_dir,
            pitch,
            turns,
        )?;
        Ok(solid_id_to_u32(solid_id))
    }

    pub(crate) fn guided_sweep_impl(
        &mut self,
        face: u32,
        spine: RawNurbs<'_>,
        aux: RawNurbs<'_>,
    ) -> Result<u32, WasmError> {
        for (degree, label) in [(spine.0, "spine"), (aux.0, "aux")] {
            if degree < 1 {
                return Err(WasmError::InvalidInput {
                    reason: format!("{label}_degree must be at least 1"),
                });
            }
        }
        let spine = raw_nurbs_curve(spine, "spine")?;
        let aux = raw_nurbs_curve(aux, "aux")?;
        let face_id = self.resolve_face(face)?;
        let solid = self.with_sweep_rollback(|kernel| {
            run_transacted(kernel.topo_mut(), |topo| {
                remus_operations::sweep::sweep_guided(topo, face_id, &spine, aux)
            })
        })?;
        Ok(solid_id_to_u32(solid))
    }
}

/// Validate and build one [`RawNurbs`] curve; `label` prefixes error messages.
fn raw_nurbs_curve(
    (degree, knots, cps, weights): RawNurbs<'_>,
    label: &str,
) -> Result<NurbsCurve, WasmError> {
    if !cps.len().is_multiple_of(3) {
        return Err(WasmError::InvalidInput {
            reason: format!(
                "{label}_control_points length must be a multiple of 3, got {}",
                cps.len()
            ),
        });
    }
    if weights.len() != cps.len() / 3 {
        return Err(WasmError::InvalidInput {
            reason: format!(
                "{label}_weights length ({}) must match control point count ({})",
                weights.len(),
                cps.len() / 3
            ),
        });
    }
    for (name, arr) in [
        ("knots", &knots[..]),
        ("control_points", cps),
        ("weights", &weights[..]),
    ] {
        if let Some(pos) = arr.iter().position(|v| !v.is_finite()) {
            return Err(WasmError::InvalidInput {
                reason: format!("{label}_{name}[{pos}] is not finite"),
            });
        }
    }
    let control_points: Vec<Point3> = cps
        .chunks_exact(3)
        .map(|c| Point3::new(c[0], c[1], c[2]))
        .collect();
    Ok(NurbsCurve::new(
        degree as usize,
        knots,
        control_points,
        weights,
    )?)
}

#[cfg(test)]
#[path = "tapered_hollow_sweep_tests.rs"]
mod tapered_hollow_sweep_tests;

#[cfg(test)]
mod tests {
    #![allow(
        clippy::unwrap_used,
        clippy::expect_used,
        clippy::panic,
        clippy::disallowed_methods
    )]

    use std::collections::HashSet;

    use remus_math::mat::Mat4;
    use remus_math::nurbs::surface::NurbsSurface;
    use remus_math::vec::{Point3, Vec3};
    use remus_topology::builder::{make_planar_face, make_polygon_wire};
    use remus_topology::face::{Face, FaceSurface};

    use crate::handles::{
        edge_id_to_u32, face_id_to_u32, shell_id_to_u32, solid_id_to_u32, wire_id_to_u32,
    };
    use crate::helpers::TOL;
    use crate::kernel::RemusKernel;

    #[test]
    fn variable_fillet_json_rejects_malformed_references_and_laws_without_mutation() {
        let mut kernel = RemusKernel::new();
        let solid = kernel.make_box_solid(10.0, 10.0, 10.0).unwrap();
        let edge = kernel.get_solid_edges(solid).unwrap()[0];
        let before = kernel.serialize_solids(&[solid]).unwrap();
        let slots = kernel.topo().allocated_slot_count();
        let mut invalid = Vec::new();
        for value in [
            serde_json::json!(u64::from(u32::MAX) + 1),
            serde_json::json!(u64::from(edge) + (1_u64 << 32)),
            serde_json::json!(-1),
            serde_json::json!(0.5),
            serde_json::Value::Null,
            serde_json::json!("0"),
        ] {
            invalid.push(serde_json::json!({ "edge": value, "law": "constant", "radius": 1.0 }));
        }
        for law in [
            serde_json::json!("linear_typo"),
            serde_json::json!(""),
            serde_json::Value::Null,
            serde_json::json!(7),
            serde_json::json!({}),
            serde_json::json!([]),
        ] {
            invalid.push(serde_json::json!({ "edge": edge, "law": law, "radius": 1.0 }));
        }
        for spec in invalid {
            assert!(
                matches!(
                    super::parse_variable_fillet_specs(&kernel, std::slice::from_ref(&spec)),
                    Err(crate::error::WasmError::InvalidInput { .. })
                ),
                "{spec}"
            );
            assert_eq!(kernel.serialize_solids(&[solid]).unwrap(), before);
            assert_eq!(kernel.topo().allocated_slot_count(), slots);
        }
    }

    #[test]
    fn variable_fillet_json_rejects_malformed_explicit_numeric_fields() {
        let mut kernel = RemusKernel::new();
        let solid = kernel.make_box_solid(10.0, 10.0, 10.0).unwrap();
        let edge = kernel.get_solid_edges(solid).unwrap()[0];
        for field in [
            "radius",
            "start",
            "end",
            "startRadius",
            "endRadius",
            "startSetback",
            "endSetback",
        ] {
            for invalid in [
                serde_json::json!("1"),
                serde_json::json!(true),
                serde_json::json!([]),
                serde_json::json!({}),
            ] {
                // Even a lower-precedence alias or an unused field must not
                // silently hide a malformed, explicitly supplied number.
                let mut spec = serde_json::json!({
                    "edge": edge, "law": "constant", "radius": 1.0,
                    "start": 1.0, "end": 1.0,
                });
                spec[field] = invalid;
                let error =
                    super::parse_variable_fillet_specs(&kernel, std::slice::from_ref(&spec))
                        .expect_err("a malformed explicit field must not become a default");
                assert!(
                    matches!(error, crate::error::WasmError::InvalidInput { ref reason }
                        if reason.contains(field) && reason.contains("must be a number")),
                    "{spec}: {error}"
                );
            }
        }
    }

    #[test]
    fn variable_fillet_json_keeps_numeric_null_defaults_and_alias_precedence() {
        use remus_operations::fillet::FilletRadiusLaw;

        let mut kernel = RemusKernel::new();
        let solid = kernel.make_box_solid(10.0, 10.0, 10.0).unwrap();
        let edge = kernel.get_solid_edges(solid).unwrap()[0];
        let specs = [
            serde_json::json!({ "edge": edge, "radius": null, "start": null, "end": null,
                "startRadius": null, "endRadius": null, "startSetback": null, "endSetback": null }),
            serde_json::json!({ "edge": edge, "start": null, "end": null, "startRadius": 1.0, "endRadius": 2.0 }),
            serde_json::json!({ "edge": edge, "law": "linear", "start": 2.0, "end": 3.0,
                "startRadius": 4.0, "endRadius": 5.0 }),
            serde_json::json!({ "edge": edge, "law": "constant", "radius": 4.0, "start": 2.0 }),
        ];
        let parsed = super::parse_variable_fillet_specs(&kernel, &specs).unwrap();
        assert!(matches!(&parsed[0].law, FilletRadiusLaw::Constant(radius)
            if radius.to_bits() == 1.0_f64.to_bits()));
        assert_eq!(parsed[0].start_setback.to_bits(), 0.0_f64.to_bits());
        assert_eq!(parsed[0].end_setback.to_bits(), 0.0_f64.to_bits());
        assert!(
            matches!(&parsed[1].law, FilletRadiusLaw::Linear { start, end }
            if start.to_bits() == 1.0_f64.to_bits() && end.to_bits() == 2.0_f64.to_bits())
        );
        assert!(
            matches!(&parsed[2].law, FilletRadiusLaw::Linear { start, end }
            if start.to_bits() == 2.0_f64.to_bits() && end.to_bits() == 3.0_f64.to_bits())
        );
        assert!(matches!(&parsed[3].law, FilletRadiusLaw::Constant(radius)
            if radius.to_bits() == 4.0_f64.to_bits()));
    }

    #[test]
    fn variable_fillet_json_reads_interior_stations_under_linear_and_scurve() {
        use remus_operations::fillet::{FilletRadiusLaw, FilletStationBlend};

        let mut kernel = RemusKernel::new();
        let solid = kernel.make_box_solid(10.0, 10.0, 10.0).unwrap();
        let edge = kernel.get_solid_edges(solid).unwrap()[0];
        let specs = [
            serde_json::json!({ "edge": edge, "law": "linear", "start": 1.0, "end": 2.0,
                "stations": [{ "at": 0.25, "radius": 3.0 }, { "at": 0.6, "radius": 1.5 }] }),
            serde_json::json!({ "edge": edge, "law": "scurve", "start": 1.0, "end": 2.0,
                "stations": [{ "at": 0.5, "radius": 3.0 }] }),
            serde_json::json!({ "edge": edge, "law": "linear", "start": 1.0, "end": 2.0,
                "stations": [] }),
            serde_json::json!({ "edge": edge, "law": "linear", "start": 1.0, "end": 2.0,
                "stations": null }),
        ];
        let parsed = super::parse_variable_fillet_specs(&kernel, &specs).unwrap();
        assert!(
            matches!(&parsed[0].law, FilletRadiusLaw::Stations { blend: FilletStationBlend::Linear, stations }
            if stations == &vec![(0.0, 1.0), (0.25, 3.0), (0.6, 1.5), (1.0, 2.0)])
        );
        assert!(
            matches!(&parsed[1].law, FilletRadiusLaw::Stations { blend: FilletStationBlend::SCurve, stations }
            if stations == &vec![(0.0, 1.0), (0.5, 3.0), (1.0, 2.0)])
        );
        for plain in &parsed[2..] {
            assert!(matches!(&plain.law, FilletRadiusLaw::Linear { .. }));
        }

        for (spec, needle) in [
            (
                serde_json::json!({ "edge": edge, "law": "constant", "radius": 1.0,
                "stations": [{ "at": 0.5, "radius": 2.0 }] }),
                "linear or scurve",
            ),
            (
                serde_json::json!({ "edge": edge, "law": "linear", "start": 1.0, "end": 2.0,
                "stations": { "at": 0.5 } }),
                "must be an array",
            ),
            (
                serde_json::json!({ "edge": edge, "law": "linear", "start": 1.0, "end": 2.0,
                "stations": [{ "radius": 2.0 }] }),
                "'at'",
            ),
            (
                serde_json::json!({ "edge": edge, "law": "linear", "start": 1.0, "end": 2.0,
                "stations": [{ "at": 0.5 }] }),
                "'radius'",
            ),
            (
                serde_json::json!({ "edge": edge, "law": "linear", "start": 1.0, "end": 2.0,
                "stations": [{ "at": 1.0, "radius": 2.0 }] }),
                "strictly between",
            ),
            (
                serde_json::json!({ "edge": edge, "law": "linear", "start": 1.0, "end": 2.0,
                "stations": [{ "at": "half", "radius": 2.0 }] }),
                "must be a number",
            ),
        ] {
            let error = super::parse_variable_fillet_specs(&kernel, std::slice::from_ref(&spec))
                .expect_err("malformed stations must be refused");
            assert!(
                matches!(&error, crate::error::WasmError::InvalidInput { reason } if reason.contains(needle)),
                "{spec}: {error}"
            );
        }
    }

    #[test]
    fn variable_fillet_json_reads_ball_corners_as_one_call_wide_flag() {
        use remus_operations::fillet::VariableCorners;
        let plain = serde_json::json!({ "edge": 0, "law": "linear" });
        let ball = serde_json::json!({ "edge": 1, "law": "scurve", "ballCorners": true });
        let off = serde_json::json!({ "edge": 2, "ballCorners": false });
        let null = serde_json::json!({ "edge": 2, "ballCorners": null });
        assert_eq!(
            super::variable_fillet_corners(&[plain.clone(), off.clone(), null]).unwrap(),
            VariableCorners::Declared
        );
        assert_eq!(
            super::variable_fillet_corners(&[plain, ball, off]).unwrap(),
            VariableCorners::TangentBall
        );
        let error = super::variable_fillet_corners(&[serde_json::json!({ "ballCorners": "yes" })])
            .unwrap_err();
        assert!(
            matches!(&error, crate::error::WasmError::InvalidInput { reason } if reason.contains("boolean")),
            "{error}"
        );
    }

    #[test]
    fn variable_fillet_closes_a_box_corner_with_its_tangent_ball() {
        let mut kernel = RemusKernel::new();
        let solid = kernel.make_box_solid(10.0, 10.0, 10.0).unwrap();
        let at_origin: Vec<u32> = kernel
            .get_solid_edges(solid)
            .unwrap()
            .into_iter()
            .filter(|&edge| {
                let ends = kernel.get_edge_vertices(edge).unwrap();
                ends[..3].iter().all(|c| c.abs() < 1e-9) || ends[3..].iter().all(|c| c.abs() < 1e-9)
            })
            .collect();
        assert_eq!(at_origin.len(), 3);
        let specs: Vec<_> = at_origin
            .iter()
            .map(|&edge| serde_json::json!({ "edge": edge, "law": "constant", "start": 1.0, "ballCorners": true }))
            .collect();
        let rounded = kernel
            .fillet_variable(solid, &serde_json::Value::Array(specs).to_string())
            .unwrap();
        assert_eq!(kernel.get_solid_faces(rounded).unwrap().len(), 10);
    }

    #[test]
    fn variable_fillet_json_keeps_omitted_law_defaults_and_radius_aliases() {
        use remus_operations::fillet::FilletRadiusLaw;

        let mut kernel = RemusKernel::new();
        let solid = kernel.make_box_solid(10.0, 10.0, 10.0).unwrap();
        let edge = kernel.get_solid_edges(solid).unwrap()[0];
        let specs = [
            serde_json::json!({ "edge": edge }),
            serde_json::json!({ "edge": edge, "startRadius": 1.0, "endRadius": 2.0 }),
            serde_json::json!({ "edge": edge, "law": "linear" }),
            serde_json::json!({ "edge": edge, "law": "scurve", "start": 2.0, "end": 3.0 }),
            serde_json::json!({ "edge": edge, "law": "constant", "radius": 4.0, "startSetback": 0.5 }),
        ];
        let parsed = super::parse_variable_fillet_specs(&kernel, &specs).unwrap();
        assert!(
            matches!(&parsed[0].law, FilletRadiusLaw::Constant(radius) if radius.to_bits() == 1.0_f64.to_bits())
        );
        assert!(
            matches!(&parsed[1].law, FilletRadiusLaw::Linear { start, end } if start.to_bits() == 1.0_f64.to_bits() && end.to_bits() == 2.0_f64.to_bits())
        );
        assert!(
            matches!(&parsed[2].law, FilletRadiusLaw::Linear { start, end } if start.to_bits() == 1.0_f64.to_bits() && end.to_bits() == 1.0_f64.to_bits())
        );
        assert!(
            matches!(&parsed[3].law, FilletRadiusLaw::SCurve { start, end } if start.to_bits() == 2.0_f64.to_bits() && end.to_bits() == 3.0_f64.to_bits())
        );
        assert!(
            matches!(&parsed[4].law, FilletRadiusLaw::Constant(radius) if radius.to_bits() == 4.0_f64.to_bits())
        );
        assert_eq!(parsed[4].start_setback.to_bits(), 0.5_f64.to_bits());
        assert_eq!(parsed[4].end_setback.to_bits(), 0.0_f64.to_bits());
    }

    #[test]
    fn quality_offset_sample_counts_cannot_bypass_the_grid_budget() {
        for samples in [
            101.0,
            10_000.0,
            4_294_967_297.0,
            f64::NAN,
            f64::INFINITY,
            -1.0,
            0.0,
            1.5,
        ] {
            assert!(
                super::parse_offset_approximation_samples(samples).is_err(),
                "{samples}"
            );
        }
        assert_eq!(super::parse_offset_approximation_samples(1.0).unwrap(), 1);
        assert_eq!(
            super::parse_offset_approximation_samples(100.0).unwrap(),
            100
        );
        // Batch zero retains its existing minimum-grid behavior.
        assert_eq!(
            super::validate_offset_sample_grid(0, "approximationSamples").unwrap(),
            0
        );
        let mut kernel = RemusKernel::new();
        let solid = kernel.make_box_solid(2.0, 3.0, 4.0).unwrap();
        let solid_id = kernel.resolve_solid(solid).unwrap();
        let face = face_id_to_u32(
            remus_topology::explorer::solid_faces(kernel.topo(), solid_id).unwrap()[0],
        );
        let before = kernel.topo().num_faces();
        for samples in [101, 10_000, u32::MAX] {
            let result = dispatch(
                &mut kernel,
                "offsetFaceWithQuality",
                serde_json::json!({"face":face,"distance":0.5,"approximationSamples":samples}),
            );
            assert!(
                result["error"]
                    .as_str()
                    .unwrap()
                    .contains("must be at most")
            );
            assert_eq!(kernel.topo().num_faces(), before);
        }
        for samples in [
            serde_json::Value::Null,
            serde_json::json!(0),
            serde_json::json!(4),
        ] {
            let result = dispatch(
                &mut kernel,
                "offsetFaceWithQuality",
                serde_json::json!({"face":face,"distance":0.5,"approximationSamples":samples}),
            );
            assert_eq!(result["ok"]["quality"], "exact");
        }
    }

    fn square_wire(k: &mut RemusKernel) -> u32 {
        let pts = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(10.0, 0.0, 0.0),
            Point3::new(10.0, 10.0, 0.0),
            Point3::new(0.0, 10.0, 0.0),
        ];
        let wid = make_polygon_wire(k.topo_mut(), &pts, TOL).unwrap();
        wire_id_to_u32(wid)
    }

    fn l_bracket_handle(k: &mut RemusKernel) -> u32 {
        let profile = make_planar_face(
            k.topo_mut(),
            &[
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(4.0, 0.0, 0.0),
                Point3::new(4.0, 1.0, 0.0),
                Point3::new(1.0, 1.0, 0.0),
                Point3::new(1.0, 4.0, 0.0),
                Point3::new(0.0, 4.0, 0.0),
            ],
            TOL,
        )
        .unwrap();
        let solid = remus_operations::extrude::extrude(
            k.topo_mut(),
            profile,
            Vec3::new(0.0, 0.0, 1.0),
            2.0,
        )
        .unwrap();
        solid_id_to_u32(solid)
    }

    fn saddle_annulus_profile(k: &mut RemusKernel) -> u32 {
        let height = |x: f64, y: f64| 0.1 * x * y;
        let point = |x: f64, y: f64| Point3::new(x, y, height(x, y));
        let outer_points = [
            point(-2.0, -2.0),
            point(2.0, -2.0),
            point(2.0, 2.0),
            point(-2.0, 2.0),
        ];
        let hole_points = [
            point(-1.0, -1.0),
            point(-1.0, 1.0),
            point(1.0, 1.0),
            point(1.0, -1.0),
        ];
        let outer = make_polygon_wire(k.topo_mut(), &outer_points, TOL).unwrap();
        let hole = make_polygon_wire(k.topo_mut(), &hole_points, TOL).unwrap();
        let surface = NurbsSurface::new(
            1,
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            vec![
                vec![outer_points[0], outer_points[1]],
                vec![outer_points[3], outer_points[2]],
            ],
            vec![vec![1.0, 1.0], vec![1.0, 1.0]],
        )
        .unwrap();
        let face = k
            .topo_mut()
            .add_face(Face::new(outer, vec![hole], FaceSurface::Nurbs(surface)));
        face_id_to_u32(face)
    }

    fn assert_saddle_annulus_sweep(k: &RemusKernel, handle: u32, label: &str) -> f64 {
        let solid = k.resolve_solid(handle).unwrap();
        let faces = remus_topology::explorer::solid_faces(k.topo(), solid).unwrap();
        let holed_caps = faces
            .iter()
            .filter(|&&face_id| {
                let face = k.topo().face(face_id).unwrap();
                matches!(face.surface(), FaceSurface::Nurbs(_)) && face.inner_wires().len() == 1
            })
            .count();
        assert_eq!(holed_caps, 2, "{label}: both non-planar caps keep the hole");

        let report = remus_operations::validate::validate_solid(k.topo(), solid).unwrap();
        assert_eq!(
            report.error_count(),
            0,
            "{label}: invalid solid: {report:?}"
        );
        let mesh = remus_operations::tessellate::tessellate_solid(k.topo(), solid, 0.01).unwrap();
        let quality = remus_operations::tessellate::welded_mesh_quality(&mesh);
        assert!(
            quality.is_watertight(),
            "{label}: mesh has {} boundary and {} non-manifold edges",
            quality.boundary_edges,
            quality.non_manifold_edges
        );

        let options = remus_check::classify::ClassifyOptions::default();
        let opening = remus_check::classify::classify_point(
            k.topo(),
            solid,
            Point3::new(0.0, 0.0, 3.0),
            &options,
        )
        .unwrap();
        assert_eq!(
            opening,
            remus_check::classify::PointClassification::Outside,
            "{label}: the opening was silently capped"
        );

        let volume = remus_operations::measure::solid_volume(k.topo(), solid, 1e-4).unwrap();
        assert!(
            (volume - 72.0).abs() / 72.0 < 1e-4,
            "{label}: volume {volume} vs extruded-annulus ground truth 72"
        );
        volume
    }

    fn topology_counts(
        topology: &remus_topology::Topology,
    ) -> (usize, usize, usize, usize, usize, usize) {
        (
            topology.num_vertices(),
            topology.num_edges(),
            topology.num_wires(),
            topology.num_faces(),
            topology.num_shells(),
            topology.num_solids(),
        )
    }

    /// A 0.2 inset leaves material in both 1 mm arms. It reaches the
    /// unsupported concave wire walk and fails after allocating edges.
    /// At 0.6 the arms would instead vanish before construction (below).
    #[test]
    fn direct_offset_exports_rollback_post_allocation_failure() {
        let mut kernel = RemusKernel::new();
        let solid = l_bracket_handle(&mut kernel);
        let before = topology_counts(kernel.topo());

        let mut native_topology = kernel.topo().clone();
        let slots_before = native_topology.allocated_slot_count();
        let solid_id = kernel.resolve_solid(solid).unwrap();
        let error =
            remus_operations::offset_v2::offset_solid_v2(&mut native_topology, solid_id, -0.2)
                .expect_err("the concave wire walk cannot close this L prism");
        assert!(error.to_string().contains("assembly failed"), "{error}");
        assert!(
            matches!(
                &error,
                remus_operations::OperationsError::Offset(remus_offset::OffsetError::AssemblyFailed { reason })
                    if reason.contains("wire loop walk")
            ),
            "{error:?}"
        );
        let message = error.to_string();
        // Native offsets roll back. Retired arena slots prove that this
        // exercises a post-allocation failure rather than merely refusing
        // the input before construction.
        assert!(
            native_topology.allocated_slot_count() > slots_before,
            "witness must exercise a failure after topology allocation"
        );
        assert_eq!(topology_counts(&native_topology), before);

        let error = kernel
            .offset_solid_impl(solid, -0.2)
            .expect_err("direct offset must surface the assembly refusal");
        assert!(error.to_string().contains("assembly failed"), "{error}");
        assert_eq!(error.to_string(), message);
        assert!(kernel.topo().allocated_slot_count() > slots_before);
        assert_eq!(topology_counts(kernel.topo()), before);
        assert!(kernel.resolve_solid(solid).is_ok());
    }

    /// At -0.6 the two sides of each arm pass through one another.
    /// Preserve the typed loss of adjacency across the native adapter,
    /// both direct exports and both batch formats, without allocating.
    #[test]
    fn inward_offset_of_vanishing_l_arms_refuses_before_allocation() {
        let mut kernel = RemusKernel::new();
        let solid = l_bracket_handle(&mut kernel);
        let id = kernel.resolve_solid(solid).unwrap();
        let before = topology_counts(kernel.topo());
        let slots = kernel.topo().allocated_slot_count();
        let journal = kernel.topo().journal().snapshot();
        let distance = -0.6;
        let error = remus_operations::offset_v2::offset_solid_v2(kernel.topo_mut(), id, distance)
            .unwrap_err();
        assert!(
            matches!(
                &error,
                remus_operations::OperationsError::Offset(
                    remus_offset::OffsetError::TopologyChange {
                        kind: remus_offset::RefusalKind::Limit,
                        edge: Some(_),
                        ..
                    }
                )
            ),
            "{error:?}"
        );
        let message = error.to_string();
        assert!(
            message.contains("inward offset") && message.contains("collapses edge"),
            "{message}"
        );
        assert_eq!(
            kernel
                .offset_solid_impl(solid, distance)
                .unwrap_err()
                .to_string(),
            message
        );
        let detailed =
            serde_json::to_value(kernel.offset_detailed_impl(solid, distance, false)).unwrap();
        assert_eq!(detailed["code"], "topology_change", "{detailed}");
        assert_eq!(detailed["category"], "unsupported", "{detailed}");
        for operation in ["offsetSolidV2", "offsetDetailed"] {
            let request = serde_json::json!([{
                "op": operation,
                "args": { "solid": solid, "distance": distance }
            }])
            .to_string();
            let v1: serde_json::Value =
                serde_json::from_str(&kernel.execute_batch(&request)).unwrap();
            let v2: serde_json::Value =
                serde_json::from_str(&kernel.execute_batch_v2(&request)).unwrap();
            if operation == "offsetDetailed" {
                assert_eq!(v1[0]["ok"], detailed);
                assert_eq!(v2[0]["ok"], detailed);
            } else {
                assert_eq!(v1[0]["error"], message);
                assert_eq!(
                    v2[0]["error"]["details"]["kernelCode"], "topology_change",
                    "{v2}"
                );
                assert_eq!(v2[0]["error"]["message"], message);
            }
        }
        assert_eq!(kernel.topo().allocated_slot_count(), slots);
        assert_eq!(topology_counts(kernel.topo()), before);
        assert_eq!(kernel.topo().journal().snapshot(), journal);
        assert_eq!(kernel.resolve_solid(solid).unwrap(), id);
    }

    /// The certified collapse answers alike on every surface: native typed
    /// `OffsetCollapsed`; legacy direct and batch v1 by message; batch v2
    /// `invalid_argument` with `kernelCode: offset_collapsed`; detailed
    /// (direct and through both batches) `offset_collapsed` itself. None of
    /// them changes the session.
    #[test]
    fn offset_collapse_refusal_agrees_across_native_direct_and_batch() {
        let mut kernel = RemusKernel::new();
        let solid = kernel.make_box_solid(10.0, 10.0, 10.0).unwrap();
        let other = kernel.make_box_solid(2.0, 2.0, 2.0).unwrap();
        let before = topology_counts(kernel.topo());
        let journal = kernel.topo().journal().snapshot();
        let slots = kernel.topo().allocated_slot_count();
        let unchanged = |kernel: &RemusKernel, label: &str| {
            assert_eq!(topology_counts(kernel.topo()), before, "{label}");
            assert_eq!(kernel.topo().journal().snapshot(), journal, "{label}");
            assert_eq!(kernel.topo().allocated_slot_count(), slots, "{label}");
            assert!(kernel.resolve_solid(solid).is_ok(), "{label}");
            assert!(kernel.resolve_solid(other).is_ok(), "{label}");
        };

        for distance in [-5.0, -6.0, -1e6] {
            let solid_id = kernel.resolve_solid(solid).unwrap();
            let mut native = kernel.topo().clone();
            let error =
                remus_operations::offset_v2::offset_solid_v2(&mut native, solid_id, distance)
                    .unwrap_err();
            assert!(
                matches!(
                    error,
                    remus_operations::OperationsError::OffsetCollapsed {
                        thickness: Some(t),
                        ..
                    } if (t - 10.0).abs() < 1e-12
                ),
                "{error:?}"
            );
            let message = error.to_string();
            assert!(message.contains("collapsed the solid"), "{message}");

            let direct = kernel.offset_solid_impl(solid, distance).unwrap_err();
            assert_eq!(direct.to_string(), message, "legacy direct");
            unchanged(&kernel, "legacy direct");

            let detailed =
                serde_json::to_value(kernel.offset_detailed_impl(solid, distance, false)).unwrap();
            assert_eq!(detailed["status"], "error", "{detailed}");
            assert_eq!(detailed["code"], "offset_collapsed", "{detailed}");
            assert_eq!(detailed["category"], "invalid_input", "{detailed}");
            assert_eq!(detailed["details"]["thickness"], 10.0, "{detailed}");
            assert_eq!(detailed["details"]["distance"], distance, "{detailed}");
            assert_eq!(
                detailed["details"]["message"],
                message.as_str(),
                "{detailed}"
            );
            unchanged(&kernel, "detailed");

            for operation in ["offsetSolidV2", "offsetDetailed"] {
                let request = serde_json::json!([{
                    "op": operation,
                    "args": { "solid": solid, "distance": distance }
                }])
                .to_string();
                let v1: serde_json::Value =
                    serde_json::from_str(&kernel.execute_batch(&request)).unwrap();
                let v2: serde_json::Value =
                    serde_json::from_str(&kernel.execute_batch_v2(&request)).unwrap();
                unchanged(&kernel, operation);
                if operation == "offsetDetailed" {
                    for row in [&v1[0]["ok"], &v2[0]["ok"]] {
                        assert_eq!(row["status"], "error", "{row}");
                        assert_eq!(row["code"], "offset_collapsed", "{row}");
                        assert_eq!(row["category"], "invalid_input", "{row}");
                        assert_eq!(row["details"]["message"], message.as_str(), "{row}");
                    }
                } else {
                    assert_eq!(v1[0]["error"], message.as_str(), "{v1}");
                    let error = &v2[0]["error"];
                    assert_eq!(error["code"], "invalid_argument", "{error}");
                    assert_eq!(error["category"], "invalid_input", "{error}");
                    assert_eq!(
                        error["details"]["kernelCode"], "offset_collapsed",
                        "{error}"
                    );
                    assert_eq!(error["details"]["argument"], "distance", "{error}");
                    assert_eq!(error["details"]["thickness"], 10.0, "{error}");
                    assert_eq!(error["message"], message.as_str(), "{error}");
                }
            }
        }

        // Just short of the half-thickness the offset is still a body.
        let result = kernel.offset_solid_impl(solid, -4.9).unwrap();
        let result = kernel.resolve_solid(result).unwrap();
        let volume = remus_operations::measure::solid_volume(kernel.topo(), result, 0.001).unwrap();
        assert!((volume - 0.2_f64.powi(3)).abs() < 1e-9, "{volume}");
    }

    /// P-Class 5.7b: a fold no removal is qualified for answers alike on
    /// every surface. Native typed `OffsetInterference` (or `OffsetCollapsed`
    /// for a capped cylinder shrunk past half its height); legacy direct and
    /// batch v1 by message; batch v2 `invalid_argument` with the stable
    /// `kernelCode`; detailed the code itself. None of them changes the
    /// session.
    #[test]
    fn offset_fold_refusal_agrees_across_native_direct_and_batch() {
        let mut kernel = RemusKernel::new();
        let hollow = {
            let topo = kernel.topo_mut();
            let mut body = remus_operations::primitives::make_box(topo, 20.0, 10.0, 10.0).unwrap();
            for x in [7.0, 11.0] {
                let void = remus_operations::primitives::make_box(topo, 2.0, 2.0, 2.0).unwrap();
                remus_operations::transform::transform_solid(
                    topo,
                    void,
                    &Mat4::translation(x, 4.0, 4.0),
                )
                .unwrap();
                body = remus_operations::boolean::boolean(
                    topo,
                    remus_operations::boolean::BooleanOp::Cut,
                    body,
                    void,
                )
                .unwrap();
            }
            solid_id_to_u32(body)
        };
        let cylinder = kernel.make_cylinder_solid(5.0, 2.0).unwrap();
        let before = topology_counts(kernel.topo());
        let journal = kernel.topo().journal().snapshot();
        let unchanged = |kernel: &RemusKernel, label: &str| {
            assert_eq!(topology_counts(kernel.topo()), before, "{label}");
            assert_eq!(kernel.topo().journal().snapshot(), journal, "{label}");
            assert!(kernel.resolve_solid(hollow).is_ok(), "{label}");
            assert!(kernel.resolve_solid(cylinder).is_ok(), "{label}");
        };

        for (solid, distance, code, kind) in [
            (
                hollow,
                -1.2,
                "offset_fold_unresolved",
                Some("cavity_cavity"),
            ),
            (
                hollow,
                1.2,
                "offset_fold_unresolved",
                Some("cavity_collapse"),
            ),
            (cylinder, -1.5, "offset_collapsed", None),
        ] {
            let solid_id = kernel.resolve_solid(solid).unwrap();
            let mut native = kernel.topo().clone();
            let error =
                remus_operations::offset_v2::offset_solid_v2(&mut native, solid_id, distance)
                    .unwrap_err();
            match (&error, kind) {
                (
                    remus_operations::OperationsError::OffsetInterference { interference, .. },
                    Some(kind),
                ) => assert_eq!(interference.kind.code(), kind),
                (
                    remus_operations::OperationsError::OffsetCollapsed {
                        thickness: Some(t), ..
                    },
                    None,
                ) => assert!((t - 2.0).abs() < 1e-12, "{t}"),
                _ => panic!("mistyped native refusal {error:?}"),
            }
            let message = error.to_string();

            let direct = kernel.offset_solid_impl(solid, distance).unwrap_err();
            assert_eq!(direct.to_string(), message, "legacy direct");
            unchanged(&kernel, "legacy direct");

            let detailed =
                serde_json::to_value(kernel.offset_detailed_impl(solid, distance, false)).unwrap();
            assert_eq!(detailed["status"], "error", "{detailed}");
            assert_eq!(detailed["code"], code, "{detailed}");
            assert_eq!(detailed["category"], "invalid_input", "{detailed}");
            assert_eq!(detailed["details"]["distance"], distance, "{detailed}");
            assert_eq!(
                detailed["details"]["message"],
                message.as_str(),
                "{detailed}"
            );
            if let Some(kind) = kind {
                assert_eq!(detailed["details"]["kind"], kind, "{detailed}");
                assert!(detailed["details"]["shell"].is_u64(), "{detailed}");
                assert_eq!(detailed["details"]["required"], 2.4, "{detailed}");
            }
            unchanged(&kernel, "detailed");

            for operation in ["offsetSolidV2", "offsetDetailed"] {
                let request = serde_json::json!([{
                    "op": operation,
                    "args": { "solid": solid, "distance": distance }
                }])
                .to_string();
                let v1: serde_json::Value =
                    serde_json::from_str(&kernel.execute_batch(&request)).unwrap();
                let v2: serde_json::Value =
                    serde_json::from_str(&kernel.execute_batch_v2(&request)).unwrap();
                unchanged(&kernel, operation);
                if operation == "offsetDetailed" {
                    for row in [&v1[0]["ok"], &v2[0]["ok"]] {
                        assert_eq!(row["status"], "error", "{row}");
                        assert_eq!(row["code"], code, "{row}");
                        assert_eq!(row["category"], "invalid_input", "{row}");
                        assert_eq!(row["details"]["message"], message.as_str(), "{row}");
                    }
                } else {
                    assert_eq!(v1[0]["error"], message.as_str(), "{v1}");
                    let error = &v2[0]["error"];
                    assert_eq!(error["code"], "invalid_argument", "{error}");
                    assert_eq!(error["category"], "invalid_input", "{error}");
                    assert_eq!(error["details"]["kernelCode"], code, "{error}");
                    assert_eq!(error["details"]["argument"], "distance", "{error}");
                    if let Some(kind) = kind {
                        assert_eq!(error["details"]["kind"], kind, "{error}");
                    }
                    assert_eq!(error["message"], message.as_str(), "{error}");
                }
            }
        }

        // Short of the fold both bodies still offset to their closed forms.
        let result = kernel.offset_solid_impl(hollow, -0.5).unwrap();
        let result = kernel.resolve_solid(result).unwrap();
        let volume = remus_operations::measure::solid_volume(kernel.topo(), result, 0.001).unwrap();
        assert!((volume - (19.0 * 81.0 - 54.0)).abs() < 1e-9, "{volume}");
        let result = kernel.offset_solid_impl(cylinder, -0.5).unwrap();
        let result = kernel.resolve_solid(result).unwrap();
        let volume = remus_operations::measure::solid_volume(kernel.topo(), result, 0.001).unwrap();
        assert!(
            (volume - std::f64::consts::PI * 4.5 * 4.5).abs() < 1e-9,
            "{volume}"
        );
    }

    /// P-Class 5.7b: a separation the certificate cannot prove (a void in a
    /// cone frustum, offset inward to a legal distance) is the certificate's
    /// boundary, not a fold the distance caused. It answers `unsupported`
    /// with its own `kernelCode`, names no argument, and reports no
    /// `required` room; the session is unchanged on every surface.
    #[test]
    fn unproven_offset_separation_is_unsupported_not_invalid_input() {
        let mut kernel = RemusKernel::new();
        let hollow = {
            let topo = kernel.topo_mut();
            let body = remus_operations::primitives::make_cone(topo, 5.0, 3.0, 10.0).unwrap();
            let void = remus_operations::primitives::make_box(topo, 2.0, 2.0, 2.0).unwrap();
            remus_operations::transform::transform_solid(
                topo,
                void,
                &Mat4::translation(-1.0, -1.0, 4.0),
            )
            .unwrap();
            let body = remus_operations::boolean::boolean(
                topo,
                remus_operations::boolean::BooleanOp::Cut,
                body,
                void,
            )
            .unwrap();
            solid_id_to_u32(body)
        };
        let before = topology_counts(kernel.topo());
        let journal = kernel.topo().journal().snapshot();
        let unchanged = |kernel: &RemusKernel, label: &str| {
            assert_eq!(topology_counts(kernel.topo()), before, "{label}");
            assert_eq!(kernel.topo().journal().snapshot(), journal, "{label}");
            assert!(kernel.resolve_solid(hollow).is_ok(), "{label}");
        };
        let distance = -0.5;

        let solid_id = kernel.resolve_solid(hollow).unwrap();
        let mut native = kernel.topo().clone();
        let error = remus_operations::offset_v2::offset_solid_v2(&mut native, solid_id, distance)
            .unwrap_err();
        let remus_operations::OperationsError::OffsetInterference { interference, .. } = &error
        else {
            panic!("mistyped native refusal {error:?}");
        };
        assert_eq!(interference.kind.code(), "separation_unproven");
        let message = error.to_string();
        assert!(!message.contains("needs more than"), "{message}");

        let direct = kernel.offset_solid_impl(hollow, distance).unwrap_err();
        assert_eq!(direct.to_string(), message, "legacy direct");
        unchanged(&kernel, "legacy direct");

        let detailed =
            serde_json::to_value(kernel.offset_detailed_impl(hollow, distance, false)).unwrap();
        assert_eq!(detailed["status"], "error", "{detailed}");
        assert_eq!(detailed["code"], "offset_separation_unproven", "{detailed}");
        assert_eq!(detailed["category"], "unsupported", "{detailed}");
        assert_eq!(
            detailed["details"]["kind"], "separation_unproven",
            "{detailed}"
        );
        assert!(detailed["details"].get("required").is_none(), "{detailed}");
        assert!(detailed["details"].get("argument").is_none(), "{detailed}");
        unchanged(&kernel, "detailed");

        let request = serde_json::json!([{
            "op": "offsetSolidV2",
            "args": { "solid": hollow, "distance": distance }
        }])
        .to_string();
        let v2: serde_json::Value =
            serde_json::from_str(&kernel.execute_batch_v2(&request)).unwrap();
        unchanged(&kernel, "batch v2");
        let error = &v2[0]["error"];
        assert_eq!(error["code"], "operation_failed", "{error}");
        assert_eq!(error["category"], "unsupported", "{error}");
        assert_eq!(
            error["details"]["kernelCode"], "offset_separation_unproven",
            "{error}"
        );
        assert_eq!(error["details"]["kind"], "separation_unproven", "{error}");
        assert!(error["details"].get("argument").is_none(), "{error}");
        assert!(error["details"].get("required").is_none(), "{error}");
        // The shell named is the constructed result's, so its index depends
        // on what the arena held when that attempt ran; the rest is fixed.
        let text = error["message"].as_str().unwrap();
        assert!(
            text.starts_with("offset by -0.5 is refused: cavity shell ")
                && text.ends_with(
                    "cannot be proven to stay inside the outer boundary \
                     (no separation certificate covers this body; the offset may be valid)"
                ),
            "{error}"
        );
    }

    #[test]
    fn folded_l_bracket_shell_has_direct_batch_parity() {
        let mut direct = RemusKernel::new();
        let direct_source = l_bracket_handle(&mut direct);
        let direct_result = direct.shell_solid(direct_source, 0.6, Vec::new()).unwrap();
        let direct_id = direct.resolve_solid(direct_result).unwrap();
        let direct_faces = remus_topology::explorer::solid_faces(direct.topo(), direct_id).unwrap();
        let direct_volume =
            remus_operations::measure::solid_volume(direct.topo(), direct_id, 0.01).unwrap();
        assert_eq!(direct_faces.len(), 8);
        assert!((direct_volume - 14.0).abs() < 1e-10);

        let mut batch = RemusKernel::new();
        let batch_source = l_bracket_handle(&mut batch);
        let output = dispatch(
            &mut batch,
            "shell",
            serde_json::json!({"solid": batch_source, "thickness": 0.6}),
        );
        let batch_result = u32::try_from(output["ok"].as_u64().unwrap()).unwrap();
        let batch_id = batch.resolve_solid(batch_result).unwrap();
        let batch_faces = remus_topology::explorer::solid_faces(batch.topo(), batch_id).unwrap();
        let batch_volume =
            remus_operations::measure::solid_volume(batch.topo(), batch_id, 0.01).unwrap();
        assert_eq!(batch_faces.len(), direct_faces.len());
        assert_eq!(batch_volume.to_bits(), direct_volume.to_bits());

        let structured: Vec<serde_json::Value> = serde_json::from_str(
            &batch.execute_batch_v2(
                &serde_json::json!([{
                    "op": "shell",
                    "args": {"solid": batch_source, "thickness": 0.6}
                }])
                .to_string(),
            ),
        )
        .unwrap();
        let structured_result = u32::try_from(structured[0]["ok"].as_u64().unwrap()).unwrap();
        let structured_id = batch.resolve_solid(structured_result).unwrap();
        let structured_volume =
            remus_operations::measure::solid_volume(batch.topo(), structured_id, 0.01).unwrap();
        assert_eq!(structured_volume.to_bits(), direct_volume.to_bits());
    }

    fn dispatch(k: &mut RemusKernel, op: &str, args: serde_json::Value) -> serde_json::Value {
        let batch = serde_json::json!([{ "op": op, "args": args }]);
        let out = k.execute_batch(&batch.to_string());
        let parsed: Vec<serde_json::Value> = serde_json::from_str(&out).unwrap();
        parsed[0].clone()
    }

    fn cylindrical_sheet_handles(k: &mut RemusKernel) -> (u32, u32) {
        let blank = remus_operations::primitives::make_box(k.topo_mut(), 10.0, 10.0, 10.0).unwrap();
        let carrier = remus_operations::primitives::make_cylinder(k.topo_mut(), 2.0, 12.0).unwrap();
        remus_operations::transform::transform_solid(
            k.topo_mut(),
            carrier,
            &Mat4::translation(5.0, 5.0, -1.0),
        )
        .unwrap();
        let lateral = remus_topology::explorer::solid_faces(k.topo(), carrier)
            .unwrap()
            .into_iter()
            .find(|&face| {
                matches!(
                    k.topo().face(face).unwrap().surface(),
                    FaceSurface::Cylinder(_)
                )
            })
            .unwrap();
        let sheet = remus_operations::sew::make_sheet_body(k.topo_mut(), &[lateral]).unwrap();
        (solid_id_to_u32(blank), shell_id_to_u32(sheet))
    }

    fn planar_sheet_handles(k: &mut RemusKernel) -> (u32, u32) {
        let blank = remus_operations::primitives::make_box(k.topo_mut(), 10.0, 10.0, 10.0).unwrap();
        let points = [
            Point3::new(-2.0, -2.0, 5.0),
            Point3::new(12.0, -2.0, 5.0),
            Point3::new(12.0, 12.0, 5.0),
            Point3::new(-2.0, 12.0, 5.0),
        ];
        let wire = make_polygon_wire(k.topo_mut(), &points, TOL).unwrap();
        let face = k.topo_mut().add_face(Face::new(
            wire,
            Vec::new(),
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 5.0,
            },
        ));
        let sheet = remus_operations::sew::make_sheet_body(k.topo_mut(), &[face]).unwrap();
        (solid_id_to_u32(blank), shell_id_to_u32(sheet))
    }

    fn perpendicular_sheet_handles(k: &mut RemusKernel) -> (u32, u32) {
        let make_sheet = |k: &mut RemusKernel, points: [Point3; 4], normal: Vec3, d: f64| {
            let wire = make_polygon_wire(k.topo_mut(), &points, TOL).unwrap();
            let face = k.topo_mut().add_face(Face::new(
                wire,
                Vec::new(),
                FaceSurface::Plane { normal, d },
            ));
            shell_id_to_u32(remus_operations::sew::make_sheet_body(k.topo_mut(), &[face]).unwrap())
        };
        let horizontal = make_sheet(
            k,
            [
                Point3::new(-2.0, -2.0, 0.0),
                Point3::new(2.0, -2.0, 0.0),
                Point3::new(2.0, 2.0, 0.0),
                Point3::new(-2.0, 2.0, 0.0),
            ],
            Vec3::new(0.0, 0.0, 1.0),
            0.0,
        );
        let vertical = make_sheet(
            k,
            [
                Point3::new(0.0, -2.0, -2.0),
                Point3::new(0.0, 2.0, -2.0),
                Point3::new(0.0, 2.0, 2.0),
                Point3::new(0.0, -2.0, 2.0),
            ],
            Vec3::new(1.0, 0.0, 0.0),
            0.0,
        );
        (horizontal, vertical)
    }

    fn disjoint_face_handles(k: &mut RemusKernel) -> (u32, u32) {
        let make_face = |k: &mut RemusKernel, points: [Point3; 4], normal: Vec3| {
            let wire = make_polygon_wire(k.topo_mut(), &points, TOL).unwrap();
            face_id_to_u32(k.topo_mut().add_face(Face::new(
                wire,
                Vec::new(),
                FaceSurface::Plane { normal, d: 0.0 },
            )))
        };
        let horizontal = make_face(
            k,
            [
                Point3::new(0.5, 0.0, 0.0),
                Point3::new(0.5, 10.0, 0.0),
                Point3::new(4.0, 10.0, 0.0),
                Point3::new(4.0, 0.0, 0.0),
            ],
            Vec3::new(0.0, 0.0, -1.0),
        );
        let vertical = make_face(
            k,
            [
                Point3::new(0.0, 0.0, 0.5),
                Point3::new(0.0, 0.0, 4.0),
                Point3::new(0.0, 10.0, 4.0),
                Point3::new(0.0, 10.0, 0.5),
            ],
            Vec3::new(-1.0, 0.0, 0.0),
        );
        (horizontal, vertical)
    }

    #[test]
    fn direct_and_batch_face_face_blends_match_with_and_without_hold_line() {
        let mut signatures = Vec::new();
        for use_hold in [false, true] {
            for batch in [false, true] {
                let mut kernel = RemusKernel::new();
                let (first, second) = disjoint_face_handles(&mut kernel);
                let sheet = match (use_hold, batch) {
                    (false, false) => kernel.face_face_blend(first, second, 1.0).unwrap(),
                    (false, true) => dispatch(
                        &mut kernel,
                        "faceFaceBlend",
                        serde_json::json!({
                            "firstFace": first,
                            "secondFace": second,
                            "radius": 1.0,
                        }),
                    )["ok"]
                        .as_u64()
                        .unwrap() as u32,
                    (true, false) => kernel
                        .face_face_blend_with_hold_line(
                            first, second, 1.0, first, 1.0, 0.0, 0.0, 1.0, 10.0, 0.0,
                        )
                        .unwrap(),
                    (true, true) => dispatch(
                        &mut kernel,
                        "faceFaceBlendWithHoldLine",
                        serde_json::json!({
                            "firstFace": first,
                            "secondFace": second,
                            "radius": 1.0,
                            "holdFace": first,
                            "startX": 1.0,
                            "startY": 0.0,
                            "startZ": 0.0,
                            "endX": 1.0,
                            "endY": 10.0,
                            "endZ": 0.0,
                        }),
                    )["ok"]
                        .as_u64()
                        .unwrap() as u32,
                };
                let sheet_id = kernel.resolve_shell(sheet).unwrap();
                let report = remus_check::validate::validate_sheet_body(
                    kernel.topo(),
                    sheet_id,
                    &remus_check::validate::ValidateOptions::default(),
                )
                .unwrap();
                assert!(report.is_valid());
                let area =
                    remus_operations::measure::sheet_surface_area(kernel.topo(), sheet_id, 0.01)
                        .unwrap();
                signatures.push((use_hold, batch, (area * 1.0e9).round() as i64));
            }
        }
        assert_eq!(signatures[0].2, signatures[1].2);
        assert_eq!(signatures[2].2, signatures[3].2);
        assert_eq!(signatures[0].2, signatures[2].2);
    }

    #[test]
    fn batch_v2_face_face_hold_mismatch_is_typed_and_transactional() {
        let mut kernel = RemusKernel::new();
        let (first, second) = disjoint_face_handles(&mut kernel);
        let before = topology_counts(kernel.topo());
        let input = serde_json::json!([{
            "op": "faceFaceBlendWithHoldLine",
            "args": {
                "firstFace": first,
                "secondFace": second,
                "radius": 1.0,
                "holdFace": first,
                "startX": 2.0,
                "startY": 0.0,
                "startZ": 0.0,
                "endX": 2.0,
                "endY": 10.0,
                "endZ": 0.0,
            }
        }]);
        let output: Vec<serde_json::Value> =
            serde_json::from_str(&kernel.execute_batch_v2(&input.to_string())).unwrap();
        assert_eq!(
            output[0]["error"]["details"]["kernelCode"],
            "unsupported-face-face-blend"
        );
        assert_eq!(output[0]["error"]["category"], "unsupported");
        assert_eq!(topology_counts(kernel.topo()), before);
    }

    #[test]
    fn direct_and_batch_split_by_sheet_return_valid_compounds() {
        let mut signatures = Vec::new();
        for batch in [false, true] {
            let mut kernel = RemusKernel::new();
            let (solid, sheet) = cylindrical_sheet_handles(&mut kernel);
            let compound = if batch {
                dispatch(
                    &mut kernel,
                    "splitBySheet",
                    serde_json::json!({"solid": solid, "sheet": sheet}),
                )["ok"]
                    .as_u64()
                    .unwrap() as u32
            } else {
                kernel.split_by_sheet_body(solid, sheet).unwrap()
            };
            let regions = kernel.get_compound_solids(compound).unwrap();
            assert_eq!(regions.len(), 2);
            let volumes: Vec<f64> = regions
                .iter()
                .map(|&region| kernel.volume(region, 0.01).unwrap())
                .collect();
            assert!((volumes.iter().sum::<f64>() - 1000.0).abs() < 1.0e-7);
            signatures.push(
                volumes
                    .into_iter()
                    .map(|volume| (volume * 1.0e9).round() as i64)
                    .collect::<Vec<_>>(),
            );
        }
        assert_eq!(signatures[0], signatures[1]);
    }

    #[test]
    fn batch_v2_split_by_sheet_preserves_typed_refusal() {
        let mut kernel = RemusKernel::new();
        let blank =
            remus_operations::primitives::make_box(kernel.topo_mut(), 10.0, 10.0, 10.0).unwrap();
        let face = remus_topology::explorer::solid_faces(kernel.topo(), blank).unwrap()[0];
        let sheet = remus_operations::sew::make_sheet_body(kernel.topo_mut(), &[face]).unwrap();
        let input = serde_json::json!([{
            "op": "splitBySheet",
            "args": {
                "solid": solid_id_to_u32(blank),
                "sheet": shell_id_to_u32(sheet),
            }
        }]);
        let output: Vec<serde_json::Value> =
            serde_json::from_str(&kernel.execute_batch_v2(&input.to_string())).unwrap();
        assert_eq!(
            output[0]["error"]["details"]["kernelCode"],
            "unsupported_sheet_split"
        );
        assert_eq!(output[0]["error"]["category"], "unsupported");
    }

    #[test]
    fn direct_and_batch_trim_sheet_by_solid_match_for_both_sides() {
        let mut signatures = Vec::new();
        for batch in [false, true] {
            for keep_inside in [true, false] {
                let mut kernel = RemusKernel::new();
                let (solid, sheet) = planar_sheet_handles(&mut kernel);
                let trimmed = if batch {
                    dispatch(
                        &mut kernel,
                        "trimSheetBySolid",
                        serde_json::json!({
                            "sheet": sheet,
                            "solid": solid,
                            "keepInside": keep_inside,
                        }),
                    )["ok"]
                        .as_u64()
                        .unwrap() as u32
                } else {
                    kernel
                        .trim_sheet_by_solid_body(sheet, solid, keep_inside)
                        .unwrap()
                };
                let sheet_id = kernel.resolve_shell(trimmed).unwrap();
                let area =
                    remus_operations::measure::sheet_surface_area(kernel.topo(), sheet_id, 1.0e-3)
                        .unwrap();
                let report = remus_check::validate::validate_sheet_body(
                    kernel.topo(),
                    sheet_id,
                    &remus_check::validate::ValidateOptions::default(),
                )
                .unwrap();
                assert!(report.is_valid(), "{:#?}", report.issues);
                signatures.push((keep_inside, (area * 1.0e9).round() as i64));
            }
        }
        assert_eq!(signatures[0], (true, 100_000_000_000));
        assert_eq!(signatures[1], (false, 96_000_000_000));
        assert_eq!(&signatures[..2], &signatures[2..]);
    }

    #[test]
    fn batch_v2_trim_sheet_by_solid_preserves_typed_refusal() {
        let mut kernel = RemusKernel::new();
        let blank =
            remus_operations::primitives::make_box(kernel.topo_mut(), 10.0, 10.0, 10.0).unwrap();
        let face = remus_topology::explorer::solid_faces(kernel.topo(), blank).unwrap()[0];
        let sheet = remus_operations::sew::make_sheet_body(kernel.topo_mut(), &[face]).unwrap();
        let input = serde_json::json!([{
            "op": "trimSheetBySolid",
            "args": {
                "solid": solid_id_to_u32(blank),
                "sheet": shell_id_to_u32(sheet),
                "keepInside": true,
            }
        }]);
        let output: Vec<serde_json::Value> =
            serde_json::from_str(&kernel.execute_batch_v2(&input.to_string())).unwrap();
        assert_eq!(
            output[0]["error"]["details"]["kernelCode"],
            "unsupported_sheet_trim"
        );
        assert_eq!(output[0]["error"]["category"], "unsupported");
    }

    #[test]
    fn direct_and_batch_planar_sheet_trims_match() {
        let mut signatures = Vec::new();
        for batch in [false, true] {
            let mut kernel = RemusKernel::new();
            let (target, tool) = perpendicular_sheet_handles(&mut kernel);
            let one_way = if batch {
                dispatch(
                    &mut kernel,
                    "trimSheetBySheet",
                    serde_json::json!({
                        "target": target,
                        "tool": tool,
                        "keepPositive": true,
                    }),
                )["ok"]
                    .as_u64()
                    .unwrap() as u32
            } else {
                kernel.trim_sheet_by_sheet_body(target, tool, true).unwrap()
            };
            let one_way_id = kernel.resolve_shell(one_way).unwrap();
            let one_way_area =
                remus_operations::measure::sheet_surface_area(kernel.topo(), one_way_id, 1.0e-3)
                    .unwrap();

            let mut kernel = RemusKernel::new();
            let (sheet_a, sheet_b) = perpendicular_sheet_handles(&mut kernel);
            let mutual = if batch {
                dispatch(
                    &mut kernel,
                    "mutualTrimSheets",
                    serde_json::json!({
                        "sheetA": sheet_a,
                        "sheetB": sheet_b,
                        "keepAPositive": true,
                        "keepBPositive": false,
                    }),
                )["ok"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|value| value.as_u64().unwrap() as u32)
                    .collect::<Vec<_>>()
            } else {
                kernel
                    .mutual_trim_sheets_body(sheet_a, sheet_b, true, false)
                    .unwrap()
            };
            let mutual_areas: Vec<i64> = mutual
                .into_iter()
                .map(|sheet| {
                    let sheet_id = kernel.resolve_shell(sheet).unwrap();
                    let area = remus_operations::measure::sheet_surface_area(
                        kernel.topo(),
                        sheet_id,
                        1.0e-3,
                    )
                    .unwrap();
                    (area * 1.0e9).round() as i64
                })
                .collect();
            signatures.push(((one_way_area * 1.0e9).round() as i64, mutual_areas));
        }
        assert_eq!(signatures[0], (8_000_000_000, vec![8_000_000_000; 2]));
        assert_eq!(signatures[0], signatures[1]);
    }

    #[test]
    fn batch_v2_mutual_sheet_trim_preserves_typed_refusal() {
        let mut kernel = RemusKernel::new();
        let (sheet, _) = perpendicular_sheet_handles(&mut kernel);
        let input = serde_json::json!([{
            "op": "mutualTrimSheets",
            "args": {
                "sheetA": sheet,
                "sheetB": sheet,
                "keepAPositive": true,
                "keepBPositive": false,
            }
        }]);
        let output: Vec<serde_json::Value> =
            serde_json::from_str(&kernel.execute_batch_v2(&input.to_string())).unwrap();
        assert_eq!(
            output[0]["error"]["details"]["kernelCode"],
            "unsupported_sheet_trim"
        );
        assert_eq!(output[0]["error"]["category"], "unsupported");
    }

    fn batch_solid_handle(result: &serde_json::Value, label: &str) -> u32 {
        result
            .get("ok")
            .and_then(serde_json::Value::as_u64)
            .unwrap_or_else(|| panic!("{label}: expected an ok solid handle, got {result}"))
            as u32
    }

    fn assert_batch_solid_geometry(k: &RemusKernel, handle: u32, label: &str) {
        let solid = k.resolve_solid(handle).unwrap();
        let shell = k
            .topo
            .shell(k.topo.solid(solid).unwrap().outer_shell())
            .unwrap();
        remus_topology::validation::validate_shell_closed(shell, &k.topo)
            .unwrap_or_else(|error| panic!("{label}: solid must be closed: {error:?}"));
        remus_topology::validation::validate_shell_manifold(shell, &k.topo)
            .unwrap_or_else(|error| panic!("{label}: solid must be manifold: {error:?}"));

        let coarse = remus_operations::measure::solid_volume(&k.topo, solid, 0.25).unwrap();
        let fine = remus_operations::measure::solid_volume(&k.topo, solid, 0.05).unwrap();
        assert!(fine > 0.0, "{label}: volume must be positive, got {fine}");
        assert!(
            (coarse - fine).abs() / fine < 0.02,
            "{label}: volume must converge under mesh refinement: coarse={coarse}, fine={fine}"
        );
    }

    fn cylinder_cone_shoulder_handles(k: &mut RemusKernel) -> (u32, u32) {
        let cylinder = remus_operations::primitives::make_cylinder(k.topo_mut(), 3.0, 5.0).unwrap();
        let cone = remus_operations::primitives::make_cone(k.topo_mut(), 3.0, 1.0, 4.0).unwrap();
        remus_operations::transform::transform_solid(
            k.topo_mut(),
            cone,
            &Mat4::translation(0.0, 0.0, 5.0),
        )
        .unwrap();
        let solid = remus_operations::boolean::boolean(
            k.topo_mut(),
            remus_operations::boolean::BooleanOp::Fuse,
            cylinder,
            cone,
        )
        .unwrap();
        let adjacency = k.topo().build_adjacency(solid).unwrap();
        let shoulder = remus_topology::explorer::solid_edges(k.topo(), solid)
            .unwrap()
            .into_iter()
            .find(|edge| {
                let faces = adjacency.faces_for_edge(*edge);
                faces.len() == 2
                    && matches!(
                        (
                            k.topo().face(faces[0]).unwrap().surface(),
                            k.topo().face(faces[1]).unwrap().surface(),
                        ),
                        (FaceSurface::Cylinder(_), FaceSurface::Cone(_))
                            | (FaceSurface::Cone(_), FaceSurface::Cylinder(_))
                    )
            })
            .expect("fused body must retain its cylinder-cone shoulder");
        (solid_id_to_u32(solid), edge_id_to_u32(shoulder))
    }

    fn wire_perimeter(k: &RemusKernel, wire_handle: u32) -> f64 {
        let wid = k.resolve_wire(wire_handle).unwrap();
        remus_operations::measure::wire_length(&k.topo, wid).unwrap()
    }

    // ── Closed-rim chamfer fixture (shared by both entry points) ──
    //
    // The flange rim from OpenZCAD, reduced: a cylinder whose end cap is
    // bounded by ONE closed circular edge. The v1 flat-bevel engine is
    // planar-only and fails it ("cannot normalize zero vector"); only the v2
    // fallback inside `try_chamfer` can build it. Both the single-call binding
    // and the batch dispatch must therefore reach that fallback.

    const RIM_R: f64 = 45.0;
    const RIM_H: f64 = 10.0;

    /// Cylinder solid handle plus the handles of its two closed rim circles.
    fn rim_cylinder(k: &mut RemusKernel) -> (u32, Vec<u32>) {
        use remus_topology::explorer::solid_faces;

        let cyl = remus_operations::primitives::make_cylinder(k.topo_mut(), RIM_R, RIM_H).unwrap();
        let topo = &k.topo;
        let mut rims = Vec::new();
        for fid in solid_faces(topo, cyl).unwrap() {
            let f = topo.face(fid).unwrap();
            for wid in std::iter::once(f.outer_wire()).chain(f.inner_wires().iter().copied()) {
                for oe in topo.wire(wid).unwrap().edges() {
                    let ed = topo.edge(oe.edge()).unwrap();
                    if ed.start() == ed.end()
                        && ed.curve().type_tag() == "circle"
                        && !rims.contains(&oe.edge())
                    {
                        rims.push(oe.edge());
                    }
                }
            }
        }
        assert_eq!(rims.len(), 2, "a cylinder has two closed rim circles");
        (
            solid_id_to_u32(cyl),
            rims.into_iter()
                .map(crate::handles::edge_id_to_u32)
                .collect(),
        )
    }

    /// Material left after a symmetric chamfer of setback `d` on a rim of
    /// radius `RIM_R`, by Pappus: the right triangle (legs `d`, `d`, area
    /// `d²/2`) revolved about the axis at centroid radius `RIM_R − d/3`.
    fn rim_chamfer_volume(d: f64) -> f64 {
        let full = std::f64::consts::PI * RIM_R * RIM_R * RIM_H;
        full - 0.5 * d * d * std::f64::consts::TAU * (RIM_R - d / 3.0)
    }

    fn assert_complete_evolution(payload: &crate::types::FaceEvolutionPayloadV1) {
        let source: HashSet<u32> = payload.source.faces.iter().copied().collect();
        let result: HashSet<u32> = payload.result.faces.iter().copied().collect();
        let accounted_sources: HashSet<u32> = payload
            .evolution
            .modified
            .iter()
            .map(|claim| claim.source)
            .chain(payload.evolution.deleted.iter().copied())
            .chain(payload.evolution.unresolved_sources.iter().copied())
            .collect();
        let accounted_results: HashSet<u32> = payload
            .evolution
            .modified
            .iter()
            .chain(&payload.evolution.generated)
            .flat_map(|claim| claim.results.iter().copied())
            .chain(
                payload
                    .evolution
                    .unresolved_results
                    .iter()
                    .map(|claim| claim.result),
            )
            .collect();
        assert_eq!(accounted_sources, source);
        assert_eq!(accounted_results, result);
    }

    #[test]
    fn fillet_evolution_payload_covers_single_and_multi_edge_boxes() {
        for edge_slots in [&[0_usize][..], &[0_usize, 2][..]] {
            let mut kernel = RemusKernel::new();
            let solid = kernel.make_box_solid(10.0, 10.0, 10.0).unwrap();
            let edges = kernel.get_solid_edges(solid).unwrap();
            let selected: Vec<u32> = edge_slots.iter().map(|&slot| edges[slot]).collect();
            let payload = kernel
                .fillet_with_evolution_impl(solid, selected, 1.0)
                .unwrap();

            assert_eq!(payload.schema_version, 1);
            assert_eq!(payload.source.solid, solid);
            assert_eq!(
                payload.evolution.provenance,
                crate::types::EvolutionProvenanceV1::Construction
            );
            assert!(payload.evolution.deleted.is_empty());
            assert!(payload.evolution.unresolved_sources.is_empty());
            assert!(payload.evolution.unresolved_results.is_empty());
            let generated: HashSet<u32> = payload
                .evolution
                .generated
                .iter()
                .flat_map(|claim| claim.results.iter().copied())
                .collect();
            assert_eq!(generated.len(), edge_slots.len());
            assert_complete_evolution(&payload);
        }
    }

    /// The binding must not impose a ceiling of its own on how many edge
    /// handles a selection carries, and repeated handles — how face-adjacency
    /// selections come out of JS — must be collapsed, not refused.
    #[test]
    fn fillet_v2_binding_takes_a_repeated_selection_past_the_old_handle_cap() {
        let mut kernel = RemusKernel::new();
        let solid = kernel.make_box_solid(10.0, 10.0, 10.0).unwrap();
        let edges = kernel.get_solid_edges(solid).unwrap();
        let selection: Vec<u32> = std::iter::repeat_n(edges[0], 300).collect();

        let filleted = kernel.fillet_v2(solid, selection, 1.0).unwrap();

        let solid_id = kernel.resolve_solid(filleted).unwrap();
        let faces = remus_topology::explorer::solid_faces(&kernel.topo, solid_id)
            .unwrap()
            .len();
        let volume = remus_operations::measure::solid_volume(&kernel.topo, solid_id, 0.01).unwrap();
        assert!(faces > 6, "fillet must add a face, got {faces}");
        assert!(
            volume < 1000.0,
            "convex fillet must remove material, got {volume}"
        );
    }

    #[test]
    fn cylinder_cone_fillet_matches_direct_and_batch_wasm_routes() {
        let mut direct = RemusKernel::new();
        let (solid, shoulder) = cylinder_cone_shoulder_handles(&mut direct);
        let direct_result = direct.fillet_v2(solid, vec![shoulder], 0.25).unwrap();
        assert_batch_solid_geometry(&direct, direct_result, "direct cylinder-cone fillet");
        let direct_volume = remus_operations::measure::solid_volume(
            direct.topo(),
            direct.resolve_solid(direct_result).unwrap(),
            0.01,
        )
        .unwrap();

        let mut batch = RemusKernel::new();
        let (solid, shoulder) = cylinder_cone_shoulder_handles(&mut batch);
        let response = dispatch(
            &mut batch,
            "filletV2",
            serde_json::json!({ "solid": solid, "edges": [shoulder], "radius": 0.25 }),
        );
        let batch_result = batch_solid_handle(&response, "batch cylinder-cone fillet");
        assert_batch_solid_geometry(&batch, batch_result, "batch cylinder-cone fillet");
        let batch_volume = remus_operations::measure::solid_volume(
            batch.topo(),
            batch.resolve_solid(batch_result).unwrap(),
            0.01,
        )
        .unwrap();

        assert!(
            (direct_volume - batch_volume).abs() / direct_volume < 1.0e-9,
            "direct and batch paths diverged: {direct_volume} vs {batch_volume}"
        );
    }

    #[test]
    fn all_edge_box_vertex_blend_matches_direct_and_batch_wasm_routes() {
        let run = |batch_route: bool| {
            let mut kernel = RemusKernel::new();
            let solid = kernel.make_box_solid(12.0, 10.0, 8.0).unwrap();
            let edges = kernel.get_solid_edges(solid).unwrap();
            assert_eq!(edges.len(), 12);
            let result = if batch_route {
                let response = dispatch(
                    &mut kernel,
                    "filletV2",
                    serde_json::json!({ "solid": solid, "edges": edges, "radius": 0.5 }),
                );
                batch_solid_handle(&response, "batch all-edge box fillet")
            } else {
                kernel.fillet_v2(solid, edges, 0.5).unwrap()
            };
            assert_batch_solid_geometry(&kernel, result, "all-edge box fillet");
            let result_id = kernel.resolve_solid(result).unwrap();
            let faces = remus_topology::explorer::solid_faces(kernel.topo(), result_id).unwrap();
            assert_eq!(
                faces
                    .iter()
                    .filter(|&&face| matches!(
                        kernel.topo().face(face).unwrap().surface(),
                        FaceSurface::Sphere(_)
                    ))
                    .count(),
                8
            );
            remus_operations::measure::solid_volume(kernel.topo(), result_id, 0.01).unwrap()
        };

        let direct_volume = run(false);
        let batch_volume = run(true);
        assert!(
            (direct_volume - batch_volume).abs() / direct_volume < 1.0e-9,
            "direct and batch paths diverged: {direct_volume} vs {batch_volume}"
        );
    }

    #[test]
    fn resize_blend_bindings_preserve_v1_evolution_contract() {
        let mut kernel = RemusKernel::new();
        let sharp = kernel.make_box_solid(10.0, 10.0, 10.0).unwrap();
        let edge = kernel.get_solid_edges(sharp).unwrap()[0];
        let fillet = kernel
            .fillet_with_evolution_impl(sharp, vec![edge], 1.0)
            .unwrap();
        let bands: HashSet<u32> = fillet
            .evolution
            .generated
            .iter()
            .flat_map(|claim| claim.results.iter().copied())
            .collect();
        assert_eq!(bands.len(), 1);
        let band = *bands.iter().next().unwrap();

        let grouped = dispatch(
            &mut kernel,
            "getBlendRegion",
            serde_json::json!({ "solid": fillet.result.solid, "face": band }),
        );
        assert_eq!(grouped["ok"]["faces"], serde_json::json!([band]));
        assert_eq!(grouped["ok"]["radius"].as_f64(), Some(1.0));

        let resized = kernel
            .resize_blend_with_evolution_impl(fillet.result.solid, band, 1.0, 2.0)
            .unwrap();
        assert_eq!(resized.schema_version, 1);
        assert_eq!(
            resized.evolution.provenance,
            crate::types::EvolutionProvenanceV1::Construction
        );
        assert!(resized.evolution.deleted.contains(&band));
        assert_complete_evolution(&resized);

        let mut direct_kernel = RemusKernel::new();
        let sharp = direct_kernel.make_box_solid(10.0, 10.0, 10.0).unwrap();
        let edge = direct_kernel.get_solid_edges(sharp).unwrap()[0];
        let fillet = direct_kernel
            .fillet_with_evolution_impl(sharp, vec![edge], 1.0)
            .unwrap();
        let band = fillet.evolution.generated[0].results[0];
        let result = direct_kernel
            .resize_blend_binding(fillet.result.solid, band, 1.0, 0.0)
            .unwrap();
        assert_eq!(direct_kernel.get_solid_faces(result).unwrap().len(), 6);
    }

    #[test]
    fn fillet_and_chamfer_evolution_cover_cylinder_rims() {
        let mut fillet_kernel = RemusKernel::new();
        let (fillet_solid, fillet_rims) = rim_cylinder(&mut fillet_kernel);
        let fillet = fillet_kernel
            .fillet_with_evolution_impl(fillet_solid, vec![fillet_rims[0]], 2.0)
            .unwrap();
        assert_eq!(
            fillet.evolution.provenance,
            crate::types::EvolutionProvenanceV1::Construction
        );
        assert!(!fillet.evolution.generated.is_empty());
        assert_complete_evolution(&fillet);

        let mut chamfer_kernel = RemusKernel::new();
        let (chamfer_solid, chamfer_rims) = rim_cylinder(&mut chamfer_kernel);
        let chamfer = chamfer_kernel
            .chamfer_with_evolution_impl(chamfer_solid, vec![chamfer_rims[0]], 2.0)
            .unwrap();
        assert_eq!(
            chamfer.evolution.provenance,
            crate::types::EvolutionProvenanceV1::Construction
        );
        assert!(!chamfer.evolution.generated.is_empty());
        assert_complete_evolution(&chamfer);
    }

    #[test]
    fn chamfer_evolution_payload_covers_box_bevels() {
        let mut kernel = RemusKernel::new();
        let solid = kernel.make_box_solid(10.0, 10.0, 10.0).unwrap();
        let edge = kernel.get_solid_edges(solid).unwrap()[0];
        let payload = kernel
            .chamfer_with_evolution_impl(solid, vec![edge], 1.0)
            .unwrap();
        assert_eq!(
            payload.evolution.provenance,
            crate::types::EvolutionProvenanceV1::Construction
        );
        let bevels: HashSet<u32> = payload
            .evolution
            .generated
            .iter()
            .flat_map(|claim| claim.results.iter().copied())
            .collect();
        assert_eq!(bevels.len(), 1);
        assert_complete_evolution(&payload);
    }

    #[test]
    fn chamfer_distance_angle_evolution_matches_plain_geometry() {
        // The evolution variant must return the SAME exact bevel the plain
        // entry point builds, plus construction history. Pinned against the
        // closed form: a 60° bevel of depth 2 on one edge of a 10³ box cuts
        // a triangular prism of legs 2 and 2·tan60° along the 10-long edge.
        let angle = std::f64::consts::FRAC_PI_3;
        let expected = 1000.0 - (2.0 * 2.0 * angle.tan() / 2.0) * 10.0;

        let mut plain = RemusKernel::new();
        let plain_solid = plain.make_box_solid(10.0, 10.0, 10.0).unwrap();
        let plain_edge = plain.get_solid_edges(plain_solid).unwrap()[0];
        let plain_result = plain
            .chamfer_distance_angle(plain_solid, vec![plain_edge], 2.0, angle)
            .unwrap();
        let plain_volume = plain.volume(plain_result, 0.1).unwrap();
        assert!((plain_volume - expected).abs() < 1e-6);

        let mut kernel = RemusKernel::new();
        let solid = kernel.make_box_solid(10.0, 10.0, 10.0).unwrap();
        let edge = kernel.get_solid_edges(solid).unwrap()[0];
        let payload = kernel
            .chamfer_distance_angle_with_evolution_impl(solid, vec![edge], 2.0, angle)
            .unwrap();
        let volume = kernel.volume(payload.result.solid, 0.1).unwrap();
        assert!((volume - plain_volume).abs() < 1e-9);
        assert_eq!(
            payload.evolution.provenance,
            crate::types::EvolutionProvenanceV1::Construction
        );
        let bevels: HashSet<u32> = payload
            .evolution
            .generated
            .iter()
            .flat_map(|claim| claim.results.iter().copied())
            .collect();
        assert_eq!(bevels.len(), 1);
        assert_complete_evolution(&payload);
    }

    /// Which JS entry point ran the chamfer. Both must reach the same engine
    /// chain (`try_chamfer`: v1, roll back, then v2).
    #[derive(Clone, Copy)]
    enum Entry {
        /// The single-call `chamfer` binding.
        Binding,
        /// The `"chamfer"` op inside `executeBatch`.
        Batch,
    }

    impl Entry {
        const fn label(self) -> &'static str {
            match self {
                Self::Binding => "binding",
                Self::Batch => "batch",
            }
        }
    }

    /// Chamfer one edge through `entry`, returning the result solid handle.
    fn chamfer_via(k: &mut RemusKernel, entry: Entry, solid: u32, edge: u32, d: f64) -> u32 {
        match entry {
            Entry::Binding => k.chamfer_solid(solid, vec![edge], d).unwrap(),
            Entry::Batch => {
                let out = dispatch(
                    k,
                    "chamfer",
                    serde_json::json!({ "solid": solid, "edges": [edge], "distance": d }),
                );
                assert!(
                    out.get("error").is_none(),
                    "batch chamfer d={d} errored: {out}"
                );
                out["ok"].as_u64().unwrap() as u32
            }
        }
    }

    /// Assert the chamfered solid is a closed, manifold B-Rep whose mesh is
    /// also watertight, and whose volume matches the analytic ring wedge.
    /// A closed B-Rep can still tessellate open, so both are checked.
    /// Returns the measured volume so callers can compare entry points.
    fn assert_rim_chamfer_ok(k: &RemusKernel, handle: u32, d: f64, label: &str) -> f64 {
        let sid = k.resolve_solid(handle).unwrap();
        let shell = k
            .topo
            .shell(k.topo.solid(sid).unwrap().outer_shell())
            .unwrap();
        remus_topology::validation::validate_shell_closed(shell, &k.topo)
            .unwrap_or_else(|e| panic!("{label}: chamfered solid must be closed: {e:?}"));
        remus_topology::validation::validate_shell_manifold(shell, &k.topo)
            .unwrap_or_else(|e| panic!("{label}: chamfered solid must be manifold: {e:?}"));

        let mesh =
            remus_operations::tessellate::tessellate_solid_with_tolerance(&k.topo, sid, 0.01, 0.1)
                .unwrap();
        let quality = remus_operations::tessellate::welded_mesh_quality(&mesh);
        assert!(
            quality.is_watertight(),
            "{label}: tessellation must be watertight ({} boundary, {} non-manifold edges)",
            quality.boundary_edges,
            quality.non_manifold_edges
        );

        let vol = remus_operations::measure::solid_volume(&k.topo, sid, 0.02).unwrap();
        let want = rim_chamfer_volume(d);
        assert!(
            (vol - want).abs() / want < 1e-6,
            "{label}: volume {vol} vs Pappus {want}"
        );
        vol
    }

    #[test]
    fn both_entry_points_chamfer_a_closed_rim_identically() {
        // The batch arm used to call `remus_operations::chamfer::chamfer`
        // directly, skipping the v2 fallback that `try_chamfer` provides — so
        // this exact geometry errored through `executeBatch` ("cannot normalize
        // zero vector") while succeeding through the single-call binding.
        // Asserting the analytic volume, not merely `Ok`, is what makes this
        // guard the fix; asserting the two agree is the property that broke.
        for d in [0.5_f64, 1.5] {
            for rim_index in 0..2 {
                let mut volumes = Vec::new();
                for entry in [Entry::Binding, Entry::Batch] {
                    let mut k = RemusKernel::new();
                    let (cyl, rims) = rim_cylinder(&mut k);
                    let out = chamfer_via(&mut k, entry, cyl, rims[rim_index], d);
                    let label = format!("{} d={d} rim={rim_index}", entry.label());
                    volumes.push(assert_rim_chamfer_ok(&k, out, d, &label));
                }
                assert!(
                    (volumes[0] - volumes[1]).abs() < 1e-9,
                    "d={d} rim={rim_index}: entry points disagree: \
                     binding {} vs batch {}",
                    volumes[0],
                    volumes[1]
                );
            }
        }
    }

    #[test]
    fn both_entry_points_agree_on_a_planar_box_edge() {
        // The case the v1 flat-bevel engine builds on its own: routing the
        // batch arm through the fallback chain must leave it unchanged.
        // A 1×1 bevel along one 10-long edge removes 0.5 · 1² · 10 = 5.
        let d = 1.0;
        let mut volumes = Vec::new();
        for entry in [Entry::Binding, Entry::Batch] {
            let mut k = RemusKernel::new();
            let cube =
                remus_operations::primitives::make_box(k.topo_mut(), 10.0, 10.0, 10.0).unwrap();
            let edge = first_box_edge(&k, cube);
            let out = chamfer_via(&mut k, entry, solid_id_to_u32(cube), edge, d);
            let vol = k.volume(out, 0.05).unwrap();
            assert!(
                (vol - 995.0).abs() < 0.05,
                "{}: chamfered box volume {vol}, expected ~995",
                entry.label()
            );
            volumes.push(vol);
        }
        assert!(
            (volumes[0] - volumes[1]).abs() < 1e-9,
            "entry points disagree: binding {} vs batch {}",
            volumes[0],
            volumes[1]
        );
    }

    fn first_box_edge(k: &RemusKernel, solid: remus_topology::solid::SolidId) -> u32 {
        let topo = &k.topo;
        let shell = topo
            .shell(topo.solid(solid).unwrap().outer_shell())
            .unwrap();
        let face = topo.face(shell.faces()[0]).unwrap();
        let wire = topo.wire(face.outer_wire()).unwrap();
        crate::handles::edge_id_to_u32(wire.edges()[0].edge())
    }

    #[test]
    fn multi_section_sweep_lofts_circles_along_line() {
        let mut k = RemusKernel::new();
        let big = k.make_circle_face(10.0, 24).unwrap();
        let small = k.make_circle_face(5.0, 24).unwrap();
        // Degree-1 line spine from the origin to (0, 0, 50).
        let solid = k
            .multi_section_sweep(
                vec![big, small],
                vec![0.0, 1.0],
                1,
                vec![0.0, 0.0, 1.0, 1.0],
                vec![0.0, 0.0, 0.0, 0.0, 0.0, 50.0],
                vec![1.0, 1.0],
                true,
            )
            .unwrap();
        let vol = k.volume(solid, 0.5).unwrap();
        assert!(
            vol > 0.0,
            "tapered tube should have positive volume, got {vol}"
        );
        // (Validation paths — <2 sections, length mismatch, out-of-range param —
        // are covered by the operations-layer tests; the error path can't be
        // exercised here because JsError can't be constructed off-wasm.)
    }

    #[test]
    fn multi_section_sweep_batch_accepts_analytic_line_spine() {
        let mut k = RemusKernel::new();
        let big = k.make_circle_face(10.0, 24).unwrap();
        let small = k.make_circle_face(5.0, 24).unwrap();
        let spine = k.make_line_edge(0.0, 0.0, 0.0, 0.0, 0.0, 50.0).unwrap();
        let out = dispatch(
            &mut k,
            "multiSectionSweep",
            serde_json::json!({
                "faces": [big, small],
                "params": [0.0, 1.0],
                "spineEdge": spine,
                "ruled": true,
            }),
        );
        let solid = batch_solid_handle(&out, "multiSectionSweep with Line spine");
        assert_batch_solid_geometry(&k, solid, "multiSectionSweep with Line spine");
    }

    #[test]
    fn guided_sweep_produces_solid() {
        let mut k = RemusKernel::new();
        let profile = k.make_circle_face(2.0, 24).unwrap();
        // Spine: line (0,0,0)→(0,0,20). Aux: parallel guide offset +10 in X.
        let solid = k
            .guided_sweep(
                profile,
                1,
                vec![0.0, 0.0, 1.0, 1.0],
                vec![0.0, 0.0, 0.0, 0.0, 0.0, 20.0],
                vec![1.0, 1.0],
                1,
                vec![0.0, 0.0, 1.0, 1.0],
                vec![10.0, 0.0, 0.0, 10.0, 0.0, 20.0],
                vec![1.0, 1.0],
            )
            .unwrap();
        let vol = k.volume(solid, 0.5).unwrap();
        assert!(vol > 0.0, "guided sweep volume, got {vol}");
    }

    #[test]
    fn guided_sweep_batch_accepts_analytic_line_spine_and_guide() {
        let mut k = RemusKernel::new();
        let profile = k.make_circle_face(2.0, 24).unwrap();
        let mk_line =
            |k: &mut RemusKernel, x: f64| k.make_line_edge(x, 0.0, 0.0, x, 0.0, 20.0).unwrap();
        let spine = mk_line(&mut k, 0.0);
        let aux = mk_line(&mut k, 10.0);
        let out = dispatch(
            &mut k,
            "guidedSweep",
            serde_json::json!({ "face": profile, "spineEdge": spine, "auxEdge": aux }),
        );
        let solid = batch_solid_handle(&out, "guidedSweep with Line rails");
        assert_batch_solid_geometry(&k, solid, "guidedSweep with Line rails");
    }

    #[test]
    fn sweep_batch_accepts_analytic_line_path() {
        let mut k = RemusKernel::new();
        let profile = k.make_rectangle(2.0, 3.0).unwrap();
        let path = k.make_line_edge(0.0, 0.0, 0.0, 0.0, 0.0, 12.0).unwrap();
        let out = dispatch(
            &mut k,
            "sweep",
            serde_json::json!({"face": profile, "pathEdge": path}),
        );
        let solid = batch_solid_handle(&out, "sweep with Line path");
        assert_batch_solid_geometry(&k, solid, "sweep with Line path");
    }

    #[test]
    fn nonplanar_annulus_sweep_matches_direct_and_batch_contracts() {
        let mut direct = RemusKernel::new();
        let direct_profile = saddle_annulus_profile(&mut direct);
        let direct_solid = direct
            .sweep_face(
                direct_profile,
                1,
                vec![0.0, 0.0, 1.0, 1.0],
                vec![0.0, 0.0, 0.0, 0.0, 0.0, 6.0],
                vec![1.0, 1.0],
            )
            .unwrap();
        let direct_volume = assert_saddle_annulus_sweep(&direct, direct_solid, "direct sweep");

        let mut batch = RemusKernel::new();
        let batch_profile = saddle_annulus_profile(&mut batch);
        let path = batch.make_line_edge(0.0, 0.0, 0.0, 0.0, 0.0, 6.0).unwrap();
        let result = dispatch(
            &mut batch,
            "sweep",
            serde_json::json!({"face": batch_profile, "pathEdge": path}),
        );
        let batch_solid = batch_solid_handle(&result, "non-planar annulus sweep");
        let batch_volume = assert_saddle_annulus_sweep(&batch, batch_solid, "batch sweep");

        assert!((direct_volume - batch_volume).abs() < 1e-9);
    }

    /// B12 annular-Coons cell: hexagon-outer / iso-rect-hole saddle profile.
    /// The carrier comes from the shared cap builder so the hole loop sits
    /// at exactly the carrier-evaluated positions the certifier requires.
    fn hexagon_annulus_profile(k: &mut RemusKernel) -> u32 {
        const OUTER_XY: [[f64; 2]; 6] = [
            [-2.0, -1.0],
            [0.0, -2.0],
            [2.0, -1.0],
            [2.0, 1.0],
            [0.0, 2.0],
            [-2.0, 1.0],
        ];
        let corners: Vec<Point3> = OUTER_XY
            .iter()
            .map(|&[x, y]| Point3::new(x, y, 0.1 * x * y))
            .collect();
        let carrier = remus_operations::nonplanar_ring_surface(&corners).unwrap();
        // Wound opposite the outer boundary per B-Rep convention.
        let hole_pts: Vec<Point3> = [(0.55, 0.55), (0.55, 0.8), (0.8, 0.8), (0.8, 0.55)]
            .iter()
            .map(|&(u, v)| carrier.evaluate(u, v))
            .collect();
        let outer = make_polygon_wire(k.topo_mut(), &corners, TOL).unwrap();
        let hole = make_polygon_wire(k.topo_mut(), &hole_pts, TOL).unwrap();
        let face = k
            .topo_mut()
            .add_face(Face::new(outer, vec![hole], FaceSurface::Nurbs(carrier)));
        face_id_to_u32(face)
    }

    fn assert_hexagon_annulus_sweep(k: &RemusKernel, handle: u32, label: &str) -> f64 {
        let solid = k.resolve_solid(handle).unwrap();
        let faces = remus_topology::explorer::solid_faces(k.topo(), solid).unwrap();
        let holed_caps = faces
            .iter()
            .filter(|&&face_id| {
                let face = k.topo().face(face_id).unwrap();
                matches!(face.surface(), FaceSurface::Nurbs(_)) && face.inner_wires().len() == 1
            })
            .count();
        assert_eq!(
            holed_caps, 2,
            "{label}: both n-sided caps must be single trimmed holed faces"
        );

        let report = remus_operations::validate::validate_solid(k.topo(), solid).unwrap();
        assert_eq!(
            report.error_count(),
            0,
            "{label}: invalid solid: {report:?}"
        );
        let mesh = remus_operations::tessellate::tessellate_solid(k.topo(), solid, 0.01).unwrap();
        let quality = remus_operations::tessellate::welded_mesh_quality(&mesh);
        assert!(
            quality.is_watertight(),
            "{label}: mesh has {} boundary and {} non-manifold edges",
            quality.boundary_edges,
            quality.non_manifold_edges
        );

        // Closed form for a straight sweep: length times enclosed chord-polygon
        // area, outer minus hole (outer from literals, hole read back).
        let outer_area: f64 = [
            [-2.0, -1.0],
            [0.0, -2.0],
            [2.0, -1.0],
            [2.0, 1.0],
            [0.0, 2.0],
            [-2.0, 1.0],
        ]
        .iter()
        .zip(
            [
                [0.0, -2.0],
                [2.0, -1.0],
                [2.0, 1.0],
                [0.0, 2.0],
                [-2.0, 1.0],
                [-2.0, -1.0],
            ]
            .iter(),
        )
        .map(|(a, b)| a[0] * b[1] - b[0] * a[1])
        .sum::<f64>()
            / 2.0;
        let outer_area = outer_area.abs();
        // Hole area is read from the RESULT solid's cap hole loop (B-Rep
        // facts), keeping the area math independent of the kernel's volume
        // integration while the classification probes below verify intent.
        let cap_hole: Vec<[f64; 2]> = faces
            .iter()
            .find_map(|&fid| {
                let face = k.topo().face(fid).unwrap();
                if !(matches!(face.surface(), FaceSurface::Nurbs(_))
                    && face.inner_wires().len() == 1)
                {
                    return None;
                }
                Some(
                    k.topo()
                        .wire(face.inner_wires()[0])
                        .unwrap()
                        .edges()
                        .iter()
                        .map(|oe| {
                            let e = k.topo().edge(oe.edge()).unwrap();
                            let p = k.topo().vertex(e.start()).unwrap().point();
                            [p.x(), p.y()]
                        })
                        .collect::<Vec<_>>(),
                )
            })
            .unwrap();
        let hole_area: f64 = cap_hole
            .iter()
            .zip(cap_hole.iter().cycle().skip(1))
            .map(|(a, b)| a[0] * b[1] - b[0] * a[1])
            .sum::<f64>()
            / 2.0;
        let expected = 6.0 * (outer_area - hole_area.abs());
        // The opening must remain void (ray-cast spot check, mirroring the
        // native fixture's classification probes).
        let mid_x = cap_hole.iter().map(|p| p[0]).sum::<f64>() / cap_hole.len() as f64;
        let mid_y = cap_hole.iter().map(|p| p[1]).sum::<f64>() / cap_hole.len() as f64;
        let opening = remus_check::classify::classify_point(
            k.topo(),
            solid,
            Point3::new(mid_x, mid_y, 3.0),
            &remus_check::classify::ClassifyOptions::default(),
        )
        .unwrap();
        assert_eq!(
            opening,
            remus_check::classify::PointClassification::Outside,
            "{label}: the opening was silently capped"
        );
        let volume = remus_operations::measure::solid_volume(k.topo(), solid, 1e-4).unwrap();
        assert!(
            (volume - expected).abs() / expected < 1e-6,
            "{label}: volume {volume} vs closed form {expected}"
        );
        volume
    }

    #[test]
    fn nsided_annulus_sweep_matches_direct_and_batch_contracts() {
        let mut direct = RemusKernel::new();
        let direct_profile = hexagon_annulus_profile(&mut direct);
        let direct_solid = direct
            .sweep_face(
                direct_profile,
                1,
                vec![0.0, 0.0, 1.0, 1.0],
                vec![0.0, 0.0, 0.0, 0.0, 0.0, 6.0],
                vec![1.0, 1.0],
            )
            .unwrap();
        let direct_volume = assert_hexagon_annulus_sweep(&direct, direct_solid, "direct sweep");

        let mut batch = RemusKernel::new();
        let batch_profile = hexagon_annulus_profile(&mut batch);
        let path = batch.make_line_edge(0.0, 0.0, 0.0, 0.0, 0.0, 6.0).unwrap();
        let result = dispatch(
            &mut batch,
            "sweep",
            serde_json::json!({"face": batch_profile, "pathEdge": path}),
        );
        let batch_solid = batch_solid_handle(&result, "n-sided annulus sweep");
        let batch_volume = assert_hexagon_annulus_sweep(&batch, batch_solid, "batch sweep");

        assert!((direct_volume - batch_volume).abs() < 1e-9);
    }

    #[test]
    fn wire_sweep_has_direct_and_batch_measurement_parity() {
        let mut direct = RemusKernel::new();
        let direct_profile = square_wire(&mut direct);
        let direct_path = direct
            .make_line_edge(0.0, 0.0, 0.0, 0.0, 0.0, 12.0)
            .unwrap();
        let direct_solid = direct.sweep_wire(direct_profile, direct_path).unwrap();
        assert!((direct.wire_length(direct_profile).unwrap() - 40.0).abs() < 1e-9);
        assert!((direct.volume(direct_solid, 0.1).unwrap() - 1200.0).abs() < 1e-7);

        let mut batch = RemusKernel::new();
        let batch_profile = square_wire(&mut batch);
        let batch_path = batch.make_line_edge(0.0, 0.0, 0.0, 0.0, 0.0, 12.0).unwrap();
        let length = dispatch(
            &mut batch,
            "wireLength",
            serde_json::json!({ "wire": batch_profile }),
        );
        assert!((length["ok"].as_f64().unwrap() - 40.0).abs() < 1e-9);
        let swept = dispatch(
            &mut batch,
            "sweepWire",
            serde_json::json!({ "profile": batch_profile, "pathEdge": batch_path }),
        );
        let batch_solid = batch_solid_handle(&swept, "sweepWire");
        assert!((batch.volume(batch_solid, 0.1).unwrap() - 1200.0).abs() < 1e-7);
        assert!((batch.wire_length(batch_profile).unwrap() - 40.0).abs() < 1e-9);
    }

    #[test]
    fn pipe_batch_accepts_analytic_line_path() {
        let mut k = RemusKernel::new();
        let profile = k.make_rectangle(2.0, 3.0).unwrap();
        let path = k.make_line_edge(0.0, 0.0, 0.0, 0.0, 0.0, 12.0).unwrap();
        let out = dispatch(
            &mut k,
            "pipe",
            serde_json::json!({"face": profile, "pathEdge": path}),
        );
        let solid = batch_solid_handle(&out, "pipe with Line path");
        assert_batch_solid_geometry(&k, solid, "pipe with Line path");
    }

    #[test]
    fn sweep_with_options_batch_dispatches_all_options() {
        let mut k = RemusKernel::new();
        let profile = k.make_rectangle(2.0, 3.0).unwrap();
        let path = k.make_line_edge(0.0, 0.0, 0.0, 0.0, 0.0, 12.0).unwrap();
        let out = dispatch(
            &mut k,
            "sweepWithOptions",
            serde_json::json!({
                "profile": profile,
                "pathEdge": path,
                "contactMode": "fixed",
                "scaleValues": [0.0, 1.0, 1.0, 0.75],
                "segments": 6,
                "cornerMode": "miter",
            }),
        );
        let solid = batch_solid_handle(&out, "sweepWithOptions");
        assert_batch_solid_geometry(&k, solid, "sweepWithOptions");
    }

    #[test]
    fn loft_with_options_batch_dispatches_options_object() {
        let mut k = RemusKernel::new();
        let lower = k.make_circle_face(4.0, 24).unwrap();
        let upper = k.make_circle_face(2.0, 24).unwrap();
        k.transform_face(
            upper,
            vec![
                1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 10.0, 0.0, 0.0, 0.0, 1.0,
            ],
        )
        .unwrap();
        let out = dispatch(
            &mut k,
            "loftWithOptions",
            serde_json::json!({
                "faces": [lower, upper],
                "options": {"ruled": true},
            }),
        );
        let solid = batch_solid_handle(&out, "loftWithOptions");
        assert_batch_solid_geometry(&k, solid, "loftWithOptions");
    }

    #[test]
    fn helical_sweep_batch_dispatches_parameters() {
        let mut k = RemusKernel::new();
        let profile = k.make_rectangle(1.0, 1.0).unwrap();
        let out = dispatch(
            &mut k,
            "helicalSweep",
            serde_json::json!({
                "profile": profile,
                "axisOriginX": 0.0,
                "axisOriginY": 0.0,
                "axisOriginZ": 0.0,
                "axisDirX": 0.0,
                "axisDirY": 0.0,
                "axisDirZ": 1.0,
                "radius": 3.75,
                "pitch": 12.0,
                "turns": 0.5,
            }),
        );
        let solid = batch_solid_handle(&out, "helicalSweep");
        assert_batch_solid_geometry(&k, solid, "helicalSweep");
    }

    #[test]
    fn helical_sweep_in_place_batch_dispatches_parameters() {
        let mut k = RemusKernel::new();
        let profile = k.make_rectangle(1.0, 1.0).unwrap();
        // The unit square spans x ∈ [-0.5, 0.5] in the XY plane: an axis
        // along Y through x = 3 leaves it beside the axis, in a meridian
        // plane.
        let out = dispatch(
            &mut k,
            "helicalSweepInPlace",
            serde_json::json!({
                "profile": profile,
                "axisOriginX": 3.0,
                "axisOriginY": 0.0,
                "axisOriginZ": 0.0,
                "axisDirX": 0.0,
                "axisDirY": 1.0,
                "axisDirZ": 0.0,
                "pitch": 2.5,
                "turns": 1.5,
            }),
        );
        let solid = batch_solid_handle(&out, "helicalSweepInPlace");
        assert_batch_solid_geometry(&k, solid, "helicalSweepInPlace");
        let solid_id = k.resolve_solid(solid).unwrap();
        // Pappus for a screw motion: unit area, centroid 3 from the axis.
        let volume = remus_operations::measure::mass_properties(k.topo(), solid_id)
            .unwrap()
            .mass;
        let exact = std::f64::consts::TAU * 3.0 * 1.5;
        assert!((volume - exact).abs() < 1e-4 * exact, "{volume} vs {exact}");
    }

    #[test]
    fn validate_solid_batch_returns_error_count() {
        let mut k = RemusKernel::new();
        let solid = remus_operations::primitives::make_box(k.topo_mut(), 2.0, 3.0, 4.0).unwrap();
        let out = dispatch(
            &mut k,
            "validateSolid",
            serde_json::json!({"solid": solid_id_to_u32(solid)}),
        );
        assert_eq!(out["ok"], serde_json::json!(0));
    }

    #[test]
    fn boolean_evolution_batch_variants_marshal_solid_and_evolution() {
        for op in [
            "fuseWithEvolution",
            "cutWithEvolution",
            "intersectWithEvolution",
        ] {
            let mut k = RemusKernel::new();
            let a = k.make_box_solid(4.0, 4.0, 4.0).unwrap();
            let b = k
                .copy_and_transform_solid(
                    a,
                    vec![
                        1.0, 0.0, 0.0, 2.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0,
                        1.0,
                    ],
                )
                .unwrap();
            let out = dispatch(&mut k, op, serde_json::json!({"solidA": a, "solidB": b}));
            let ok = out
                .get("ok")
                .unwrap_or_else(|| panic!("{op}: expected ok result, got {out}"));
            let solid = ok["solid"].as_u64().unwrap() as u32;
            assert!(ok["evolution"].is_object(), "{op}: {out}");
            assert_batch_solid_geometry(&k, solid, op);
        }
    }

    #[test]
    fn fillet_2d_batch_returns_rounded_polygon() {
        let mut k = RemusKernel::new();
        let coords = [0.0, 0.0, 10.0, 0.0, 10.0, 10.0, 0.0, 10.0];
        let out = dispatch(
            &mut k,
            "fillet2d",
            serde_json::json!({"coords": coords, "radius": 1.0}),
        );
        let rounded = out["ok"].as_array().unwrap();
        assert!(rounded.len() > coords.len());
    }

    #[test]
    fn chamfer_2d_batch_returns_beveled_polygon() {
        let mut k = RemusKernel::new();
        let coords = [0.0, 0.0, 10.0, 0.0, 10.0, 10.0, 0.0, 10.0];
        let out = dispatch(
            &mut k,
            "chamfer2d",
            serde_json::json!({"coords": coords, "distance": 1.0}),
        );
        let beveled = out["ok"].as_array().unwrap();
        assert!(beveled.len() > coords.len());
    }

    #[test]
    fn minkowski_sum_binding_box10_box2_is_box12() {
        let mut k = RemusKernel::new();
        let a = remus_operations::primitives::make_box(k.topo_mut(), 10.0, 10.0, 10.0).unwrap();
        let b = remus_operations::primitives::make_box(k.topo_mut(), 2.0, 2.0, 2.0).unwrap();
        let sum = k
            .minkowski_sum(solid_id_to_u32(a), solid_id_to_u32(b))
            .unwrap();
        let vol = k.volume(sum, 0.1).unwrap();
        assert!(
            (vol - 1728.0).abs() < 0.5,
            "expected ~1728 (12³), got {vol}"
        );
    }

    #[test]
    fn minkowski_sum_batch_dispatch() {
        let mut k = RemusKernel::new();
        let a = remus_operations::primitives::make_box(k.topo_mut(), 4.0, 4.0, 4.0).unwrap();
        let b = remus_operations::primitives::make_box(k.topo_mut(), 2.0, 2.0, 2.0).unwrap();
        let out = dispatch(
            &mut k,
            "minkowskiSum",
            serde_json::json!({ "solidA": solid_id_to_u32(a), "solidB": solid_id_to_u32(b) }),
        );
        assert!(
            out.get("ok").and_then(serde_json::Value::as_u64).is_some(),
            "expected an ok solid handle, got {out}"
        );
    }

    #[test]
    fn project_edges_batch_dispatch_box_oblique() {
        let mut k = RemusKernel::new();
        let solid = remus_operations::primitives::make_box(k.topo_mut(), 10.0, 10.0, 10.0).unwrap();
        let out = dispatch(
            &mut k,
            "projectEdges",
            serde_json::json!({
                "solid": solid_id_to_u32(solid),
                "originX": -100.0, "originY": -100.0, "originZ": -100.0,
                "dirX": 1.0, "dirY": 1.0, "dirZ": 1.0,
                "xAxisX": 1.0, "xAxisY": -1.0, "xAxisZ": 0.0,
                "hiddenLines": true, "deflection": 0.1,
            }),
        );
        let ok = out.get("ok").expect("projectEdges batch should return ok");
        let nonempty = |key: &str| {
            ok.get(key)
                .and_then(serde_json::Value::as_array)
                .is_some_and(|a| !a.is_empty())
        };
        assert!(nonempty("visible"), "visible polylines expected, got {out}");
        assert!(nonempty("hidden"), "hidden polylines expected, got {out}");
    }

    /// A cylinder from the side: two visible outline rulings at x = ±5 from
    /// rim to rim, nothing hidden or unsupported. A torus has an outline too,
    /// and a NURBS face a traced one, listed as approximate.
    #[test]
    fn project_silhouettes_batch_dispatch_cylinder_torus_and_nurbs() {
        let mut k = RemusKernel::new();
        let cylinder =
            remus_operations::primitives::make_cylinder(k.topo_mut(), 5.0, 10.0).unwrap();
        let view = |solid| {
            serde_json::json!({
                "solid": solid_id_to_u32(solid),
                "originX": 0.0, "originY": 0.0, "originZ": 0.0,
                "dirX": 1.0, "dirY": 1.0, "dirZ": 0.0,
                "xAxisX": -1.0, "xAxisY": 1.0, "xAxisZ": 0.0,
                "deflection": 0.1,
            })
        };
        let out = dispatch(&mut k, "projectSilhouettes", view(cylinder));
        let ok = out
            .get("ok")
            .expect("projectSilhouettes batch should return ok");
        let visible = ok["visible"].as_array().unwrap();
        assert_eq!(visible.len(), 2, "{out}");
        let mut xs: Vec<f64> = visible
            .iter()
            .map(|line| {
                let flat = line.as_array().unwrap();
                let ys: Vec<f64> = flat
                    .iter()
                    .skip(1)
                    .step_by(2)
                    .map(|v| v.as_f64().unwrap())
                    .collect();
                let (lo, hi) = ys
                    .iter()
                    .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &y| {
                        (lo.min(y), hi.max(y))
                    });
                assert!((hi - lo - 10.0).abs() < 1e-6, "{out}");
                flat[0].as_f64().unwrap()
            })
            .collect();
        xs.sort_by(f64::total_cmp);
        assert!(
            (xs[0] + 5.0).abs() < 1e-9 && (xs[1] - 5.0).abs() < 1e-9,
            "{xs:?}"
        );
        assert!(ok["hidden"].as_array().unwrap().is_empty(), "{out}");
        assert!(ok["unsupported"].as_array().unwrap().is_empty(), "{out}");

        let torus = remus_operations::primitives::make_torus(k.topo_mut(), 6.0, 1.5, 8).unwrap();
        let out = dispatch(&mut k, "projectSilhouettes", view(torus));
        assert!(
            !out["ok"]["visible"].as_array().unwrap().is_empty(),
            "{out}"
        );
        assert!(
            out["ok"]["unsupported"].as_array().unwrap().is_empty(),
            "{out}"
        );

        let nurbs = remus_operations::primitives::make_cylinder(k.topo_mut(), 5.0, 10.0).unwrap();
        remus_operations::heal::convert_to_bspline(k.topo_mut(), nurbs).unwrap();
        let out = dispatch(&mut k, "projectSilhouettes", view(nurbs));
        assert!(
            !out["ok"]["visible"].as_array().unwrap().is_empty(),
            "{out}"
        );
        assert!(
            out["ok"]["unsupported"].as_array().unwrap().is_empty(),
            "{out}"
        );
        let approximate = out["ok"]["approximate"].as_array().unwrap();
        assert!(!approximate.is_empty(), "{out}");
        assert!(approximate.iter().all(serde_json::Value::is_u64), "{out}");
    }

    #[test]
    fn offset_wire_2d_with_join_routes_arc_distinct_from_chamfer() {
        let mut k = RemusKernel::new();
        let w_int = square_wire(&mut k);
        let w_arc = square_wire(&mut k);
        let w_chamfer = square_wire(&mut k);

        let intersection = dispatch(
            &mut k,
            "offsetWire2DWithJoin",
            serde_json::json!({"wire": w_int, "distance": 2.0, "joinType": "intersection"}),
        );
        let arc = dispatch(
            &mut k,
            "offsetWire2DWithJoin",
            serde_json::json!({"wire": w_arc, "distance": 2.0, "joinType": "arc"}),
        );
        let chamfer = dispatch(
            &mut k,
            "offsetWire2DWithJoin",
            serde_json::json!({"wire": w_chamfer, "distance": 2.0, "joinType": "chamfer"}),
        );

        for (label, entry) in [
            ("intersection", &intersection),
            ("arc", &arc),
            ("chamfer", &chamfer),
        ] {
            assert!(entry.get("error").is_none(), "{label} errored: {entry}");
        }

        let int_wire = intersection["ok"].as_u64().unwrap() as u32;
        let arc_wire = arc["ok"].as_u64().unwrap() as u32;
        let chamfer_wire = chamfer["ok"].as_u64().unwrap() as u32;

        let int_len = wire_perimeter(&k, int_wire);
        let arc_len = wire_perimeter(&k, arc_wire);
        let chamfer_len = wire_perimeter(&k, chamfer_wire);

        assert!(int_len > 0.0 && arc_len > 0.0 && chamfer_len > 0.0);
        // Arc joins round the four convex corners, so the perimeter must
        // differ from the sharp/chamfer join shapes — proving the join type
        // is actually threaded through rather than silently ignored.
        assert!(
            (arc_len - chamfer_len).abs() > 1.0,
            "arc ({arc_len}) should differ from chamfer ({chamfer_len})"
        );
    }

    #[test]
    fn offset_wire_2d_with_join_rejects_unknown_join_type() {
        let mut k = RemusKernel::new();
        let w = square_wire(&mut k);
        let entry = dispatch(
            &mut k,
            "offsetWire2DWithJoin",
            serde_json::json!({"wire": w, "distance": 2.0, "joinType": "bogus"}),
        );
        assert!(
            entry.get("error").is_some(),
            "unknown join type should error: {entry}"
        );
    }

    #[test]
    fn reverse_shape_reverses_authoritative_curve_trim() {
        let mut kernel = RemusKernel::new();
        let circle = remus_math::curves::Circle3D::new(
            Point3::new(0.0, 0.0, 0.0),
            remus_math::vec::Vec3::new(0.0, 0.0, 1.0),
            3.0,
        )
        .unwrap();
        let start_parameter = 0.7;
        let end_parameter = 2.2;
        let start = circle.evaluate(start_parameter);
        let end = circle.evaluate(end_parameter);
        let expected_midpoint = circle.evaluate(f64::midpoint(start_parameter, end_parameter));
        let edge = kernel
            .add_certified_curve_edge(
                remus_topology::edge::EdgeCurve::Circle(circle),
                (start_parameter, end_parameter),
                start,
                end,
                false,
                TOL,
            )
            .unwrap();

        let reversed = kernel.reverse_shape(edge_id_to_u32(edge)).unwrap();
        let reversed_id = kernel.resolve_edge(reversed).unwrap();
        let reversed_edge = kernel.topo().edge(reversed_id).unwrap();
        assert_eq!(
            reversed_edge.strict_domain().unwrap(),
            (end_parameter, start_parameter)
        );
        assert!(
            (kernel.topo().vertex(reversed_edge.start()).unwrap().point() - end).length() < 1e-12
        );
        assert!(
            (kernel.topo().vertex(reversed_edge.end()).unwrap().point() - start).length() < 1e-12
        );
        let midpoint = RemusKernel::curve_point(
            reversed_edge.curve(),
            f64::midpoint(end_parameter, start_parameter),
        );
        assert!((midpoint - expected_midpoint).length() < 1e-12);
    }
}

#[cfg(test)]
mod offset_refusal_contract_tests {
    //! Typed F7 refusals share the direct/batch contract and preserve live state.
    //! The fused box and cylinder have trimmed arcs between a plane and the
    //! cylinder, so the offset refuses before construction (OpSeq 8.1).
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

    use super::super::transaction_tests::{assert_stale, observe, slot_marks};
    use crate::error::StructuredWasmError;
    use crate::kernel::RemusKernel;
    use serde_json::{Value, json};

    fn setup() -> (RemusKernel, u32) {
        let mut k = RemusKernel::new();
        let result: Vec<Value> = serde_json::from_str(&k.execute_batch(r#"[
            {"op":"makeCylinder","args":{"radius":1,"height":1}},
            {"op":"makeBox","args":{"width":1,"height":1,"depth":1}},
            {"op":"booleanWithQuality","args":{"solidA":1,"solidB":0,"operation":"fuse","exactOnly":true}}
        ]"#)).unwrap();
        assert_eq!(result[2]["ok"]["quality"], "exact");
        let solid = u32::try_from(result[2]["ok"]["solid"].as_u64().unwrap()).unwrap();
        let control = k.make_box_solid(3.0, 3.0, 3.0).unwrap();
        k.offset_journaled_js(control, 0.1).unwrap();
        k.assembly_new("retained assembly").unwrap();
        let sketch = k.sketch_new().unwrap();
        k.sketch_add_point(sketch, 1.0, 2.0, false).unwrap();
        k.gcs_new().unwrap();
        k.checkpoint().unwrap();
        (k, solid)
    }

    #[test]
    fn offset_assembly_refusal_has_direct_and_both_batch_parity() {
        for surface in ["direct", "executeBatch", "executeBatchV2"] {
            for operation in [
                "offsetSolid",
                "offsetSolidV2",
                "offsetDetailed",
                "offsetJournaled",
            ] {
                let (mut k, solid) = setup();
                let before = observe(&k);
                let marks = slot_marks(k.topo());
                if surface == "direct" && operation == "offsetDetailed" {
                    let result =
                        serde_json::to_value(k.offset_detailed_impl(solid, -0.25, false)).unwrap();
                    assert_eq!(result["status"], "error");
                    assert_eq!(result["category"], "internal");
                    assert!(
                        result["details"]["message"]
                            .as_str()
                            .unwrap()
                            .contains("no construction for trimmed circle edge")
                    );
                } else if surface == "direct" && operation != "offsetJournaled" {
                    // Both exports delegate to this fallible body. Actual FFI
                    // error objects are exercised by the packaged JS witness.
                    let error =
                        StructuredWasmError::from(k.offset_solid_impl(solid, -0.25).unwrap_err());
                    let (code, category, details) = error.into_direct_parts();
                    assert_eq!(code, "operation_failed");
                    assert_eq!(category, "internal");
                    assert!(
                        details["message"]
                            .as_str()
                            .unwrap()
                            .contains("no construction for trimmed circle edge")
                    );
                } else if surface != "direct" {
                    let request =
                        json!([{ "op": operation, "args": { "solid":solid, "distance":-0.25 } }]);
                    let response = if surface == "executeBatch" {
                        k.execute_batch(&request.to_string())
                    } else {
                        k.execute_batch_v2(&request.to_string())
                    };
                    let rows: Vec<Value> = serde_json::from_str(&response).unwrap();
                    if operation == "offsetDetailed" {
                        assert_eq!(rows[0]["ok"]["status"], "error");
                        assert_eq!(rows[0]["ok"]["category"], "internal");
                    } else if surface == "executeBatchV2" {
                        assert_eq!(rows[0]["error"]["code"], "operation_failed");
                        assert_eq!(rows[0]["error"]["category"], "internal");
                        assert!(
                            rows[0]["error"]["message"]
                                .as_str()
                                .unwrap()
                                .contains("no construction for trimmed circle edge")
                        );
                    } else {
                        assert!(
                            rows[0]["error"]
                                .as_str()
                                .unwrap()
                                .contains("no construction for trimmed circle edge")
                        );
                        assert!(
                            !rows[0]["error"]
                                .as_str()
                                .unwrap()
                                .starts_with("invalid input")
                        );
                    }
                } else {
                    // A direct JsError cannot be constructed on native targets.
                    continue;
                }
                assert_eq!(observe(&k), before, "{surface}/{operation}");
                // Refused before construction: no handle slot is spent.
                let after = slot_marks(k.topo());
                assert_eq!(after, marks, "{surface}/{operation}");
                assert_stale(k.topo(), marks, after);
                assert_eq!(k.checkpoint_count(), 1);
            }
        }
    }

    #[test]
    fn invalid_offset_distance_keeps_caller_error_classification() {
        let (mut k, solid) = setup();
        let before = observe(&k);
        for distance in [0.0, f64::NAN, f64::INFINITY] {
            let error =
                StructuredWasmError::from(k.offset_solid_impl(solid, distance).unwrap_err());
            let (code, category, _) = error.into_direct_parts();
            assert_eq!(code, "invalid_argument");
            assert_eq!(category, "invalid_input");
            assert_eq!(observe(&k), before);
        }
        for v2 in [false, true] {
            let request =
                json!([{ "op":"offsetSolidV2", "args": { "solid":solid, "distance":0 } }]);
            let response = if v2 {
                k.execute_batch_v2(&request.to_string())
            } else {
                k.execute_batch(&request.to_string())
            };
            let rows: Vec<Value> = serde_json::from_str(&response).unwrap();
            if v2 {
                assert_eq!(rows[0]["error"]["code"], "invalid_argument");
            } else {
                assert!(rows[0]["error"].as_str().unwrap().contains("invalid input"));
            }
            assert_eq!(observe(&k), before);
        }
    }
}
