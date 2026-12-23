//! Feature model bindings (imported feature editing, Layer 6):
//! `featureAt`, `deleteFaces` and `editFeature`, direct and in
//! `executeBatch` / `executeBatchV2`.
//!
//! - `featureAt(solid, face)` reads the feature a face belongs to
//!   ([`feature_model::feature_at`]): its kind, faces, parameters (each with
//!   whether an edit reaches it), whether it can be deleted, its quality and
//!   closed-form volume, a kind-specific `detail`, and an `expect` object the
//!   caller passes back to `editFeature` unchanged.
//! - `deleteFaces(solid, faces, options?)` deletes any set of outer-shell
//!   faces and closes the gap ([`journal_ops::delete_faces_journaled`]),
//!   journaling face, edge and vertex evolution. No option is defined yet:
//!   `options` must be absent, `null` or an empty object, so a future option
//!   is never silently ignored by an older kernel.
//! - `editFeature(solid, spec)` dispatches a delete, a parameter change, a
//!   move, a copy or a pattern ([`journal_ops::edit_feature_journaled`]),
//!   after re-reading the feature and refusing a stale expectation.
//!
//! Every refusal is typed: `kernelCode` (`delete_faces:*`, `feature:*`, or
//! the route's own), `refusalKind`, and the face, parameter, edit or
//! instance it names. Mutations roll back topology and journal together.
//!
//! Tier: core (reads and edits live handles and writes the journal).

use remus_math::vec::{Point3, Vec3};
use remus_operations::feature_model::{
    self, Editability, Feature, FeatureEdit, FeatureEditRoute, FeatureEditSpec, FeatureExpectation,
    FeatureKind, FeatureQuality, FeatureReading, MaterialSense, Parameter, Profile, Recognizer,
    StageForm,
};
use remus_operations::journal_ops;
use serde_json::{Map, Value};
use wasm_bindgen::prelude::*;

use crate::error::{StructuredWasmError, validate_work_count};
use crate::handles::{face_id_to_u32, solid_id_to_u32};
use crate::helpers::{get_u32, get_u32_array};
use crate::json_out::{IntoJson as _, PutJson as _, json_object};
use crate::kernel::RemusKernel;

fn faces_json(faces: &[remus_topology::face::FaceId]) -> Value {
    Value::Array(
        faces
            .iter()
            .map(|&f| Value::from(face_id_to_u32(f)))
            .collect(),
    )
}

fn point_json(p: Point3) -> Value {
    [p.x(), p.y(), p.z()].into_json()
}

fn vec_json(v: Vec3) -> Value {
    [v.x(), v.y(), v.z()].into_json()
}

/// A direct call's refusal: the message prefixed with its stable code (the
/// native `kernelCode` when there is one, as in `executeBatchV2`).
pub(super) fn structured_to_js(error: StructuredWasmError) -> JsError {
    let message = error.message().to_string();
    let (code, _, _) = error.into_direct_parts();
    JsError::new(&format!("{code}: {message}"))
}

/// `{ name, stage? }`.
fn parameter_json(parameter: Parameter) -> Map<String, Value> {
    let mut map = Map::new();
    crate::error::put_parameter(&mut map, parameter);
    map.remove("parameter")
        .map(|name| map.insert("name".to_owned(), name));
    map
}

const fn sense_str(sense: MaterialSense) -> &'static str {
    match sense {
        MaterialSense::Add => "add",
        MaterialSense::Remove => "remove",
    }
}

fn quality_json(quality: &FeatureQuality) -> Value {
    match quality {
        FeatureQuality::Exact => json_object!({ "kind": "exact" }),
        FeatureQuality::Approximate {
            max_deviation,
            tier,
            sources,
        } => json_object!({
            "kind": "approximate",
            "maxDeviation": *max_deviation,
            "tier": match tier {
                remus_operations::blend_face::BlendFaceTier::Recognized => "recognized",
                remus_operations::blend_face::BlendFaceTier::Approximate => "approximate",
            },
            "sources": faces_json(sources),
        }),
    }
}

fn detail_json(feature: &Feature) -> Value {
    match feature {
        Feature::Blend(blend) => json_object!({
            "chamfer": blend.chamfer,
            "convexity": match blend.convexity {
                remus_operations::blend_cluster::Convexity::Convex => "convex",
                remus_operations::blend_cluster::Convexity::Concave => "concave",
            },
            "bounded": blend.bounded,
            "supports": faces_json(&blend.supports),
        }),
        Feature::Axial(axial) => json_object!({
            "sense": sense_str(axial.sense),
            "through": axial.through,
            "origin": point_json(axial.origin),
            "direction": vec_json(axial.direction),
            "stages": Value::Array(
                axial
                    .stages
                    .iter()
                    .map(|stage| {
                        json_object!({
                            "form": match stage.form {
                                StageForm::Cylinder { .. } => "cylinder",
                                StageForm::Cone { .. } => "cone",
                            },
                            "entryRadius": stage.form.entry_radius(),
                            "exitRadius": stage.form.exit_radius(),
                            "depths": stage.depths,
                            "faces": faces_json(&stage.faces),
                        })
                    })
                    .collect(),
            ),
            "endFace": axial.end_face.map(face_id_to_u32),
            "steps": faces_json(&axial.steps),
        }),
        Feature::Prismatic(prismatic) => json_object!({
            "sense": sense_str(prismatic.sense),
            "direction": vec_json(prismatic.direction),
            "base": face_id_to_u32(prismatic.base),
            "walls": faces_json(&prismatic.walls),
            "extent": prismatic.extent,
            "profile": match prismatic.profile {
                Profile::Rectangle {
                    length,
                    width,
                    length_direction,
                    width_direction,
                } => json_object!({
                    "kind": "rectangle",
                    "length": length,
                    "width": width,
                    "lengthDirection": vec_json(length_direction),
                    "widthDirection": vec_json(width_direction),
                }),
                Profile::Polygon { corners } => json_object!({
                    "kind": "polygon",
                    "corners": corners,
                }),
            },
            "openSides": prismatic.open_sides.clone(),
        }),
        Feature::Faces(faces) => json_object!({
            "declines": Value::Array(
                faces
                    .declined
                    .iter()
                    .map(|declined| {
                        json_object!({
                            "recognizer": match declined.recognizer {
                                Recognizer::Blend => "blend",
                                Recognizer::Axial => "axial",
                                Recognizer::Prismatic => "prismatic",
                            },
                            "reason": declined.reason.as_str(),
                        })
                    })
                    .collect(),
            ),
        }),
    }
}

/// The `featureAt` payload.
fn reading_json(reading: &FeatureReading) -> Value {
    let mut parameters = Vec::with_capacity(reading.parameters.len());
    let mut editable = Vec::new();
    let mut expected = Vec::with_capacity(reading.parameters.len());
    for parameter in &reading.parameters {
        let name = parameter_json(parameter.name);
        let mut entry = name.clone();
        entry.put("value", parameter.value);
        expected.push(Value::Object(entry.clone()));
        match &parameter.editable {
            Editability::Editable => {
                entry.put("editable", true);
                editable.push(Value::Object(name));
            }
            Editability::NotEditable(reason) => {
                entry.put("editable", false);
                entry.put("reason", reason.to_string());
            }
        }
        parameters.push(Value::Object(entry));
    }
    let mut out = Map::new();
    out.put("kind", reading.kind.as_str());
    out.put("seed", face_id_to_u32(reading.seed));
    out.put("faces", faces_json(&reading.faces));
    out.put("parameters", Value::Array(parameters));
    out.put("editableParameters", Value::Array(editable));
    out.put("deletable", reading.deletable.is_editable());
    if let Editability::NotEditable(reason) = &reading.deletable {
        out.put("notDeletableReason", reason.to_string());
    }
    out.put("quality", quality_json(&reading.quality));
    out.put("volume", reading.volume);
    out.put("detail", detail_json(&reading.feature));
    out.put(
        "expect",
        json_object!({
            "kind": reading.kind.as_str(),
            "parameters": Value::Array(expected),
        }),
    );
    Value::Object(out)
}

const fn route_str(route: FeatureEditRoute) -> &'static str {
    match route {
        FeatureEditRoute::DeleteFaces(_) => "delete_faces",
        FeatureEditRoute::ResizeBlend => "resize_blend",
        FeatureEditRoute::ResizeCylindricalFace => "resize_cylindrical_face",
        FeatureEditRoute::MoveFaces => "move_faces",
        FeatureEditRoute::Boolean => "boolean",
    }
}

fn op_u32(op: remus_topology::journal::OpId) -> u32 {
    u32::try_from(op.value()).unwrap_or(u32::MAX)
}

// ── Strict JSON readers ───────────────────────────────────────────

#[inline(never)]
fn invalid(message: String, argument: &str) -> StructuredWasmError {
    StructuredWasmError::invalid_argument(message, Some(argument))
}

/// `value` as an object whose keys are all in `allowed`.
fn object<'v>(
    value: &'v Value,
    what: &str,
    allowed: &[&str],
) -> Result<&'v Map<String, Value>, StructuredWasmError> {
    let map = value
        .as_object()
        .ok_or_else(|| invalid(format!("'{what}' must be an object"), what))?;
    if let Some(key) = map.keys().find(|key| !allowed.contains(&key.as_str())) {
        return Err(invalid(format!("unknown field '{key}' in '{what}'"), what));
    }
    Ok(map)
}

fn field<'v>(
    map: &'v Map<String, Value>,
    key: &str,
    what: &str,
) -> Result<&'v Value, StructuredWasmError> {
    map.get(key)
        .ok_or_else(|| invalid(format!("'{what}' needs '{key}'"), what))
}

fn finite(value: &Value, what: &str) -> Result<f64, StructuredWasmError> {
    value
        .as_f64()
        .filter(|v| v.is_finite())
        .ok_or_else(|| invalid(format!("'{what}' must be a finite number"), what))
}

fn string<'v>(value: &'v Value, what: &str) -> Result<&'v str, StructuredWasmError> {
    value
        .as_str()
        .ok_or_else(|| invalid(format!("'{what}' must be a string"), what))
}

fn vector(value: &Value, what: &str) -> Result<Vec3, StructuredWasmError> {
    match value.as_array().map(Vec::as_slice) {
        Some([x, y, z]) => Ok(Vec3::new(
            finite(x, what)?,
            finite(y, what)?,
            finite(z, what)?,
        )),
        _ => Err(invalid(
            format!("'{what}' must be an array of three finite numbers"),
            what,
        )),
    }
}

/// A parameter named by `name` (and `stage` for a stepped hole's stage).
fn parameter(
    map: &Map<String, Value>,
    key: &str,
    what: &str,
) -> Result<Parameter, StructuredWasmError> {
    let name = string(field(map, key, what)?, what)?;
    let stage = map
        .get("stage")
        .map(|stage| {
            stage
                .as_u64()
                .and_then(|s| usize::try_from(s).ok())
                .ok_or_else(|| invalid(format!("'{what}.stage' must be a whole number"), what))
        })
        .transpose()?;
    let plain = |p: Parameter| match stage {
        None => Ok(p),
        Some(_) => Err(invalid(format!("'{name}' takes no 'stage'"), what)),
    };
    let staged = |make: fn(usize) -> Parameter| {
        stage
            .map(make)
            .ok_or_else(|| invalid(format!("'{name}' needs a 'stage'"), what))
    };
    match name {
        "radius" => plain(Parameter::Radius),
        "distance" => plain(Parameter::Distance),
        "depth" => plain(Parameter::Depth),
        "height" => plain(Parameter::Height),
        "width" => plain(Parameter::Width),
        "length" => plain(Parameter::Length),
        "stage_radius" => staged(Parameter::StageRadius),
        "stage_depth" => staged(Parameter::StageDepth),
        other => Err(invalid(format!("unknown parameter '{other}'"), what)),
    }
}

fn feature_kind(name: &str) -> Result<FeatureKind, StructuredWasmError> {
    const KINDS: [FeatureKind; 11] = [
        FeatureKind::Fillet,
        FeatureKind::Chamfer,
        FeatureKind::ThroughHole,
        FeatureKind::BlindHole,
        FeatureKind::Counterbore,
        FeatureKind::Countersink,
        FeatureKind::Boss,
        FeatureKind::Pocket,
        FeatureKind::ThroughSlot,
        FeatureKind::Pad,
        FeatureKind::Faces,
    ];
    KINDS
        .into_iter()
        .find(|kind| kind.as_str() == name)
        .ok_or_else(|| invalid(format!("unknown feature kind '{name}'"), "expect.kind"))
}

fn expectation(value: &Value) -> Result<FeatureExpectation, StructuredWasmError> {
    let map = object(value, "expect", &["kind", "parameters"])?;
    let kind = feature_kind(string(field(map, "kind", "expect")?, "expect.kind")?)?;
    let parameters = match map.get("parameters") {
        None | Some(Value::Null) => Vec::new(),
        Some(Value::Array(entries)) => entries
            .iter()
            .map(|entry| {
                let what = "expect.parameters";
                let entry = object(entry, what, &["name", "stage", "value"])?;
                Ok((
                    parameter(entry, "name", what)?,
                    finite(field(entry, "value", what)?, what)?,
                ))
            })
            .collect::<Result<_, StructuredWasmError>>()?,
        Some(_) => {
            return Err(invalid(
                "'expect.parameters' must be an array".to_owned(),
                "expect.parameters",
            ));
        }
    };
    Ok(FeatureExpectation { kind, parameters })
}

fn edit(value: &Value) -> Result<FeatureEdit, StructuredWasmError> {
    let kind = value
        .get("kind")
        .and_then(Value::as_str)
        .ok_or_else(|| invalid("'edit.kind' must be a string".to_owned(), "edit.kind"))?;
    Ok(match kind {
        "delete" => {
            object(value, "edit", &["kind"])?;
            FeatureEdit::Delete
        }
        "set_parameter" => {
            let map = object(value, "edit", &["kind", "parameter", "stage", "value"])?;
            FeatureEdit::SetParameter {
                parameter: parameter(map, "parameter", "edit")?,
                value: finite(field(map, "value", "edit")?, "edit.value")?,
            }
        }
        "move" | "copy" => {
            let map = object(value, "edit", &["kind", "translation"])?;
            let translation = vector(field(map, "translation", "edit")?, "edit.translation")?;
            if kind == "move" {
                FeatureEdit::Move { translation }
            } else {
                FeatureEdit::Copy { translation }
            }
        }
        "pattern" => {
            let map = object(value, "edit", &["kind", "translations"])?;
            let list = field(map, "translations", "edit")?
                .as_array()
                .ok_or_else(|| {
                    invalid(
                        "'edit.translations' must be an array".to_owned(),
                        "edit.translations",
                    )
                })?;
            validate_work_count(
                u32::try_from(list.len()).unwrap_or(u32::MAX),
                "edit.translations",
            )
            .map_err(StructuredWasmError::from)?;
            FeatureEdit::Pattern {
                translations: list
                    .iter()
                    .map(|t| vector(t, "edit.translations"))
                    .collect::<Result<_, _>>()?,
            }
        }
        other => return Err(invalid(format!("unknown edit kind '{other}'"), "edit.kind")),
    })
}

/// `{ face, expect, edit }`, plus `solid` when `with_solid` (the batch
/// form).
fn spec(
    kernel: &RemusKernel,
    value: &Value,
    with_solid: bool,
) -> Result<FeatureEditSpec, StructuredWasmError> {
    let allowed: &[&str] = if with_solid {
        &["solid", "face", "expect", "edit"]
    } else {
        &["face", "expect", "edit"]
    };
    let map = object(value, "spec", allowed)?;
    let face = get_u32(value, "face")?;
    Ok(FeatureEditSpec {
        face: kernel.resolve_face_structured(face)?,
        expect: expectation(field(map, "expect", "spec")?)?,
        edit: edit(field(map, "edit", "spec")?)?,
    })
}

/// `deleteFaces` options: none are defined yet, so only an absent, `null`
/// or empty object is accepted.
fn delete_options(value: Option<&Value>) -> Result<(), StructuredWasmError> {
    match value {
        None | Some(Value::Null) => Ok(()),
        Some(value) => object(value, "options", &[]).map(|_| ()),
    }
}

impl RemusKernel {
    pub(crate) fn feature_at_json(
        &self,
        solid: u32,
        face: u32,
    ) -> Result<Value, StructuredWasmError> {
        let solid = self.resolve_solid_structured(solid)?;
        let face = self.resolve_face_structured(face)?;
        let reading = feature_model::feature_at(&self.topo, solid, face)?;
        Ok(reading_json(&reading))
    }

    pub(crate) fn delete_faces_json(
        &mut self,
        solid: u32,
        faces: &[u32],
        options: Option<&Value>,
    ) -> Result<Value, StructuredWasmError> {
        delete_options(options)?;
        super::operations::validate_defeature_face_count(faces.len())
            .map_err(StructuredWasmError::from)?;
        let solid = self.resolve_solid_structured(solid)?;
        let faces = self.resolve_faces_structured(faces)?;
        let result = journal_ops::delete_faces_journaled(self.topo_mut(), solid, &faces)
            .map_err(StructuredWasmError::from)?;
        let mut witness = Map::new();
        witness.put("kind", result.witness.as_str());
        if let remus_operations::delete_faces::WitnessVerdict::Declined(reason) = &result.witness {
            witness.put("reason", reason.as_str());
        }
        Ok(json_object!({
            "solid": solid_id_to_u32(result.solid),
            "op": op_u32(result.op),
            "route": result.route.as_str(),
            "witness": Value::Object(witness),
        }))
    }

    pub(crate) fn edit_feature_json(
        &mut self,
        solid: u32,
        spec_value: &Value,
        with_solid: bool,
    ) -> Result<Value, StructuredWasmError> {
        let solid = self.resolve_solid_structured(solid)?;
        let spec = spec(self, spec_value, with_solid)?;
        let result = journal_ops::edit_feature_journaled(self.topo_mut(), solid, &spec)
            .map_err(StructuredWasmError::from)?;
        let mut out = Map::new();
        out.put("solid", solid_id_to_u32(result.solid));
        out.put("op", op_u32(result.op));
        out.put("route", route_str(result.route));
        if let FeatureEditRoute::DeleteFaces(route) = result.route {
            out.put("deleteRoute", route.as_str());
        }
        out.put("quality", quality_json(&result.quality));
        Ok(Value::Object(out))
    }

    /// Batch dispatch of the feature model operations; `None` for other
    /// names.
    pub(crate) fn dispatch_feature_model_op(
        &mut self,
        op: &str,
        args: &Value,
    ) -> Option<Result<Value, StructuredWasmError>> {
        Some(match op {
            "featureAt" => object(args, "args", &["solid", "face"])
                .and_then(|_| get_u32(args, "solid"))
                .and_then(|solid| self.feature_at_json(solid, get_u32(args, "face")?)),
            "deleteFaces" => (|| {
                object(args, "args", &["solid", "faces", "options"])?;
                let solid = get_u32(args, "solid")?;
                if let Some(faces) = args["faces"].as_array() {
                    super::operations::validate_defeature_face_count(faces.len())
                        .map_err(StructuredWasmError::from)?;
                }
                let faces = get_u32_array(args, "faces")?;
                self.delete_faces_json(solid, &faces, args.get("options"))
            })(),
            "editFeature" => {
                get_u32(args, "solid").and_then(|solid| self.edit_feature_json(solid, args, true))
            }
            _ => return None,
        })
    }
}

#[wasm_bindgen]
impl RemusKernel {
    /// Read the feature `face` of `solid` belongs to (read-only).
    ///
    /// Returns JSON `{ kind, seed, faces, parameters, editableParameters,
    /// deletable, notDeletableReason?, quality, volume, detail, expect }`.
    /// `kind` is one of `fillet`, `chamfer`, `through_hole`, `blind_hole`,
    /// `counterbore`, `countersink`, `boss`, `pocket`, `through_slot`, `pad`
    /// or `faces`. Each parameter is `{ name, stage?, value, editable,
    /// reason? }`; `quality` is `{ kind: "exact" }` or `{ kind:
    /// "approximate", maxDeviation, tier, sources }`; `expect` is the
    /// expectation `editFeature` takes for this reading. Batch arguments:
    /// `solid`, `face`.
    ///
    /// # Errors
    ///
    /// Throws `"<code>: <message>"` for a stale handle, a face of another
    /// solid (`feature:foreign_face`) or a reading that fails.
    #[wasm_bindgen(js_name = "featureAt")]
    pub fn feature_at_js(&self, solid: u32, face: u32) -> Result<String, JsError> {
        self.feature_at_json(solid, face)
            .map(|value| value.to_string())
            .map_err(structured_to_js)
    }

    /// Delete `faces` of `solid` and close the gap from the faces around
    /// them, with face, edge and vertex history.
    ///
    /// `options_json` may be omitted, `null` or `{}` (no option is defined
    /// yet; unknown keys are refused). Returns JSON `{ solid, op, route,
    /// witness: { kind, reason? } }`, `route` one of `closure`,
    /// `blend_cluster`, `remove_blends`, `defeature`, and the witness kind
    /// `agreed`, `declined` or `not_run`. Refusals carry `kernelCode`
    /// `delete_faces:*` and roll back topology and journal. Batch
    /// arguments: `solid`, `faces`, optional `options` object.
    ///
    /// # Errors
    ///
    /// Throws `"<code>: <message>"` for malformed options, stale handles or
    /// a refused delete; the session is left as it was.
    #[wasm_bindgen(js_name = "deleteFaces")]
    pub fn delete_faces_js(
        &mut self,
        solid: u32,
        faces: &[u32],
        options_json: Option<String>,
    ) -> Result<String, JsError> {
        let options = options_json
            .as_deref()
            .map(serde_json::from_str::<Value>)
            .transpose()
            .map_err(|error| structured_to_js(StructuredWasmError::invalid_json(&error)))?;
        self.delete_faces_json(solid, faces, options.as_ref())
            .map(|value| value.to_string())
            .map_err(structured_to_js)
    }

    /// Edit the feature a face of `solid` belongs to, journaled.
    ///
    /// `spec_json` is `{ face, expect: { kind, parameters? }, edit }` with
    /// `edit` one of `{ kind: "delete" }`, `{ kind: "set_parameter",
    /// parameter, stage?, value }`, `{ kind: "move" | "copy", translation:
    /// [x, y, z] }` or `{ kind: "pattern", translations: [[x, y, z], ...] }`.
    /// `expect` is what `featureAt` returned as `expect`; a reading that no
    /// longer matches refuses (`feature:stale`). Returns JSON `{ solid, op,
    /// route, deleteRoute?, quality }`. Refusals carry `kernelCode`
    /// `feature:*` (or the route's own) and roll back topology and journal.
    /// Batch arguments: `solid`, `face`, `expect`, `edit`.
    ///
    /// # Errors
    ///
    /// Throws `"<code>: <message>"` for a malformed spec, stale handles or
    /// a refused edit; the session is left as it was.
    #[wasm_bindgen(js_name = "editFeature")]
    pub fn edit_feature_js(&mut self, solid: u32, spec_json: &str) -> Result<String, JsError> {
        let spec = serde_json::from_str::<Value>(spec_json)
            .map_err(|error| structured_to_js(StructuredWasmError::invalid_json(&error)))?;
        self.edit_feature_json(solid, &spec, false)
            .map(|value| value.to_string())
            .map_err(structured_to_js)
    }
}

#[cfg(test)]
#[path = "feature_model_tests.rs"]
mod tests;
