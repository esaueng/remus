// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! WASM-boundary error types.
//!
//! [`WasmError`] aggregates errors from all lower layers. Because
//! `wasm-bindgen` provides a blanket `impl<E: Error> From<E> for JsError`,
//! any `WasmError` can be converted to `JsError` automatically via `?`.

use crate::json_out::PutJson as _;
use remus_math::diagnostic::{FailureCategory, ToDiagnostic};
use remus_operations::{OperationsError, RefusalKind};
use serde_json::{Map, Value};

/// Maximum JS-controlled work count accepted by scalar WASM parameters.
pub const MAX_WASM_WORK_ITEMS: u32 = 10_000;
/// Maximum topology-derived work allowed for one blend-aware face move.
///
/// The move implementation may scan and reconstruct the complete solid once
/// for every edge incident to the selected faces.
pub const MAX_MOVE_FACES_TOPOLOGY_WORK: u64 = 1_000_000;
/// Maximum faces accepted by a query that may compare every unordered pair.
pub const MAX_WASM_FACE_PAIR_FACES: u32 = 512;

/// Errors that can occur in WASM-exposed operations.
#[derive(Debug, thiserror::Error)]
pub enum WasmError {
    /// A JS-provided handle index does not correspond to a valid entity.
    #[error("invalid {entity} handle: index {index} is out of bounds")]
    InvalidHandle {
        /// The kind of entity (e.g. "face", "solid").
        entity: &'static str,
        /// The raw index that was provided.
        index: usize,
    },

    /// An input value is invalid (NaN, infinite, out of range, etc.).
    #[error("invalid input: {reason}")]
    InvalidInput {
        /// Description of what is wrong.
        reason: String,
    },

    /// A `fromBREP` document id that cannot name exactly one entity.
    #[error("invalid input: fromBREP {location}: {entity} id {id} is {problem}")]
    InvalidBrepId {
        /// The id namespace (`"vertex"` or `"edge"`).
        entity: &'static str,
        /// The id as written in the document.
        id: String,
        /// Where in the document the id appears, e.g. `edges[3].startVertex`.
        location: String,
        /// Why the id is refused.
        problem: BrepIdProblem,
    },

    /// An error from a constraint solve or rank analysis.
    #[error(transparent)]
    Sketch(#[from] remus_sketch::SketchError),

    /// A persistent linked-sketch input cannot be resolved or projected.
    #[error("linked-sketch:{code}: {0}", code = .0.code())]
    LinkedSketch(#[from] remus_operations::linked_sketch::LinkedSketchError),

    /// An error from a modeling operation.
    #[error(transparent)]
    Operations(#[from] remus_operations::OperationsError),

    /// An error from topology lookup.
    #[error(transparent)]
    Topology(#[from] remus_topology::TopologyError),

    /// A math error (e.g. singular matrix).
    #[error(transparent)]
    Math(#[from] remus_math::MathError),

    /// An error from a geometric check (outlining, containment, distance).
    #[error(transparent)]
    Check(#[from] remus_check::CheckError),
}

/// Why a `fromBREP` document id was refused.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum BrepIdProblem {
    /// A reference to an id that no entity in the document declares.
    Unknown,
    /// A second entity declaring an id already in use.
    Duplicate,
    /// An integer outside the `u32` id range, which would otherwise alias a
    /// smaller id.
    OutOfRange,
}

impl BrepIdProblem {
    /// Stable wire spelling.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Unknown => "unknown",
            Self::Duplicate => "duplicate",
            Self::OutOfRange => "out_of_range",
        }
    }
}

impl std::fmt::Display for BrepIdProblem {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::Unknown => "unknown",
            Self::Duplicate => "a duplicate",
            Self::OutOfRange => "outside the u32 id range",
        })
    }
}

/// Stable machine-readable error codes used by structured WASM contracts.
///
/// These names are a public wire contract. They deliberately do not mirror
/// Rust error variant names, which may evolve independently.
#[derive(Clone, Copy, Debug, Eq, PartialEq, serde::Serialize)]
#[serde(rename_all = "snake_case")]
pub(crate) enum WasmErrorCode {
    InvalidJson,
    BatchLimitExceeded,
    MissingOperation,
    UnknownOperation,
    InvalidArgument,
    InvalidHandle,
    TopologyError,
    OperationFailed,
    Cancelled,
    ResourceLimitExceeded,
    InternalError,
}

impl WasmErrorCode {
    /// Stable wire spelling used when no finer native kernel code exists.
    pub(crate) const fn as_str(self) -> &'static str {
        match self {
            Self::InvalidJson => "invalid_json",
            Self::BatchLimitExceeded => "batch_limit_exceeded",
            Self::MissingOperation => "missing_operation",
            Self::UnknownOperation => "unknown_operation",
            Self::InvalidArgument => "invalid_argument",
            Self::InvalidHandle => "invalid_handle",
            Self::TopologyError => "topology_error",
            Self::OperationFailed => "operation_failed",
            Self::Cancelled => "cancelled",
            Self::ResourceLimitExceeded => "resource_limit_exceeded",
            Self::InternalError => "internal_error",
        }
    }

    /// The kernel-wide failure category this wire code projects
    /// (`remus_math::diagnostic::FailureCategory`). Explicit per code:
    /// never derived from names.
    pub(crate) const fn category(self) -> FailureCategory {
        match self {
            Self::InvalidJson
            | Self::MissingOperation
            | Self::UnknownOperation
            | Self::InvalidArgument
            | Self::InvalidHandle => FailureCategory::InvalidInput,
            Self::BatchLimitExceeded | Self::ResourceLimitExceeded => {
                FailureCategory::ResourceLimit
            }
            Self::TopologyError => FailureCategory::InvalidTopology,
            Self::Cancelled => FailureCategory::Cancelled,
            Self::OperationFailed | Self::InternalError => FailureCategory::Internal,
        }
    }
}

/// Structured error carried internally until the selected WASM contract is
/// serialized.
///
/// The fields live behind one allocation so every `Result` that carries
/// this error stays as small as its success value: the bindings move these
/// results through hundreds of `?`s, and a wide error made each move copy
/// the whole record. `Debug` and `Serialize` read the fields as before.
pub(crate) struct StructuredWasmError(Box<fields::StructuredWasmError>);

mod fields {
    use super::{Map, Value, WasmErrorCode};

    #[derive(Debug, serde::Serialize)]
    pub struct StructuredWasmError {
        pub(super) code: WasmErrorCode,
        pub(super) category: &'static str,
        pub(super) message: String,
        pub(super) details: Map<String, Value>,
    }
}

impl std::ops::Deref for StructuredWasmError {
    type Target = fields::StructuredWasmError;

    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

impl std::ops::DerefMut for StructuredWasmError {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}

impl std::fmt::Debug for StructuredWasmError {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.0.fmt(formatter)
    }
}

impl serde::Serialize for StructuredWasmError {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        self.0.serialize(serializer)
    }
}

impl StructuredWasmError {
    /// Mutable access to the structured detail map (e.g. for attaching a
    /// native `kernelCode` alongside the wire code).
    pub(crate) fn details_mut(&mut self) -> &mut Map<String, Value> {
        &mut self.details
    }

    pub(crate) fn new(code: WasmErrorCode, message: impl Into<String>) -> Self {
        Self(Box::new(fields::StructuredWasmError {
            code,
            category: code.category().as_str(),
            message: message.into(),
            details: Map::new(),
        }))
    }

    /// Attach the native kernel registry entry (`kernelCode`) from a typed
    /// error's diagnostic, giving v2 consumers the fine-grained code
    /// alongside the coarse wire code.
    fn with_kernel_diagnostic(mut self, source: &impl ToDiagnostic) -> Self {
        self.details.put("kernelCode", source.diagnostic().code());
        self
    }

    /// Structured form of a blend-family operations error: keeps the generic
    /// wire `code`/`message` mapping and attaches the stable machine-readable
    /// failure code (`kernelCode` detail) that the direct `fillet`/`chamfer`
    /// bindings prefix onto the message, so batch consumers can branch on the
    /// cause without matching prose.
    pub(crate) fn blend_failure(error: remus_operations::OperationsError) -> Self {
        let kind = error.refusal_kind();
        let code = remus_operations::blend_ops::blend_failure_code(&error);
        let chain: Option<Vec<u32>> =
            if let remus_operations::OperationsError::ChamferTangentChainRequired {
                chain, ..
            } = &error
            {
                chain
                    .iter()
                    .map(|&index| u32::try_from(index).ok())
                    .collect()
            } else {
                None
            };
        let overflow = if let remus_operations::OperationsError::Blend(
            remus_operations::blend_ops::BlendError::CliffEncountered {
                requested_radius,
                available_radius,
                ..
            },
        ) = &error
        {
            Some((*requested_radius, *available_radius))
        } else {
            None
        };
        let boundary_unproved = code == "unsupported-variable-boundary";
        let unsupported =
            overflow.is_some() || code == "unsupported-face-face-blend" || boundary_unproved;
        let mut structured = if boundary_unproved {
            Self::operation_failed(error.to_string())
        } else {
            Self::from(error)
        };
        if unsupported {
            structured.category = FailureCategory::Unsupported.as_str();
        }
        structured.details.put("kernelCode", code);
        if let Some(chain) = chain {
            // Edge handles are arena indices: the caller can select these
            // directly and chamfer the whole chain.
            structured.details.put("chainEdges", chain);
        }
        if let Some((requested, available)) = overflow {
            // An overflow's measured limit, as data: the radius asked for and
            // the width the support face has where the band would leave it.
            structured.details.put("requestedRadius", requested);
            structured.details.put("availableRadius", available);
        }
        structured.with_refusal_kind(if boundary_unproved {
            RefusalKind::Unproven
        } else {
            kind
        })
    }

    /// [`Self::blend_failure`], with the entities the refusal names located
    /// on the input solid: `details.sites` lists each one's handle and
    /// position (a vertex with the edges meeting there and which of them were
    /// selected, an edge's ends and middle, a face's surface kind, box and a
    /// plane's outward normal), and the message ends with where they are, so a
    /// caller that reads only the message (an AI agent) can tell which corner
    /// or face stopped the blend. Entities no longer in `solid` are left out.
    pub(crate) fn blend_failure_at(
        error: OperationsError,
        topo: &remus_topology::Topology,
        solid: remus_topology::solid::SolidId,
        selected: &[remus_topology::edge::EdgeId],
    ) -> Self {
        let sites = remus_operations::blend_ops::locate_blend_refusal(topo, solid, &error)
            .unwrap_or_default();
        let mut structured = Self::blend_failure(error);
        if sites.is_empty() {
            return structured;
        }
        let mut described = Vec::with_capacity(sites.len());
        let mut json = Vec::with_capacity(sites.len());
        for site in &sites {
            let (text, value) = describe_blend_site(site, selected);
            described.push(text);
            json.push(value);
        }
        structured.message = format!("{} ({})", structured.message, described.join("; "));
        structured.details.put("sites", Value::Array(json));
        structured
    }

    /// Classify the declared linked-sketch boundary before adding reference
    /// resolution details. Malformed or unavailable references follow the
    /// existing naming taxonomy; splits and missing evolution support remain
    /// explicit capability gaps rather than internal failures.
    pub(crate) fn linked_sketch_failure(
        error: &remus_operations::linked_sketch::LinkedSketchError,
    ) -> Self {
        use remus_operations::linked_sketch::LinkedSketchError;
        use remus_topology::naming::Resolution;

        let category = match error {
            LinkedSketchError::InvalidFrame
            | LinkedSketchError::InvalidReferenceKind(_)
            | LinkedSketchError::EndpointMismatch
            | LinkedSketchError::ReadOnlyExternalPoint => FailureCategory::InvalidInput,
            LinkedSketchError::InferredReference
            | LinkedSketchError::UnsupportedAttachment
            | LinkedSketchError::UnsupportedCurve => FailureCategory::Unsupported,
            LinkedSketchError::Unbound { resolution, .. } => match resolution {
                Resolution::BoundMany { .. } | Resolution::UnresolvedAcrossOperation { .. } => {
                    FailureCategory::Unsupported
                }
                Resolution::Bound { .. }
                | Resolution::Ambiguous { .. }
                | Resolution::Dangling { .. }
                | Resolution::UnknownOperation { .. }
                | Resolution::NoMatch { .. }
                | Resolution::Stale { .. } => FailureCategory::InvalidInput,
            },
            LinkedSketchError::Topology(error) => error.diagnostic().category(),
        };
        let code = match category {
            FailureCategory::InvalidInput => WasmErrorCode::InvalidArgument,
            FailureCategory::InvalidTopology => WasmErrorCode::TopologyError,
            _ => WasmErrorCode::OperationFailed,
        };
        let mut structured = Self::new(code, format!("linked-sketch:{}: {error}", error.code()));
        structured.category = category.as_str();
        structured
    }

    /// Append a hint telling the caller what to do instead, to the message
    /// (which agents read) and as `details.hint`.
    pub(crate) fn with_hint(mut self, hint: String) -> Self {
        self.message = format!("{}. {hint}", self.message.trim_end_matches('.'));
        self.details.put("hint", hint);
        self
    }

    pub(crate) fn invalid_argument(message: impl Into<String>, argument: Option<&str>) -> Self {
        let mut error = Self::new(WasmErrorCode::InvalidArgument, message);
        if let Some(argument) = argument {
            error.details.put("argument", argument);
        }
        error
    }

    pub(crate) fn invalid_json(error: &serde_json::Error) -> Self {
        let mut structured =
            Self::new(WasmErrorCode::InvalidJson, format!("invalid JSON: {error}"));
        structured.details.put("line", error.line());
        structured.details.put("column", error.column());
        structured
    }

    pub(crate) fn batch_limit(
        message: impl Into<String>,
        resource: &'static str,
        limit: usize,
        actual: usize,
    ) -> Self {
        let mut error = Self::new(WasmErrorCode::BatchLimitExceeded, message);
        error.details.put("resource", resource);
        error.details.put("limit", limit);
        error.details.put("actual", actual);
        error
    }

    pub(crate) fn missing_operation(operation_index: usize) -> Self {
        let mut error = Self::new(
            WasmErrorCode::MissingOperation,
            "missing or invalid 'op' field",
        );
        error.details.put("operationIndex", operation_index);
        error
    }

    pub(crate) fn unknown_operation(operation: &str) -> Self {
        let mut error = Self::new(
            WasmErrorCode::UnknownOperation,
            format!("unknown operation: {operation}"),
        );
        error.details.put("operation", operation);
        error
    }

    pub(crate) fn operation_failed(message: impl Into<String>) -> Self {
        Self::new(WasmErrorCode::OperationFailed, message)
    }

    /// A declared capability boundary, with no attempted approximation.
    pub(crate) fn unsupported(message: impl Into<String>) -> Self {
        let mut error = Self::operation_failed(message);
        error.category = FailureCategory::Unsupported.as_str();
        error
    }

    /// An exact-only request whose only available result is approximate:
    /// category `quality_refused`, native code `exact_only_unattainable` —
    /// the same projection as `OperationsError::ExactOnlyUnattainable`.
    pub(crate) fn exact_only_unattainable(message: impl Into<String>) -> Self {
        let mut structured = Self::operation_failed(message);
        structured.category = FailureCategory::QualityRefused.as_str();
        structured
            .details
            .put("kernelCode", "exact_only_unattainable");
        structured
    }

    /// The native registry code attached to this error, if any.
    pub(crate) fn kernel_code(&self) -> Option<&str> {
        self.details.get("kernelCode")?.as_str()
    }

    /// Carry the native verdict alongside the existing batch and detailed codes.
    pub(crate) fn from_edit(error: OperationsError) -> Self {
        let kind = error.refusal_kind();
        Self::from(error).with_refusal_kind(kind)
    }

    pub(crate) fn with_refusal_kind(self, kind: RefusalKind) -> Self {
        self.with_detail("refusalKind", kind.code())
    }

    /// Fill in the verdict for binding-level validation, work limits and runtime failures.
    pub(crate) fn with_edit_context(mut self, operation: &str) -> Self {
        if is_direct_edit(operation) && !self.details.contains_key("refusalKind") {
            let kind = match self.category {
                "invalid_input" => RefusalKind::InvalidInput,
                "unsupported" | "quality_refused" => RefusalKind::Unsupported,
                _ => RefusalKind::Unproven,
            };
            self = self.with_refusal_kind(kind);
        }
        self
    }

    /// Attach one structured detail field.
    pub(crate) fn with_detail(mut self, key: &str, value: impl Into<Value>) -> Self {
        self.details.insert(key.to_string(), value.into());
        self
    }

    /// Replace only the human message for a scoped error projection.
    /// Wire code, category and native detail fields remain intact.
    pub(crate) fn with_message(mut self, message: impl Into<String>) -> Self {
        self.message = message.into();
        self
    }

    pub(crate) fn resource_limit(
        message: impl Into<String>,
        resource: &'static str,
        limit: usize,
        actual: usize,
    ) -> Self {
        let mut error = Self::new(WasmErrorCode::ResourceLimitExceeded, message);
        error.details.put("resource", resource);
        error.details.put("limit", limit);
        error.details.put("actual", actual);
        error
    }

    pub(crate) fn internal(message: impl Into<String>) -> Self {
        Self::new(WasmErrorCode::InternalError, message)
    }

    pub(crate) fn with_operation_context(
        mut self,
        operation_index: usize,
        operation: &str,
    ) -> Self {
        self.details.put("operationIndex", operation_index);
        self.details.put("operation", operation);
        self.with_edit_context(operation)
    }

    /// Attach operation context for a direct method, which has no batch index.
    pub(crate) fn with_direct_operation(mut self, operation: &'static str) -> Self {
        self.details.put("operation", operation);
        self.with_edit_context(operation)
    }

    /// Project this batch-compatible error into an O4.7 direct-method result.
    ///
    /// Native registry codes are more specific than the WASM wire code, so
    /// they win when present. Errors without a native code retain the stable
    /// batch-v2 code. The human message stays data rather than becoming a
    /// thrown exception.
    pub(crate) fn into_direct_parts(self) -> (String, &'static str, Map<String, Value>) {
        let mut error = *self.0;
        let code = error
            .details
            .get("kernelCode")
            .and_then(Value::as_str)
            .map_or_else(|| error.code.as_str().to_string(), str::to_string);
        error.details.put("message", error.message);
        (code, error.category, error.details)
    }

    pub(crate) fn message(&self) -> &str {
        &self.message
    }
}

impl StructuredWasmError {
    /// The wire projection of a typed refusal: `invalid_argument` for the
    /// caller's input, category `unsupported` for a declared capability
    /// boundary, `operation_failed` otherwise; always with the native
    /// `kernelCode` and the `refusalKind`.
    #[inline(never)]
    fn typed_refusal(message: String, kind: RefusalKind, code: &'static str) -> Self {
        let structured = match kind {
            RefusalKind::InvalidInput => Self::invalid_argument(message, None),
            RefusalKind::Unsupported => Self::unsupported(message),
            _ => Self::operation_failed(message),
        };
        structured
            .with_detail("kernelCode", code)
            .with_refusal_kind(kind)
    }

    /// A face-set delete's refusal, with the faces, closures or route it
    /// names as locators.
    #[inline(never)]
    fn delete_faces_refusal(
        message: String,
        error: &remus_operations::delete_faces::DeleteFacesError,
    ) -> Self {
        use remus_operations::delete_faces::DeleteFacesError;
        let mut structured = Self::typed_refusal(message, error.refusal_kind(), error.code());
        let details = &mut structured.details;
        match error {
            DeleteFacesError::UnsupportedNeighbour { face, surface, .. } => {
                details.put("face", *face);
                details.put("surface", *surface);
            }
            DeleteFacesError::BlendConsumedFace { faces, .. } => {
                details.put("faces", faces.as_slice());
            }
            DeleteFacesError::AmbiguousClosure { closures, .. } => {
                details.put("closures", *closures);
            }
            DeleteFacesError::CheckFailed { route, .. } => details.put("route", *route),
            DeleteFacesError::InvalidSelection { .. }
            | DeleteFacesError::WitnessDisagrees { .. } => {}
        }
        structured
    }

    /// A feature read's or edit's refusal, with the face, kind, parameter,
    /// edit or instance it names as locators.
    #[inline(never)]
    fn feature_edit_refusal(
        message: String,
        error: &remus_operations::feature_model::FeatureEditError,
    ) -> Self {
        use remus_operations::feature_model::FeatureEditError;
        let mut structured = Self::typed_refusal(message, error.refusal_kind(), error.code());
        let details = &mut structured.details;
        match error {
            FeatureEditError::ForeignFace { face, solid } => {
                details.put("face", *face);
                details.put("solid", *solid);
            }
            FeatureEditError::Stale { expected, found } => {
                details.put("expected", expected.as_str());
                details.put("found", found.as_str());
            }
            FeatureEditError::UnknownParameter { kind, parameter } => {
                details.put("kind", *kind);
                put_parameter(details, *parameter);
            }
            FeatureEditError::NotEditable {
                kind,
                parameter,
                reason,
            } => {
                details.put("kind", *kind);
                put_parameter(details, *parameter);
                details.put("reason", reason.to_string());
            }
            FeatureEditError::NotDeletable { kind, reason } => {
                details.put("kind", *kind);
                details.put("reason", reason.to_string());
            }
            FeatureEditError::UnsupportedEdit { kind, edit, .. } => {
                details.put("kind", *kind);
                details.put("edit", *edit);
            }
            FeatureEditError::InvalidValue { what, .. } => details.put("what", *what),
            FeatureEditError::Collision { kind, instance, .. } => {
                details.put("kind", *kind);
                details.put("instance", *instance);
            }
            FeatureEditError::CheckFailed { edit, .. } => details.put("edit", *edit),
            _ => {}
        }
        structured
    }
}

/// A feature parameter as `parameter` (its stable name) and, for a stepped
/// hole's stage parameters, `stage`.
pub(crate) fn put_parameter(
    details: &mut Map<String, Value>,
    parameter: remus_operations::feature_model::Parameter,
) {
    use remus_operations::feature_model::Parameter;
    details.put("parameter", parameter.as_str());
    if let Parameter::StageRadius(stage) | Parameter::StageDepth(stage) = parameter {
        details.put("stage", stage);
    }
}

/// Operations for which the binding publishes direct-edit refusal evidence.
fn is_direct_edit(operation: &str) -> bool {
    operation.starts_with("moveFaces")
        || operation.starts_with("resizeCylindricalFace")
        || matches!(
            operation,
            "pushPullFace"
                | "resizeBlendJournaled"
                | "removeBlendsJournaled"
                | "replaceSurfaceJournaled"
                | "fillet"
                | "filletV2"
                | "filletDetailed"
                | "filletV2Detailed"
                | "filletJournaled"
                | "draftJournaled"
                | "deleteFaces"
                | "editFeature"
                | "previewPreparedGroupEdit"
                | "commitPreparedGroupEdit"
                | "commitPreparedGroupEditJournaled"
        )
}

/// Radius validation for a new cylindrical carrier. Keep the argument
/// diagnostic while distinguishing a finite nonpositive radius from malformed data.
pub(crate) fn validate_resize_radius(
    radius: f64,
    argument: &str,
) -> Result<(), StructuredWasmError> {
    validate_positive(radius, argument).map_err(|error| {
        let kind = if radius.is_finite() {
            RefusalKind::Limit
        } else {
            RefusalKind::InvalidInput
        };
        StructuredWasmError::from(error).with_refusal_kind(kind)
    })
}

impl From<String> for StructuredWasmError {
    fn from(message: String) -> Self {
        Self::invalid_argument(message, None)
    }
}

impl From<&str> for StructuredWasmError {
    fn from(message: &str) -> Self {
        Self::invalid_argument(message, None)
    }
}

impl From<serde_json::Error> for StructuredWasmError {
    fn from(error: serde_json::Error) -> Self {
        Self::internal(error.to_string())
    }
}

impl From<WasmError> for StructuredWasmError {
    fn from(error: WasmError) -> Self {
        let message = error.to_string();
        match error {
            WasmError::InvalidHandle { entity, index } => {
                let mut structured = Self::new(WasmErrorCode::InvalidHandle, message);
                structured.details.put("entity", entity);
                structured.details.put("index", index);
                structured
            }
            WasmError::InvalidInput { .. } => Self::invalid_argument(message, None),
            WasmError::InvalidBrepId {
                location, problem, ..
            } => {
                let mut structured = Self::invalid_argument(message, Some(&location));
                structured.details.put("problem", problem.as_str());
                structured
            }
            WasmError::LinkedSketch(error) => Self::from(error),
            WasmError::Operations(error) => Self::from(error),
            WasmError::Topology(error) => Self::from(error),
            WasmError::Math(error) => Self::from(error),
            WasmError::Check(error) => Self::from(error),
            WasmError::Sketch(error) => match error {
                remus_sketch::SketchError::ResourceLimitExceeded {
                    resource,
                    limit,
                    actual,
                } => Self::resource_limit(message, resource, limit, actual),
                _ => Self::invalid_argument(message, None),
            },
        }
    }
}

impl From<remus_topology::TopologyError> for StructuredWasmError {
    fn from(error: remus_topology::TopologyError) -> Self {
        let message = error.to_string();
        let kernel = &error;
        let (entity, index) = match &error {
            remus_topology::TopologyError::VertexNotFound(id) => ("vertex", Some(id.index())),
            remus_topology::TopologyError::EdgeNotFound(id) => ("edge", Some(id.index())),
            remus_topology::TopologyError::WireNotFound(id) => ("wire", Some(id.index())),
            remus_topology::TopologyError::FaceNotFound(id) => ("face", Some(id.index())),
            remus_topology::TopologyError::ShellNotFound(id) => ("shell", Some(id.index())),
            remus_topology::TopologyError::SolidNotFound(id) => ("solid", Some(id.index())),
            remus_topology::TopologyError::CompoundNotFound(id) => ("compound", Some(id.index())),
            remus_topology::TopologyError::CompSolidNotFound(id) => ("compsolid", Some(id.index())),
            remus_topology::TopologyError::WireNotClosed
            | remus_topology::TopologyError::NotPlanar => ("wire", None),
            remus_topology::TopologyError::InvalidColorChannel { .. } => ("attributes", None),
            remus_topology::TopologyError::JournalDuplicateEvent { .. }
            | remus_topology::TopologyError::RefAmbiguous { .. }
            | remus_topology::TopologyError::RefDangling { .. }
            | remus_topology::TopologyError::RefUnresolvedAcrossOperation { .. }
            | remus_topology::TopologyError::RefUnknownOperation { .. }
            | remus_topology::TopologyError::RefNoMatch { .. }
            | remus_topology::TopologyError::RefStale { .. }
            | remus_topology::TopologyError::JournalSnapshotInvalid { .. } => ("journal", None),
            remus_topology::TopologyError::LoopNotFound(id) => ("loop", Some(id.index())),
            remus_topology::TopologyError::CoedgeNotFound(id) => ("coedge", Some(id.index())),
            remus_topology::TopologyError::LoopWireMismatch { face }
            | remus_topology::TopologyError::LoopNotConnected { face }
            | remus_topology::TopologyError::SeamPcurveAmbiguous { face, .. }
            | remus_topology::TopologyError::SameParameterExceeded { face, .. }
            | remus_topology::TopologyError::SameRangeExceeded { face, .. } => {
                ("face", Some(face.index()))
            }
            remus_topology::TopologyError::Empty { entity } => (*entity, None),
            remus_topology::TopologyError::InvalidToleranceValue { entity, .. } => (*entity, None),
            remus_topology::TopologyError::InvalidBodyClass { entity, .. }
            | remus_topology::TopologyError::BodyClassMismatch { entity, .. } => (*entity, None),
            remus_topology::TopologyError::VertexBallExceeded { vertex, .. } => {
                ("vertex", Some(vertex.index()))
            }
            remus_topology::TopologyError::EdgeTubeExceeded { face, .. } => {
                ("face", Some(face.index()))
            }
            remus_topology::TopologyError::NonManifold { .. } => ("topology", None),
            // Internal control flow for the append-only fast path: rewound
            // and retried internally, never surfaced to callers.
            remus_topology::TopologyError::AppendOnlyGuardTrip { .. } => ("topology", None),
        };
        let mut structured = Self::new(WasmErrorCode::TopologyError, message);
        structured.details.put("entity", entity);
        if let Some(index) = index {
            structured.details.put("index", index);
        }
        structured.with_kernel_diagnostic(kernel)
    }
}

impl From<remus_math::MathError> for StructuredWasmError {
    fn from(error: remus_math::MathError) -> Self {
        if let remus_math::MathError::ResourceLimitExceeded {
            resource,
            limit,
            actual,
        } = error
        {
            return Self::resource_limit(error.to_string(), resource, limit, actual)
                .with_kernel_diagnostic(&error);
        }
        if let remus_math::MathError::CoincidentFitPoints { index } = error {
            return Self::invalid_argument(error.to_string(), None)
                .with_kernel_diagnostic(&error)
                .with_detail("index", index);
        }
        let code = match &error {
            remus_math::MathError::ConvergenceFailure { .. } => WasmErrorCode::OperationFailed,
            remus_math::MathError::Cancelled => WasmErrorCode::Cancelled,
            _ => WasmErrorCode::InvalidArgument,
        };
        Self::new(code, error.to_string()).with_kernel_diagnostic(&error)
    }
}

impl From<remus_math::nurbs::reuse::ReuseError> for StructuredWasmError {
    fn from(error: remus_math::nurbs::reuse::ReuseError) -> Self {
        let diagnostic = error.diagnostic();
        let category = diagnostic.category();
        let code = match category {
            FailureCategory::InvalidInput => WasmErrorCode::InvalidArgument,
            FailureCategory::ResourceLimit => WasmErrorCode::ResourceLimitExceeded,
            FailureCategory::Cancelled => WasmErrorCode::Cancelled,
            _ => WasmErrorCode::OperationFailed,
        };
        let mut structured = Self::new(code, error.to_string()).with_kernel_diagnostic(&error);
        structured.category = category.as_str();
        for (key, value) in diagnostic.details() {
            use remus_math::diagnostic::DetailValue;
            let value = match value {
                DetailValue::Int(value) => Value::from(*value),
                DetailValue::Float(value) => Value::from(*value),
                DetailValue::Text(value) => Value::from(value.clone()),
            };
            structured.details.insert((*key).to_owned(), value);
        }
        structured
    }
}

impl From<remus_check::CheckError> for StructuredWasmError {
    fn from(error: remus_check::CheckError) -> Self {
        let message = error.to_string();
        match error {
            remus_check::CheckError::Topology(error) => Self::from(error),
            remus_check::CheckError::Math(error) => Self::from(error),
            _ => Self::operation_failed(message),
        }
    }
}

impl From<remus_operations::OperationsError> for StructuredWasmError {
    fn from(error: remus_operations::OperationsError) -> Self {
        let message = error.to_string();
        match error {
            remus_operations::OperationsError::ExactOnlyUnattainable { cause } => {
                let mut structured = Self::exact_only_unattainable(message);
                if let Some(cause) = cause {
                    structured.details.put("cause", cause);
                }
                structured
            }
            remus_operations::OperationsError::BlendCluster(error) => {
                let mut structured = Self::operation_failed(message);
                structured.details.put("kernelCode", error.code());
                if let remus_operations::blend_cluster::BlendClusterError::DiameterUnbuildable {
                    diameter,
                    cause,
                    ..
                } = error
                {
                    structured.details.put("requestedDiameter", diameter);
                    structured.details.put("reason", cause.code());
                }
                structured
            }
            remus_operations::OperationsError::InvalidInput { .. }
            | remus_operations::OperationsError::EditRefused { .. } => {
                Self::invalid_argument(message, None)
            }
            remus_operations::OperationsError::DeleteFaces(error) => {
                Self::delete_faces_refusal(message, &error)
            }
            remus_operations::OperationsError::FeatureEdit(error) => {
                Self::feature_edit_refusal(message, &error)
            }
            // The engine built a result that failed its own validation: an
            // engine failure (category `internal`), not the caller's input.
            // One `kernelCode` spelling on every path, the blend code
            // `blend_failure` attaches too.
            remus_operations::OperationsError::PostconditionFailed { error_count, .. } => {
                let mut structured = Self::operation_failed(message);
                structured.details.put("kernelCode", "postcondition-failed");
                structured.details.put("errorCount", error_count);
                structured
            }
            // Same wire code as the untyped inside-out refusal it replaces
            // (`invalid_argument`), with a stable native code beside it.
            // `operation` is left to the binding context, which names the
            // JS entry point.
            remus_operations::OperationsError::OffsetCollapsed {
                distance,
                thickness,
                ..
            } => {
                let mut structured = Self::invalid_argument(message, Some("distance"));
                structured.details.put("kernelCode", "offset_collapsed");
                structured.details.put("distance", distance);
                if let Some(thickness) = thickness {
                    structured.details.put("thickness", thickness);
                }
                structured
            }
            // P-Class 5.7b: a fold no qualified removal exists for. Same wire
            // code as the untyped cavity refusals it replaces, with the
            // stable native code and the shells it names beside it. A
            // separation the certificate could not prove is not a fold the
            // distance caused: it is the certificate's own boundary, so it is
            // `unsupported` and carries no `required` room (the value there is
            // only the proof's clearance).
            remus_operations::OperationsError::OffsetInterference {
                distance,
                interference,
                ..
            } => {
                let unproven =
                    interference.kind == remus_offset::ShellInterferenceKind::SeparationUnproven;
                let mut structured = if unproven {
                    Self::unsupported(message)
                } else {
                    Self::invalid_argument(message, Some("distance"))
                };
                structured.details.put(
                    "kernelCode",
                    if unproven {
                        "offset_separation_unproven"
                    } else {
                        "offset_fold_unresolved"
                    },
                );
                structured.details.put("kind", interference.kind.code());
                structured.details.put("distance", distance);
                structured.details.put("shell", interference.shell);
                if let Some(other) = interference.other_shell {
                    structured.details.put("otherShell", other);
                }
                if let Some(available) = interference.available {
                    structured.details.put("available", available);
                }
                if !unproven {
                    structured.details.put("required", interference.required);
                }
                structured
            }
            // A history-free rim band a face move cannot read as a chamfer or
            // a draft (#1957): the caller's decision, category `unsupported`
            // with a stable native code and the setbacks. Handles are left to
            // the move bindings (`MoveInput::refusal`).
            remus_operations::OperationsError::AmbiguousRimChamfer(band) => {
                let mut structured = Self::unsupported(message);
                structured
                    .details
                    .put("kernelCode", "ambiguous_rim_chamfer");
                structured.details.put("capSetback", band.cap_setback);
                structured.details.put("wallSetback", band.wall_setback);
                structured
            }
            // A declared move-face / replace-surface capability boundary
            // (capability matrix, "Direct edits"): category `unsupported`
            // with a stable native code and the typed cause as `reason`.
            // Surface types only; entity handles may name a rolled-back
            // intermediate solid, so they are left to bindings that can
            // check them against the live input.
            remus_operations::OperationsError::Offset(
                remus_offset::OffsetError::UnsupportedMoveFace {
                    surface_type,
                    cause,
                    ..
                },
            ) => {
                let mut structured = Self::unsupported(message);
                structured
                    .details
                    .put("kernelCode", "unsupported_move_face");
                structured.details.put("reason", cause.code());
                if let remus_offset::UnsupportedMoveCause::UnsupportedNeighbor {
                    selected_surface_type,
                    ..
                } = cause
                {
                    structured.details.put("surfaceType", selected_surface_type);
                    structured.details.put("neighborSurfaceType", surface_type);
                } else {
                    structured.details.put("surfaceType", surface_type);
                }
                structured
            }
            // A topology-preserving direct edit that would change the source
            // adjacency (a face collapses, folds, splits or reaches material
            // it must not): a capability boundary, category `unsupported`,
            // with a stable native code. Like `unsupported_move_face` the
            // entity handles are left to the bindings, which can check them
            // against the live input (`topology_change_refusal`).
            remus_operations::OperationsError::Offset(
                remus_offset::OffsetError::TopologyChange { .. },
            ) => {
                let mut structured = Self::unsupported(message);
                structured.details.put("kernelCode", "topology_change");
                structured
            }
            remus_operations::OperationsError::Unsupported {
                operation: "sweep" | "sweep_guided" | "profile sweep" | "extrude",
                ..
            } => {
                let mut structured = Self::operation_failed(message);
                structured.category = FailureCategory::Unsupported.as_str();
                structured
            }
            remus_operations::OperationsError::Unsupported {
                operation: "revolve_with_entity_evolution",
                ..
            } => {
                let mut structured = Self::operation_failed(message);
                structured.category = FailureCategory::Unsupported.as_str();
                structured
                    .details
                    .put("kernelCode", "revolve_history_unsupported");
                structured
            }
            remus_operations::OperationsError::Topology(error) => Self::from(error),
            remus_operations::OperationsError::Heal(error) => {
                let mut structured = Self::from(error);
                structured.message = message;
                structured
            }
            remus_operations::OperationsError::Math(error) => Self::from(error),
            remus_operations::OperationsError::Algo(remus_algo::error::AlgoError::Math(error)) => {
                Self::from(error)
            }
            remus_operations::OperationsError::Algo(error) => {
                let mut structured = Self::from(error);
                structured.message = message;
                structured
            }
            remus_operations::OperationsError::Check(error) => {
                let mut structured = Self::from(error);
                structured.message = message;
                structured
            }
            remus_operations::OperationsError::PatternInstancesOverlap {
                first,
                second,
                overlap_volume,
                threshold,
            } => {
                let mut structured = Self::operation_failed(message);
                structured.category = FailureCategory::Unsupported.as_str();
                structured
                    .details
                    .put("kernelCode", "pattern_instances_overlap");
                structured.details.put("firstInstance", first);
                structured.details.put("secondInstance", second);
                structured.details.put("overlapVolume", overlap_volume);
                structured.details.put("threshold", threshold);
                structured
            }
            remus_operations::OperationsError::BodyClassMeasureMismatch {
                operation,
                expected,
                actual,
            } => {
                let mut structured = Self::invalid_argument(message, None);
                structured
                    .details
                    .put("kernelCode", "body_class_measure_mismatch");
                structured.details.put("operation", operation);
                structured.details.put("expected", expected);
                structured.details.put("actual", actual);
                structured
            }
            remus_operations::OperationsError::BodyClassOperationUnsupported {
                operation,
                actual,
            } => {
                let mut structured = Self::operation_failed(message);
                structured.category = FailureCategory::Unsupported.as_str();
                structured
                    .details
                    .put("kernelCode", "body_class_operand_unsupported");
                structured.details.put("operation", operation);
                structured.details.put("actual", actual);
                structured
            }
            remus_operations::OperationsError::BodyValidationFailed {
                body_class,
                error_count,
            } => {
                let mut structured = Self::new(WasmErrorCode::TopologyError, message);
                structured
                    .details
                    .put("kernelCode", "body_validation_failed");
                structured.details.put("bodyClass", body_class);
                structured.details.put("errorCount", error_count);
                structured
            }
            remus_operations::OperationsError::HealingValidationFailed {
                operations_errors,
                check_errors,
                healing,
            } => {
                let mut structured = Self::new(WasmErrorCode::TopologyError, message);
                structured.category = FailureCategory::InvalidTopology.as_str();
                structured
                    .details
                    .put("kernelCode", "healing_validation_failed");
                structured
                    .details
                    .put("operationsErrorCount", operations_errors);
                structured.details.put("checkErrorCount", check_errors);
                structured.details.put(
                    "repairs",
                    Value::Array(
                        healing
                            .changes()
                            .into_iter()
                            .map(|change| {
                                crate::json_out::json_object!({
                                    "kind": change.kind.code(),
                                    "count": change.count,
                                })
                            })
                            .collect(),
                    ),
                );
                structured
            }
            remus_operations::OperationsError::HealingVerificationUnavailable {
                validator,
                healing,
                ..
            } => {
                let mut structured = Self::operation_failed(message);
                structured
                    .details
                    .put("kernelCode", "healing_verification_unavailable");
                structured.details.put("validator", validator);
                structured.details.put(
                    "repairs",
                    Value::Array(
                        healing
                            .changes()
                            .into_iter()
                            .map(|change| {
                                crate::json_out::json_object!({
                                    "kind": change.kind.code(),
                                    "count": change.count,
                                })
                            })
                            .collect(),
                    ),
                );
                structured
            }
            remus_operations::OperationsError::HealingRepairRefused {
                refusal_count,
                actions,
                refusals,
            } => {
                let mut structured = Self::operation_failed(message);
                structured.category = FailureCategory::Unsupported.as_str();
                structured
                    .details
                    .put("kernelCode", "healing_repair_refused");
                structured.details.put("refusalCount", refusal_count);
                structured.details.put(
                    "repairs",
                    Value::Array(
                        actions
                            .into_iter()
                            .map(|action| {
                                crate::json_out::json_object!({
                                    "kind": action.kind.code(),
                                    "count": action.count,
                                })
                            })
                            .collect(),
                    ),
                );
                structured.details.put(
                    "refusals",
                    Value::Array(
                        refusals
                            .into_iter()
                            .map(|refusal| {
                                crate::json_out::json_object!({
                                    "kind": refusal.kind.code(),
                                    "count": refusal.count,
                                })
                            })
                            .collect(),
                    ),
                );
                structured
            }
            remus_operations::OperationsError::ConfiguredHealingValidationFailed {
                operations_errors,
                check_errors,
                actions,
            } => {
                let mut structured = Self::new(WasmErrorCode::TopologyError, message);
                structured.category = FailureCategory::InvalidTopology.as_str();
                structured
                    .details
                    .put("kernelCode", "healing_validation_failed");
                structured
                    .details
                    .put("operationsErrorCount", operations_errors);
                structured.details.put("checkErrorCount", check_errors);
                structured.details.put(
                    "repairs",
                    Value::Array(
                        actions
                            .into_iter()
                            .map(|action| {
                                crate::json_out::json_object!({
                                    "kind": action.kind.code(),
                                    "count": action.count,
                                })
                            })
                            .collect(),
                    ),
                );
                structured
            }
            remus_operations::OperationsError::ConfiguredHealingVerificationUnavailable {
                validator,
                actions,
                ..
            } => {
                let mut structured = Self::operation_failed(message);
                structured
                    .details
                    .put("kernelCode", "healing_verification_unavailable");
                structured.details.put("validator", validator);
                structured.details.put(
                    "repairs",
                    Value::Array(
                        actions
                            .into_iter()
                            .map(|action| {
                                crate::json_out::json_object!({
                                    "kind": action.kind.code(),
                                    "count": action.count,
                                })
                            })
                            .collect(),
                    ),
                );
                structured
            }
            _ => Self::operation_failed(message),
        }
    }
}

impl From<remus_geometry::error::GeomError> for StructuredWasmError {
    fn from(error: remus_geometry::error::GeomError) -> Self {
        Self::operation_failed(error.to_string())
    }
}

impl From<remus_heal::HealError> for StructuredWasmError {
    fn from(error: remus_heal::HealError) -> Self {
        let message = error.to_string();
        match error {
            remus_heal::HealError::ResourceLimitExceeded {
                resource,
                limit,
                actual,
            } => Self::resource_limit(message, resource, limit, actual),
            _ => Self::operation_failed(message),
        }
    }
}

impl From<remus_algo::error::AlgoError> for StructuredWasmError {
    fn from(error: remus_algo::error::AlgoError) -> Self {
        if let remus_algo::error::AlgoError::ResourceLimitExceeded {
            resource,
            limit,
            actual,
        } = &error
        {
            return Self::resource_limit(error.to_string(), resource, *limit, *actual)
                .with_kernel_diagnostic(&error);
        }
        let diagnostic = error.diagnostic();
        let mut structured = Self::operation_failed(error.to_string());
        structured.category = diagnostic.category().as_str();
        structured.details.put("kernelCode", diagnostic.code());
        // The N-ary fuse refusal's cause is part of its wire contract.
        if let remus_algo::error::AlgoError::UnsupportedNaryFuse { cause, .. } = &error {
            structured.details.put("reason", cause.code());
        }
        structured
    }
}

impl From<remus_io::IoError> for StructuredWasmError {
    fn from(error: remus_io::IoError) -> Self {
        let message = error.to_string();
        match error {
            remus_io::IoError::LimitExceeded {
                resource,
                limit,
                actual,
            } => Self::resource_limit(message, resource, limit, actual),
            remus_io::IoError::ParseError { .. } => Self::invalid_argument(message, None),
            remus_io::IoError::InvalidValidationProperties { code, .. } => {
                let mut structured = Self::invalid_argument(message, None);
                structured.details.put("kernelCode", code);
                structured
            }
            remus_io::IoError::InvalidTopology { .. } => {
                Self::new(WasmErrorCode::TopologyError, message)
            }
            remus_io::IoError::Topology(error) => Self::from(error),
            remus_io::IoError::Operations(error) => Self::from(error),
            _ => Self::internal(message),
        }
    }
}

/// Validate that a `f64` value is finite (not NaN or infinite).
///
/// # Errors
///
/// Returns [`WasmError::InvalidInput`] if `value` is NaN or infinite.
pub fn validate_finite(value: f64, name: &str) -> Result<(), WasmError> {
    value
        .is_finite()
        .then_some(())
        .ok_or_else(|| WasmError::InvalidInput {
            reason: format!("{name} must be finite, got {value}"),
        })
}

/// Validate that every element of a JS-supplied `f64` array is finite.
///
/// NaN and infinity survive every tolerance comparison in the kernel (a
/// comparison against NaN is always false), so a poisoned coordinate is not
/// caught downstream — it silently produces geometry that measures, validates,
/// and exports as if it were sound. The public boundary is the only place the
/// bad value is still attributable to the caller's input, so reject it here.
///
/// # Errors
///
/// Returns [`WasmError::InvalidInput`] naming the first offending index.
pub fn validate_all_finite(values: &[f64], name: &str) -> Result<(), WasmError> {
    match values.iter().position(|v| !v.is_finite()) {
        None => Ok(()),
        Some(index) => Err(WasmError::InvalidInput {
            reason: format!(
                "{name}[{index}] must be finite, got {value}",
                value = values[index]
            ),
        }),
    }
}

/// Validate that a `f64` value is finite and strictly positive.
///
/// # Errors
///
/// Returns [`WasmError::InvalidInput`] if `value` is NaN, infinite, zero,
/// or negative.
pub fn validate_positive(value: f64, name: &str) -> Result<(), WasmError> {
    validate_finite(value, name)?;
    (value > 0.0)
        .then_some(())
        .ok_or_else(|| WasmError::InvalidInput {
            reason: format!("{name} must be positive, got {value}"),
        })
}

/// Validate a JS-controlled scalar before it reaches a loop or allocation.
///
/// # Errors
///
/// Returns [`WasmError::InvalidInput`] when `value` exceeds the public work
/// budget.
pub fn validate_work_count(value: u32, name: &str) -> Result<usize, WasmError> {
    if value > MAX_WASM_WORK_ITEMS {
        return Err(WasmError::InvalidInput {
            reason: format!("{name} must be at most {MAX_WASM_WORK_ITEMS}, got {value}"),
        });
    }
    Ok(value as usize)
}

/// Validate the total work implied by two multiplicative JS counts.
///
/// # Errors
///
/// Returns [`WasmError::InvalidInput`] when the product exceeds the public
/// work budget.
pub fn validate_work_product(left: u32, right: u32, name: &str) -> Result<usize, WasmError> {
    let work = u64::from(left) * u64::from(right);
    if work > u64::from(MAX_WASM_WORK_ITEMS) {
        return Err(WasmError::InvalidInput {
            reason: format!("{name} must be at most {MAX_WASM_WORK_ITEMS}, got {work}"),
        });
    }
    Ok(work as usize)
}

/// Bound the solid-wide work implied by a multi-face direct edit.
///
/// # Errors
///
/// Returns [`WasmError::InvalidInput`] when repeated full-solid scans implied
/// by the selected faces exceed the operation budget.
pub fn validate_move_faces_work(
    entity_count: usize,
    incident_edge_count: usize,
) -> Result<(), WasmError> {
    let work = (entity_count as u64).saturating_mul((incident_edge_count as u64).saturating_add(1));
    if work > MAX_MOVE_FACES_TOPOLOGY_WORK {
        return Err(WasmError::InvalidInput {
            reason: format!(
                "moveFaces topology work must be at most {MAX_MOVE_FACES_TOPOLOGY_WORK}, got {work}"
            ),
        });
    }
    Ok(())
}

/// Validate a JS-supplied iteration budget (a non-negative integer count).
///
/// Zero is legal — it disables the governed refinement entirely, matching the
/// Rust-side `WorkBudgets` semantics. The upper bound reuses the public work
/// budget so a JS caller cannot buy unbounded per-refinement work.
///
/// # Errors
///
/// Returns [`WasmError::InvalidInput`] if `value` is NaN, infinite, negative,
/// fractional, or exceeds the public work budget.
pub fn validate_iteration_budget(value: f64, name: &str) -> Result<usize, WasmError> {
    validate_finite(value, name)?;
    if value < 0.0 || value.fract() != 0.0 {
        return Err(WasmError::InvalidInput {
            reason: format!("{name} must be a non-negative integer, got {value}"),
        });
    }
    if value > f64::from(MAX_WASM_WORK_ITEMS) {
        return Err(WasmError::InvalidInput {
            reason: format!("{name} must be at most {MAX_WASM_WORK_ITEMS}, got {value}"),
        });
    }
    Ok(value as usize)
}

/// Bound a potentially quadratic face-pair query before topology work starts.
///
/// # Errors
///
/// Returns [`WasmError::InvalidInput`] when the face count exceeds the query
/// budget.
pub fn validate_face_pair_count(value: u32) -> Result<usize, WasmError> {
    if value > MAX_WASM_FACE_PAIR_FACES {
        return Err(WasmError::InvalidInput {
            reason: format!(
                "solid faces for face-pair query must be at most {MAX_WASM_FACE_PAIR_FACES}, got {value}"
            ),
        });
    }
    Ok(value as usize)
}

/// A coordinate for a refusal message: six decimals at most, trailing zeros
/// and a negative zero dropped, so `-5.000000000000001` reads `-5`. A nonzero
/// value six decimals would round to zero keeps six significant digits in
/// exponent form (`4e-7`), so it never reads as the origin.
fn short_coordinate(value: f64) -> String {
    if value != 0.0 && value.abs() < 5e-7 {
        let text = format!("{value:.5e}");
        let (mantissa, exponent) = text.split_once('e').unwrap_or((&text, "0"));
        let mantissa = mantissa.trim_end_matches('0').trim_end_matches('.');
        return format!("{mantissa}e{exponent}");
    }
    let text = format!("{value:.6}");
    let text = text.trim_end_matches('0').trim_end_matches('.');
    if text == "-0" {
        "0".to_string()
    } else {
        text.to_string()
    }
}

fn short_point(x: f64, y: f64, z: f64) -> String {
    format!(
        "({}, {}, {})",
        short_coordinate(x),
        short_coordinate(y),
        short_coordinate(z)
    )
}

fn point_json(point: remus_math::vec::Point3) -> Value {
    serde_json::json!([point.x(), point.y(), point.z()])
}

fn handle_list(handles: &[u32]) -> String {
    match handles {
        [] => String::new(),
        [one] => one.to_string(),
        [rest @ .., last] => format!(
            "{} and {last}",
            rest.iter()
                .map(u32::to_string)
                .collect::<Vec<_>>()
                .join(", ")
        ),
    }
}

/// One located refusal site: its sentence for the message and its
/// `details.sites` entry.
fn describe_blend_site(
    site: &remus_operations::blend_ops::RefusalSite,
    selected: &[remus_topology::edge::EdgeId],
) -> (String, Value) {
    use crate::handles::{edge_id_to_u32, face_id_to_u32, vertex_id_to_u32};
    use remus_operations::blend_ops::RefusalSite;
    match site {
        RefusalSite::Vertex {
            vertex,
            position,
            edges,
        } => {
            let handle = vertex_id_to_u32(*vertex);
            let all: Vec<u32> = edges.iter().map(|&e| edge_id_to_u32(e)).collect();
            let chosen: Vec<u32> = edges
                .iter()
                .filter(|e| selected.contains(e))
                .map(|&e| edge_id_to_u32(e))
                .collect();
            let meeting = if chosen.is_empty() {
                String::new()
            } else {
                format!(", where selected edges {} meet", handle_list(&chosen))
            };
            let text = format!(
                "vertex {handle} is at {}{meeting}",
                short_point(position.x(), position.y(), position.z())
            );
            let value = crate::json_out::json_object!({
                "kind": "vertex",
                "vertex": handle,
                "position": point_json(*position),
                "edges": all,
                "selectedEdges": chosen,
            });
            (text, value)
        }
        RefusalSite::Edge {
            edge,
            curve,
            start,
            end,
            middle,
        } => {
            let handle = edge_id_to_u32(*edge);
            let through = middle.map_or_else(String::new, |middle| {
                format!(
                    " through {}",
                    short_point(middle.x(), middle.y(), middle.z())
                )
            });
            let text = format!(
                "edge {handle} is a {curve} from {} to {}{through}",
                short_point(start.x(), start.y(), start.z()),
                short_point(end.x(), end.y(), end.z()),
            );
            let value = crate::json_out::json_object!({
                "kind": "edge",
                "edge": handle,
                "curve": curve,
                "start": point_json(*start),
                "end": point_json(*end),
                "middle": middle.map(point_json),
            });
            (text, value)
        }
        RefusalSite::Face {
            face,
            surface,
            min,
            max,
            normal,
        } => {
            let handle = face_id_to_u32(*face);
            let facing = normal.map_or_else(String::new, |normal| {
                format!(
                    " facing {}",
                    short_point(normal.x(), normal.y(), normal.z())
                )
            });
            let text = format!(
                "face {handle} is a {surface}{facing} spanning {} to {}",
                short_point(min.x(), min.y(), min.z()),
                short_point(max.x(), max.y(), max.z())
            );
            let value = crate::json_out::json_object!({
                "kind": "face",
                "face": handle,
                "surface": surface,
                "min": point_json(*min),
                "max": point_json(*max),
                "normal": normal.map(|n| serde_json::json!([n.x(), n.y(), n.z()])),
            });
            (text, value)
        }
    }
}

#[cfg(test)]
mod work_limit_tests {
    #![allow(clippy::unwrap_used)]

    use super::{
        MAX_MOVE_FACES_TOPOLOGY_WORK, MAX_WASM_FACE_PAIR_FACES, MAX_WASM_WORK_ITEMS, WasmErrorCode,
        validate_face_pair_count, validate_move_faces_work, validate_work_count,
        validate_work_product,
    };

    #[test]
    fn healing_resource_refusal_preserves_classification() {
        let refusal = || remus_heal::HealError::ResourceLimitExceeded {
            resource: "duplicate_face_work",
            limit: 50_000_000,
            actual: 50_000_001,
        };
        for structured in [
            super::StructuredWasmError::from(refusal()),
            super::StructuredWasmError::from(remus_operations::OperationsError::Heal(refusal())),
        ] {
            assert_eq!(structured.code, WasmErrorCode::ResourceLimitExceeded);
            assert_eq!(
                structured.category,
                remus_math::diagnostic::FailureCategory::ResourceLimit.as_str()
            );
            assert_eq!(structured.details["resource"], "duplicate_face_work");
            assert_eq!(structured.details["limit"], 50_000_000);
            assert_eq!(structured.details["actual"], 50_000_001);
        }
    }

    #[test]
    fn chamfer_chain_refusal_names_the_chain_handles() {
        let error = remus_operations::OperationsError::ChamferTangentChainRequired {
            selected: vec![43],
            chain: vec![43, 40, 41, 44, 45],
            reason: "chamfer: unsupported configuration: corner on a curved face".into(),
        };
        let message = error.to_string();
        let structured = super::StructuredWasmError::blend_failure(error);
        assert_eq!(structured.message, message);
        assert_eq!(
            structured.details["kernelCode"],
            "chamfer-tangent-chain-required"
        );
        assert_eq!(
            structured.details["chainEdges"],
            serde_json::json!([43, 40, 41, 44, 45])
        );
    }

    /// #1814: a blend whose result fails its own validation postcondition
    /// blames the engine (`operation_failed` / `internal`), not the input
    /// (`invalid_argument` / `invalid_input`, its code before), on the batch
    /// path and on the blend path that the direct bindings prefix.
    #[test]
    fn blend_postcondition_failure_is_an_engine_failure() {
        let error = || remus_operations::OperationsError::PostconditionFailed {
            operation: "fillet",
            error_count: 2,
            summary: "shell has 2 connected components (7 of 8 faces reached); \
                      shell has 66 free (boundary) edges"
                .into(),
        };
        let message = error().to_string();
        assert_eq!(
            message,
            "fillet postcondition validation failed with 2 error(s): shell has 2 connected \
             components (7 of 8 faces reached); shell has 66 free (boundary) edges"
        );
        assert_eq!(
            remus_operations::blend_ops::blend_failure_code(&error()),
            "postcondition-failed"
        );
        for structured in [
            super::StructuredWasmError::from(error()),
            super::StructuredWasmError::blend_failure(error()),
        ] {
            assert_eq!(structured.code, WasmErrorCode::OperationFailed);
            assert_eq!(structured.code.as_str(), "operation_failed");
            assert_eq!(structured.category, "internal");
            assert_eq!(structured.message, message);
            assert_eq!(structured.details["kernelCode"], "postcondition-failed");
            assert_eq!(structured.details["errorCount"], 2);
        }
        // Input rejected before an engine runs keeps its code.
        let invalid = remus_operations::OperationsError::InvalidInput {
            reason: "radius must be finite and positive, got -1".into(),
        };
        assert_eq!(
            remus_operations::blend_ops::blend_failure_code(&invalid),
            "invalid-input"
        );
        let structured = super::StructuredWasmError::blend_failure(invalid);
        assert_eq!(structured.code, WasmErrorCode::InvalidArgument);
        assert_eq!(structured.category, "invalid_input");
        assert_eq!(structured.details["kernelCode"], "invalid-input");
    }

    #[test]
    fn ordinary_healing_errors_keep_the_wrapped_message() {
        let error = remus_operations::OperationsError::Heal(remus_heal::HealError::FixFailed(
            "unsupported carrier".into(),
        ));
        let message = error.to_string();
        let structured = super::StructuredWasmError::from(error);
        assert_eq!(structured.code, WasmErrorCode::OperationFailed);
        assert_eq!(structured.message, message);
    }

    #[test]
    fn gfa_work_refusal_preserves_resource_details_through_operations() {
        let error = remus_operations::OperationsError::Algo(
            remus_algo::error::AlgoError::ResourceLimitExceeded {
                resource: "GFA vertex pairs",
                limit: 255,
                actual: 256,
            },
        );
        let structured = super::StructuredWasmError::from(error);
        assert_eq!(structured.code, WasmErrorCode::ResourceLimitExceeded);
        assert_eq!(structured.category, "resource_limit");
        assert_eq!(structured.details["resource"], "GFA vertex pairs");
        assert_eq!(structured.details["limit"], 255);
        assert_eq!(structured.details["actual"], 256);
        assert_eq!(structured.details["kernelCode"], "resource_limit_exceeded");
        let (code, category, details) = structured.into_direct_parts();
        assert_eq!(code, "resource_limit_exceeded");
        assert_eq!(category, "resource_limit");
        assert_eq!(details["actual"], 256);

        let control = super::StructuredWasmError::from(
            remus_algo::error::AlgoError::AssemblyFailed("no faces selected".into()),
        );
        assert_eq!(control.code, WasmErrorCode::OperationFailed);
        assert_eq!(control.details["kernelCode"], "assembly_failed");
    }

    #[test]
    fn math_fit_refusals_keep_their_classification() {
        let structured =
            super::StructuredWasmError::from(remus_math::MathError::ResourceLimitExceeded {
                resource: "fit_points",
                limit: 1 << 20,
                actual: (1 << 20) + 1,
            });
        assert_eq!(structured.code, WasmErrorCode::ResourceLimitExceeded);
        assert_eq!(structured.category, "resource_limit");
        assert_eq!(structured.details["resource"], "fit_points");
        assert_eq!(structured.details["limit"], 1 << 20);
        assert_eq!(structured.details["actual"], (1 << 20) + 1);
        assert_eq!(structured.details["kernelCode"], "resource_limit_exceeded");

        let coincident =
            super::StructuredWasmError::from(remus_math::MathError::CoincidentFitPoints {
                index: 7,
            });
        assert_eq!(coincident.code, WasmErrorCode::InvalidArgument);
        assert_eq!(coincident.category, "invalid_input");
        assert_eq!(coincident.details["kernelCode"], "coincident_fit_points");
        assert_eq!(coincident.details["index"], 7);
        // The operations wrapper delegates and keeps the detail.
        let wrapped = super::StructuredWasmError::from(remus_operations::OperationsError::Math(
            remus_math::MathError::CoincidentFitPoints { index: 7 },
        ));
        assert_eq!(wrapped.code, WasmErrorCode::InvalidArgument);
        assert_eq!(wrapped.details["index"], 7);
    }

    #[test]
    fn unproved_variable_boundary_is_unsupported_without_changing_other_errors() {
        let boundary = super::StructuredWasmError::blend_failure(
            remus_operations::OperationsError::Unsupported {
                operation: "fillet_variable",
                reason: "boundary certificate unavailable".into(),
            },
        );
        assert_eq!(boundary.code, WasmErrorCode::OperationFailed);
        assert_eq!(boundary.category, "unsupported");
        assert_eq!(
            boundary.details["kernelCode"],
            "unsupported-variable-boundary"
        );
        let existing = super::StructuredWasmError::blend_failure(
            remus_operations::OperationsError::Unsupported {
                operation: "another_operation",
                reason: "existing generic contract".into(),
            },
        );
        assert_eq!(existing.code, WasmErrorCode::OperationFailed);
        assert_eq!(existing.category, "internal");
        assert_eq!(existing.details["kernelCode"], "fillet-failed");
    }

    #[test]
    fn move_face_refusals_project_their_typed_cause() {
        use remus_offset::{OffsetError, UnsupportedMoveCause};

        // Registry pin: `unsupported_move_face` and its `reason` codes are a
        // public wire contract; the cause is read from the typed field,
        // never from the message.
        let mut topo = remus_topology::Topology::new();
        let solid = remus_operations::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        let faces = remus_topology::explorer::solid_faces(&topo, solid).unwrap();
        let edge = remus_topology::explorer::solid_edges(&topo, solid).unwrap()[0];
        let refusal = |face, surface_type, cause| {
            super::StructuredWasmError::from(remus_operations::OperationsError::Offset(
                OffsetError::UnsupportedMoveFace {
                    face,
                    surface_type,
                    cause,
                    reason: "prose that is not parsed".into(),
                },
            ))
        };
        let cases = [
            (
                refusal(
                    faces[1],
                    "sphere",
                    UnsupportedMoveCause::UnsupportedNeighbor {
                        selected: faces[0],
                        selected_surface_type: "cylinder",
                        edge,
                    },
                ),
                "unsupported_neighbor",
                Some("sphere"),
            ),
            (
                refusal(
                    faces[0],
                    "cylinder",
                    UnsupportedMoveCause::PartialReversedWall,
                ),
                "partial_reversed_wall",
                None,
            ),
            (
                refusal(faces[0], "cylinder", UnsupportedMoveCause::Unclassified),
                "unclassified",
                None,
            ),
        ];
        for (structured, reason, neighbor) in cases {
            assert_eq!(structured.code, WasmErrorCode::OperationFailed);
            assert_eq!(structured.category, "unsupported");
            assert_eq!(structured.details["kernelCode"], "unsupported_move_face");
            assert_eq!(structured.details["reason"], reason);
            assert_eq!(structured.details["surfaceType"], "cylinder");
            assert_eq!(
                structured
                    .details
                    .get("neighborSurfaceType")
                    .and_then(|v| v.as_str()),
                neighbor
            );
            assert!(structured.message.contains("move-face does not support"));
            let (code, category, details) = structured.into_direct_parts();
            assert_eq!(code, "unsupported_move_face");
            assert_eq!(category, "unsupported");
            assert_eq!(details["reason"], reason);
        }

        // Other offset failures keep their existing projection.
        let other = super::StructuredWasmError::from(remus_operations::OperationsError::Offset(
            OffsetError::AssemblyFailed {
                reason: "wire loop walk".into(),
            },
        ));
        assert_eq!(other.code, WasmErrorCode::OperationFailed);
        assert_eq!(other.category, "internal");
        assert!(other.details.get("kernelCode").is_none());
    }

    #[test]
    fn direct_fallback_codes_match_batch_v2_serialization() {
        for code in [
            WasmErrorCode::InvalidJson,
            WasmErrorCode::BatchLimitExceeded,
            WasmErrorCode::MissingOperation,
            WasmErrorCode::UnknownOperation,
            WasmErrorCode::InvalidArgument,
            WasmErrorCode::InvalidHandle,
            WasmErrorCode::TopologyError,
            WasmErrorCode::OperationFailed,
            WasmErrorCode::Cancelled,
            WasmErrorCode::ResourceLimitExceeded,
            WasmErrorCode::InternalError,
        ] {
            assert_eq!(serde_json::to_value(code).unwrap(), code.as_str());
        }
    }

    #[test]
    fn move_faces_work_is_bounded_by_topology_and_incident_edges() {
        validate_move_faces_work(10_000, 99).unwrap();
        let error = validate_move_faces_work(10_000, 100).unwrap_err();
        assert!(
            error
                .to_string()
                .contains(&format!("at most {MAX_MOVE_FACES_TOPOLOGY_WORK}"))
        );
    }

    #[test]
    fn scalar_work_count_accepts_limit_and_rejects_larger_values() {
        assert_eq!(
            validate_work_count(MAX_WASM_WORK_ITEMS, "segments").unwrap(),
            MAX_WASM_WORK_ITEMS as usize
        );
        let error = validate_work_count(MAX_WASM_WORK_ITEMS + 1, "segments").unwrap_err();
        assert_eq!(
            error.to_string(),
            "invalid input: segments must be at most 10000, got 10001"
        );
        assert!(validate_work_count(u32::MAX, "segments").is_err());
    }

    #[test]
    fn face_pair_query_has_a_quadratic_work_bound() {
        assert_eq!(
            validate_face_pair_count(MAX_WASM_FACE_PAIR_FACES).unwrap(),
            MAX_WASM_FACE_PAIR_FACES as usize
        );
        assert!(validate_face_pair_count(MAX_WASM_FACE_PAIR_FACES + 1).is_err());
    }

    #[test]
    fn multiplicative_work_count_is_limited_by_total() {
        assert_eq!(
            validate_work_product(100, 100, "grid copies").unwrap(),
            10_000
        );
        assert!(validate_work_product(101, 100, "grid copies").is_err());
        assert!(validate_work_product(u32::MAX, u32::MAX, "grid copies").is_err());
    }
}

#[cfg(test)]
mod short_coordinate_tests {
    use super::short_coordinate;

    #[test]
    fn coordinates_read_short_and_never_round_to_the_origin() {
        assert_eq!(short_coordinate(-5.000_000_000_000_001), "-5");
        assert_eq!(short_coordinate(-0.0), "0");
        assert_eq!(short_coordinate(0.0), "0");
        assert_eq!(short_coordinate(12.5), "12.5");
        assert_eq!(short_coordinate(1e-6), "0.000001");
        assert_eq!(short_coordinate(4e-7), "4e-7");
        assert_eq!(short_coordinate(-1.234_567e-9), "-1.23457e-9");
    }
}
