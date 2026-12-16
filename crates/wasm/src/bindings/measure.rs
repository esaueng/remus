// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Measurement, validation, and distance query bindings.

#![allow(clippy::missing_errors_doc)]

use wasm_bindgen::prelude::*;

use remus_math::vec::Point3;
use remus_operations::measure;

use crate::error::{WasmError, validate_finite, validate_positive};
use crate::kernel::RemusKernel;

/// Deepest refinement `massProperties` accepts; the native integrator caps any
/// larger request at this safety depth, so the binding refuses it instead of
/// clamping silently.
const MASS_PROPERTIES_MAX_DEPTH: usize = 32;

/// Native query shared by the direct binding and both batch contracts.
pub(super) fn mesh_quality_at(
    topo: &remus_topology::Topology,
    solid: remus_topology::solid::SolidId,
    deflection: f64,
    angular_tol: f64,
) -> Result<remus_operations::tessellate::WeldedMeshQuality, remus_operations::OperationsError> {
    let mesh = remus_operations::tessellate::tessellate_solid_for_analysis(
        topo,
        solid,
        deflection,
        angular_tol,
    )?;
    Ok(remus_operations::tessellate::welded_mesh_quality(&mesh))
}

/// Resolve the optional `massProperties` numerical controls onto the native
/// [`measure::mass_properties_default_options`].
///
/// An absent control keeps its default, so the no-argument call is the
/// historical `massProperties`. A present control is validated strictly;
/// failures name the JS argument that caused them.
pub fn mass_properties_options(
    adaptive_eps: Option<f64>,
    max_depth: Option<f64>,
    gauss_order: Option<f64>,
) -> Result<remus_check::properties::PropertiesOptions, (WasmError, &'static str)> {
    let mut options = measure::mass_properties_default_options();
    if let Some(eps) = adaptive_eps {
        validate_positive(eps, "adaptiveEps").map_err(|e| (e, "adaptiveEps"))?;
        options.adaptive_eps = eps;
    }
    if let Some(depth) = max_depth {
        let depth = crate::error::validate_iteration_budget(depth, "maxDepth")
            .map_err(|e| (e, "maxDepth"))?;
        if depth > MASS_PROPERTIES_MAX_DEPTH {
            return Err((
                WasmError::InvalidInput {
                    reason: format!(
                        "maxDepth must be at most {MASS_PROPERTIES_MAX_DEPTH}, got {depth}"
                    ),
                },
                "maxDepth",
            ));
        }
        options.max_depth = depth;
    }
    if let Some(order) = gauss_order {
        let order = crate::error::validate_iteration_budget(order, "gaussOrder")
            .map_err(|e| (e, "gaussOrder"))?;
        if !(1..=remus_math::quadrature::MAX_ORDER).contains(&order) {
            return Err((
                WasmError::InvalidInput {
                    reason: format!(
                        "gaussOrder must be in 1..={}, got {order}",
                        remus_math::quadrature::MAX_ORDER
                    ),
                },
                "gaussOrder",
            ));
        }
        options.gauss_order = order;
    }
    Ok(options)
}

/// Serialize mass properties into the `MassPropertiesResult` shape.
pub fn mass_properties_result(
    props: &remus_check::properties::GProps,
) -> crate::types::MassPropertiesResult {
    let (moments, axes) = props.principal_inertia();
    crate::types::MassPropertiesResult {
        volume: props.mass,
        center_of_mass: vec![props.center.x(), props.center.y(), props.center.z()],
        inertia: props.inertia.to_vec(),
        principal_moments: moments.to_vec(),
        principal_axes: axes.iter().flatten().copied().collect(),
    }
}

fn detailed_validation_result(
    report: remus_operations::validate::ValidationReport,
) -> crate::types::ValidationReportResult {
    #[allow(clippy::cast_possible_truncation)]
    let error_count = report.error_count() as u32;
    #[allow(clippy::cast_possible_truncation)]
    let warning_count = report.warning_count() as u32;
    let issues = report
        .issues
        .into_iter()
        .map(|issue| crate::types::ValidationIssueResult {
            severity: match issue.severity {
                remus_operations::validate::Severity::Error => "error".into(),
                remus_operations::validate::Severity::Warning => "warning".into(),
            },
            description: issue.description,
        })
        .collect();

    crate::types::ValidationReportResult {
        error_count,
        warning_count,
        issues,
    }
}

fn detailed_sheet_validation_result(
    report: remus_check::validate::ValidationReport,
) -> crate::types::ValidationReportResult {
    #[allow(clippy::cast_possible_truncation)]
    let error_count = report.error_count() as u32;
    #[allow(clippy::cast_possible_truncation)]
    let warning_count = report.warning_count() as u32;
    let issues = report
        .issues
        .into_iter()
        .map(|issue| crate::types::ValidationIssueResult {
            severity: match issue.severity {
                remus_check::validate::Severity::Info => "info".into(),
                remus_check::validate::Severity::Error => "error".into(),
                remus_check::validate::Severity::Warning => "warning".into(),
            },
            description: issue.description,
        })
        .collect();

    crate::types::ValidationReportResult {
        error_count,
        warning_count,
        issues,
    }
}

#[wasm_bindgen]
impl RemusKernel {
    // ── Measurement ───────────────────────────────────────────────

    /// Compute the axis-aligned bounding box of a solid.
    ///
    /// Returns `[min_x, min_y, min_z, max_x, max_y, max_z]`.
    ///
    /// # Errors
    ///
    /// Returns an error if the solid handle is invalid or has no vertices.
    #[wasm_bindgen(js_name = "boundingBox")]
    pub fn bounding_box(&self, solid: u32) -> Result<Vec<f64>, JsError> {
        let solid_id = self.resolve_solid(solid)?;
        let aabb = measure::solid_bounding_box(&self.topo, solid_id)?;
        Ok(vec![
            aabb.min.x(),
            aabb.min.y(),
            aabb.min.z(),
            aabb.max.x(),
            aabb.max.y(),
            aabb.max.z(),
        ])
    }

    /// Compute the volume of a solid.
    ///
    /// Exact analytic and Gauss-quadrature paths run first, so the result
    /// is deflection-independent on those paths; `deflection` only controls
    /// the tessellation fallback. A body with a face the per-face routes
    /// mis-measure (a quadric wall trimmed by a NURBS curve, such as a
    /// countersink cut through a wall) is measured on its closed whole-solid
    /// mesh; if that mesh comes out open, the exact Gauss integral is
    /// returned instead, never the per-face estimate.
    ///
    /// # Errors
    ///
    /// Returns an error if the solid handle is invalid or tessellation fails,
    /// and refuses (`solid_volume: unsupported configuration: …`) when such a
    /// body's mesh is open and one of its faces is outside the exact
    /// integrator as well.
    #[wasm_bindgen(js_name = "volume")]
    pub fn volume(&self, solid: u32, deflection: f64) -> Result<f64, JsError> {
        validate_positive(deflection, "deflection")?;
        let solid_id = self.resolve_solid(solid)?;
        Ok(measure::solid_volume(&self.topo, solid_id, deflection)?)
    }

    /// Compute the total surface area of a solid.
    ///
    /// Analytic curved faces and exact planar boundaries integrate their
    /// exact geometry, so the result is deflection-independent on those
    /// paths; `deflection` only controls the NURBS-face tessellation and
    /// the sampled planar fallback.
    ///
    /// # Errors
    ///
    /// Returns an error if the solid handle is invalid or tessellation fails.
    #[wasm_bindgen(js_name = "surfaceArea")]
    pub fn surface_area(&self, solid: u32, deflection: f64) -> Result<f64, JsError> {
        validate_positive(deflection, "deflection")?;
        let solid_id = self.resolve_solid(solid)?;
        Ok(measure::solid_surface_area(
            &self.topo, solid_id, deflection,
        )?)
    }

    /// Compute the area of a first-class sheet body.
    #[wasm_bindgen(js_name = "sheetArea")]
    pub fn sheet_area(&self, sheet: u32, deflection: f64) -> Result<f64, JsError> {
        validate_positive(deflection, "deflection")?;
        let sheet_id = self.resolve_shell(sheet)?;
        Ok(measure::body_surface_area(
            &self.topo,
            remus_topology::BodyId::Shell(sheet_id),
            deflection,
        )?)
    }

    /// Compute the axis-aligned bounding box of a first-class sheet body.
    ///
    /// Returns `[min_x, min_y, min_z, max_x, max_y, max_z]`.
    #[wasm_bindgen(js_name = "sheetBoundingBox")]
    pub fn sheet_bounding_box(&self, sheet: u32) -> Result<Vec<f64>, JsError> {
        let sheet_id = self.resolve_shell(sheet)?;
        let aabb = measure::sheet_bounding_box(&self.topo, sheet_id)?;
        Ok(vec![
            aabb.min.x(),
            aabb.min.y(),
            aabb.min.z(),
            aabb.max.x(),
            aabb.max.y(),
            aabb.max.z(),
        ])
    }

    /// Compute the area-weighted center of a first-class sheet body.
    #[wasm_bindgen(js_name = "sheetCenterOfArea")]
    pub fn sheet_center_of_area(&self, sheet: u32) -> Result<Vec<f64>, JsError> {
        let sheet_id = self.resolve_shell(sheet)?;
        let center = measure::sheet_center_of_area(&self.topo, sheet_id)?;
        Ok(vec![center.x(), center.y(), center.z()])
    }

    /// Refuse volume measurement for a sheet with a stable typed diagnostic.
    #[wasm_bindgen(js_name = "sheetVolume")]
    pub fn sheet_volume(&self, sheet: u32, deflection: f64) -> Result<f64, JsError> {
        validate_positive(deflection, "deflection")?;
        Ok(self.sheet_volume_impl(sheet, deflection)?)
    }

    /// Validate a first-class sheet body and return every diagnostic.
    ///
    /// The JSON payload is `{ errorCount, warningCount, issues }`. An open
    /// boundary contributes warnings, not errors.
    #[wasm_bindgen(js_name = "validateSheetBody")]
    pub fn validate_sheet_body(&self, sheet: u32) -> Result<JsValue, JsError> {
        let sheet_id = self.resolve_shell(sheet)?;
        let report = remus_check::validate::validate_sheet_body(
            &self.topo,
            sheet_id,
            &remus_check::validate::ValidateOptions::default(),
        )?;
        let result = detailed_sheet_validation_result(report);
        Ok(serde_json::to_string(&result)
            .map_err(|error| JsError::new(&error.to_string()))?
            .into())
    }

    /// Compute the area of a single face.
    ///
    /// Planar faces with line/circle/ellipse/parabola/hyperbola/recognized-
    /// NURBS boundaries and all analytic curved faces integrate their exact
    /// geometry, deflection-independent; `deflection` only controls the
    /// NURBS-face tessellation and the sampled planar fallback.
    ///
    /// # Errors
    ///
    /// Returns an error if the face handle is invalid or tessellation fails.
    #[wasm_bindgen(js_name = "faceArea")]
    pub fn face_area(&self, face: u32, deflection: f64) -> Result<f64, JsError> {
        validate_positive(deflection, "deflection")?;
        let face_id = self.resolve_face(face)?;
        Ok(measure::face_area(&self.topo, face_id, deflection)?)
    }

    /// Compute the center of mass of a solid (uniform density).
    ///
    /// Returns `[x, y, z]`. Integrates the exact face geometry, so the
    /// result is deflection-independent; `deflection` is accepted for API
    /// compatibility and ignored.
    ///
    /// # Errors
    ///
    /// Returns an error if the solid has zero volume or integration fails.
    #[wasm_bindgen(js_name = "centerOfMass")]
    pub fn center_of_mass(&self, solid: u32, deflection: f64) -> Result<Vec<f64>, JsError> {
        validate_positive(deflection, "deflection")?;
        let solid_id = self.resolve_solid(solid)?;
        let com = measure::solid_center_of_mass(&self.topo, solid_id, deflection)?;
        Ok(vec![com.x(), com.y(), com.z()])
    }

    /// Compute the uniform-density inertia tensor about the center of mass.
    ///
    /// Returns the symmetric 3x3 matrix in row-major order, expressed in the
    /// kernel's global axes. Density is `1`; with the canonical millimetre
    /// length unit, each component has units of `mm^5`.
    ///
    /// # Errors
    ///
    /// Returns an error if the solid handle is invalid, integration fails, or
    /// the solid has effectively zero volume.
    #[wasm_bindgen(js_name = "inertiaTensor")]
    pub fn inertia_tensor(&self, solid: u32) -> Result<Vec<f64>, JsError> {
        let solid_id = self.resolve_solid(solid)?;
        let properties = remus_check::properties::solid_properties(
            &self.topo,
            solid_id,
            &remus_check::properties::PropertiesOptions::default(),
        )?;
        let matrix = properties.matrix_of_inertia();
        Ok(matrix.into_iter().flatten().collect())
    }

    /// Compute the full mass properties of a solid (unit density).
    ///
    /// Returns a JSON string containing
    /// `{ volume, centerOfMass, inertia, principalMoments, principalAxes }`
    /// (see the `MassPropertiesResult` TypeScript type). The inertia tensor
    /// `[Ixx, Iyy, Izz, Ixy, Ixz, Iyz]` is taken about the center of mass in
    /// the global axis directions; `principalAxes` is row-major, one unit
    /// vector per ascending principal moment. For just the 3x3 matrix, see
    /// [`inertia_tensor`](Self::inertia_tensor).
    ///
    /// Integration runs on the exact face geometry (analytic and NURBS
    /// surfaces, no tessellation), so there is no deflection parameter.
    ///
    /// # Numerical controls (optional)
    ///
    /// Omitting all three reproduces the historical call exactly
    /// (`gaussOrder = 8`, `adaptiveEps = 1e-6`, `maxDepth = 8`).
    ///
    /// * `adaptiveEps` — positive finite relative tolerance of the
    ///   coarse-versus-refined quadrature estimator, applied to every area,
    ///   volume and moment component per initial patch.
    /// * `maxDepth` — integer `0..=32`: refinement levels beyond the initial
    ///   patches. Larger values are rejected, not clamped.
    /// * `gaussOrder` — integer `1..=20`: the Gauss rule per quadrature cell.
    ///
    /// Untrimmed analytic patches always refine. Trimmed curved faces, NURBS
    /// faces and torus tube bands keep the historical fixed rule while
    /// `adaptiveEps` and `maxDepth` are both at their defaults and refine with
    /// any other pair; passing the default values explicitly is the same as
    /// omitting them. Refinement converges the quadrature over the face's
    /// resolved domain; it does not reduce the chord error of a sampled trim
    /// outline. Exact and sampled planar faces integrate in closed form.
    ///
    /// # Errors
    ///
    /// Returns an error if the solid handle is invalid, a control is out of
    /// range, the requested tolerance cannot be met within `maxDepth` or the
    /// per-face work budget (never an unconverged result), integration
    /// fails, or the solid has zero volume.
    #[wasm_bindgen(js_name = "massProperties")]
    pub fn mass_properties(
        &self,
        solid: u32,
        adaptive_eps: Option<f64>,
        max_depth: Option<f64>,
        gauss_order: Option<f64>,
    ) -> Result<JsValue, JsError> {
        let options =
            mass_properties_options(adaptive_eps, max_depth, gauss_order).map_err(|(e, _)| e)?;
        let solid_id = self.resolve_solid(solid)?;
        let props = measure::mass_properties_with_options(&self.topo, solid_id, &options)?;
        let result = mass_properties_result(&props);
        Ok(serde_json::to_string(&result)
            .map_err(|e| JsError::new(&e.to_string()))?
            .into())
    }

    /// Tessellate a solid and report position-welded mesh quality metrics.
    ///
    /// Returns a JSON string containing
    /// `{ triangleCount, boundaryEdges, nonManifoldEdges, eulerCharacteristic, isWatertight }`
    /// (see the `MeshQualityResult` TypeScript type). Vertices are welded on a
    /// 1 µm grid before counting, so position-duplicate vertices cannot mask
    /// a leak. Pass the same optional angular tolerance used for rendering or
    /// export so the quality report describes that exact tessellation.
    ///
    /// # Errors
    ///
    /// Returns an error if the solid handle is invalid or tessellation fails.
    #[wasm_bindgen(js_name = "meshQuality")]
    pub fn mesh_quality(
        &self,
        solid: u32,
        deflection: f64,
        angular_tolerance: Option<f64>,
    ) -> Result<JsValue, JsError> {
        validate_positive(deflection, "deflection")?;
        let angular_tol = super::tessellate::resolve_angular_tol(angular_tolerance)?;
        let solid_id = self.resolve_solid(solid)?;
        let quality = mesh_quality_at(&self.topo, solid_id, deflection, angular_tol)?;
        #[allow(clippy::cast_possible_truncation)]
        let result = crate::types::MeshQualityResult {
            triangle_count: quality.triangle_count as u32,
            boundary_edges: quality.boundary_edges as u32,
            non_manifold_edges: quality.non_manifold_edges as u32,
            euler_characteristic: quality.euler_characteristic as i32,
            is_watertight: quality.is_watertight(),
        };
        Ok(serde_json::to_string(&result)
            .map_err(|e| JsError::new(&e.to_string()))?
            .into())
    }

    /// Classify a point relative to a solid: inside, outside, or on boundary.
    ///
    /// Returns `"inside"`, `"outside"`, or `"boundary"`.
    ///
    /// # Errors
    ///
    /// Returns an error if the solid handle is invalid.
    #[wasm_bindgen(js_name = "classifyPoint")]
    pub fn classify_point(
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
        let point = remus_math::vec::Point3::new(x, y, z);
        let options = remus_check::classify::ClassifyOptions {
            tolerance,
            ..Default::default()
        };
        // Persistent preparation (PERF-Q02): reuse bounds/BVH/trims across
        // calls while the topology identity matches; any mutation, restore,
        // or rollback bumps the generation and forces a rebuild. A
        // re-entrant borrow (not reachable through this binding) falls back
        // to the one-shot path rather than panicking.
        let verdict = if let Ok(mut cache) = self.classify_cache.try_borrow_mut() {
            cache.classify_point(&self.topo, solid_id, point, &options)?
        } else {
            remus_check::classify::classify_point(&self.topo, solid_id, point, &options)?
        };
        Ok(match verdict {
            remus_check::classify::PointClassification::Inside => "inside".into(),
            remus_check::classify::PointClassification::Outside => "outside".into(),
            remus_check::classify::PointClassification::OnBoundary => "boundary".into(),
        })
    }

    /// Compute the length of an edge.
    ///
    /// # Errors
    ///
    /// Returns an error if the edge handle is invalid.
    #[wasm_bindgen(js_name = "edgeLength")]
    pub fn edge_length(&self, edge: u32) -> Result<f64, JsError> {
        let edge_id = self.resolve_edge(edge)?;
        Ok(measure::edge_length(&self.topo, edge_id)?)
    }

    /// Compute the perimeter of a face.
    ///
    /// # Errors
    ///
    /// Returns an error if the face handle is invalid.
    #[wasm_bindgen(js_name = "facePerimeter")]
    pub fn face_perimeter(&self, face: u32) -> Result<f64, JsError> {
        let face_id = self.resolve_face(face)?;
        Ok(measure::face_perimeter(&self.topo, face_id)?)
    }

    /// Validate a solid, returning the number of errors found.
    ///
    /// Returns 0 if the solid is valid.
    ///
    /// # Errors
    ///
    /// Returns an error if the solid handle is invalid.
    #[wasm_bindgen(js_name = "validateSolid")]
    pub fn validate_solid(&self, solid: u32) -> Result<u32, JsError> {
        let solid_id = self.resolve_solid(solid)?;
        let report = remus_operations::validate::validate_solid(&self.topo, solid_id)?;
        #[allow(clippy::cast_possible_truncation)]
        Ok(report.error_count() as u32)
    }

    /// Validate a solid with relaxed checks suitable for assembled geometry.
    ///
    /// Operations like boolean, fillet, and shell produce geometrically
    /// correct shapes that may not have fully manifold topology (faces
    /// from different operations may not share edges). This validation
    /// skips Euler characteristic, boundary edge, non-manifold edge, and
    /// shell connectivity checks.
    ///
    /// Returns 0 if the solid passes all structural checks.
    ///
    /// # Errors
    ///
    /// Returns an error if the solid handle is invalid.
    #[wasm_bindgen(js_name = "validateSolidRelaxed")]
    pub fn validate_solid_relaxed(&self, solid: u32) -> Result<u32, JsError> {
        let solid_id = self.resolve_solid(solid)?;
        let report = remus_operations::validate::validate_solid_relaxed(&self.topo, solid_id)?;
        #[allow(clippy::cast_possible_truncation)]
        Ok(report.error_count() as u32)
    }

    /// Validate a solid with configurable tolerance scaling.
    ///
    /// `tolerance_scale` multiplies geometric tolerances used for the
    /// face-normal and face-area checks. Use `10.0` to reduce false
    /// positives on NURBS faces from fillet/shell operations.
    ///
    /// Returns 0 if the solid is valid.
    ///
    /// # Errors
    ///
    /// Returns an error if the solid handle is invalid.
    #[wasm_bindgen(js_name = "validateSolidWithOptions")]
    pub fn validate_solid_with_options(
        &self,
        solid: u32,
        tolerance_scale: f64,
    ) -> Result<u32, JsError> {
        validate_finite(tolerance_scale, "tolerance_scale")?;
        let solid_id = self.resolve_solid(solid)?;
        let options = remus_operations::validate::ValidationOptions {
            tolerance_scale,
            ..remus_operations::validate::ValidationOptions::default()
        };
        let report = remus_operations::validate::validate_solid_with_options(
            &self.topo, solid_id, &options,
        )?;
        #[allow(clippy::cast_possible_truncation)]
        Ok(report.error_count() as u32)
    }

    /// Validate a solid and return every diagnostic.
    ///
    /// Returns a JSON string containing
    /// `{ errorCount, warningCount, issues: [{ severity, description }] }`
    /// (see the `ValidationReportResult` TypeScript type). Diagnostics come
    /// from the same operations validator used by [`validate_solid`](Self::validate_solid).
    ///
    /// # Errors
    ///
    /// Returns an error if the solid handle is invalid or validation fails.
    #[wasm_bindgen(js_name = "validateSolidDetailed")]
    pub fn validate_solid_detailed(&self, solid: u32) -> Result<JsValue, JsError> {
        let solid_id = self.resolve_solid(solid)?;
        let report = remus_operations::validate::validate_solid(&self.topo, solid_id)?;
        let result = detailed_validation_result(report);
        Ok(serde_json::to_string(&result)
            .map_err(|error| JsError::new(&error.to_string()))?
            .into())
    }

    /// Validate a solid with configurable tolerance scaling and return every
    /// diagnostic.
    ///
    /// `tolerance_scale` has the same meaning as in
    /// [`validate_solid_with_options`](Self::validate_solid_with_options).
    /// Returns a JSON string containing
    /// `{ errorCount, warningCount, issues: [{ severity, description }] }`.
    ///
    /// # Errors
    ///
    /// Returns an error if the solid handle is invalid or validation fails.
    #[wasm_bindgen(js_name = "validateSolidDetailedWithOptions")]
    pub fn validate_solid_detailed_with_options(
        &self,
        solid: u32,
        tolerance_scale: f64,
    ) -> Result<JsValue, JsError> {
        validate_finite(tolerance_scale, "tolerance_scale")?;
        let solid_id = self.resolve_solid(solid)?;
        let options = remus_operations::validate::ValidationOptions {
            tolerance_scale,
            ..remus_operations::validate::ValidationOptions::default()
        };
        let report = remus_operations::validate::validate_solid_with_options(
            &self.topo, solid_id, &options,
        )?;
        let result = detailed_validation_result(report);
        Ok(serde_json::to_string(&result)
            .map_err(|error| JsError::new(&error.to_string()))?
            .into())
    }

    // ── Distance ──────────────────────────────────────────────────

    /// Compute minimum distance from a point to a solid.
    ///
    /// Returns `[distance, closest_x, closest_y, closest_z]`.
    ///
    /// # Errors
    ///
    /// Returns an error if the solid handle is invalid.
    #[wasm_bindgen(js_name = "pointToSolidDistance")]
    pub fn point_to_solid_distance(
        &self,
        px: f64,
        py: f64,
        pz: f64,
        solid: u32,
    ) -> Result<Vec<f64>, JsError> {
        validate_finite(px, "px")?;
        validate_finite(py, "py")?;
        validate_finite(pz, "pz")?;
        let solid_id = self.resolve_solid(solid)?;
        let result = remus_operations::distance::point_to_solid_distance(
            &self.topo,
            Point3::new(px, py, pz),
            solid_id,
        )?;
        Ok(vec![
            result.distance,
            result.point_b.x(),
            result.point_b.y(),
            result.point_b.z(),
        ])
    }

    /// Compute minimum distance between two solids.
    ///
    /// Returns `[distance, point_a_x, point_a_y, point_a_z, point_b_x, point_b_y, point_b_z]`.
    ///
    /// # Errors
    ///
    /// Returns an error if either solid handle is invalid.
    #[wasm_bindgen(js_name = "solidToSolidDistance")]
    pub fn solid_to_solid_distance(&self, a: u32, b: u32) -> Result<Vec<f64>, JsError> {
        let a_id = self.resolve_solid(a)?;
        let b_id = self.resolve_solid(b)?;
        let result = remus_operations::distance::solid_to_solid_distance(&self.topo, a_id, b_id)?;
        Ok(vec![
            result.distance,
            result.point_a.x(),
            result.point_a.y(),
            result.point_a.z(),
            result.point_b.x(),
            result.point_b.y(),
            result.point_b.z(),
        ])
    }

    /// Compute minimum distance from a point to a face.
    ///
    /// Returns `[distance, closest_x, closest_y, closest_z]`.
    ///
    /// # Errors
    ///
    /// Returns an error if the face handle is invalid.
    #[wasm_bindgen(js_name = "pointToFaceDistance")]
    pub fn point_to_face_distance(
        &self,
        px: f64,
        py: f64,
        pz: f64,
        face: u32,
    ) -> Result<Vec<f64>, JsError> {
        validate_finite(px, "px")?;
        validate_finite(py, "py")?;
        validate_finite(pz, "pz")?;
        let face_id = self.resolve_face(face)?;
        let result = remus_operations::distance::point_to_face(
            &self.topo,
            Point3::new(px, py, pz),
            face_id,
        )?;
        Ok(vec![
            result.distance,
            result.point_b.x(),
            result.point_b.y(),
            result.point_b.z(),
        ])
    }

    /// Compute minimum distance from a point to an edge.
    ///
    /// Returns `[distance, closest_x, closest_y, closest_z]`.
    ///
    /// # Errors
    ///
    /// Returns an error if the edge handle is invalid.
    #[wasm_bindgen(js_name = "pointToEdgeDistance")]
    pub fn point_to_edge_distance(
        &self,
        px: f64,
        py: f64,
        pz: f64,
        edge: u32,
    ) -> Result<Vec<f64>, JsError> {
        validate_finite(px, "px")?;
        validate_finite(py, "py")?;
        validate_finite(pz, "pz")?;
        let edge_id = self.resolve_edge(edge)?;
        let result = remus_operations::distance::point_to_edge(
            &self.topo,
            Point3::new(px, py, pz),
            edge_id,
        )?;
        Ok(vec![
            result.distance,
            result.point_b.x(),
            result.point_b.y(),
            result.point_b.z(),
        ])
    }
}

impl RemusKernel {
    pub(crate) fn sheet_volume_impl(&self, sheet: u32, deflection: f64) -> Result<f64, WasmError> {
        let sheet_id = self.resolve_shell(sheet)?;
        Ok(measure::body_volume(
            &self.topo,
            remus_topology::BodyId::Shell(sheet_id),
            deflection,
        )?)
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::disallowed_methods)]

    use crate::kernel::RemusKernel;

    fn batch_has_error(result: &str, idx: usize) -> bool {
        let parsed: serde_json::Value = serde_json::from_str(result).unwrap();
        parsed[idx]["error"].is_string()
    }

    #[test]
    fn detailed_validation_serializes_counts_and_issue_prose() {
        let report = remus_operations::validate::ValidationReport {
            issues: vec![
                remus_operations::validate::ValidationIssue {
                    severity: remus_operations::validate::Severity::Error,
                    description: "open shell".into(),
                },
                remus_operations::validate::ValidationIssue {
                    severity: remus_operations::validate::Severity::Warning,
                    description: "small face".into(),
                },
            ],
        };

        let result = super::detailed_validation_result(report);
        let json = serde_json::to_value(result).unwrap();
        assert_eq!(json["errorCount"], 1);
        assert_eq!(json["warningCount"], 1);
        assert_eq!(json["issues"][0]["severity"], "error");
        assert_eq!(json["issues"][0]["description"], "open shell");
        assert_eq!(json["issues"][1]["severity"], "warning");
        assert_eq!(json["issues"][1]["description"], "small face");
    }

    #[test]
    fn detailed_validation_of_box_matches_numeric_validator_counts() {
        let mut topo = remus_topology::topology::Topology::new();
        let solid = remus_operations::primitives::make_box(&mut topo, 2.0, 3.0, 4.0).unwrap();
        let report = remus_operations::validate::validate_solid(&topo, solid).unwrap();
        let expected_errors = report.error_count();
        let expected_warnings = report.warning_count();

        let result = super::detailed_validation_result(report);
        assert_eq!(result.error_count as usize, expected_errors);
        assert_eq!(result.warning_count as usize, expected_warnings);
        assert_eq!(
            result.issues.len(),
            expected_errors + expected_warnings,
            "detailed validation must not drop diagnostics"
        );
    }

    #[test]
    fn box_inertia_tensor_matches_analytic_result() {
        let mut kernel = RemusKernel::new();
        let solid = kernel.make_box_solid(2.0, 3.0, 4.0).unwrap();
        let inertia = kernel.inertia_tensor(solid).unwrap();
        let expected = [50.0, 0.0, 0.0, 0.0, 40.0, 0.0, 0.0, 0.0, 26.0];

        assert_eq!(inertia.len(), expected.len());
        for (actual, expected) in inertia.iter().zip(expected) {
            assert!(
                (actual - expected).abs() < 1e-9,
                "expected inertia {expected}, got {actual}"
            );
        }
    }

    // ── Volume ─────────────────────────────────────────────────────

    #[test]
    fn box_volume_matches_w_times_h_times_d() {
        let mut k = RemusKernel::new();
        let r = k.execute_batch(
            r#"[
                {"op": "makeBox", "args": {"width": 2, "height": 3, "depth": 4}},
                {"op": "volume", "args": {"solid": 0}}
            ]"#,
        );
        let parsed: serde_json::Value = serde_json::from_str(&r).unwrap();
        let v = parsed[1]["ok"].as_f64().unwrap();
        assert!(
            (v - 24.0).abs() < 0.1,
            "2x3x4 box volume should be 24.0, got {v}"
        );
    }

    #[test]
    fn unit_box_volume_is_one() {
        let mut k = RemusKernel::new();
        let r = k.execute_batch(
            r#"[
                {"op": "makeBox", "args": {"width": 1, "height": 1, "depth": 1}},
                {"op": "volume", "args": {"solid": 0}}
            ]"#,
        );
        let parsed: serde_json::Value = serde_json::from_str(&r).unwrap();
        let v = parsed[1]["ok"].as_f64().unwrap();
        assert!(
            (v - 1.0).abs() < 1e-6,
            "unit box volume should be 1.0, got {v}"
        );
    }

    #[test]
    fn volume_invalid_handle_is_error() {
        let mut k = RemusKernel::new();
        let r = k.execute_batch(r#"[{"op": "volume", "args": {"solid": 9999}}]"#);
        assert!(batch_has_error(&r, 0));
    }

    // ── Surface area ───────────────────────────────────────────────

    #[test]
    fn box_surface_area_matches_formula() {
        let (w, h, d) = (2.0_f64, 3.0_f64, 4.0_f64);
        let expected = 2.0 * (w * h + w * d + h * d);
        let mut k = RemusKernel::new();
        let r = k.execute_batch(
            r#"[
                {"op": "makeBox", "args": {"width": 2, "height": 3, "depth": 4}},
                {"op": "surfaceArea", "args": {"solid": 0}}
            ]"#,
        );
        let parsed: serde_json::Value = serde_json::from_str(&r).unwrap();
        let area = parsed[1]["ok"].as_f64().unwrap();
        assert!(
            (area - expected).abs() < 0.1,
            "surface area should be {expected}, got {area}"
        );
    }

    #[test]
    fn cylinder_surface_area_is_exact_in_direct_and_batch_contracts() {
        let (radius, height) = (3.0_f64, 10.0_f64);
        let expected = 2.0 * std::f64::consts::PI * radius * (radius + height);
        let expected_cap = std::f64::consts::PI * radius * radius;
        let mut k = RemusKernel::new();
        let solid = k.make_cylinder_solid(radius, height).unwrap();
        let faces = k.get_solid_faces(solid).unwrap();

        for deflection in [1e-6, 1e6] {
            let mut face_areas: Vec<_> = faces
                .iter()
                .map(|&face| k.face_area(face, deflection).unwrap())
                .collect();
            face_areas.sort_by(f64::total_cmp);
            assert_eq!(face_areas.len(), 3, "cylinder must expose three faces");
            for cap in &face_areas[..2] {
                let rel = (*cap - expected_cap).abs() / expected_cap;
                assert!(
                    rel < 1e-12,
                    "direct faceArea cap: expected {expected_cap}, got {cap}, rel={rel:e}"
                );
            }

            let direct = k.surface_area(solid, deflection).unwrap();
            let direct_rel = (direct - expected).abs() / expected;
            assert!(
                direct_rel < 1e-12,
                "direct surfaceArea: expected {expected}, got {direct}, rel={direct_rel:e}"
            );

            let batch = k.execute_batch(&format!(
                r#"[{{"op":"surfaceArea","args":{{"solid":{solid},"deflection":{deflection}}}}}]"#
            ));
            let parsed: serde_json::Value = serde_json::from_str(&batch).unwrap();
            let actual = parsed[0]["ok"].as_f64().unwrap();
            let batch_rel = (actual - expected).abs() / expected;
            assert!(
                batch_rel < 1e-12,
                "batch surfaceArea: expected {expected}, got {actual}, rel={batch_rel:e}"
            );
        }
    }

    #[test]
    fn surface_area_invalid_handle_is_error() {
        let mut k = RemusKernel::new();
        let r = k.execute_batch(r#"[{"op": "surfaceArea", "args": {"solid": 9999}}]"#);
        assert!(batch_has_error(&r, 0));
    }

    // ── Bounding box ───────────────────────────────────────────────

    #[test]
    fn box_bounding_box_corner_at_origin() {
        let mut k = RemusKernel::new();
        let r = k.execute_batch(
            r#"[
                {"op": "makeBox", "args": {"width": 2, "height": 3, "depth": 5}},
                {"op": "boundingBox", "args": {"solid": 0}}
            ]"#,
        );
        let parsed: serde_json::Value = serde_json::from_str(&r).unwrap();
        let bb = parsed[1]["ok"].as_array().unwrap();
        assert_eq!(bb.len(), 6, "bounding box must have 6 components");
        let min_x = bb[0].as_f64().unwrap();
        let min_y = bb[1].as_f64().unwrap();
        let min_z = bb[2].as_f64().unwrap();
        let max_x = bb[3].as_f64().unwrap();
        let max_y = bb[4].as_f64().unwrap();
        let max_z = bb[5].as_f64().unwrap();
        assert!(min_x.abs() < 1e-6, "min_x should be ~0, got {min_x}");
        assert!(min_y.abs() < 1e-6, "min_y should be ~0, got {min_y}");
        assert!(min_z.abs() < 1e-6, "min_z should be ~0, got {min_z}");
        assert!(
            (max_x - 2.0).abs() < 1e-6,
            "max_x should be ~2, got {max_x}"
        );
        assert!(
            (max_y - 3.0).abs() < 1e-6,
            "max_y should be ~3, got {max_y}"
        );
        assert!(
            (max_z - 5.0).abs() < 1e-6,
            "max_z should be ~5, got {max_z}"
        );
    }

    #[test]
    fn bounding_box_invalid_handle_is_error() {
        let mut k = RemusKernel::new();
        let r = k.execute_batch(r#"[{"op": "boundingBox", "args": {"solid": 9999}}]"#);
        assert!(batch_has_error(&r, 0));
    }

    // ── Center of mass ─────────────────────────────────────────────

    #[test]
    fn box_center_of_mass_is_geometric_center() {
        let (w, h, d) = (4.0_f64, 6.0_f64, 2.0_f64);
        let mut k = RemusKernel::new();
        let r = k.execute_batch(
            r#"[
                {"op": "makeBox", "args": {"width": 4, "height": 6, "depth": 2}},
                {"op": "centerOfMass", "args": {"solid": 0}}
            ]"#,
        );
        let parsed: serde_json::Value = serde_json::from_str(&r).unwrap();
        let com = parsed[1]["ok"].as_array().unwrap();
        assert_eq!(com.len(), 3);
        let cx = com[0].as_f64().unwrap();
        let cy = com[1].as_f64().unwrap();
        let cz = com[2].as_f64().unwrap();
        assert!(
            (cx - w / 2.0).abs() < 0.1,
            "CoM x should be ~{}, got {cx}",
            w / 2.0
        );
        assert!(
            (cy - h / 2.0).abs() < 0.1,
            "CoM y should be ~{}, got {cy}",
            h / 2.0
        );
        assert!(
            (cz - d / 2.0).abs() < 0.1,
            "CoM z should be ~{}, got {cz}",
            d / 2.0
        );
    }

    // ── Mass properties ────────────────────────────────────────────

    #[test]
    fn box_mass_properties_match_closed_form() {
        let mut k = RemusKernel::new();
        let r = k.execute_batch(
            r#"[
                {"op": "makeBox", "args": {"width": 2, "height": 3, "depth": 4}},
                {"op": "massProperties", "args": {"solid": 0}}
            ]"#,
        );
        let parsed: serde_json::Value = serde_json::from_str(&r).unwrap();
        let props = &parsed[1]["ok"];
        let volume = props["volume"].as_f64().unwrap();
        assert!((volume - 24.0).abs() < 1e-9, "volume = {volume}");

        let com = props["centerOfMass"].as_array().unwrap();
        assert!((com[0].as_f64().unwrap() - 1.0).abs() < 1e-9);
        assert!((com[1].as_f64().unwrap() - 1.5).abs() < 1e-9);
        assert!((com[2].as_f64().unwrap() - 2.0).abs() < 1e-9);

        // Box about CoM: Ixx = m/12 (h² + d²), etc.; products vanish.
        let inertia = props["inertia"].as_array().unwrap();
        let m = 24.0;
        let expected = [
            m / 12.0 * (9.0 + 16.0),
            m / 12.0 * (4.0 + 16.0),
            m / 12.0 * (4.0 + 9.0),
        ];
        for (k_idx, exp) in expected.iter().enumerate() {
            let got = inertia[k_idx].as_f64().unwrap();
            assert!(
                (got - exp).abs() < 1e-9,
                "inertia[{k_idx}] = {got}, expected {exp}"
            );
        }
        for k_idx in 3..6 {
            assert!(inertia[k_idx].as_f64().unwrap().abs() < 1e-9);
        }

        // Principal moments of an axis-aligned box are the sorted diagonal.
        let moments = props["principalMoments"].as_array().unwrap();
        let mut sorted = expected;
        sorted.sort_by(f64::total_cmp);
        for (k_idx, exp) in sorted.iter().enumerate() {
            let got = moments[k_idx].as_f64().unwrap();
            assert!((got - exp).abs() < 1e-9, "principal[{k_idx}] = {got}");
        }
        assert_eq!(props["principalAxes"].as_array().unwrap().len(), 9);
    }

    #[test]
    fn cylinder_mass_properties_match_closed_form() {
        // Exercises the curved-surface (patch-tiled trimmed quadrature) and
        // exact circular-cap (Green's theorem) paths end to end.
        let mut k = RemusKernel::new();
        let r = k.execute_batch(
            r#"[
                {"op": "makeCylinder", "args": {"radius": 3, "height": 10}},
                {"op": "massProperties", "args": {"solid": 0}}
            ]"#,
        );
        let parsed: serde_json::Value = serde_json::from_str(&r).unwrap();
        let props = &parsed[1]["ok"];
        let m = std::f64::consts::PI * 90.0;
        let volume = props["volume"].as_f64().unwrap();
        assert!(
            ((volume - m) / m).abs() < 1e-8,
            "volume = {volume}, expected {m}"
        );
        let inertia = props["inertia"].as_array().unwrap();
        let izz = m * 9.0 / 2.0;
        let ixx = m * 9.0f64.mul_add(3.0, 100.0) / 12.0;
        assert!(
            ((inertia[0].as_f64().unwrap() - ixx) / ixx).abs() < 1e-8,
            "Ixx = {}, expected {ixx}",
            inertia[0]
        );
        assert!(
            ((inertia[2].as_f64().unwrap() - izz) / izz).abs() < 1e-8,
            "Izz = {}, expected {izz}",
            inertia[2]
        );
    }

    /// B20: direct + batch parity on a bored-box cavity primitive at three
    /// model scales — volume, centroid, and inertia against the closed form
    /// at ≤ 1e-6 relative, at coarse and fine caller deflections.
    #[test]
    fn b20_bored_box_direct_and_batch_parity_across_scales() {
        use std::f64::consts::PI;
        for scale in [1e-3_f64, 1.0, 1e3] {
            let mut k = RemusKernel::new();
            let plate = k
                .make_box_solid(20.0 * scale, 20.0 * scale, 20.0 * scale)
                .unwrap();
            let bore = k.make_cylinder_solid(2.0 * scale, 24.0 * scale).unwrap();
            k.transform_solid_binding(
                bore,
                vec![
                    1.0,
                    0.0,
                    0.0,
                    10.0 * scale,
                    0.0,
                    1.0,
                    0.0,
                    10.0 * scale,
                    0.0,
                    0.0,
                    1.0,
                    -2.0 * scale,
                    0.0,
                    0.0,
                    0.0,
                    1.0,
                ],
            )
            .unwrap();
            let cut = k.cut(plate, bore).unwrap();

            let r = 2.0 * scale;
            let expected_v = (8000.0 - PI * 4.0 * 20.0) * scale.powi(3);
            let vb = 8000.0 * scale.powi(3);
            let vc = PI * r * r * 20.0 * scale;
            let dx = 20.0 * scale;
            let expected_izz = vb / 12.0 * (dx * dx + dx * dx) - vc * r * r / 2.0;

            for deflection in [scale * 1e3, scale * 1e-4] {
                // Direct bindings.
                let v = k.volume(cut, deflection).unwrap();
                assert!(
                    ((v - expected_v) / expected_v).abs() < 1e-6,
                    "direct volume scale={scale:e} d={deflection:e}: {v:e} vs {expected_v:e}"
                );
                let com = k.center_of_mass(cut, deflection).unwrap();
                assert!(
                    (com[0] - 10.0 * scale).abs() < 1e-6 * 20.0 * scale,
                    "direct CoM x"
                );
                assert!(
                    (com[1] - 10.0 * scale).abs() < 1e-6 * 20.0 * scale,
                    "direct CoM y"
                );
                assert!(
                    (com[2] - 10.0 * scale).abs() < 1e-6 * 20.0 * scale,
                    "direct CoM z"
                );
                let inertia = k.inertia_tensor(cut).unwrap();
                assert!(
                    ((inertia[8] - expected_izz) / expected_izz).abs() < 1e-6,
                    "direct Izz: {} vs {expected_izz}",
                    inertia[8]
                );

                // Batch bindings on the same body.
                let out = k.execute_batch(&format!(
                    "[{{\"op\":\"volume\",\"args\":{{\"solid\":{cut},\"deflection\":{deflection}}}}},{{\"op\":\"centerOfMass\",\"args\":{{\"solid\":{cut},\"deflection\":{deflection}}}}},{{\"op\":\"massProperties\",\"args\":{{\"solid\":{cut}}}}}]"
                ));
                let parsed: serde_json::Value = serde_json::from_str(&out).unwrap();
                let bv = parsed[0]["ok"].as_f64().unwrap();
                assert!(
                    ((bv - expected_v) / expected_v).abs() < 1e-6,
                    "batch volume: {bv:e} vs {expected_v:e}"
                );
                let bcom = parsed[1]["ok"].as_array().unwrap();
                assert!(
                    (bcom[0].as_f64().unwrap() - 10.0 * scale).abs() < 1e-6 * 20.0 * scale,
                    "batch CoM x"
                );
                let bprops = &parsed[2]["ok"];
                let bvol = bprops["volume"].as_f64().unwrap();
                assert!(
                    ((bvol - expected_v) / expected_v).abs() < 1e-6,
                    "batch massProperties volume"
                );
                let binertia = bprops["inertia"].as_array().unwrap();
                let bizz = binertia[2].as_f64().unwrap();
                assert!(
                    ((bizz - expected_izz) / expected_izz).abs() < 1e-6,
                    "batch Izz: {bizz} vs {expected_izz}"
                );
            }
        }
    }

    // ── Mass-properties numerical controls (B20 follow-up) ──────────

    #[test]
    fn torus_periodic_pocket_mass_matches_sections_through_direct_body_and_both_batches() {
        let expected = 336.286_642_360_514_2;
        for entry_point in 0..3 {
            let mut kernel = RemusKernel::new();
            let solid = if entry_point == 0 {
                let torus = kernel.make_torus_solid(5.0, 2.0, 16).unwrap();
                let cylinder = kernel.make_cylinder_solid(5.5, 7.5).unwrap();
                kernel
                    .transform_solid_binding(
                        torus,
                        vec![
                            1.0, 0.0, 0.0, 3.0, 0.0, 1.0, 0.0, 1.5, 0.0, 0.0, 1.0, -0.5, 0.0, 0.0,
                            0.0, 1.0,
                        ],
                    )
                    .unwrap();
                let result = kernel
                    .boolean_with_quality_impl(
                        "cut",
                        torus,
                        cylinder,
                        Some(true),
                        None,
                        None,
                        None,
                        None,
                        None,
                        None,
                    )
                    .unwrap();
                assert_eq!(result.quality, "exact");
                result.solid
            } else {
                let script = r#"[
                    {"op":"makeTorus","args":{"majorRadius":5,"minorRadius":2,"segments":16}},
                    {"op":"makeCylinder","args":{"radius":5.5,"height":7.5}},
                    {"op":"transform","args":{"solid":0,"matrix":[1,0,0,3,0,1,0,1.5,0,0,1,-0.5,0,0,0,1]}},
                    {"op":"booleanWithQuality","args":{"operation":"cut","solidA":0,"solidB":1,"exactOnly":true}}
                ]"#;
                let result = if entry_point == 1 {
                    kernel.execute_batch(script)
                } else {
                    kernel.execute_batch_v2(script)
                };
                let result: serde_json::Value = serde_json::from_str(&result).unwrap();
                assert_eq!(result[3]["ok"]["quality"], "exact", "{result}");
                u32::try_from(result[3]["ok"]["solid"].as_u64().unwrap()).unwrap()
            };
            let before = remus_io::arena_io::serialize_solids(
                &kernel.topo,
                &[kernel.resolve_solid(solid).unwrap()],
            )
            .unwrap();
            let properties = if entry_point == 0 {
                // The direct wrapper's final JsValue conversion cannot run
                // natively. Exercise its exact measurement/serialization body;
                // the installed-package test also calls the actual JS wrapper.
                let options = super::mass_properties_options(None, None, None).unwrap();
                let native = remus_operations::measure::mass_properties_with_options(
                    &kernel.topo,
                    kernel.resolve_solid(solid).unwrap(),
                    &options,
                )
                .unwrap();
                serde_json::to_value(super::mass_properties_result(&native)).unwrap()
            } else {
                let script =
                    serde_json::json!([{"op":"massProperties","args":{"solid":solid}}]).to_string();
                let result = if entry_point == 1 {
                    kernel.execute_batch(&script)
                } else {
                    kernel.execute_batch_v2(&script)
                };
                serde_json::from_str::<serde_json::Value>(&result).unwrap()[0]["ok"].clone()
            };
            let volume = properties["volume"].as_f64().unwrap();
            assert!(
                (volume - expected).abs() < expected * 1e-5,
                "entry={entry_point}, properties={properties}"
            );
            assert_eq!(
                remus_io::arena_io::serialize_solids(
                    &kernel.topo,
                    &[kernel.resolve_solid(solid).unwrap()],
                )
                .unwrap(),
                before
            );
        }
    }

    fn batch_v2(k: &mut RemusKernel, script: &str) -> serde_json::Value {
        serde_json::from_str(&k.execute_batch_v2(script)).unwrap()
    }

    #[test]
    fn mass_properties_controls_default_to_the_native_contract() {
        let options = super::mass_properties_options(None, None, None).unwrap();
        let native = remus_operations::measure::mass_properties_default_options();
        assert_eq!(options.gauss_order, 8);
        assert_eq!(options.gauss_order, native.gauss_order);
        assert_eq!(
            options.adaptive_eps.to_bits(),
            native.adaptive_eps.to_bits()
        );
        assert_eq!(options.max_depth, native.max_depth);
        let set = super::mass_properties_options(Some(1e-9), Some(12.0), Some(3.0)).unwrap();
        assert_eq!(
            (set.adaptive_eps, set.max_depth, set.gauss_order),
            (1e-9, 12, 3)
        );
    }

    #[test]
    fn batch_mass_properties_absent_controls_equal_explicit_defaults_bitwise() {
        for build in [
            r#"{"op": "makeSphere", "args": {"radius": 2}}"#,
            r#"{"op": "makeCylinder", "args": {"radius": 3, "height": 10}}"#,
            r#"{"op": "makeTorus", "args": {"majorRadius": 3, "minorRadius": 1}}"#,
        ] {
            let mut k = RemusKernel::new();
            let r = k.execute_batch(&format!(
                r#"[{build},
                    {{"op": "massProperties", "args": {{"solid": 0}}}},
                    {{"op": "massProperties", "args": {{"solid": 0, "adaptiveEps": 1e-6, "maxDepth": 8, "gaussOrder": 8}}}},
                    {{"op": "massProperties", "args": {{"solid": 0, "adaptiveEps": null, "maxDepth": null, "gaussOrder": null}}}}]"#
            ));
            let parsed: serde_json::Value = serde_json::from_str(&r).unwrap();
            assert!(parsed[1]["ok"].is_object(), "{r}");
            assert_eq!(parsed[1]["ok"], parsed[2]["ok"], "{build}: {r}");
            assert_eq!(parsed[1]["ok"], parsed[3]["ok"], "{build}: {r}");
            let native =
                remus_operations::measure::mass_properties(&k.topo, k.resolve_solid(0).unwrap())
                    .unwrap();
            assert_eq!(
                parsed[1]["ok"]["volume"].as_f64().unwrap().to_bits(),
                native.mass.to_bits()
            );
        }
    }

    /// The controls must change the answer within their documented meaning:
    /// a coarse request is accepted with a visibly larger error than a tight
    /// one, and the tight one meets the closed form. The sphere and torus are
    /// untrimmed analytic patches. The cylinder wall carries a polygon seam
    /// mask, which used to refuse any non-default control; it now refines as
    /// a sliced domain (its full-revolution moments are exact under any rule,
    /// so it shows acceptance and accuracy rather than a coarse gap).
    #[test]
    fn batch_mass_properties_controls_converge_to_closed_forms() {
        use remus_check::properties::analytic;
        let coarse = r#""gaussOrder": 1, "adaptiveEps": 0.1, "maxDepth": 20"#;
        let tight = r#""gaussOrder": 3, "adaptiveEps": 1e-9, "maxDepth": 24"#;
        for (build, expected, gap) in [
            (
                r#"{"op": "makeSphere", "args": {"radius": 2}}"#,
                analytic::sphere_props(2.0),
                true,
            ),
            (
                r#"{"op": "makeTorus", "args": {"majorRadius": 3, "minorRadius": 1}}"#,
                analytic::torus_props(3.0, 1.0),
                true,
            ),
            (
                r#"{"op": "makeCylinder", "args": {"radius": 2, "height": 3}}"#,
                analytic::cylinder_props(2.0, 3.0),
                false,
            ),
        ] {
            let mut k = RemusKernel::new();
            let r = batch_v2(
                &mut k,
                &format!(
                    r#"[{build},
                    {{"op": "massProperties", "args": {{"solid": 0, {coarse}}}}},
                    {{"op": "massProperties", "args": {{"solid": 0, {tight}}}}}]"#
                ),
            );
            let error = |i: usize| {
                let ok = &r[i]["ok"];
                assert!(ok.is_object(), "{build}: {r}");
                let volume = ok["volume"].as_f64().unwrap();
                let ixx = ok["inertia"][0].as_f64().unwrap();
                let izz = ok["inertia"][2].as_f64().unwrap();
                [
                    (volume - expected.mass).abs() / expected.mass,
                    (ixx - expected.inertia[0]).abs() / expected.inertia[0],
                    (izz - expected.inertia[2]).abs() / expected.inertia[2],
                ]
                .into_iter()
                .fold(0.0, f64::max)
            };
            let (coarse_error, tight_error) = (error(1), error(2));
            assert!(tight_error <= 1e-10, "{build}: tight error {tight_error:e}");
            if gap {
                assert!(
                    coarse_error > 1e-3 && coarse_error > 1e6 * tight_error.max(1e-16),
                    "{build}: coarse {coarse_error:e} vs tight {tight_error:e}"
                );
            } else {
                assert!(coarse_error <= 1e-13, "{build}: coarse {coarse_error:e}");
            }
        }
    }

    #[test]
    fn batch_mass_properties_unreachable_tolerance_refuses_typed() {
        let mut k = RemusKernel::new();
        let r = batch_v2(
            &mut k,
            r#"[{"op": "makeSphere", "args": {"radius": 2}},
                {"op": "massProperties", "args": {"solid": 0, "gaussOrder": 1, "adaptiveEps": 1e-14, "maxDepth": 0}}]"#,
        );
        assert!(
            r[1]["ok"].is_null(),
            "an unconverged result must not be returned: {r}"
        );
        let message = r[1]["error"]["message"].as_str().unwrap_or_default();
        assert!(message.contains("max_depth"), "{r}");
        assert_ne!(r[1]["error"]["code"], "invalid_argument", "{r}");
    }

    #[test]
    fn batch_mass_properties_rejects_invalid_controls_naming_the_argument() {
        for (argument, bad) in [
            ("adaptiveEps", "0"),
            ("adaptiveEps", "-1e-6"),
            ("adaptiveEps", r#""tight""#),
            ("adaptiveEps", "true"),
            ("maxDepth", "-1"),
            ("maxDepth", "2.5"),
            ("maxDepth", "33"),
            ("maxDepth", r#""deep""#),
            ("gaussOrder", "0"),
            ("gaussOrder", "21"),
            ("gaussOrder", "4.5"),
            ("gaussOrder", "[8]"),
        ] {
            let mut k = RemusKernel::new();
            let r = batch_v2(
                &mut k,
                &format!(
                    r#"[{{"op": "makeSphere", "args": {{"radius": 2}}}},
                    {{"op": "massProperties", "args": {{"solid": 0, "{argument}": {bad}}}}}]"#
                ),
            );
            assert_eq!(
                r[1]["error"]["code"], "invalid_argument",
                "{argument}={bad}: {r}"
            );
            assert_eq!(
                r[1]["error"]["details"]["argument"], argument,
                "{argument}={bad}: {r}"
            );
        }
    }

    #[test]
    fn mass_properties_invalid_handle_is_error() {
        let mut k = RemusKernel::new();
        let r = k.execute_batch(r#"[{"op": "massProperties", "args": {"solid": 9999}}]"#);
        assert!(batch_has_error(&r, 0));
    }

    // ── Mesh quality ───────────────────────────────────────────────

    #[test]
    fn mesh_quality_direct_and_both_batches_preserve_display_retention() {
        use remus_operations::tessellate::{
            WeldedMeshQuality, disable_face_mesh_cache, enable_face_mesh_cache,
            enable_face_mesh_cache_with_limits, face_mesh_cache_stats,
            tessellate_solid_with_tolerance, welded_mesh_quality,
        };
        fn json(quality: WeldedMeshQuality) -> serde_json::Value {
            serde_json::json!({
                "triangleCount": quality.triangle_count,
                "boundaryEdges": quality.boundary_edges,
                "nonManifoldEdges": quality.non_manifold_edges,
                "eulerCharacteristic": quality.euler_characteristic,
                "isWatertight": quality.is_watertight(),
            })
        }
        struct CacheGuard;
        impl Drop for CacheGuard {
            fn drop(&mut self) {
                disable_face_mesh_cache();
            }
        }
        for entry_point in 0..3 {
            for byte_limited in [false, true] {
                let mut kernel = RemusKernel::new();
                disable_face_mesh_cache();
                let _guard = CacheGuard;
                let handle = kernel.make_box_solid(1.0, 2.0, 3.0).unwrap();
                let solid = kernel.resolve_solid(handle).unwrap();
                let references: Vec<_> = (0..16)
                    .map(|i| {
                        let mesh = tessellate_solid_with_tolerance(
                            &kernel.topo,
                            solid,
                            0.02 + f64::from(i) * 0.001,
                            0.1,
                        )
                        .unwrap();
                        json(welded_mesh_quality(&mesh))
                    })
                    .collect();
                enable_face_mesh_cache();
                let shown =
                    tessellate_solid_with_tolerance(&kernel.topo, solid, 0.05, 0.3).unwrap();
                let display = face_mesh_cache_stats().unwrap();
                let (max_entries, max_bytes) = if byte_limited {
                    (64, display.retained_bytes)
                } else {
                    (12, usize::MAX)
                };
                enable_face_mesh_cache_with_limits(max_entries, max_bytes);
                for (i, reference) in references.iter().enumerate() {
                    let deflection = 0.02 + f64::from(u32::try_from(i).unwrap()) * 0.001;
                    let result = if entry_point == 0 {
                        json(super::mesh_quality_at(&kernel.topo, solid, deflection, 0.1).unwrap())
                    } else {
                        let input = serde_json::json!([{"op":"meshQuality", "args":{
                            "solid":handle, "deflection":deflection, "angularTolerance":0.1,
                        }}])
                        .to_string();
                        let output = if entry_point == 1 {
                            kernel.execute_batch(&input)
                        } else {
                            kernel.execute_batch_v2(&input)
                        };
                        serde_json::from_str::<serde_json::Value>(&output).unwrap()[0]["ok"].clone()
                    };
                    assert_eq!(&result, reference);
                    let stats = face_mesh_cache_stats().unwrap();
                    assert!(stats.entries <= max_entries && stats.retained_bytes <= max_bytes);
                }
                let before = face_mesh_cache_stats().unwrap();
                let replay =
                    tessellate_solid_with_tolerance(&kernel.topo, solid, 0.05, 0.3).unwrap();
                let after = face_mesh_cache_stats().unwrap();
                assert_eq!(after.exact_hits - before.exact_hits, display.entries as u64);
                assert_eq!(after.misses, before.misses);
                assert_eq!(replay.positions, shown.positions);
                assert_eq!(replay.indices, shown.indices);
                assert_eq!(replay.normals, shown.normals);
            }
        }
    }

    #[test]
    fn box_mesh_quality_is_watertight() {
        let mut k = RemusKernel::new();
        let r = k.execute_batch(
            r#"[
                {"op": "makeBox", "args": {"width": 2, "height": 2, "depth": 2}},
                {"op": "meshQuality", "args": {"solid": 0, "deflection": 0.1}}
            ]"#,
        );
        let parsed: serde_json::Value = serde_json::from_str(&r).unwrap();
        let q = &parsed[1]["ok"];
        assert!(q["triangleCount"].as_u64().unwrap() > 0);
        assert_eq!(q["boundaryEdges"].as_u64().unwrap(), 0);
        assert_eq!(q["nonManifoldEdges"].as_u64().unwrap(), 0);
        assert_eq!(q["eulerCharacteristic"].as_i64().unwrap(), 2);
        assert!(q["isWatertight"].as_bool().unwrap());
    }

    #[test]
    fn cylinder_mesh_quality_is_watertight_genus0() {
        let mut k = RemusKernel::new();
        let r = k.execute_batch(
            r#"[
                {"op": "makeCylinder", "args": {"radius": 3, "height": 10}},
                {"op": "meshQuality", "args": {"solid": 0, "deflection": 0.05}}
            ]"#,
        );
        let parsed: serde_json::Value = serde_json::from_str(&r).unwrap();
        let q = &parsed[1]["ok"];
        assert!(q["triangleCount"].as_u64().unwrap() > 0);
        assert!(q["isWatertight"].as_bool().unwrap(), "quality = {q}");
        assert_eq!(q["eulerCharacteristic"].as_i64().unwrap(), 2);
    }

    #[test]
    fn cross_drilled_render_and_measure_agree_across_ratios_and_scales() {
        // Independent unit-scale volume oracles: shaft volume minus the
        // orthogonal-cylinder intersection, evaluated by high-resolution
        // Simpson quadrature (the equal-radius case is also 270π - 144).
        let cases = [
            (3.0_f64, 704.230_016_469_242_4_f64),
            (2.0, 777.293_907_481_907),
            (1.0, 829.646_029_044_615_8),
        ];

        for scale in [0.1_f64, 1.0, 10.0] {
            for (bore_radius, unit_volume) in cases {
                let mut k = RemusKernel::new();
                let operations = serde_json::json!([
                    {"op": "makeCylinder", "args": {
                        "radius": 3.0 * scale, "height": 30.0 * scale
                    }},
                    {"op": "makeCylinder", "args": {
                        "radius": bore_radius * scale, "height": 40.0 * scale
                    }},
                    {"op": "transform", "args": {"solid": 1, "matrix": [
                        0, 0, 1, 0,
                        0, 1, 0, 0,
                        -1, 0, 0, 0,
                        0, 0, 0, 1
                    ]}},
                    {"op": "transform", "args": {"solid": 1, "matrix": [
                        1, 0, 0, -20.0 * scale,
                        0, 1, 0, 0,
                        0, 0, 1, 15.0 * scale,
                        0, 0, 0, 1
                    ]}},
                    {"op": "cut", "args": {"solidA": 0, "solidB": 1}},
                    {"op": "volume", "args": {
                        "solid": 2, "deflection": 0.08 * scale
                    }},
                    {"op": "meshQuality", "args": {
                        "solid": 2, "deflection": 0.3 * scale, "angularTolerance": 0.06
                    }},
                    {"op": "meshQuality", "args": {
                        "solid": 2, "deflection": 0.01 * scale, "angularTolerance": 0.06
                    }}
                ]);
                let output = k.execute_batch(&operations.to_string());
                let parsed: serde_json::Value = serde_json::from_str(&output).unwrap();
                assert_eq!(
                    parsed[4]["ok"], 2,
                    "scale={scale} bore={bore_radius}: {parsed}"
                );

                if bore_radius < 3.0 {
                    let solid = k.topo.solid_id_from_index(2).unwrap();
                    let mut holes = 0;
                    for face in remus_topology::explorer::solid_faces(&k.topo, solid).unwrap() {
                        holes += k.topo.face(face).unwrap().inner_wires().len();
                        let issues =
                            remus_check::validate::check_face_inner_wire_orientation(&k.topo, face)
                                .unwrap();
                        assert!(
                            issues.is_empty(),
                            "scale={scale} bore={bore_radius}: {issues:?}"
                        );
                    }
                    assert_eq!(holes, 2);
                }
                let measured = parsed[5]["ok"].as_f64().unwrap();
                let expected = unit_volume * scale.powi(3);
                assert!(
                    (measured - expected).abs() <= 1e-4 * expected,
                    "scale={scale} bore={bore_radius}: volume {measured} vs {expected}"
                );
                for quality in [&parsed[6]["ok"], &parsed[7]["ok"]] {
                    assert!(
                        quality["triangleCount"]
                            .as_u64()
                            .is_some_and(|count| count > 0),
                        "scale={scale} bore={bore_radius}: empty mesh = {quality}"
                    );
                    assert_eq!(
                        quality["boundaryEdges"], 0,
                        "scale={scale} bore={bore_radius}: open mesh = {quality}"
                    );
                    assert_eq!(
                        quality["nonManifoldEdges"], 0,
                        "scale={scale} bore={bore_radius}: branching mesh = {quality}"
                    );
                    assert_eq!(
                        quality["isWatertight"], true,
                        "scale={scale} bore={bore_radius}: non-watertight mesh = {quality}"
                    );
                }
            }
        }
    }

    #[test]
    fn mesh_quality_invalid_handle_is_error() {
        let mut k = RemusKernel::new();
        let r = k.execute_batch(r#"[{"op": "meshQuality", "args": {"solid": 9999}}]"#);
        assert!(batch_has_error(&r, 0));
    }

    #[test]
    fn mesh_quality_rejects_nonpositive_angular_tolerance() {
        let mut k = RemusKernel::new();
        let r = k.execute_batch(
            r#"[
                {"op": "makeBox", "args": {"width": 1, "height": 1, "depth": 1}},
                {"op": "meshQuality", "args": {
                    "solid": 0, "deflection": 0.1, "angularTolerance": 0
                }}
            ]"#,
        );
        assert!(batch_has_error(&r, 1));
    }

    // ── Edge length ────────────────────────────────────────────────
    // edge_length happy path works because JsError is only constructed
    // on error; use internal operations for edge-level queries.

    #[test]
    fn box_edge_length_via_operations() {
        // Use operations layer directly to avoid JsError on error paths.
        let mut topo = remus_topology::topology::Topology::new();
        let solid = remus_operations::primitives::make_box(&mut topo, 3.0, 3.0, 3.0).unwrap();
        let edges = remus_topology::explorer::solid_edges(&topo, solid).unwrap();
        assert_eq!(edges.len(), 12, "box must have 12 edges");
        for &e in &edges {
            let len = remus_operations::measure::edge_length(&topo, e).unwrap();
            assert!(
                (len - 3.0).abs() < 1e-6,
                "all edges of a 3x3x3 box should have length 3, got {len}"
            );
        }
    }

    #[test]
    fn edge_length_rectangular_box_has_three_distinct_lengths() {
        let mut topo = remus_topology::topology::Topology::new();
        let solid = remus_operations::primitives::make_box(&mut topo, 1.0, 2.0, 4.0).unwrap();
        let edges = remus_topology::explorer::solid_edges(&topo, solid).unwrap();
        let mut lengths: Vec<f64> = edges
            .iter()
            .map(|&e| remus_operations::measure::edge_length(&topo, e).unwrap())
            .collect();
        lengths.sort_by(|a, b| a.partial_cmp(b).unwrap());
        assert!((lengths[0] - 1.0).abs() < 1e-6);
        assert!((lengths[4] - 2.0).abs() < 1e-6);
        assert!((lengths[8] - 4.0).abs() < 1e-6);
    }

    // ── Classify point ─────────────────────────────────────────────

    #[test]
    fn classify_point_inside_box() {
        let mut k = RemusKernel::new();
        let r = k.execute_batch(
            r#"[
                {"op": "makeBox", "args": {"width": 4, "height": 4, "depth": 4}},
                {"op": "classifyPoint", "args": {"solid": 0, "x": 2, "y": 2, "z": 2}}
            ]"#,
        );
        let parsed: serde_json::Value = serde_json::from_str(&r).unwrap();
        assert_eq!(parsed[1]["ok"].as_str().unwrap(), "inside");
    }

    #[test]
    fn classify_point_outside_box() {
        let mut k = RemusKernel::new();
        let r = k.execute_batch(
            r#"[
                {"op": "makeBox", "args": {"width": 1, "height": 1, "depth": 1}},
                {"op": "classifyPoint", "args": {"solid": 0, "x": 5, "y": 5, "z": 5}}
            ]"#,
        );
        let parsed: serde_json::Value = serde_json::from_str(&r).unwrap();
        assert_eq!(parsed[1]["ok"].as_str().unwrap(), "outside");
    }

    #[test]
    fn classify_point_returns_valid_string() {
        let mut k = RemusKernel::new();
        let r = k.execute_batch(
            r#"[
                {"op": "makeBox", "args": {"width": 2, "height": 2, "depth": 2}},
                {"op": "classifyPoint", "args": {"solid": 0, "x": 1, "y": 1, "z": 1}}
            ]"#,
        );
        let parsed: serde_json::Value = serde_json::from_str(&r).unwrap();
        let result = parsed[1]["ok"].as_str().unwrap();
        assert!(
            matches!(result, "inside" | "outside" | "boundary"),
            "classify_point must return inside/outside/boundary, got {result}"
        );
    }

    #[test]
    fn classify_point_invalid_handle_is_error() {
        let mut k = RemusKernel::new();
        let r = k.execute_batch(
            r#"[{"op": "classifyPoint", "args": {"solid": 9999, "x": 0, "y": 0, "z": 0}}]"#,
        );
        assert!(batch_has_error(&r, 0));
    }

    // ── Face area via operations layer ──────────────────────────────

    #[test]
    fn face_area_of_box_face_is_correct() {
        let mut topo = remus_topology::topology::Topology::new();
        let solid = remus_operations::primitives::make_box(&mut topo, 2.0, 3.0, 4.0).unwrap();
        let faces = remus_topology::explorer::solid_faces(&topo, solid).unwrap();
        assert_eq!(faces.len(), 6);
        let valid_areas = [6.0_f64, 8.0_f64, 12.0_f64];
        for &f in &faces {
            let area = remus_operations::measure::face_area(&topo, f, 0.01).unwrap();
            let ok = valid_areas.iter().any(|&a| (area - a).abs() < 0.05);
            assert!(ok, "face area {area} should be one of {valid_areas:?}");
        }
    }

    // ── Distance ───────────────────────────────────────────────────

    #[test]
    fn point_to_solid_distance_from_outside() {
        let mut topo = remus_topology::topology::Topology::new();
        let solid = remus_operations::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        let result = remus_operations::distance::point_to_solid_distance(
            &topo,
            remus_math::vec::Point3::new(3.0, 0.5, 0.5),
            solid,
        )
        .unwrap();
        assert!(
            (result.distance - 2.0).abs() < 1e-4,
            "point (3,0.5,0.5) should be 2.0 from box, got {}",
            result.distance
        );
    }
}
