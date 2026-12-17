use remus_heal::fix::{FixConfig, FixResult};
use remus_io::ImportLimits;
use remus_io::step::{StepReadResult, StepWriteOptions};
use remus_math::aabb::Aabb3;
use remus_math::context::OperationContext;
use remus_math::mat::Mat4;
use remus_math::nurbs::cubic_fit::{CubicFitOptions, CubicFitOutcome};
use remus_math::nurbs::reuse::{ReductionOptions, ReductionOutcome, ReuseError};
use remus_math::nurbs::{NurbsCurve, NurbsSurface};
use remus_math::vec::{Point3, Vec3};
use remus_operations::blend_ops::BlendResult;
use remus_operations::boolean::{BooleanOp, BooleanOutcome};
use remus_operations::journal_ops::{JournaledBlend, JournaledBoolean, JournaledEntityOp};
use remus_operations::tessellate::TriangleMesh;
use remus_operations::validate::{ValidationOptions, ValidationReport};
use remus_topology::journal::Journal;
use remus_topology::naming::{PersistentRef, Resolution};
use remus_topology::{EdgeId, FaceId, SolidId, Topology};

use crate::{GProps, HealError, IoError, OperationsError, TopologyError};

/// An owned native modeling session.
///
/// `Model` keeps the B-Rep topology and caller-visible operation policy
/// together. Modeling methods take and return typed arena handles; query and
/// export methods read the same topology, and persistent-reference resolution
/// reads its evolution journal.
#[derive(Debug, Clone)]
pub struct Model {
    topology: Topology,
    context: OperationContext,
}

impl Model {
    /// Creates an empty model with the default operation policy.
    #[must_use]
    pub fn new() -> Self {
        Self::with_context(OperationContext::new())
    }

    /// Creates an empty model with explicit tolerance, work, and fallback policy.
    #[must_use]
    pub fn with_context(context: OperationContext) -> Self {
        Self {
            topology: Topology::new(),
            context,
        }
    }

    /// Wraps an existing topology with the default operation policy.
    #[must_use]
    pub fn from_topology(topology: Topology) -> Self {
        Self {
            topology,
            context: OperationContext::new(),
        }
    }

    /// Wraps an existing topology with explicit operation policy.
    #[must_use]
    pub const fn from_parts(topology: Topology, context: OperationContext) -> Self {
        Self { topology, context }
    }

    /// Returns the session's topology for read-only interrogation.
    #[must_use]
    pub const fn topology(&self) -> &Topology {
        &self.topology
    }

    /// Returns the session's topology for lower-level construction.
    ///
    /// Direct mutation is intentionally explicit. The topology journal detects
    /// unjournaled mutations and inserts a fail-closed barrier before the next
    /// journaled operation.
    pub const fn topology_mut(&mut self) -> &mut Topology {
        &mut self.topology
    }

    /// Returns the session's operation policy.
    #[must_use]
    pub const fn context(&self) -> &OperationContext {
        &self.context
    }

    /// Removes one U knot from a NURBS carrier using the session policy.
    ///
    /// Returns carrier geometry and its whole-domain deviation bound. This
    /// does not replace a face or reconstruct its trims.
    ///
    /// # Errors
    /// Returns a typed refusal for unsupported geometry, tolerance, or resources.
    pub fn surface_knot_remove_u(
        &self,
        surface: &NurbsSurface,
        knot: f64,
        options: &ReductionOptions,
    ) -> Result<ReductionOutcome<NurbsSurface>, ReuseError> {
        remus_math::nurbs::reduction::surface_knot_remove_u(surface, knot, options, &self.context)
    }

    /// Removes one V knot from a NURBS carrier using the session policy.
    ///
    /// # Errors
    /// Returns a typed refusal for unsupported geometry, tolerance, or resources.
    pub fn surface_knot_remove_v(
        &self,
        surface: &NurbsSurface,
        knot: f64,
        options: &ReductionOptions,
    ) -> Result<ReductionOutcome<NurbsSurface>, ReuseError> {
        remus_math::nurbs::reduction::surface_knot_remove_v(surface, knot, options, &self.context)
    }

    /// Simplifies a curve carrier with a bound against the original geometry.
    ///
    /// # Errors
    /// Returns a typed refusal for unsupported geometry, tolerance, or resources.
    pub fn simplify_nurbs_curve(
        &self,
        curve: &NurbsCurve,
        options: &ReductionOptions,
    ) -> Result<ReductionOutcome<NurbsCurve>, ReuseError> {
        remus_math::nurbs::reduction::simplify_curve(curve, options, &self.context)
    }

    /// Simplifies both surface axes with a bound against the original carrier.
    ///
    /// # Errors
    /// Returns a typed refusal for unsupported geometry, tolerance, or resources.
    pub fn simplify_nurbs_surface(
        &self,
        surface: &NurbsSurface,
        options: &ReductionOptions,
    ) -> Result<ReductionOutcome<NurbsSurface>, ReuseError> {
        remus_math::nurbs::reduction::simplify_surface(surface, options, &self.context)
    }

    /// Fits disclosed cubic carrier geometry under the session's approximation policy.
    ///
    /// Bounds cover position and first derivative in the original parameter.
    ///
    /// # Errors
    /// Returns a typed refusal for unsupported geometry, tolerance, or resources.
    pub fn fit_cubic_curve(
        &self,
        curve: &NurbsCurve,
        options: &CubicFitOptions,
    ) -> Result<CubicFitOutcome, ReuseError> {
        remus_math::nurbs::cubic_fit::fit_cubic_curve(curve, options, &self.context)
    }

    /// Returns the operation policy for in-place caller configuration.
    pub const fn context_mut(&mut self) -> &mut OperationContext {
        &mut self.context
    }

    /// Replaces the operation policy and returns the session for chaining.
    #[must_use]
    pub fn with_operation_context(mut self, context: OperationContext) -> Self {
        self.context = context;
        self
    }

    /// Returns the append-only evolution journal.
    #[must_use]
    pub fn journal(&self) -> &Journal {
        self.topology.journal()
    }

    /// Splits the session back into its owned topology and operation policy.
    #[must_use]
    pub fn into_parts(self) -> (Topology, OperationContext) {
        (self.topology, self.context)
    }

    /// Creates a box anchored at the origin.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] for invalid dimensions.
    pub fn make_box(&mut self, dx: f64, dy: f64, dz: f64) -> Result<SolidId, OperationsError> {
        remus_operations::primitives::make_box(&mut self.topology, dx, dy, dz)
    }

    /// Creates a cylinder along +Z with its base at the origin.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] for an invalid radius or height.
    pub fn make_cylinder(&mut self, radius: f64, height: f64) -> Result<SolidId, OperationsError> {
        remus_operations::primitives::make_cylinder(&mut self.topology, radius, height)
    }

    /// Creates a cone or frustum along +Z.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] for invalid radii or height.
    pub fn make_cone(
        &mut self,
        bottom_radius: f64,
        top_radius: f64,
        height: f64,
    ) -> Result<SolidId, OperationsError> {
        remus_operations::primitives::make_cone(
            &mut self.topology,
            bottom_radius,
            top_radius,
            height,
        )
    }

    /// Creates a sphere centered at the origin.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] for an invalid radius or segment count.
    pub fn make_sphere(
        &mut self,
        radius: f64,
        segments: usize,
    ) -> Result<SolidId, OperationsError> {
        remus_operations::primitives::make_sphere(&mut self.topology, radius, segments)
    }

    /// Creates a torus centered at the origin in the XY plane.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] for invalid radii or segment count.
    pub fn make_torus(
        &mut self,
        major_radius: f64,
        minor_radius: f64,
        segments: usize,
    ) -> Result<SolidId, OperationsError> {
        remus_operations::primitives::make_torus(
            &mut self.topology,
            major_radius,
            minor_radius,
            segments,
        )
    }

    /// Runs a boolean under this model's fallback policy and returns its quality.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`], including the typed exact-only refusal when
    /// the selected policy forbids a required approximation.
    pub fn boolean(
        &mut self,
        operation: BooleanOp,
        a: SolidId,
        b: SolidId,
    ) -> Result<BooleanOutcome, OperationsError> {
        remus_operations::boolean::boolean_with_context(
            &mut self.topology,
            operation,
            a,
            b,
            &self.context,
        )
    }

    /// Fuses two solids with disclosed result quality.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] if the boolean fails or policy refuses it.
    pub fn fuse(&mut self, a: SolidId, b: SolidId) -> Result<BooleanOutcome, OperationsError> {
        self.boolean(BooleanOp::Fuse, a, b)
    }

    /// Subtracts `b` from `a` with disclosed result quality.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] if the boolean fails or policy refuses it.
    pub fn cut(&mut self, a: SolidId, b: SolidId) -> Result<BooleanOutcome, OperationsError> {
        self.boolean(BooleanOp::Cut, a, b)
    }

    /// Intersects two solids with disclosed result quality.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] if the boolean fails or policy refuses it.
    pub fn intersect(&mut self, a: SolidId, b: SolidId) -> Result<BooleanOutcome, OperationsError> {
        self.boolean(BooleanOp::Intersect, a, b)
    }

    /// Runs an exact boolean and records construction-derived evolution.
    ///
    /// This is the persistent-naming path. Unlike [`Self::boolean`], it never
    /// uses an approximate fallback because a mesh result has no exact
    /// construction history to record.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] if the exact boolean or its evolution
    /// record cannot be completed transactionally.
    pub fn boolean_journaled(
        &mut self,
        operation: BooleanOp,
        a: SolidId,
        b: SolidId,
    ) -> Result<JournaledBoolean, OperationsError> {
        remus_operations::journal_ops::boolean_journaled_with_operation(
            &mut self.topology,
            operation,
            a,
            b,
        )
    }

    /// Fillets selected edges through the kernel's one fillet cascade.
    ///
    /// The walking engine runs first, then the rolling-ball rebuild; the
    /// engine that produced the result is disclosed in
    /// [`BlendResult::engine`]. This is the same policy the WASM `fillet`
    /// binding runs, so both surfaces return the same geometry for the same
    /// request. Like that binding, it first drops edges with no dihedral to
    /// round — tangent edges and the flat seams a fuse leaves between coplanar
    /// faces — so "every edge of the body" is a valid selection. The dropped
    /// edges are named in [`BlendResult::skipped`].
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] for invalid or unsupported blends, or when
    /// no selected edge is filletable; a refusal leaves the topology
    /// unchanged.
    pub fn fillet(
        &mut self,
        solid: SolidId,
        edges: &[EdgeId],
        radius: f64,
    ) -> Result<BlendResult, OperationsError> {
        let selection = remus_operations::query::normalize_fillet_selection_with_skips(
            &self.topology,
            solid,
            edges,
        )?;
        let mut result = remus_operations::blend_ops::fillet_cascade(
            &mut self.topology,
            solid,
            &selection.kept,
            radius,
        )?;
        result.skipped = selection.skipped;
        Ok(result)
    }

    /// Chamfers selected edges with the v2 validated blend engine.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] for invalid or unsupported blends.
    pub fn chamfer(
        &mut self,
        solid: SolidId,
        edges: &[EdgeId],
        first_distance: f64,
        second_distance: f64,
    ) -> Result<BlendResult, OperationsError> {
        remus_operations::blend_ops::chamfer_v2(
            &mut self.topology,
            solid,
            edges,
            first_distance,
            second_distance,
        )
    }

    /// Fillets selected edges and records face evolution in one transaction.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] if the blend or journal record fails. A
    /// refusal leaves both topology and journal unchanged.
    pub fn fillet_journaled(
        &mut self,
        solid: SolidId,
        edges: &[EdgeId],
        radius: f64,
    ) -> Result<JournaledBlend, OperationsError> {
        remus_operations::journal_ops::fillet_journaled(&mut self.topology, solid, edges, radius)
    }

    /// Chamfers selected edges and records face evolution in one transaction.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] if the blend or journal record fails. A
    /// refusal leaves both topology and journal unchanged.
    pub fn chamfer_journaled(
        &mut self,
        solid: SolidId,
        edges: &[EdgeId],
        first_distance: f64,
        second_distance: f64,
    ) -> Result<JournaledBlend, OperationsError> {
        remus_operations::journal_ops::chamfer_journaled(
            &mut self.topology,
            solid,
            edges,
            first_distance,
            second_distance,
        )
    }

    /// Creates a planar profile face from an ordered boundary polygon.
    ///
    /// # Errors
    ///
    /// Returns [`TopologyError`] when the points do not define a valid planar
    /// face. A refusal leaves the model unchanged.
    pub fn make_planar_face(&mut self, points: &[Point3]) -> Result<FaceId, TopologyError> {
        let tolerance = self.context.tolerance.linear;
        remus_topology::transaction::run_transacted(&mut self.topology, |topology| {
            let wire = remus_topology::builder::make_polygon_wire(topology, points, tolerance)?;
            remus_topology::builder::make_planar_face_from_wire(topology, wire)
        })
    }

    /// Applies a non-degenerate affine transform to a solid.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] for a missing solid, non-finite matrix, or
    /// transform that collapses three-dimensional space. A refusal leaves the
    /// model unchanged.
    pub fn transform(&mut self, solid: SolidId, matrix: &Mat4) -> Result<(), OperationsError> {
        remus_topology::transaction::run_transacted(&mut self.topology, |topology| {
            remus_operations::transform::transform_solid(topology, solid, matrix)
        })
    }

    /// Moves a solid by `by`.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] for a missing solid or a non-finite
    /// offset. A refusal leaves the model unchanged.
    pub fn translate(&mut self, solid: SolidId, by: Vec3) -> Result<(), OperationsError> {
        if !(by.x().is_finite() && by.y().is_finite() && by.z().is_finite()) {
            return Err(OperationsError::InvalidInput {
                reason: "translation must be finite".to_string(),
            });
        }
        self.transform(solid, &Mat4::translation(by.x(), by.y(), by.z()))
    }

    /// Rotates a solid by `degrees` about the line through `pivot` along
    /// `axis` (right-hand rule).
    ///
    /// The matrix is built by the kernel, so it is an exact rotation and
    /// every analytic face keeps its exact carrier; quarter turns about a
    /// coordinate axis are exact bit for bit. Prefer this to
    /// [`Self::transform`] with a hand-written rotation matrix, whose rounded
    /// `cos`/`sin` reads as a slight stretch.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] for a missing solid, a zero or non-finite
    /// axis, or a non-finite angle or pivot. A refusal leaves the model
    /// unchanged.
    pub fn rotate(
        &mut self,
        solid: SolidId,
        axis: Vec3,
        degrees: f64,
        pivot: Point3,
    ) -> Result<(), OperationsError> {
        let matrix = remus_operations::transform::rotation_degrees(axis, degrees, pivot)?;
        self.transform(solid, &matrix)
    }

    /// Returns every unique edge belonging to a solid.
    ///
    /// # Errors
    ///
    /// Returns [`TopologyError`] if the solid or any referenced topology is missing.
    pub fn solid_edges(&self, solid: SolidId) -> Result<Vec<EdgeId>, TopologyError> {
        remus_topology::explorer::solid_edges(&self.topology, solid)
    }

    /// Extrudes a profile face.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] for invalid profile or sweep geometry.
    pub fn extrude(
        &mut self,
        face: FaceId,
        direction: Vec3,
        distance: f64,
    ) -> Result<SolidId, OperationsError> {
        remus_operations::extrude::extrude(&mut self.topology, face, direction, distance)
    }

    /// Extrudes a profile face and records construction-derived evolution.
    ///
    /// This is the persistent-naming path for the construction family: both
    /// caps journal as `modified` pieces of the profile face, every side
    /// wall as `generated` from it, and every result edge and vertex carries
    /// its construction source — never a coordinate guess.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] if the extrusion, its completeness check,
    /// or the journal record fails. A refusal leaves both topology and
    /// journal unchanged.
    pub fn extrude_journaled(
        &mut self,
        face: FaceId,
        direction: Vec3,
        distance: f64,
    ) -> Result<JournaledEntityOp, OperationsError> {
        remus_operations::journal_ops::extrude_journaled(
            &mut self.topology,
            face,
            direction,
            distance,
        )
    }

    /// Revolves a profile face around an axis.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] for invalid profile or revolution geometry.
    pub fn revolve(
        &mut self,
        face: FaceId,
        axis_origin: Point3,
        axis_direction: Vec3,
        angle_radians: f64,
    ) -> Result<SolidId, OperationsError> {
        remus_operations::revolve::revolve(
            &mut self.topology,
            face,
            axis_origin,
            axis_direction,
            angle_radians,
        )
    }

    /// Revolves a qualified full-turn radial profile and journals every result
    /// face, edge and vertex from its construction identities.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] for invalid geometry, unsupported history
    /// domains or incomplete attribution. Refusal restores topology and journal.
    pub fn revolve_journaled(
        &mut self,
        face: FaceId,
        axis_origin: Point3,
        axis_direction: Vec3,
        angle_radians: f64,
    ) -> Result<JournaledEntityOp, OperationsError> {
        remus_operations::journal_ops::revolve_journaled(
            &mut self.topology,
            face,
            axis_origin,
            axis_direction,
            angle_radians,
        )
    }

    /// Sweeps a profile face along a NURBS path.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] for invalid profile or path geometry. A
    /// refusal leaves the model unchanged.
    pub fn sweep(
        &mut self,
        profile: FaceId,
        path: &NurbsCurve,
    ) -> Result<SolidId, OperationsError> {
        remus_topology::transaction::run_transacted(&mut self.topology, |topology| {
            remus_operations::sweep::sweep(topology, profile, path)
        })
    }

    /// Lofts through two or more profile faces.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] for invalid or incompatible profiles.
    pub fn loft(&mut self, profiles: &[FaceId]) -> Result<SolidId, OperationsError> {
        remus_operations::loft::loft(&mut self.topology, profiles)
    }

    /// Sweeps a profile along a path with an optional guide curve.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] for invalid profile, path, or guide
    /// geometry. A refusal leaves the model unchanged.
    pub fn pipe(
        &mut self,
        profile: FaceId,
        path: &NurbsCurve,
        guide: Option<&NurbsCurve>,
    ) -> Result<SolidId, OperationsError> {
        remus_topology::transaction::run_transacted(&mut self.topology, |topology| {
            remus_operations::pipe::pipe(topology, profile, path, guide)
        })
    }

    /// Computes a solid's volume at the requested fallback deflection.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] if the solid cannot be measured.
    pub fn volume(&self, solid: SolidId, deflection: f64) -> Result<f64, OperationsError> {
        remus_operations::measure::solid_volume(&self.topology, solid, deflection)
    }

    /// Computes a solid's total surface area.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] if the solid cannot be measured.
    pub fn surface_area(&self, solid: SolidId, deflection: f64) -> Result<f64, OperationsError> {
        remus_operations::measure::solid_surface_area(&self.topology, solid, deflection)
    }

    /// Computes a solid's center of mass for unit density.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] if the solid cannot be measured.
    pub fn center_of_mass(
        &self,
        solid: SolidId,
        deflection: f64,
    ) -> Result<Point3, OperationsError> {
        remus_operations::measure::solid_center_of_mass(&self.topology, solid, deflection)
    }

    /// Computes exact-integrated mass properties for unit density.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] if the solid cannot be integrated.
    pub fn mass_properties(&self, solid: SolidId) -> Result<GProps, OperationsError> {
        remus_operations::measure::mass_properties(&self.topology, solid)
    }

    /// Computes exact-integrated mass properties with caller-chosen numerical
    /// controls.
    ///
    /// Start from [`crate::mass_properties_default_options`] to reproduce
    /// [`Self::mass_properties`] and change only the controls you need. See
    /// [`crate::mass_properties_with_options`] for what `gauss_order`,
    /// `adaptive_eps` and `max_depth` control on each face family.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] for invalid options, a refinement request
    /// the depth or work budget cannot satisfy, or a solid that cannot be
    /// integrated.
    pub fn mass_properties_with_options(
        &self,
        solid: SolidId,
        options: &crate::PropertiesOptions,
    ) -> Result<GProps, OperationsError> {
        remus_operations::measure::mass_properties_with_options(&self.topology, solid, options)
    }

    /// Computes a solid's axis-aligned bounding box.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] if the solid cannot be measured.
    pub fn bounding_box(&self, solid: SolidId) -> Result<Aabb3, OperationsError> {
        remus_operations::measure::solid_bounding_box(&self.topology, solid)
    }

    /// Tessellates a solid into a shared-boundary triangle mesh.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] if any face cannot be tessellated.
    pub fn tessellate(
        &self,
        solid: SolidId,
        deflection: f64,
    ) -> Result<TriangleMesh, OperationsError> {
        remus_operations::tessellate::tessellate_solid(&self.topology, solid, deflection)
    }

    /// Tessellates a solid with explicit linear and angular tolerances.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] if any face cannot be tessellated.
    pub fn tessellate_with_tolerance(
        &self,
        solid: SolidId,
        deflection: f64,
        angular_tolerance: f64,
    ) -> Result<TriangleMesh, OperationsError> {
        remus_operations::tessellate::tessellate_solid_with_tolerance(
            &self.topology,
            solid,
            deflection,
            angular_tolerance,
        )
    }

    /// Validates a solid with the default strict options.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] if validation cannot inspect the topology.
    pub fn validate(&self, solid: SolidId) -> Result<ValidationReport, OperationsError> {
        remus_operations::validate::validate_solid(&self.topology, solid)
    }

    /// Validates a solid with caller-supplied options.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] if validation cannot inspect the topology.
    pub fn validate_with_options(
        &self,
        solid: SolidId,
        options: &ValidationOptions,
    ) -> Result<ValidationReport, OperationsError> {
        remus_operations::validate::validate_solid_with_options(&self.topology, solid, options)
    }

    /// Imports every solid from STEP into this model.
    ///
    /// # Errors
    ///
    /// Returns [`IoError`] for malformed, unsupported, or over-budget input.
    pub fn read_step(&mut self, input: &str) -> Result<Vec<SolidId>, IoError> {
        remus_io::step::read_step(input, &mut self.topology)
    }

    /// Imports STEP and returns bounded healing diagnostics.
    ///
    /// # Errors
    ///
    /// Returns [`IoError`] for malformed, unsupported, or over-budget input.
    pub fn read_step_with_report(&mut self, input: &str) -> Result<StepReadResult, IoError> {
        remus_io::step::read_step_with_report(input, &mut self.topology)
    }

    /// Imports STEP under explicit hostile-input resource limits.
    ///
    /// # Errors
    ///
    /// Returns [`IoError`] for malformed, unsupported, or over-budget input.
    pub fn read_step_with_limits(
        &mut self,
        input: &str,
        limits: ImportLimits,
    ) -> Result<Vec<SolidId>, IoError> {
        remus_io::step::read_step_with_limits(input, &mut self.topology, limits)
    }

    /// Imports STEP with explicit limits and bounded healing diagnostics.
    ///
    /// # Errors
    ///
    /// Returns [`IoError`] for malformed, unsupported, or over-budget input.
    pub fn read_step_with_limits_and_report(
        &mut self,
        input: &str,
        limits: ImportLimits,
    ) -> Result<StepReadResult, IoError> {
        remus_io::step::read_step_with_limits_and_report(input, &mut self.topology, limits)
    }

    /// Exports one or more solids as STEP AP203.
    ///
    /// # Errors
    ///
    /// Returns [`IoError`] for missing or unsupported topology.
    pub fn write_step(&self, solids: &[SolidId]) -> Result<String, IoError> {
        remus_io::step::write_step(&self.topology, solids)
    }

    /// Exports one or more solids as STEP with explicit metadata.
    ///
    /// # Errors
    ///
    /// Returns [`IoError`] for missing or unsupported topology.
    pub fn write_step_with_options(
        &self,
        solids: &[SolidId],
        options: &StepWriteOptions,
    ) -> Result<String, IoError> {
        remus_io::step::write_step_with_options(&self.topology, solids, options)
    }

    /// Runs the raw L2 configurable healing pipeline on a solid.
    ///
    /// The returned [`FixResult`] discloses repairs and refusals but has
    /// [`remus_heal::fix::FixVerification::NotPerformed`]. Use
    /// [`Self::heal_verified`] before presenting the result as valid.
    ///
    /// # Errors
    ///
    /// Returns [`HealError`] when topology access or mutation fails. Typed
    /// repair refusals are carried in the successful [`FixResult`].
    pub fn heal(
        &mut self,
        solid: SolidId,
        config: &FixConfig,
    ) -> Result<(SolidId, FixResult), HealError> {
        remus_heal::fix::fix_shape(&mut self.topology, solid, config)
    }

    /// Runs configurable healing transactionally and returns its complete
    /// repair disclosure only after both validators accept the result.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError`] when a fixer declines requested work or
    /// validity cannot be established. Refused mutations are rolled back.
    pub fn heal_verified(
        &mut self,
        solid: SolidId,
        config: &FixConfig,
    ) -> Result<remus_operations::heal::ConfiguredRepairReport, OperationsError> {
        remus_operations::heal::fix_shape_verified(
            &mut self.topology,
            solid,
            config,
            Some(self.context.tolerance.linear),
        )
    }

    /// Resolves a persistent reference against the model's journal and topology.
    #[must_use]
    pub fn resolve(&self, reference: &PersistentRef) -> Resolution {
        remus_topology::naming::resolve(&self.topology, reference)
    }

    /// Projects one edge along a direction onto a face's trimmed region
    /// (P-Class 7.4).
    ///
    /// Returns free edges with a disclosed quality. Success records a scoped
    /// journal barrier for the new image vertices and edges. Refusals leave the
    /// journal unchanged. See [`remus_operations::project_curve`] for the
    /// qualified cells and typed refusals.
    ///
    /// # Errors
    ///
    /// Returns [`remus_operations::project_curve::ProjectCurveError`] for every refusal in the design-note
    /// contract (unsupported cells, grazing/tangent geometry, empty
    /// projections, invalid inputs).
    pub fn project_curve_onto_face(
        &mut self,
        source: EdgeId,
        direction: Vec3,
        face: FaceId,
        options: &remus_operations::project_curve::ProjectCurveOptions,
    ) -> Result<
        remus_operations::project_curve::ProjectedCurves,
        remus_operations::project_curve::ProjectCurveError,
    > {
        remus_operations::project_curve::project_curve_onto_face(
            &mut self.topology,
            source,
            direction,
            face,
            options,
        )
    }

    /// Projects edges along a direction onto a solid's first-hit faces.
    ///
    /// Atomic: a per-source refusal fails the whole call and creates
    /// nothing.
    ///
    /// # Errors
    ///
    /// Returns [`remus_operations::project_curve::ProjectCurveError`] (bare
    /// call-level refusals, or `SourceRefused` naming the refused source).
    pub fn project_curves_onto_solid(
        &mut self,
        sources: &[EdgeId],
        direction: Vec3,
        solid: SolidId,
        options: &remus_operations::project_curve::ProjectCurveOptions,
    ) -> Result<
        remus_operations::project_curve::SolidProjection,
        remus_operations::project_curve::ProjectCurveError,
    > {
        remus_operations::project_curve::project_curves_onto_solid(
            &mut self.topology,
            sources,
            direction,
            solid,
            options,
        )
    }

    /// Projects edges along a direction onto an unbounded sketch plane
    /// (read-only; the topology is untouched).
    ///
    /// # Errors
    ///
    /// Returns [`remus_operations::project_curve::ProjectCurveError`] (bare
    /// direction/frame refusals, or `SourceRefused` per source).
    pub fn project_curves_onto_plane(
        &self,
        sources: &[EdgeId],
        direction: Vec3,
        frame: &remus_math::frame::Frame3,
    ) -> Result<
        Vec<remus_topology::pcurve::PCurve>,
        remus_operations::project_curve::ProjectCurveError,
    > {
        remus_operations::project_curve::project_curves_onto_plane(
            &self.topology,
            sources,
            direction,
            frame,
        )
    }
}

impl Default for Model {
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::expect_used, clippy::unwrap_used)]

    use remus_math::context::FallbackPolicy;

    use super::*;

    #[test]
    fn model_owns_context_topology_and_journal() {
        let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
        let model = Model::with_context(context);

        assert_eq!(model.context().fallback, FallbackPolicy::ExactOnly);
        assert_eq!(model.topology().num_solids(), 0);
        assert!(model.journal().is_empty());
    }

    /// The AI CAD demo's failing step: a box filleted on every edge, then
    /// tilted 20° and moved. Written by hand with `cos`/`sin` rounded to four
    /// digits the matrix is a slight stretch and the sphere corners refuse;
    /// built by `rotate` it is exact and the body keeps its volume.
    #[test]
    fn rotate_and_translate_carry_a_filleted_box_exactly() {
        let mut model = Model::new();
        let solid = model.make_box(80.0, 8.0, 70.0).unwrap();
        let edges = model.solid_edges(solid).unwrap();
        let filleted = model.fillet(solid, &edges, 3.0).unwrap().solid;
        let before = model.volume(filleted, 0.05).unwrap();
        let bbox = model.bounding_box(filleted).unwrap();

        model
            .rotate(
                filleted,
                Vec3::new(1.0, 0.0, 0.0),
                20.0,
                Point3::new(0.0, 0.0, 0.0),
            )
            .unwrap();
        model
            .translate(filleted, Vec3::new(0.0, 60.0, 4.0))
            .unwrap();
        let after = model.volume(filleted, 0.05).unwrap();
        assert!((after - before).abs() <= 1e-9 * before, "{before} {after}");
        assert_eq!(model.validate(filleted).unwrap().error_count(), 0);

        // A quarter turn about z then back is the identity on the box's
        // extent, bit for bit up to the bounding-box reading.
        model
            .rotate(
                filleted,
                Vec3::new(0.0, 0.0, 1.0),
                90.0,
                Point3::new(5.0, 5.0, 0.0),
            )
            .unwrap();
        model
            .rotate(
                filleted,
                Vec3::new(0.0, 0.0, 1.0),
                -90.0,
                Point3::new(5.0, 5.0, 0.0),
            )
            .unwrap();
        model
            .rotate(
                filleted,
                Vec3::new(1.0, 0.0, 0.0),
                -20.0,
                Point3::new(0.0, 60.0, 4.0),
            )
            .unwrap();
        model
            .translate(filleted, Vec3::new(0.0, -60.0, -4.0))
            .unwrap();
        let back = model.bounding_box(filleted).unwrap();
        assert!((back.min - bbox.min).length() < 1e-9, "{back:?} {bbox:?}");
        assert!((back.max - bbox.max).length() < 1e-9, "{back:?} {bbox:?}");

        // The hand-written matrix is refused, and leaves the body as it was.
        let typed = Mat4([
            [1.0, 0.0, 0.0, 0.0],
            [0.0, 0.9397, -0.342, 60.0],
            [0.0, 0.342, 0.9397, 4.0],
            [0.0, 0.0, 0.0, 1.0],
        ]);
        assert!(remus_operations::transform::near_rotation_defect(&typed).is_some());
        assert!(model.transform(filleted, &typed).is_err());
        assert!((model.volume(filleted, 0.05).unwrap() - before).abs() <= 1e-9 * before);
    }

    #[test]
    fn native_front_door_builds_validates_measures_meshes_and_exports() {
        let mut model = Model::new();
        let solid = model.make_box(2.0, 3.0, 4.0).unwrap();

        assert!((model.volume(solid, 0.1).unwrap() - 24.0).abs() < 1.0e-12);
        assert!(model.validate(solid).unwrap().is_valid());
        let mesh = model.tessellate(solid, 0.1).unwrap();
        assert!(remus_operations::tessellate::is_watertight(&mesh));
        assert_eq!(
            remus_operations::tessellate::non_manifold_edge_count(&mesh),
            0
        );
        assert!(
            model
                .write_step(&[solid])
                .unwrap()
                .starts_with("ISO-10303-21;")
        );
    }

    #[test]
    fn mass_properties_with_options_honours_the_numerical_controls() {
        let mut model = Model::new();
        let sphere = model.make_sphere(2.0, 16).unwrap();
        let defaults = crate::mass_properties_default_options();
        assert_eq!(
            format!("{:?}", model.mass_properties(sphere).unwrap()),
            format!(
                "{:?}",
                model
                    .mass_properties_with_options(sphere, &defaults)
                    .unwrap()
            )
        );

        // Closed form: I = 2/5·m·r² with m = 4/3·π·r³, r = 2.
        let truth = 0.4 * (4.0 / 3.0 * std::f64::consts::PI * 8.0) * 4.0;
        let error = |options: &crate::PropertiesOptions| {
            let props = model.mass_properties_with_options(sphere, options).unwrap();
            (props.inertia[0] - truth).abs() / truth
        };
        let coarse = error(&crate::PropertiesOptions {
            gauss_order: 1,
            adaptive_eps: 0.1,
            max_depth: 20,
        });
        let tight = error(&crate::PropertiesOptions {
            gauss_order: 3,
            adaptive_eps: 1e-9,
            max_depth: 24,
        });
        assert!(tight <= 1e-10, "tight {tight:e}");
        assert!(
            coarse > 1e6 * tight.max(1e-16),
            "coarse {coarse:e}, tight {tight:e}"
        );

        let invalid = crate::PropertiesOptions {
            adaptive_eps: f64::NAN,
            ..defaults
        };
        assert!(matches!(
            model.mass_properties_with_options(sphere, &invalid),
            Err(OperationsError::Check(
                crate::CheckError::IntegrationFailed(_)
            ))
        ));
    }

    #[test]
    fn fillet_runs_the_shared_cascade_and_discloses_its_engine() {
        let mut model = Model::new();
        let solid = model.make_box(10.0, 10.0, 10.0).unwrap();
        let edges = remus_topology::explorer::solid_edges(model.topology(), solid).unwrap();
        let result = model.fillet(solid, &edges[..1], 1.0).unwrap();
        assert_eq!(
            result.engine,
            remus_operations::blend_ops::BlendEngine::RollingBall
        );
        let volume = model.volume(result.solid, 0.05).unwrap();
        assert!(volume < 1000.0 && volume > 990.0, "{volume}");
    }

    /// The seam (the one line edge) of a cylinder primitive.
    fn cylinder_seam(model: &Model, solid: SolidId) -> remus_topology::edge::EdgeId {
        remus_topology::explorer::solid_edges(model.topology(), solid)
            .unwrap()
            .into_iter()
            .find(|&e| {
                matches!(
                    model.topology().edge(e).unwrap().curve(),
                    remus_topology::edge::EdgeCurve::Line
                )
            })
            .unwrap()
    }

    #[test]
    fn fillet_skips_a_cylinder_seam_in_a_whole_body_selection() {
        let mut model = Model::new();
        let solid = model.make_cylinder(5.0, 10.0).unwrap();
        let edges = remus_topology::explorer::solid_edges(model.topology(), solid).unwrap();
        let result = model.fillet(solid, &edges, 1.0).unwrap();
        assert!(!result.succeeded.is_empty());
        assert!(result.succeeded.len() < edges.len(), "the seam is dropped");
        assert_eq!(
            result.skipped,
            vec![(
                cylinder_seam(&model, solid),
                remus_operations::blend_ops::BlendSkip::Seam
            )]
        );
        assert_eq!(result.succeeded.len() + result.skipped.len(), edges.len());
    }

    #[test]
    fn journaled_fillet_skips_a_cylinder_seam_in_a_whole_body_selection() {
        let mut model = Model::new();
        let solid = model.make_cylinder(5.0, 10.0).unwrap();
        let edges = remus_topology::explorer::solid_edges(model.topology(), solid).unwrap();
        let source_volume = model.volume(solid, 0.01).unwrap();
        let journaled = model.fillet_journaled(solid, &edges, 1.0).unwrap();
        assert!(!journaled.result.is_partial);
        assert!(journaled.result.succeeded.len() < edges.len());
        assert_eq!(
            journaled.result.skipped,
            vec![(
                cylinder_seam(&model, solid),
                remus_operations::blend_ops::BlendSkip::Seam
            )]
        );
        assert!(model.validate(journaled.result.solid).unwrap().is_valid());
        assert!(model.volume(journaled.result.solid, 0.01).unwrap() < source_volume);
        assert_eq!(
            model.volume(solid, 0.01).unwrap().to_bits(),
            source_volume.to_bits()
        );
        assert_eq!(model.journal().len(), 1);
    }

    #[test]
    fn journaled_fillet_keeps_foreign_edges_for_atomic_refusal() {
        let mut model = Model::new();
        let solid = model.make_box(10.0, 10.0, 10.0).unwrap();
        let other = model.make_box(5.0, 5.0, 5.0).unwrap();
        let own = remus_topology::explorer::solid_edges(model.topology(), solid).unwrap();
        let foreign = remus_topology::explorer::solid_edges(model.topology(), other).unwrap();
        let live = |topo: &remus_topology::Topology| {
            [
                topo.num_solids(),
                topo.num_shells(),
                topo.num_faces(),
                topo.num_wires(),
                topo.num_edges(),
                topo.num_vertices(),
            ]
        };
        let before_live = live(model.topology());
        assert!(
            model
                .fillet_journaled(solid, &[own[0], foreign[0]], 1.0)
                .is_err()
        );
        assert_eq!(live(model.topology()), before_live);
        assert!(model.journal().is_empty());
        assert!(model.validate(solid).unwrap().is_valid());
    }

    #[test]
    fn fillet_refuses_edges_of_another_solid() {
        let mut model = Model::new();
        let solid = model.make_box(10.0, 10.0, 10.0).unwrap();
        let other = model.make_box(5.0, 5.0, 5.0).unwrap();
        let own = remus_topology::explorer::solid_edges(model.topology(), solid).unwrap();
        let foreign = remus_topology::explorer::solid_edges(model.topology(), other).unwrap();
        let counts =
            remus_topology::explorer::solid_entity_counts(model.topology(), solid).unwrap();
        assert!(model.fillet(solid, &[own[0], foreign[0]], 1.0).is_err());
        assert_eq!(
            remus_topology::explorer::solid_entity_counts(model.topology(), solid).unwrap(),
            counts
        );
    }

    #[test]
    fn planar_face_accepts_valid_input_and_refuses_degeneracy_transactionally() {
        let mut model = Model::new();
        let points = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ];
        let face = model.make_planar_face(&points).unwrap();

        assert!(model.topology().face(face).is_ok());
        let live_before = (
            model.topology().num_vertices(),
            model.topology().num_edges(),
            model.topology().num_wires(),
            model.topology().num_faces(),
        );
        let collinear = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
        ];
        let error = model.make_planar_face(&collinear).unwrap_err();

        assert!(matches!(error, TopologyError::NotPlanar));
        assert_eq!(
            (
                model.topology().num_vertices(),
                model.topology().num_edges(),
                model.topology().num_wires(),
                model.topology().num_faces(),
            ),
            live_before
        );
        assert!(model.topology().face(face).is_ok());
    }

    #[test]
    fn transform_accepts_affine_input_and_refuses_collapse_transactionally() {
        let mut model = Model::new();
        let solid = model.make_box(2.0, 3.0, 4.0).unwrap();
        model
            .transform(solid, &Mat4::translation(5.0, -2.0, 7.0))
            .unwrap();
        let translated = model.bounding_box(solid).unwrap();

        assert!((translated.min.x() - 5.0).abs() < 1.0e-12);
        assert!((translated.min.y() + 2.0).abs() < 1.0e-12);
        assert!((translated.min.z() - 7.0).abs() < 1.0e-12);

        let error = model
            .transform(solid, &Mat4::scale(0.0, 1.0, 1.0))
            .unwrap_err();
        let after_refusal = model.bounding_box(solid).unwrap();

        assert!(matches!(error, OperationsError::InvalidInput { .. }));
        assert_eq!(after_refusal, translated);
        assert!(model.topology().solid(solid).is_ok());
    }

    #[test]
    fn solid_edges_accepts_live_and_refuses_stale_handles() {
        let mut model = Model::new();
        let solid = model.make_box(2.0, 3.0, 4.0).unwrap();

        assert_eq!(model.solid_edges(solid).unwrap().len(), 12);
        model.topology_mut().delete_solid(solid).unwrap();
        assert!(matches!(
            model.solid_edges(solid),
            Err(TopologyError::SolidNotFound(missing)) if missing == solid
        ));
    }

    #[test]
    fn modeling_refusal_stays_typed_and_transactional() {
        let mut model = Model::new();
        let before = model.topology().num_solids();
        let error = model.make_box(0.0, 2.0, 3.0).unwrap_err();

        assert!(matches!(error, OperationsError::InvalidInput { .. }));
        assert_eq!(model.topology().num_solids(), before);
    }

    #[test]
    fn import_refusal_stays_typed_and_transactional() {
        let mut model = Model::new();
        let existing = model.make_box(1.0, 1.0, 1.0).unwrap();
        let before = model.topology().num_solids();
        let error = model.read_step("not a STEP file").unwrap_err();

        assert!(matches!(error, IoError::ParseError { .. }));
        assert_eq!(model.topology().num_solids(), before);
        assert!(model.topology().solid(existing).is_ok());
    }

    #[test]
    fn journaled_boolean_resolves_a_persistent_output_reference() {
        let mut model = Model::new();
        let block = model.make_box(30.0, 20.0, 10.0).unwrap();
        let cutter = model.make_cylinder(5.0, 15.0).unwrap();
        let result = model
            .boolean_journaled(BooleanOp::Cut, block, cutter)
            .unwrap();

        assert_eq!(model.journal().len(), 1);
        let reference = PersistentRef::operation_output(result.op, crate::EntityKind::Face, 0);
        assert!(matches!(
            model.resolve(&reference),
            Resolution::Bound { .. }
        ));
    }

    #[test]
    fn journaled_blend_refusal_rolls_back_topology_and_journal() {
        let mut model = Model::new();
        let solid = model.make_box(2.0, 3.0, 4.0).unwrap();
        let edges = remus_topology::explorer::solid_edges(model.topology(), solid).unwrap();
        let before_slots = model.topology().allocated_slot_count();
        let error = model
            .fillet_journaled(solid, &edges[..1], 0.0)
            .err()
            .unwrap();

        assert!(matches!(error, OperationsError::InvalidInput { .. }));
        assert_eq!(model.topology().allocated_slot_count(), before_slots);
        assert!(model.journal().is_empty());
        assert!(model.topology().solid(solid).is_ok());
    }
    /// Kernel review WASM-6: a pipe whose profile edge runs along the path
    /// fails on the side-face normal after the section rings are built; the
    /// partial rings used to stay in the model.
    #[test]
    fn refused_pipe_leaves_the_model_unchanged() {
        let mut model = Model::new();
        let profile = model
            .make_planar_face(&[
                Point3::new(-1.0, -1.0, 0.0),
                Point3::new(1.0, -1.0, 0.0),
                Point3::new(1.0, 1.0, 0.0),
                Point3::new(-1.0, 1.0, 0.0),
            ])
            .unwrap();
        let counts = |model: &Model| {
            let t = model.topology();
            [
                t.num_vertices(),
                t.num_edges(),
                t.num_wires(),
                t.num_faces(),
                t.num_shells(),
                t.num_solids(),
            ]
        };
        let line = |end: Point3| {
            NurbsCurve::new(
                1,
                vec![0.0, 0.0, 1.0, 1.0],
                vec![Point3::new(0.0, 0.0, 0.0), end],
                vec![1.0, 1.0],
            )
            .unwrap()
        };
        let before = counts(&model);
        assert!(
            model
                .pipe(profile, &line(Point3::new(10.0, 0.0, 0.0)), None)
                .is_err()
        );
        assert_eq!(counts(&model), before);

        let along_normal = line(Point3::new(0.0, 0.0, 10.0));
        let piped = model.pipe(profile, &along_normal, None).unwrap();
        assert!((model.volume(piped, 0.1).unwrap() - 40.0).abs() < 1e-6);
        let swept = model.sweep(profile, &along_normal).unwrap();
        assert!((model.volume(swept, 0.1).unwrap() - 40.0).abs() < 1e-6);
    }
}
