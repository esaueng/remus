//! Feature edits: delete, parameter changes, move, copy and pattern.
//!
//! Every edit reads the feature again from the live solid before it changes
//! anything, refuses a reading that no longer matches the caller's
//! expectation, and runs on a private clone of the arena whose accepted
//! result alone is copied back, so a refusal leaves the arena as it was.
//!
//! Deletes go through [`crate::delete_faces::delete_faces`], blend radius
//! and chamfer distance changes through
//! [`crate::resize_blend::resize_blend_with_quality`], an axial stage's
//! radius through [`crate::push_pull::resize_cylindrical_face`], and depths,
//! heights, widths and lengths through [`crate::push_pull::move_faces`].
//! Moves, copies and patterns apply the feature's exact volume (its stages,
//! or its profile swept over its extent, carried a little past every face
//! that opens onto air or onto the host so the boolean meets no coplanar
//! contact) with the exact boolean: cut for a removed feature, fuse for an
//! added one. A move first deletes the feature; a copy or pattern keeps it.
//! Each instance is checked before and after: the feature's probe point at
//! the target lies in material (removed feature) or air (added feature)
//! beforehand, and afterwards the solid validates strictly, meshes closed
//! and manifold, its volume changes by exactly the feature's closed-form
//! volume, and the probe reads on the feature's side at the original and at
//! every instance.

use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::face::FaceId;
use remus_topology::journal::{EntityKey, EntityKind};
use remus_topology::solid::SolidId;
use remus_topology::transaction::run_transacted;

use super::{
    AxialFeature, Editability, Feature, FeatureEditError, FeatureKind, FeatureQuality,
    FeatureReading, MaterialSense, Parameter, PrismaticFeature, Profile, StageForm, feature_at,
    position,
};
use crate::OperationsError;
use crate::boolean::{BooleanOp, boolean};
use crate::classify::PointClassification;
use crate::delete_faces::{DeleteRoute, delete_faces};
use crate::evolution::EvolutionMap;
use crate::resize_blend::ResizeBlendQuality;

/// What the caller expects the feature to be before the edit.
#[derive(Debug, Clone, PartialEq)]
pub struct FeatureExpectation {
    /// The feature's kind.
    pub kind: FeatureKind,
    /// Parameter values the reading must match (an empty list checks the
    /// kind alone).
    pub parameters: Vec<(Parameter, f64)>,
}

impl FeatureExpectation {
    /// Expect exactly what `reading` reads: its kind and every parameter.
    #[must_use]
    pub fn of(reading: &FeatureReading) -> Self {
        Self {
            kind: reading.kind,
            parameters: reading
                .parameters
                .iter()
                .map(|parameter| (parameter.name, parameter.value))
                .collect(),
        }
    }
}

/// The edit to make.
#[derive(Debug, Clone, PartialEq)]
pub enum FeatureEdit {
    /// Delete the feature's faces and close the gap.
    Delete,
    /// Set one parameter.
    SetParameter {
        /// The parameter.
        parameter: Parameter,
        /// Its new value.
        value: f64,
    },
    /// Move the feature by a translation square to its axis or extrusion
    /// direction (axial and prismatic features).
    Move {
        /// The translation.
        translation: Vec3,
    },
    /// Copy the feature to one more place, keeping the original.
    Copy {
        /// The translation from the original.
        translation: Vec3,
    },
    /// Copy the feature to several places, keeping the original.
    Pattern {
        /// The translation of each instance from the original.
        translations: Vec<Vec3>,
    },
}

impl FeatureEdit {
    const fn name(&self) -> &'static str {
        match self {
            Self::Delete => "delete",
            Self::SetParameter { .. } => "set parameter",
            Self::Move { .. } => "move",
            Self::Copy { .. } => "copy",
            Self::Pattern { .. } => "pattern",
        }
    }
}

/// One feature edit.
#[derive(Debug, Clone, PartialEq)]
pub struct FeatureEditSpec {
    /// A face of the feature.
    pub face: FaceId,
    /// What the feature must still read as.
    pub expect: FeatureExpectation,
    /// The edit.
    pub edit: FeatureEdit,
}

/// The operation that made an edit.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FeatureEditRoute {
    /// A face-set delete, by the route it took.
    DeleteFaces(DeleteRoute),
    /// A blend radius or chamfer distance resize.
    ResizeBlend,
    /// A coaxial cylinder resize.
    ResizeCylindricalFace,
    /// A planar face move.
    MoveFaces,
    /// Exact booleans with the feature's volume (move, copy, pattern).
    Boolean,
}

/// What [`edit_feature`] made.
#[derive(Debug)]
pub struct FeatureEditResult {
    /// The edited solid; the input solid stays in the arena.
    pub solid: SolidId,
    /// The route that made it.
    pub route: FeatureEditRoute,
    /// How exactly the edit read what it replaced.
    pub quality: FeatureQuality,
    /// Face history from the input solid, where the route records one.
    pub evolution: Option<EvolutionMap>,
    /// Edge and vertex history from the input solid, where the route
    /// records one (a delete): each source edge or vertex and the result
    /// entity it became, or `None` when the edit consumed it. Sorted by
    /// source.
    pub boundary_history: Option<Vec<(EntityKey, Option<EntityKey>)>>,
    /// The feature as read before the edit.
    pub reading: FeatureReading,
}

/// Relative volume tolerance against the feature's closed-form volume.
const FEATURE_VOLUME_TOLERANCE: f64 = 1e-4;
/// Relative measurement floor against the whole part's volume.
const PART_VOLUME_FLOOR: f64 = 1e-11;

/// Deflection the volume and mesh checks read at.
const DEFLECTION: f64 = 0.01;

/// Edit the feature `spec.face` belongs to.
///
/// # Errors
///
/// [`FeatureEditError`] for a foreign face, a stale expectation, an unknown,
/// non-editable or invalid parameter, a feature that cannot be deleted or
/// moved, a colliding copy and a result that fails its checks; the routes'
/// own refusals propagate. Every refusal leaves the arena unchanged: the
/// edit runs on a private clone and only its accepted result is copied back.
pub fn edit_feature(
    topo: &mut Topology,
    solid: SolidId,
    spec: &FeatureEditSpec,
) -> Result<FeatureEditResult, OperationsError> {
    let _span = crate::performance::span("edit_feature");
    let reading = feature_at(topo, solid, spec.face)?;
    check_expectation(&reading, &spec.expect)?;
    // The edit runs on a private clone (handles kept), so a refusal leaves
    // the caller's arena as it was, high-water marks included; only the
    // accepted result is copied back.
    let mut work = topo.clone();
    let edit = spec.edit.name();
    let built = match &spec.edit {
        FeatureEdit::Delete => delete(&mut work, solid, reading),
        FeatureEdit::SetParameter { parameter, value } => {
            set_parameter(&mut work, solid, reading, *parameter, *value)
        }
        FeatureEdit::Move { translation } => move_feature(&mut work, solid, reading, *translation),
        FeatureEdit::Copy { translation } => copy_feature(
            &mut work,
            solid,
            reading,
            std::slice::from_ref(translation),
            edit,
        ),
        FeatureEdit::Pattern { translations } => {
            copy_feature(&mut work, solid, reading, translations, edit)
        }
    }?;
    run_transacted(topo, |topo| {
        let copied = crate::copy::copy_solid_between_with_entity_map(&work, topo, built.solid)?;
        let evolution = built
            .evolution
            .map(|evolution| carried(evolution, |index| copied.face_map.get(&index).copied()))
            .transpose()?;
        let boundary_history = built
            .boundary_history
            .map(|history| carried_boundary(history, &copied))
            .transpose()?;
        Ok(FeatureEditResult {
            solid: copied.solid,
            evolution,
            boundary_history,
            ..built
        })
    })
}

/// `evolution` with its result faces carried to their copies.
fn carried(
    evolution: EvolutionMap,
    lookup: impl Fn(usize) -> Option<FaceId>,
) -> Result<EvolutionMap, OperationsError> {
    let image = |index: usize| -> Result<usize, OperationsError> {
        lookup(index).map(FaceId::index).ok_or_else(|| {
            FeatureEditError::CheckFailed {
                edit: "copy back",
                reason: format!("result face {index} was not copied out"),
            }
            .into()
        })
    };
    let mut mapped = EvolutionMap {
        origin: evolution.origin,
        deleted: evolution.deleted,
        ..EvolutionMap::new()
    };
    for (source, outputs) in evolution.modified {
        for output in outputs {
            mapped.add_modified(source, image(output)?);
        }
    }
    for (source, outputs) in evolution.generated {
        for output in outputs {
            mapped.add_generated(source, image(output)?);
        }
    }
    for (output, candidates) in evolution.unresolved {
        mapped.add_unresolved(image(output)?, candidates);
    }
    Ok(mapped)
}

/// `history` with its result edges and vertices carried to their copies.
fn carried_boundary(
    history: Vec<(EntityKey, Option<EntityKey>)>,
    copied: &crate::copy::CopiedSolidEntities,
) -> Result<Vec<(EntityKey, Option<EntityKey>)>, OperationsError> {
    let image = |key: EntityKey| -> Result<EntityKey, OperationsError> {
        let index = match key.kind {
            EntityKind::Edge => copied.edge_map.get(&key.index).map(|e| e.index()),
            EntityKind::Vertex => copied.vertex_map.get(&key.index).map(|v| v.index()),
            EntityKind::Face => copied.face_map.get(&key.index).map(|f| f.index()),
        };
        index
            .map(|index| EntityKey {
                kind: key.kind,
                index,
            })
            .ok_or_else(|| {
                FeatureEditError::CheckFailed {
                    edit: "copy back",
                    reason: format!(
                        "result {} {} was not copied out",
                        key.kind.as_str(),
                        key.index
                    ),
                }
                .into()
            })
    };
    history
        .into_iter()
        .map(|(source, target)| Ok((source, target.map(image).transpose()?)))
        .collect()
}

fn check_expectation(
    reading: &FeatureReading,
    expect: &FeatureExpectation,
) -> Result<(), FeatureEditError> {
    if reading.kind != expect.kind {
        return Err(FeatureEditError::Stale {
            expected: expect.kind.as_str().to_owned(),
            found: reading.kind.as_str().to_owned(),
        });
    }
    let slack = match &reading.quality {
        FeatureQuality::Exact => 0.0,
        FeatureQuality::Approximate { max_deviation, .. } => *max_deviation,
    };
    for &(name, value) in &expect.parameters {
        let Some(current) = reading.parameter(name) else {
            return Err(FeatureEditError::Stale {
                expected: format!("{name} = {value}"),
                found: format!("no {name}"),
            });
        };
        if !value.is_finite() || (current.value - value).abs() > 1e-7 * value.abs().max(1.0) + slack
        {
            return Err(FeatureEditError::Stale {
                expected: format!("{name} = {value}"),
                found: format!("{name} = {}", current.value),
            });
        }
    }
    Ok(())
}

fn delete(
    topo: &mut Topology,
    solid: SolidId,
    reading: FeatureReading,
) -> Result<FeatureEditResult, OperationsError> {
    if let Editability::NotEditable(reason) = &reading.deletable {
        return Err(FeatureEditError::NotDeletable {
            kind: reading.kind.as_str(),
            reason: reason.clone(),
        }
        .into());
    }
    let result = delete_faces(topo, solid, &reading.faces)?;
    let quality = reading.quality.clone();
    Ok(FeatureEditResult {
        solid: result.solid,
        route: FeatureEditRoute::DeleteFaces(result.route),
        quality,
        evolution: Some(result.evolution),
        boundary_history: Some(result.boundary_history),
        reading,
    })
}

#[allow(clippy::too_many_lines)]
fn set_parameter(
    topo: &mut Topology,
    solid: SolidId,
    reading: FeatureReading,
    name: Parameter,
    value: f64,
) -> Result<FeatureEditResult, OperationsError> {
    let kind = reading.kind.as_str();
    let Some(parameter) = reading.parameter(name) else {
        return Err(FeatureEditError::UnknownParameter {
            kind,
            parameter: name,
        }
        .into());
    };
    if let Editability::NotEditable(reason) = &parameter.editable {
        return Err(FeatureEditError::NotEditable {
            kind,
            parameter: name,
            reason: reason.clone(),
        }
        .into());
    }
    if !value.is_finite() || value <= 0.0 {
        return Err(invalid("value", format!("{name} must be positive, got {value}")).into());
    }
    let current = parameter.value;
    let delta = value - current;
    if delta.abs() <= 1e-12 * current.abs().max(1.0) {
        return Err(invalid("value", format!("{name} is already {current}")).into());
    }
    let moved = |topo: &mut Topology, face: FaceId, distance: f64, reading: FeatureReading| {
        let result = crate::push_pull::move_faces(topo, solid, &[face], distance)?;
        Ok(FeatureEditResult {
            solid: result,
            route: FeatureEditRoute::MoveFaces,
            quality: FeatureQuality::Exact,
            evolution: None,
            boundary_history: None,
            reading,
        })
    };
    match &reading.feature {
        Feature::Blend(_) => {
            let resized = crate::resize_blend::resize_blend_with_quality(
                topo,
                solid,
                reading.seed,
                current,
                value,
            )?;
            let quality = match resized.quality {
                ResizeBlendQuality::Exact => FeatureQuality::Exact,
                ResizeBlendQuality::Approximate {
                    max_deviation,
                    tier,
                    sources,
                    ..
                } => FeatureQuality::Approximate {
                    max_deviation,
                    tier,
                    sources,
                },
            };
            Ok(FeatureEditResult {
                solid: resized.result.solid,
                route: FeatureEditRoute::ResizeBlend,
                quality,
                evolution: Some(resized.result.evolution),
                boundary_history: None,
                reading,
            })
        }
        Feature::Axial(axial) => {
            let sign = sense_sign(axial.sense);
            match name {
                Parameter::Radius | Parameter::StageRadius(_) => {
                    let index = match name {
                        Parameter::StageRadius(i) => i,
                        _ => 0,
                    };
                    check_stage_radius(axial, index, value)?;
                    let Some(&face) = axial.stages.get(index).and_then(|s| s.faces.first()) else {
                        return Err(unknown(kind, name).into());
                    };
                    let result =
                        crate::push_pull::resize_cylindrical_face(topo, solid, face, value)?;
                    Ok(FeatureEditResult {
                        solid: result,
                        route: FeatureEditRoute::ResizeCylindricalFace,
                        quality: FeatureQuality::Exact,
                        evolution: None,
                        boundary_history: None,
                        reading,
                    })
                }
                Parameter::Depth | Parameter::Height => {
                    let Some(face) = axial.end_face else {
                        return Err(unknown(kind, name).into());
                    };
                    if let Some(last) = axial.stages.last()
                        && value <= last.depths[0]
                    {
                        return Err(invalid(
                            "value",
                            format!(
                                "{name} {value} does not pass the last stage's start {}",
                                last.depths[0]
                            ),
                        )
                        .into());
                    }
                    moved(topo, face, sign * delta, reading)
                }
                Parameter::StageDepth(i) => {
                    let Some(&face) = axial.steps.get(i) else {
                        return Err(unknown(kind, name).into());
                    };
                    let (Some(stage), Some(next)) = (axial.stages.get(i), axial.stages.get(i + 1))
                    else {
                        return Err(unknown(kind, name).into());
                    };
                    if value <= stage.depths[0] || value >= next.depths[1] {
                        return Err(invalid(
                            "value",
                            format!(
                                "stage {i} must end between {} and {}, got {value}",
                                stage.depths[0], next.depths[1]
                            ),
                        )
                        .into());
                    }
                    moved(topo, face, sign * delta, reading)
                }
                Parameter::Distance | Parameter::Width | Parameter::Length => {
                    Err(unknown(kind, name).into())
                }
            }
        }
        Feature::Prismatic(prismatic) => match name {
            Parameter::Depth | Parameter::Height => {
                let face = prismatic.base;
                moved(topo, face, sense_sign(prismatic.sense) * delta, reading)
            }
            Parameter::Width | Parameter::Length => {
                let Profile::Rectangle {
                    length_direction,
                    width_direction,
                    ..
                } = prismatic.profile
                else {
                    return Err(unknown(kind, name).into());
                };
                let along = if name == Parameter::Width {
                    width_direction
                } else {
                    length_direction
                };
                let (face, normal) = far_wall(topo, prismatic, along)?
                    .ok_or_else(|| OperationsError::from(unknown(kind, name)))?;
                moved(topo, face, delta * normal.dot(along), reading)
            }
            Parameter::Radius
            | Parameter::Distance
            | Parameter::StageRadius(_)
            | Parameter::StageDepth(_) => Err(unknown(kind, name).into()),
        },
        Feature::Faces(_) => Err(unknown(kind, name).into()),
    }
}

/// A removed feature's faces move against their outward normals to grow it;
/// an added feature's along them.
const fn sense_sign(sense: MaterialSense) -> f64 {
    match sense {
        MaterialSense::Remove => -1.0,
        MaterialSense::Add => 1.0,
    }
}

fn check_stage_radius(
    axial: &AxialFeature,
    index: usize,
    value: f64,
) -> Result<(), FeatureEditError> {
    if axial.sense == MaterialSense::Add {
        return Ok(());
    }
    // A removed feature's stages narrow from the opening.
    if index > 0
        && let Some(before) = axial.stages.get(index - 1)
        && value >= before.form.exit_radius()
    {
        return Err(invalid(
            "value",
            format!(
                "stage {index} must stay narrower than stage {} ({})",
                index - 1,
                before.form.exit_radius()
            ),
        ));
    }
    if let Some(after) = axial.stages.get(index + 1)
        && value <= after.form.entry_radius()
    {
        return Err(invalid(
            "value",
            format!(
                "stage {index} must stay wider than stage {} ({})",
                index + 1,
                after.form.entry_radius()
            ),
        ));
    }
    Ok(())
}

/// The wall of a rectangular prismatic feature farthest along `along`, with
/// its outward normal.
fn far_wall(
    topo: &Topology,
    prismatic: &PrismaticFeature,
    along: Vec3,
) -> Result<Option<(FaceId, Vec3)>, OperationsError> {
    let mut best: Option<(FaceId, Vec3, f64)> = None;
    for &wall in &prismatic.walls {
        let data = topo.face(wall)?;
        let Some(normal) = data.effective_plane_normal() else {
            continue;
        };
        if normal.dot(along).abs() < 1.0 - super::ANGLE {
            continue;
        }
        let Some(&vertex) = remus_topology::explorer::face_vertices(topo, wall)?.first() else {
            continue;
        };
        let level = position(topo.vertex(vertex)?.point()).dot(along);
        if best.is_none_or(|(_, _, known)| level > known) {
            best = Some((wall, normal, level));
        }
    }
    Ok(best.map(|(face, normal, _)| (face, normal)))
}

fn invalid(what: &'static str, reason: String) -> FeatureEditError {
    FeatureEditError::InvalidValue { what, reason }
}

const fn unknown(kind: &'static str, parameter: Parameter) -> FeatureEditError {
    FeatureEditError::UnknownParameter { kind, parameter }
}

/// The feature's exact volume and the point inside it, for move, copy and
/// pattern; refuses features that have none.
fn movable<'r>(
    reading: &'r FeatureReading,
    edit: &'static str,
) -> Result<(Movable<'r>, f64, Point3), FeatureEditError> {
    let unsupported = |reason: &str| FeatureEditError::UnsupportedEdit {
        kind: reading.kind.as_str(),
        edit,
        reason: reason.to_owned(),
    };
    let shape = match &reading.feature {
        Feature::Axial(axial) => Movable::Axial(axial),
        Feature::Prismatic(prismatic) => Movable::Prismatic(prismatic),
        Feature::Blend(_) => {
            return Err(unsupported(
                "a blend belongs to the edges it rounds and cannot be moved apart from them",
            ));
        }
        Feature::Faces(_) => return Err(unsupported("the faces read as no named feature")),
    };
    let (Some(volume), Some(probe)) = (reading.volume, reading.probe) else {
        return Err(unsupported("the feature has no closed-form volume"));
    };
    Ok((shape, volume, probe))
}

#[derive(Clone, Copy)]
enum Movable<'r> {
    Axial(&'r AxialFeature),
    Prismatic(&'r PrismaticFeature),
}

impl Movable<'_> {
    const fn sense(self) -> MaterialSense {
        match self {
            Self::Axial(axial) => axial.sense,
            Self::Prismatic(prismatic) => prismatic.sense,
        }
    }

    const fn direction(self) -> Vec3 {
        match self {
            Self::Axial(axial) => axial.direction,
            Self::Prismatic(prismatic) => prismatic.direction,
        }
    }

    /// Boundary probes (opening and, for through features, exit) that must
    /// read on the expected side of the host solid before and after placing
    /// the feature at `translation`.
    fn boundary_probes(
        self,
        probe: Point3,
        translation: Vec3,
    ) -> Vec<(Point3, PointClassification)> {
        match self {
            Self::Axial(axial) => {
                let widest = axial
                    .stages
                    .iter()
                    .map(|stage| stage.form.entry_radius().max(stage.form.exit_radius()))
                    .fold(0.0, f64::max);
                let reach = (0.1 * widest).max(1e3 * tolerance());
                let open_side = match axial.sense {
                    MaterialSense::Remove => PointClassification::Outside,
                    MaterialSense::Add => PointClassification::Inside,
                };
                let mut out = vec![(
                    axial.origin + translation - axial.direction * (0.5 * reach),
                    open_side,
                )];
                if axial.through && axial.sense == MaterialSense::Remove {
                    let depth = axial.stages.last().map_or(0.0, |s| s.depths[1]);
                    out.push((
                        axial.origin + translation + axial.direction * (depth + 0.5 * reach),
                        PointClassification::Outside,
                    ));
                }
                out
            }
            Self::Prismatic(prismatic) => {
                let corners = &prismatic.outline;
                let n = corners.len();
                let shortest = (0..n)
                    .map(|i| (corners[(i + 1) % n] - corners[i]).length())
                    .fold(f64::INFINITY, f64::min);
                let reach = (0.1 * shortest.min(prismatic.extent)).max(1e3 * tolerance());
                let (up, sign, expected) = match prismatic.sense {
                    MaterialSense::Remove => {
                        (-prismatic.direction, 1.0, PointClassification::Outside)
                    }
                    MaterialSense::Add => (prismatic.direction, -1.0, PointClassification::Inside),
                };
                vec![(
                    probe + translation + up * (sign * (0.5 * prismatic.extent + 0.5 * reach)),
                    expected,
                )]
            }
        }
    }

    /// The solids whose union is the feature's volume carried by
    /// `translation`, each reaching a little past every face that opens
    /// onto air or the host.
    fn tools(
        self,
        topo: &mut Topology,
        translation: Vec3,
    ) -> Result<Vec<SolidId>, OperationsError> {
        match self {
            Self::Axial(axial) => axial_tools(topo, axial, translation),
            Self::Prismatic(prismatic) => {
                prismatic_tool(topo, prismatic, translation).map(|t| vec![t])
            }
        }
    }
}

/// Check a translation: finite, not zero, and square to the feature's axis
/// or extrusion direction.
fn check_translation(
    reading: &FeatureReading,
    shape: Movable<'_>,
    translation: Vec3,
    edit: &'static str,
) -> Result<(), FeatureEditError> {
    let length = translation.length();
    if !length.is_finite() || length <= 1e-9 {
        return Err(invalid(
            "translation",
            format!("{edit} needs a finite, nonzero translation"),
        ));
    }
    if translation.dot(shape.direction()).abs() > 1e-9 * length.max(1.0) {
        return Err(FeatureEditError::UnsupportedEdit {
            kind: reading.kind.as_str(),
            edit,
            reason: "the translation runs along the feature's axis or extrusion direction; \
                     edit its depth or height instead"
                .to_owned(),
        });
    }
    Ok(())
}

fn move_feature(
    topo: &mut Topology,
    solid: SolidId,
    reading: FeatureReading,
    translation: Vec3,
) -> Result<FeatureEditResult, OperationsError> {
    let edit = "move";
    let (shape, feature_volume, probe) = movable(&reading, edit)?;
    check_translation(&reading, shape, translation, edit)?;
    if let Editability::NotEditable(reason) = &reading.deletable {
        return Err(FeatureEditError::NotDeletable {
            kind: reading.kind.as_str(),
            reason: reason.clone(),
        }
        .into());
    }
    let sign = match shape.sense() {
        MaterialSense::Remove => -1.0,
        MaterialSense::Add => 1.0,
    };
    let source_volume = crate::measure::solid_volume(topo, solid, DEFLECTION)?;
    // Delete, then check the gap closed to the feature's volume.
    let deleted = delete_faces(topo, solid, &reading.faces)?;
    let closed_volume = crate::measure::solid_volume(topo, deleted.solid, DEFLECTION)?;
    if !agrees(
        closed_volume,
        source_volume - sign * feature_volume,
        feature_volume,
        source_volume,
    ) {
        return Err(FeatureEditError::CheckFailed {
            edit,
            reason: format!(
                "deleting the feature changed the volume from {source_volume} to \
                 {closed_volume}, not by its {feature_volume}"
            ),
        }
        .into());
    }
    let target = probe + translation;
    let (expected_before, expected_after) = sides(shape.sense());
    let at_target = classify_one(topo, deleted.solid, target)?;
    if at_target != expected_before {
        return Err(FeatureEditError::Collision {
            kind: reading.kind.as_str(),
            instance: 0,
            reason: format!(
                "the target {target:?} reads {at_target:?} once the feature is deleted"
            ),
        }
        .into());
    }
    let boundary = shape.boundary_probes(probe, translation);
    check_boundary_probes(topo, deleted.solid, &boundary, reading.kind.as_str(), 0)?;
    let tools = shape.tools(topo, translation)?;
    let moved = apply(topo, deleted.solid, shape.sense(), &tools)?;
    check_result(topo, moved, edit)?;
    let moved_volume = crate::measure::solid_volume(topo, moved, DEFLECTION)?;
    if !agrees(moved_volume, source_volume, feature_volume, source_volume) {
        return Err(FeatureEditError::Collision {
            kind: reading.kind.as_str(),
            instance: 0,
            reason: format!(
                "the moved feature changed the volume from {source_volume} to {moved_volume}"
            ),
        }
        .into());
    }
    check_boundary_probes(topo, moved, &boundary, reading.kind.as_str(), 0)?;
    if classify_one(topo, moved, target)? != expected_after {
        return Err(FeatureEditError::CheckFailed {
            edit,
            reason: format!("the moved feature's point {target:?} is not on its side"),
        }
        .into());
    }
    // The old place is filled back, unless the moved feature covers it.
    let covered = tools
        .iter()
        .map(|&tool| classify_one(topo, tool, probe))
        .collect::<Result<Vec<_>, _>>()?
        .contains(&PointClassification::Inside);
    if !covered && classify_one(topo, moved, probe)? != expected_before {
        return Err(FeatureEditError::CheckFailed {
            edit,
            reason: format!("the feature's old point {probe:?} was not restored"),
        }
        .into());
    }
    Ok(FeatureEditResult {
        solid: moved,
        route: FeatureEditRoute::Boolean,
        quality: FeatureQuality::Exact,
        evolution: None,
        boundary_history: None,
        reading,
    })
}

fn copy_feature(
    topo: &mut Topology,
    solid: SolidId,
    reading: FeatureReading,
    translations: &[Vec3],
    edit: &'static str,
) -> Result<FeatureEditResult, OperationsError> {
    let (shape, feature_volume, probe) = movable(&reading, edit)?;
    if translations.is_empty() {
        return Err(invalid(
            "translations",
            format!("{edit} needs at least one instance"),
        )
        .into());
    }
    for &translation in translations {
        check_translation(&reading, shape, translation, edit)?;
    }
    let sign = match shape.sense() {
        MaterialSense::Remove => -1.0,
        MaterialSense::Add => 1.0,
    };
    let (before, after) = sides(shape.sense());
    let source_volume = crate::measure::solid_volume(topo, solid, DEFLECTION)?;
    let mut current = solid;
    for (index, &translation) in translations.iter().enumerate() {
        let instance = index + 1;
        let target = probe + translation;
        let found = classify_one(topo, current, target)?;
        if found != before {
            return Err(FeatureEditError::Collision {
                kind: reading.kind.as_str(),
                instance,
                reason: format!(
                    "the instance's point {target:?} reads {found:?} before it is applied"
                ),
            }
            .into());
        }
        let boundary = shape.boundary_probes(probe, translation);
        check_boundary_probes(topo, current, &boundary, reading.kind.as_str(), instance)?;
        let tools = shape.tools(topo, translation)?;
        current = apply(topo, current, shape.sense(), &tools)?;
        let volume = crate::measure::solid_volume(topo, current, DEFLECTION)?;
        let expected = source_volume + sign * feature_volume * instance as f64;
        if !agrees(volume, expected, feature_volume, source_volume) {
            return Err(FeatureEditError::Collision {
                kind: reading.kind.as_str(),
                instance,
                reason: format!(
                    "the instance changed the volume to {volume}, not the expected {expected}"
                ),
            }
            .into());
        }
        check_boundary_probes(topo, current, &boundary, reading.kind.as_str(), instance)?;
    }
    check_result(topo, current, edit)?;
    let mut points = vec![probe];
    points.extend(translations.iter().map(|&t| probe + t));
    let classes =
        crate::classify::classify_points(topo, current, &points, DEFLECTION, tolerance())?;
    if let Some(instance) = classes.iter().position(|&class| class != after) {
        return Err(FeatureEditError::CheckFailed {
            edit,
            reason: format!(
                "instance {instance}'s point {:?} is not on the feature's side",
                points[instance]
            ),
        }
        .into());
    }
    Ok(FeatureEditResult {
        solid: current,
        route: FeatureEditRoute::Boolean,
        quality: FeatureQuality::Exact,
        evolution: None,
        boundary_history: None,
        reading,
    })
}

/// Where the feature's probe reads before and after the feature is applied.
const fn sides(sense: MaterialSense) -> (PointClassification, PointClassification) {
    match sense {
        MaterialSense::Remove => (PointClassification::Inside, PointClassification::Outside),
        MaterialSense::Add => (PointClassification::Outside, PointClassification::Inside),
    }
}

fn tolerance() -> f64 {
    remus_math::tolerance::Tolerance::new().linear
}

fn classify_one(
    topo: &Topology,
    solid: SolidId,
    point: Point3,
) -> Result<PointClassification, OperationsError> {
    Ok(
        crate::classify::classify_points(topo, solid, &[point], DEFLECTION, tolerance())?
            .first()
            .copied()
            .unwrap_or(PointClassification::OnBoundary),
    )
}

fn check_boundary_probes(
    topo: &Topology,
    solid: SolidId,
    probes: &[(Point3, PointClassification)],
    kind: &'static str,
    instance: usize,
) -> Result<(), OperationsError> {
    if probes.is_empty() {
        return Ok(());
    }
    let points: Vec<Point3> = probes.iter().map(|&(p, _)| p).collect();
    let classes = crate::classify::classify_points(topo, solid, &points, DEFLECTION, tolerance())?;
    for (&(point, expected), &got) in probes.iter().zip(&classes) {
        if got != expected {
            return Err(FeatureEditError::Collision {
                kind,
                instance,
                reason: format!("the boundary probe {point:?} reads {got:?}, not {expected:?}"),
            }
            .into());
        }
    }
    Ok(())
}

fn agrees(value: f64, expected: f64, feature_volume: f64, part_volume: f64) -> bool {
    let tol = (FEATURE_VOLUME_TOLERANCE * feature_volume.abs())
        .max(PART_VOLUME_FLOOR * part_volume.abs().max(expected.abs()))
        .max(1e-9);
    (value - expected).abs() <= tol
}

/// Cut or fuse each tool in turn.
fn apply(
    topo: &mut Topology,
    solid: SolidId,
    sense: MaterialSense,
    tools: &[SolidId],
) -> Result<SolidId, OperationsError> {
    let op = match sense {
        MaterialSense::Remove => BooleanOp::Cut,
        MaterialSense::Add => BooleanOp::Fuse,
    };
    let mut current = solid;
    for &tool in tools {
        current = boolean(topo, op, current, tool)?;
    }
    Ok(current)
}

/// Strict validation and a closed manifold mesh.
fn check_result(
    topo: &Topology,
    solid: SolidId,
    edit: &'static str,
) -> Result<(), OperationsError> {
    let report = crate::validate::validate_solid(topo, solid)?;
    if !report.is_valid() {
        return Err(FeatureEditError::CheckFailed {
            edit,
            reason: format!("the result fails validation: {:?}", report.issues.first()),
        }
        .into());
    }
    let check = remus_check::validate::validate_solid(
        topo,
        solid,
        &remus_check::validate::ValidateOptions::default(),
    )?;
    if !check.is_valid() {
        return Err(FeatureEditError::CheckFailed {
            edit,
            reason: "the result fails the check crate's validation".to_owned(),
        }
        .into());
    }
    let deflection = crate::measure::volume_tessellation_deflection(topo, solid, DEFLECTION);
    let mesh = crate::tessellate::tessellate_solid_for_measurement(topo, solid, deflection)?;
    if !crate::tessellate::welded_mesh_quality(&mesh).is_watertight() {
        return Err(FeatureEditError::CheckFailed {
            edit,
            reason: "the result does not mesh closed and manifold".to_owned(),
        }
        .into());
    }
    Ok(())
}

/// A rigid map taking `+z` to `w` (unit) and the origin to `at`: exact for
/// coordinate axes.
fn frame(w: Vec3, at: Point3) -> Result<Mat4, OperationsError> {
    let axes = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    let mut least = axes[0];
    for axis in axes {
        if axis.dot(w).abs() < least.dot(w).abs() {
            least = axis;
        }
    }
    let u = least.cross(w).normalize()?;
    let v = w.cross(u);
    Ok(Mat4([
        [u.x(), v.x(), w.x(), at.x()],
        [u.y(), v.y(), w.y(), at.y()],
        [u.z(), v.z(), w.z(), at.z()],
        [0.0, 0.0, 0.0, 1.0],
    ]))
}

/// One tool per stage, each carried from a little before the opening to its
/// own exit (and a little past it for a through feature's last stage).
fn axial_tools(
    topo: &mut Topology,
    axial: &AxialFeature,
    translation: Vec3,
) -> Result<Vec<SolidId>, OperationsError> {
    let widest = axial
        .stages
        .iter()
        .map(|stage| stage.form.entry_radius().max(stage.form.exit_radius()))
        .fold(0.0, f64::max);
    let reach = (0.1 * widest).max(1e3 * tolerance());
    let last = axial.stages.len().saturating_sub(1);
    let mut tools = Vec::new();
    for (index, stage) in axial.stages.iter().enumerate() {
        let start = -reach;
        let end = stage.depths[1]
            + if index == last && axial.through {
                reach
            } else {
                0.0
            };
        let height = end - start;
        let tool = match stage.form {
            StageForm::Cylinder { radius } => {
                crate::primitives::make_cylinder(topo, radius, height)?
            }
            StageForm::Cone {
                entry_radius,
                exit_radius,
            } => {
                if index > 0 {
                    return Err(FeatureEditError::UnsupportedEdit {
                        kind: "axial",
                        edit: "move",
                        reason: "a cone below the first stage cannot be carried past the opening"
                            .to_owned(),
                    }
                    .into());
                }
                let span = stage.depths[1] - stage.depths[0];
                let slope = (exit_radius - entry_radius) / span;
                let top = entry_radius + slope * (end - stage.depths[0]);
                let bottom = entry_radius + slope * (start - stage.depths[0]);
                if top <= 0.0 || bottom <= 0.0 {
                    return Err(FeatureEditError::UnsupportedEdit {
                        kind: "axial",
                        edit: "move",
                        reason: "the cone stage closes before its tool's end".to_owned(),
                    }
                    .into());
                }
                crate::primitives::make_cone(topo, bottom, top, height)?
            }
        };
        let at = axial.origin + translation + axial.direction * start;
        crate::transform::transform_solid(topo, tool, &frame(axial.direction, at)?)?;
        tools.push(tool);
    }
    Ok(tools)
}

/// The profile swept over the extent: from the floor out past the opening
/// (pocket, slot; a slot's open ends carried past its end faces), or from a
/// little inside the host up to the cap (pad).
fn prismatic_tool(
    topo: &mut Topology,
    prismatic: &PrismaticFeature,
    translation: Vec3,
) -> Result<SolidId, OperationsError> {
    let corners = &prismatic.outline;
    let n = corners.len();
    let shortest = (0..n)
        .map(|i| (corners[(i + 1) % n] - corners[i]).length())
        .fold(f64::INFINITY, f64::min);
    let reach = (0.1 * shortest.min(prismatic.extent)).max(1e3 * tolerance());
    // Toward the opening (pocket, slot) or the cap (pad).
    let up = match prismatic.sense {
        MaterialSense::Remove => -prismatic.direction,
        MaterialSense::Add => prismatic.direction,
    };
    let centroid = corners
        .iter()
        .map(|&c| position(c))
        .fold(Vec3::new(0.0, 0.0, 0.0), |a, b| a + b)
        * (1.0 / n as f64);
    let mut points: Vec<Point3> = corners.iter().map(|&c| c + translation).collect();
    for &side in &prismatic.open_sides {
        let (a, b) = (corners[side], corners[(side + 1) % n]);
        let along = (b - a).normalize()?;
        let mut out = up.cross(along);
        let middle = position(a) + (b - a) * 0.5;
        if out.dot(middle - centroid) < 0.0 {
            out = -out;
        }
        points[side] = points[side] + out * reach;
        points[(side + 1) % n] = points[(side + 1) % n] + out * reach;
    }
    let (shift, height) = match prismatic.sense {
        MaterialSense::Remove => (0.0, prismatic.extent + reach),
        MaterialSense::Add => (-(prismatic.extent + reach), prismatic.extent + reach),
    };
    for point in &mut points {
        *point = *point + up * shift;
    }
    // Wind the profile about `up`.
    let mut newell = Vec3::new(0.0, 0.0, 0.0);
    for i in 0..n {
        newell += position(points[i]).cross(position(points[(i + 1) % n]));
    }
    if newell.dot(up) < 0.0 {
        points.reverse();
    }
    let face = remus_topology::builder::make_planar_face(topo, &points, tolerance())?;
    crate::extrude::extrude(topo, face, up, height)
}
