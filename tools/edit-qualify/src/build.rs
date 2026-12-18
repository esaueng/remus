//! Building recipe parts: the construction both sides share, geometric
//! entity selectors, and the steps applied after the fuse.
//!
//! Selectors read geometry, never handles: an edge or face is chosen by its
//! carrier and position relative to the part's current parameters, so the
//! same rule picks the same feature on the edited body and on its twin.

use std::collections::BTreeMap;
use std::time::Instant;

use remus_math::mat::Mat4;
use remus_math::vec::Vec3;
use remus_operations::OperationsError;
use remus_operations::blend_ops::{chamfer_v2, fillet_cascade, planar_chamfer_with_origins};
use remus_operations::compound_ops::fuse_solids;
use remus_operations::heal::unify_faces_checked;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::push_pull::{move_faces, resize_cylindrical_face};
use remus_operations::query::filter_filletable_edges;
use remus_operations::resize_blend::resize_blend;
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{face_edges, solid_edges, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use crate::recipe::{BlockFace, Edit, Params, Step, Target};

/// Geometric matching tolerance for selectors (model units). Generated
/// dimensions are multiples of 1/8, so features never sit this close.
pub const SELECT_TOL: f64 = 1e-6;

/// Why a build stopped.
#[derive(Debug)]
pub enum BuildFailure {
    /// The parameters admit no valid single solid.
    Impossible(&'static str),
    /// A selector found nothing to act on (or more than it can act on).
    Selection(String),
    /// A kernel operation refused.
    Kernel(OperationsError),
    /// The finished part did not go through STEP (written or read back).
    Import(String),
}

impl From<OperationsError> for BuildFailure {
    fn from(error: OperationsError) -> Self {
        Self::Kernel(error)
    }
}

impl From<remus_topology::TopologyError> for BuildFailure {
    fn from(error: remus_topology::TopologyError) -> Self {
        Self::Kernel(error.into())
    }
}

/// Write `body` to STEP and read it back into a fresh arena that replaces
/// `topo`, as an import from another system arrives: no construction
/// history, no journal, new handles.
///
/// # Errors
///
/// [`BuildFailure::Import`] when the writer or the reader refuses, or the
/// file holds other than one solid.
pub fn step_round_trip(topo: &mut Topology, body: &mut Body) -> Result<(), BuildFailure> {
    let text = remus_io::step::writer::write_step(topo, &[body.solid])
        .map_err(|error| BuildFailure::Import(format!("write_step: {error}")))?;
    let mut fresh = Topology::new();
    let solids = remus_io::step::reader::read_step(&text, &mut fresh)
        .map_err(|error| BuildFailure::Import(format!("read_step: {error}")))?;
    let [solid] = solids[..] else {
        return Err(BuildFailure::Import(format!(
            "read_step: {} solids, expected 1",
            solids.len()
        )));
    };
    *topo = fresh;
    body.solid = solid;
    Ok(())
}

/// Block and boss, fused and unified: the construction both sides start
/// from. Uses primitives and a boolean only.
///
/// # Errors
///
/// [`BuildFailure::Impossible`] when the parameters admit no solid, or the
/// kernel's error.
pub fn construct(topo: &mut Topology, params: &Params) -> Result<SolidId, BuildFailure> {
    if let Some(reason) = params.impossible() {
        return Err(BuildFailure::Impossible(reason));
    }
    let block = make_box(
        topo,
        params.x1 - params.x0,
        params.y1 - params.y0,
        params.top,
    )?;
    transform_solid(topo, block, &Mat4::translation(params.x0, params.y0, 0.0))?;
    let boss = make_cylinder(topo, params.r, params.h)?;
    transform_solid(topo, boss, &Mat4::translation(params.cx, params.cy, 0.0))?;
    let fused = fuse_solids(topo, &[block, boss])?;
    unify_faces_checked(topo, fused)?;
    Ok(fused)
}

fn point(
    topo: &Topology,
    vertex: remus_topology::vertex::VertexId,
) -> Result<[f64; 3], BuildFailure> {
    Ok(topo.vertex(vertex)?.point().0)
}

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() <= SELECT_TOL
}

fn edge_faces(
    topo: &Topology,
    solid: SolidId,
) -> Result<BTreeMap<EdgeId, Vec<FaceId>>, BuildFailure> {
    let mut map: BTreeMap<EdgeId, Vec<FaceId>> = BTreeMap::new();
    for face in solid_faces(topo, solid)? {
        for edge in face_edges(topo, face)? {
            map.entry(edge).or_default().push(face);
        }
    }
    Ok(map)
}

/// The edges a blend target names on a body with parameters `params`.
///
/// # Errors
///
/// Topology lookups.
pub fn select_edges(
    topo: &Topology,
    solid: SolidId,
    params: &Params,
    target: Target,
) -> Result<Vec<EdgeId>, BuildFailure> {
    let adjacency = edge_faces(topo, solid)?;
    let mut edges = Vec::new();
    for edge in solid_edges(topo, solid)? {
        let data = topo.edge(edge)?;
        let a = point(topo, data.start())?;
        let b = point(topo, data.end())?;
        // A closed curve's own seam (one face on both sides) is not a feature edge.
        let faces = adjacency.get(&edge).map_or(0, |faces| {
            let mut distinct = faces.clone();
            distinct.dedup();
            distinct.len()
        });
        if faces < 2 {
            continue;
        }
        let radial = |p: [f64; 3]| (p[0] - params.cx).hypot(p[1] - params.cy);
        let picked = match (target, data.curve()) {
            (Target::BossSeams, EdgeCurve::Line) => {
                near(a[0], b[0])
                    && near(a[1], b[1])
                    && !near(a[2], b[2])
                    && near(radial(a), params.r)
                    && near(radial(b), params.r)
            }
            (Target::BossTopRim | Target::BossFootRing, EdgeCurve::Circle(circle)) => {
                let height = if target == Target::BossTopRim {
                    params.h
                } else {
                    params.top
                };
                let c = circle.center().0;
                let axis = circle.normal();
                near(circle.radius(), params.r)
                    && near(c[0], params.cx)
                    && near(c[1], params.cy)
                    && near(c[2], height)
                    && axis.z().abs() >= 1.0 - 1e-9
                    && (target == Target::BossTopRim || params.h > params.top)
            }
            (_, EdgeCurve::Line) if !target.top_sides().is_empty() => {
                near(a[2], params.top)
                    && near(b[2], params.top)
                    && target.top_sides().iter().any(|&side| match side {
                        BlockFace::XMin => near(a[0], params.x0) && near(b[0], params.x0),
                        BlockFace::XMax => near(a[0], params.x1) && near(b[0], params.x1),
                        BlockFace::YMin => near(a[1], params.y0) && near(b[1], params.y0),
                        BlockFace::YMax => near(a[1], params.y1) && near(b[1], params.y1),
                        BlockFace::ZMax => false,
                    })
            }
            _ => false,
        };
        if picked {
            edges.push(edge);
        }
    }
    Ok(edges)
}

/// The planar faces carrying a block face: outward normal and offset.
///
/// # Errors
///
/// Topology lookups.
pub fn select_block_faces(
    topo: &Topology,
    solid: SolidId,
    params: &Params,
    face: BlockFace,
) -> Result<Vec<FaceId>, BuildFailure> {
    let n = face.normal();
    let want = Vec3::new(n[0], n[1], n[2]);
    let offset = params.face_offset(face);
    let mut faces = Vec::new();
    for id in solid_faces(topo, solid)? {
        let data = topo.face(id)?;
        if let FaceSurface::Plane { normal, d } = data.surface() {
            let Ok(unit) = normal.normalize() else {
                continue;
            };
            let sign = if data.is_reversed() { -1.0 } else { 1.0 };
            if (unit * sign).dot(want) >= 1.0 - 1e-9 && near(sign * d / normal.length(), offset) {
                faces.push(id);
            }
        }
    }
    Ok(faces)
}

/// The boss wall: cylinder faces of the boss radius about the boss axis.
///
/// # Errors
///
/// Topology lookups.
pub fn select_boss_wall(
    topo: &Topology,
    solid: SolidId,
    params: &Params,
) -> Result<Vec<FaceId>, BuildFailure> {
    let mut faces = Vec::new();
    for id in solid_faces(topo, solid)? {
        if let FaceSurface::Cylinder(cylinder) = topo.face(id)?.surface() {
            let o = cylinder.origin().0;
            if near(cylinder.radius(), params.r)
                && cylinder.axis().z().abs() >= 1.0 - 1e-9
                && near(o[0], params.cx)
                && near(o[1], params.cy)
            {
                faces.push(id);
            }
        }
    }
    Ok(faces)
}

/// The analytic blend faces a fillet on `target` of `radius` produced.
///
/// # Errors
///
/// Topology lookups.
pub fn select_blend_faces(
    topo: &Topology,
    solid: SolidId,
    params: &Params,
    target: Target,
    radius: f64,
) -> Result<Vec<FaceId>, BuildFailure> {
    let mut faces = Vec::new();
    for id in solid_faces(topo, solid)? {
        let picked = match (target, topo.face(id)?.surface()) {
            (Target::BossSeams, FaceSurface::Cylinder(cylinder)) => {
                let o = cylinder.origin().0;
                near(cylinder.radius(), radius)
                    && cylinder.axis().z().abs() >= 1.0 - 1e-9
                    && (o[0] - params.cx).hypot(o[1] - params.cy) > SELECT_TOL
            }
            (Target::BossTopRim | Target::BossFootRing, FaceSurface::Torus(torus)) => {
                let c = torus.center().0;
                let height = if target == Target::BossTopRim {
                    params.h - radius
                } else {
                    params.top + radius
                };
                near(torus.minor_radius(), radius)
                    && torus.z_axis().z().abs() >= 1.0 - 1e-9
                    && near(c[0], params.cx)
                    && near(c[1], params.cy)
                    && near(c[2], height)
            }
            (_, FaceSurface::Cylinder(cylinder)) if !target.top_sides().is_empty() => {
                let o = cylinder.origin().0;
                let axis = cylinder.axis();
                // A point on the axis at the blend's height: the axis of a
                // top-edge round runs `radius` below the top and inside a side.
                near(cylinder.radius(), radius)
                    && axis.z().abs() <= 1e-9
                    && near(o[2], params.top - radius)
                    && target.top_sides().iter().any(|&side| match side {
                        BlockFace::XMin => axis.x().abs() <= 1e-9 && near(o[0], params.x0 + radius),
                        BlockFace::XMax => axis.x().abs() <= 1e-9 && near(o[0], params.x1 - radius),
                        BlockFace::YMin => axis.y().abs() <= 1e-9 && near(o[1], params.y0 + radius),
                        BlockFace::YMax => axis.y().abs() <= 1e-9 && near(o[1], params.y1 - radius),
                        BlockFace::ZMax => false,
                    })
            }
            _ => false,
        };
        if picked {
            faces.push(id);
        }
    }
    Ok(faces)
}

/// Fillet or chamfer the target's edges, through the routes the editor uses
/// (filletable-edge filter and cascade; planar bevel, then the walking
/// chamfer), restoring the arena after a rejected attempt.
///
/// # Errors
///
/// [`BuildFailure::Selection`] when the target selects no edge, or the
/// kernel's refusal.
pub fn apply_blend(
    topo: &mut Topology,
    solid: SolidId,
    params: &Params,
    target: Target,
    value: f64,
    fillet: bool,
) -> Result<SolidId, BuildFailure> {
    let edges = select_edges(topo, solid, params, target)?;
    if edges.is_empty() {
        return Err(BuildFailure::Selection(format!(
            "{} selects no edge",
            target.name()
        )));
    }
    if fillet {
        let edges = filter_filletable_edges(topo, solid, &edges)?;
        if edges.is_empty() {
            return Err(BuildFailure::Selection(format!(
                "{} selects no filletable edge",
                target.name()
            )));
        }
        return Ok(fillet_cascade(topo, solid, &edges, value)?.solid);
    }
    let closed = |topo: &Topology, s: SolidId| {
        topo.solid(s)
            .and_then(|data| topo.shell(data.outer_shell()))
            .is_ok_and(|shell| {
                remus_topology::validation::validate_shell_closed(shell, topo).is_ok()
            })
    };
    let snapshot = topo.clone();
    if let Ok((result, _)) = planar_chamfer_with_origins(topo, solid, &edges, value)
        && closed(topo, result)
    {
        return Ok(result);
    }
    topo.restore_preserving_handle_slots(&snapshot);
    match chamfer_v2(topo, solid, &edges, value, value) {
        Ok(result) if closed(topo, result.solid) => Ok(result.solid),
        Ok(_) => {
            topo.restore_preserving_handle_slots(&snapshot);
            Err(BuildFailure::Kernel(OperationsError::InvalidInput {
                reason: "chamfer produced an open shell".into(),
            }))
        }
        Err(error) => {
            topo.restore_preserving_handle_slots(&snapshot);
            Err(error.into())
        }
    }
}

/// A body part-way through a recipe's steps.
#[derive(Debug, Clone, Copy)]
pub struct Body {
    /// The current solid.
    pub solid: SolidId,
    /// The part's parameters as the steps so far have left them.
    pub params: Params,
}

/// One step's outcome on the edited side.
pub struct StepRun {
    /// Wall time of the kernel call(s), milliseconds.
    pub elapsed_ms: f64,
    /// Kernel calls made (a multi-band blend resize makes one per band).
    pub calls: usize,
}

/// Apply one step to the edited body: blends through [`apply_blend`],
/// direct edits through the public direct-edit operations.
///
/// # Errors
///
/// The step's failure; the arena is left as the kernel left it.
#[allow(clippy::too_many_lines)]
pub fn apply_step(
    topo: &mut Topology,
    body: &mut Body,
    step: &Step,
    blend_radii: &BTreeMap<usize, (Target, f64)>,
) -> Result<StepRun, BuildFailure> {
    let started = Instant::now();
    let mut calls = 1;
    match *step {
        Step::Blend {
            target,
            value,
            fillet,
            ..
        } => {
            body.solid = apply_blend(topo, body.solid, &body.params, target, value, fillet)?;
        }
        Step::Offset { face, distance, .. } | Step::Edit(Edit::MoveFace { face, distance }) => {
            let faces = select_block_faces(topo, body.solid, &body.params, face)?;
            if faces.is_empty() {
                return Err(BuildFailure::Selection(format!(
                    "block face {} not found",
                    face.name()
                )));
            }
            body.solid = move_faces(topo, body.solid, &faces, distance)?;
            body.params.offset(face, distance);
        }
        Step::Edit(Edit::BossRadius { value }) => {
            let walls = select_boss_wall(topo, body.solid, &body.params)?;
            let [wall] = walls.as_slice() else {
                return Err(BuildFailure::Selection(format!(
                    "boss wall has {} faces; expected one",
                    walls.len()
                )));
            };
            body.solid = resize_cylindrical_face(topo, body.solid, *wall, value)?;
            body.params.r = value;
        }
        Step::Edit(Edit::BlendRadius { feature, value }) => {
            let Some(&(target, radius)) = blend_radii.get(&feature) else {
                return Err(BuildFailure::Selection(format!(
                    "feature {feature} is not an applied fillet"
                )));
            };
            calls = 0;
            // One resize per band: the editor resizes the band it is given.
            // Bands of the same feature are resized in turn until none is left
            // at the old radius.
            let mut remaining = select_blend_faces(topo, body.solid, &body.params, target, radius)?;
            if remaining.is_empty() {
                return Err(BuildFailure::Selection(format!(
                    "no analytic blend face of {} at r{radius}",
                    target.name()
                )));
            }
            while let Some(&seed) = remaining.first() {
                if calls >= 8 {
                    return Err(BuildFailure::Selection(
                        "blend resize made no progress across 8 bands".into(),
                    ));
                }
                let before = remaining.len();
                body.solid = resize_blend(topo, body.solid, seed, radius, value)?.solid;
                calls += 1;
                remaining = select_blend_faces(topo, body.solid, &body.params, target, radius)?;
                if remaining.len() >= before {
                    break;
                }
            }
        }
    }
    Ok(StepRun {
        elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
        calls,
    })
}

/// Build a twin from scratch: the construction at `params`, then the blends
/// in order. Never calls a direct-edit operation.
///
/// # Errors
///
/// The first failure.
pub fn build_twin(
    topo: &mut Topology,
    params: &Params,
    blends: &[(Target, f64, bool)],
) -> Result<SolidId, BuildFailure> {
    let mut solid = construct(topo, params)?;
    for &(target, value, fillet) in blends {
        solid = apply_blend(topo, solid, params, target, value, fillet)?;
    }
    Ok(solid)
}
