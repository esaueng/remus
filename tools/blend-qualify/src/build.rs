//! Building recipe parts, resolving edge selections by geometry, and the
//! blend calls under test.
//!
//! Selectors read geometry, never handles: a face is classed by its carrier
//! (a plane's normal and offset, a cylinder's axis and radius) against the
//! recipe's parameters, and an edge by the classes of the faces it joins.

use std::collections::{BTreeMap, BTreeSet};

use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::OperationsError;
use remus_operations::blend_ops::{
    BlendResult, chamfer_v2, fillet_cascade, planar_chamfer_with_origins,
};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::compound_ops::fuse_solids;
use remus_operations::heal::unify_faces_checked;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::query::{effective_face_normal, filter_filletable_edges};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{face_edges, solid_edges, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::VertexId;

use crate::recipe::{Op, Part, Recipe, Region, SelectionKind, Tee};

/// Geometric matching tolerance for selectors (model units). Generated
/// dimensions are multiples of 1/8, so features never sit this close.
pub const SELECT_TOL: f64 = 1e-6;

/// Normal angle (radians) below which the faces at an edge sample count as
/// tangent there.
pub const TANGENT_ANGLE: f64 = 1e-4;

/// Why a build stopped.
#[derive(Debug)]
pub enum BuildFailure {
    /// A selector found nothing to act on.
    Selection(String),
    /// A kernel operation refused.
    Kernel(OperationsError),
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

/// Build the recipe's part from primitives and booleans.
///
/// # Errors
///
/// The kernel's error.
pub fn construct(topo: &mut Topology, part: &Part) -> Result<SolidId, OperationsError> {
    match part {
        Part::BlockBoss { block, boss } => {
            let body = make_box(topo, block.size[0], block.size[1], block.size[2])?;
            transform_solid(
                topo,
                body,
                &Mat4::translation(block.min[0], block.min[1], 0.0),
            )?;
            let post = make_cylinder(topo, boss.radius, boss.height)?;
            transform_solid(
                topo,
                post,
                &Mat4::translation(boss.center[0], boss.center[1], 0.0),
            )?;
            let fused = fuse_solids(topo, &[body, post])?;
            unify_faces_checked(topo, fused)?;
            Ok(fused)
        }
        Part::PipeTee(tee) => construct_tee(topo, tee),
    }
}

/// A cylinder along `x` from `x0` to `x0 + length`, axis through `(·, 0, 0)`.
fn run_cylinder(
    topo: &mut Topology,
    radius: f64,
    x0: f64,
    length: f64,
) -> Result<SolidId, OperationsError> {
    let solid = make_cylinder(topo, radius, length)?;
    transform_solid(topo, solid, &Mat4::rotation_y(std::f64::consts::FRAC_PI_2))?;
    transform_solid(topo, solid, &Mat4::translation(x0, 0.0, 0.0))?;
    Ok(solid)
}

fn construct_tee(topo: &mut Topology, tee: &Tee) -> Result<SolidId, OperationsError> {
    let run = run_cylinder(
        topo,
        tee.run_radius,
        -tee.half_length,
        2.0 * tee.half_length,
    )?;
    let branch = make_cylinder(topo, tee.branch_radius, tee.branch_height)?;
    let mut solid = fuse_solids(topo, &[run, branch])?;
    if let (Some(run_bore), Some(branch_bore)) = (tee.run_bore(), tee.branch_bore()) {
        let overrun = tee.run_radius;
        let bore = run_cylinder(
            topo,
            run_bore,
            -tee.half_length - overrun,
            2.0f64.mul_add(tee.half_length, 2.0 * overrun),
        )?;
        solid = boolean(topo, BooleanOp::Cut, solid, bore)?;
        // The branch bore stands on the run's axis, inside the run's bore.
        let bore = make_cylinder(topo, branch_bore, tee.branch_height + overrun)?;
        solid = boolean(topo, BooleanOp::Cut, solid, bore)?;
    }
    // No face unification here, matching the pipe-tee regression tests: on an
    // equal-diameter tee `unify_faces_checked` leaves a body that validates but
    // tessellates open, which would hide every such case behind
    // `construction_unverified`. That is reported as a finding, not worked
    // around further.
    let [x, y, z] = tee.origin;
    if x != 0.0 || y != 0.0 || z != 0.0 {
        transform_solid(topo, solid, &Mat4::translation(x, y, z))?;
    }
    Ok(solid)
}

/// What a face of a built part is, read from its carrier.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum FaceClass {
    /// A side plane of the block (`x` or `y` normal).
    BlockSide,
    /// The block's top plane (also the boss top when level with it).
    BlockTop,
    /// The bottom plane `z = 0`.
    Bottom,
    /// The boss wall.
    BossWall,
    /// The boss top plane above or below the block's.
    BossTop,
    /// The run's outer wall.
    RunOuter,
    /// The branch's outer wall.
    BranchOuter,
    /// The run's bore.
    RunBore,
    /// The branch's bore.
    BranchBore,
    /// A pipe's end plane.
    Cap,
    /// Anything else.
    Other,
}

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() <= SELECT_TOL
}

/// Class one face of the recipe's part.
///
/// # Errors
///
/// Topology lookups.
pub fn face_class(
    topo: &Topology,
    face: FaceId,
    part: &Part,
) -> Result<FaceClass, OperationsError> {
    let surface = topo.face(face)?.surface();
    Ok(match (part, surface) {
        (Part::BlockBoss { block, boss }, FaceSurface::Plane { normal, d }) => {
            let Ok(unit) = normal.normalize() else {
                return Ok(FaceClass::Other);
            };
            let offset = d / normal.length();
            if unit.z().abs() >= 1.0 - 1e-9 {
                let z = offset * unit.z().signum();
                if near(z, 0.0) {
                    FaceClass::Bottom
                } else if near(z, block.size[2]) {
                    FaceClass::BlockTop
                } else if near(z, boss.height) {
                    FaceClass::BossTop
                } else {
                    FaceClass::Other
                }
            } else if unit.x().abs() >= 1.0 - 1e-9 || unit.y().abs() >= 1.0 - 1e-9 {
                FaceClass::BlockSide
            } else {
                FaceClass::Other
            }
        }
        (Part::BlockBoss { boss, .. }, FaceSurface::Cylinder(cylinder)) => {
            let o = cylinder.origin().0;
            if near(cylinder.radius(), boss.radius)
                && cylinder.axis().z().abs() >= 1.0 - 1e-9
                && near(o[0], boss.center[0])
                && near(o[1], boss.center[1])
            {
                FaceClass::BossWall
            } else {
                FaceClass::Other
            }
        }
        (Part::PipeTee(_), FaceSurface::Plane { .. }) => FaceClass::Cap,
        (Part::PipeTee(tee), FaceSurface::Cylinder(cylinder)) => {
            let o = cylinder.origin().0;
            let axis = cylinder.axis();
            let [ox, oy, oz] = tee.origin;
            let radius = cylinder.radius();
            if axis.x().abs() >= 1.0 - 1e-9 && near(o[1], oy) && near(o[2], oz) {
                if near(radius, tee.run_radius) {
                    FaceClass::RunOuter
                } else if tee.run_bore().is_some_and(|b| near(radius, b)) {
                    FaceClass::RunBore
                } else {
                    FaceClass::Other
                }
            } else if axis.z().abs() >= 1.0 - 1e-9 && near(o[0], ox) && near(o[1], oy) {
                if near(radius, tee.branch_radius) {
                    FaceClass::BranchOuter
                } else if tee.branch_bore().is_some_and(|b| near(radius, b)) {
                    FaceClass::BranchBore
                } else {
                    FaceClass::Other
                }
            } else {
                FaceClass::Other
            }
        }
        _ => FaceClass::Other,
    })
}

/// The faces on each side of every edge of a solid (a closed face's own
/// seam lists its face once).
///
/// # Errors
///
/// Topology lookups.
pub fn edge_faces(
    topo: &Topology,
    solid: SolidId,
) -> Result<BTreeMap<EdgeId, Vec<FaceId>>, OperationsError> {
    let mut map: BTreeMap<EdgeId, Vec<FaceId>> = BTreeMap::new();
    for face in solid_faces(topo, solid)? {
        for edge in face_edges(topo, face)? {
            let faces = map.entry(edge).or_default();
            if !faces.contains(&face) {
                faces.push(face);
            }
        }
    }
    Ok(map)
}

/// Points along an edge at the given fractions of its parameter range.
///
/// # Errors
///
/// Topology lookups.
pub fn edge_points(
    topo: &Topology,
    edge: EdgeId,
    fractions: &[f64],
) -> Result<Vec<[f64; 3]>, OperationsError> {
    let data = topo.edge(edge)?;
    let start = topo.vertex(data.start())?.point();
    let end = topo.vertex(data.end())?.point();
    let (t0, t1) = data.domain_with_endpoints(start, end);
    if !(t0.is_finite() && t1.is_finite()) {
        return Ok(Vec::new());
    }
    Ok(fractions
        .iter()
        .map(|&fraction| {
            let t = (t1 - t0).mul_add(fraction, t0);
            data.curve().evaluate_with_endpoints(t, start, end).0
        })
        .filter(|p| p.iter().all(|x| x.is_finite()))
        .collect())
}

/// `n` + 1 evenly spaced fractions of `[0, 1]`.
#[must_use]
pub fn fractions(n: usize) -> Vec<f64> {
    #[allow(clippy::cast_precision_loss)]
    (0..=n).map(|i| i as f64 / n as f64).collect()
}

/// The effective outward normals of the two faces at a point of their edge.
#[must_use]
pub fn normals_at(
    topo: &Topology,
    faces: (FaceId, FaceId),
    p: [f64; 3],
) -> Option<([f64; 3], [f64; 3])> {
    let at = Point3::new(p[0], p[1], p[2]);
    let a = effective_face_normal(topo, faces.0, at)?.normalize().ok()?;
    let b = effective_face_normal(topo, faces.1, at)?.normalize().ok()?;
    Some(([a.x(), a.y(), a.z()], [b.x(), b.y(), b.z()]))
}

/// Angle between two unit vectors.
#[must_use]
pub fn angle(a: [f64; 3], b: [f64; 3]) -> f64 {
    let cross = [
        a[1].mul_add(b[2], -a[2] * b[1]),
        a[2].mul_add(b[0], -a[0] * b[2]),
        a[0].mul_add(b[1], -a[1] * b[0]),
    ];
    let sin = cross[0].hypot(cross[1]).hypot(cross[2]);
    let cos = a[0].mul_add(b[0], a[1].mul_add(b[1], a[2] * b[2]));
    sin.atan2(cos)
}

/// A sharp edge: two distinct faces that are not tangent at its quarter,
/// half and three-quarter points.
fn is_sharp(topo: &Topology, edge: EdgeId, faces: &[FaceId]) -> Result<bool, OperationsError> {
    let [a, b] = faces else {
        return Ok(false);
    };
    for p in edge_points(topo, edge, &[0.25, 0.5, 0.75])? {
        if let Some((na, nb)) = normals_at(topo, (*a, *b), p)
            && angle(na, nb) > TANGENT_ANGLE
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// A total geometric order on edges: midpoint, then start point, rounded to
/// the selector tolerance, then curve type. Identical constructions order
/// their edges identically, whatever their handles.
fn sort_key(topo: &Topology, edge: EdgeId) -> Result<(Vec<i64>, u8), OperationsError> {
    let data = topo.edge(edge)?;
    let mut key = Vec::new();
    #[allow(clippy::cast_possible_truncation)]
    let round = |x: f64| (x / SELECT_TOL).round() as i64;
    for p in edge_points(topo, edge, &[0.5])? {
        key.extend(p.map(round));
    }
    key.extend(topo.vertex(data.start())?.point().0.map(round));
    key.extend(topo.vertex(data.end())?.point().0.map(round));
    let curve = match data.curve() {
        EdgeCurve::Line => 0,
        EdgeCurve::Circle(_) => 1,
        EdgeCurve::Ellipse(_) => 2,
        _ => 3,
    };
    Ok((key, curve))
}

/// The unit tangent of an edge leaving `vertex` (pointing into the edge).
fn tangent_from(
    topo: &Topology,
    edge: EdgeId,
    vertex: VertexId,
) -> Result<Option<[f64; 3]>, OperationsError> {
    let data = topo.edge(edge)?;
    let at_start = data.start() == vertex;
    let (from, toward) = if at_start {
        (0.0, 1e-6)
    } else {
        (1.0, 1.0 - 1e-6)
    };
    let points = edge_points(topo, edge, &[from, toward])?;
    let [a, b] = points.as_slice() else {
        return Ok(None);
    };
    let d = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    let length = d[0].hypot(d[1]).hypot(d[2]);
    Ok((length > 0.0).then(|| d.map(|x| x / length)))
}

/// One resolved selection.
#[derive(Debug, Clone)]
pub struct Selected {
    /// The edges, in the order the candidates were sorted.
    pub edges: Vec<EdgeId>,
    /// The faces on each side of each edge.
    pub faces: Vec<(FaceId, FaceId)>,
}

/// The edges the blend route actually rounds for `selected`.
///
/// The walking fillet blends whole G1 ridgelines, not just the named edges:
/// `remus_blend::g1_chain::g1_chains` expands each seed along tangent-
/// continuous edges that carry the same smooth ridgeline (see
/// `crates/blend/src/fillet_builder.rs`). The oracle's locality zone must
/// cover that expansion or it calls the designed propagation a non-local
/// change. The chamfer route chamfers exactly the selected edges.
///
/// # Errors
///
/// Topology lookups, or a chain expansion the blend crate refuses.
pub fn blended_edges(
    topo: &Topology,
    solid: SolidId,
    selected: &Selected,
    op: Op,
) -> Result<Selected, OperationsError> {
    if op != Op::Fillet {
        return Ok(selected.clone());
    }
    let chains = remus_blend::g1_chain::g1_chains(
        topo,
        solid,
        &selected.edges,
        remus_math::tolerance::Tolerance::new(),
    )
    .map_err(|error| OperationsError::InvalidInput {
        reason: format!("g1 chain expansion: {error}"),
    })?;
    let faces_of = edge_faces(topo, solid)?;
    let mut zone = selected.clone();
    for edge in chains.into_iter().flatten() {
        if zone.edges.contains(&edge) {
            continue;
        }
        let Some(&[a, b]) = faces_of.get(&edge).map(Vec::as_slice) else {
            continue;
        };
        zone.edges.push(edge);
        zone.faces.push((a, b));
    }
    Ok(zone)
}

/// Edges a chamfer of `selected` must leave alone although they continue
/// its G1 ridgeline.
///
/// The chamfer route chamfers exactly the selection (and
/// `chamfer_v2` refuses a selection that ends inside a tangent chain), so a
/// built result has to keep these. A fillet rounds the whole ridgeline by
/// design ([`blended_edges`]), so it has none.
///
/// # Errors
///
/// Topology lookups, or a chain expansion the blend crate refuses.
pub fn unselected_continuations(
    topo: &Topology,
    solid: SolidId,
    selected: &Selected,
    op: Op,
) -> Result<Vec<EdgeId>, OperationsError> {
    if op != Op::Chamfer {
        return Ok(Vec::new());
    }
    let chains = remus_blend::g1_chain::g1_chains(
        topo,
        solid,
        &selected.edges,
        remus_math::tolerance::Tolerance::new(),
    )
    .map_err(|error| OperationsError::InvalidInput {
        reason: format!("g1 chain expansion: {error}"),
    })?;
    let mut out: Vec<EdgeId> = Vec::new();
    for edge in chains.into_iter().flatten() {
        if !selected.edges.contains(&edge) && !out.contains(&edge) {
            out.push(edge);
        }
    }
    Ok(out)
}

/// Resolve the recipe's selection on the built part.
///
/// # Errors
///
/// [`BuildFailure::Selection`] when it selects nothing, or a topology
/// lookup's error.
#[allow(clippy::too_many_lines)]
pub fn select(topo: &Topology, solid: SolidId, recipe: &Recipe) -> Result<Selected, BuildFailure> {
    let adjacency = edge_faces(topo, solid)?;
    let mut classes: BTreeMap<FaceId, FaceClass> = BTreeMap::new();
    for face in solid_faces(topo, solid)? {
        classes.insert(face, face_class(topo, face, &recipe.part)?);
    }
    let class = |face: &FaceId| classes.get(face).copied().unwrap_or(FaceClass::Other);
    // Sharp edges between two distinct faces, with their face classes.
    let mut sharp: Vec<(EdgeId, (FaceId, FaceId), [FaceClass; 2])> = Vec::new();
    for edge in solid_edges(topo, solid)? {
        let faces = adjacency.get(&edge).cloned().unwrap_or_default();
        if faces.len() == 2 && is_sharp(topo, edge, &faces)? {
            let mut pair = [class(&faces[0]), class(&faces[1])];
            pair.sort();
            sharp.push((edge, (faces[0], faces[1]), pair));
        }
    }
    let mut keyed = Vec::with_capacity(sharp.len());
    for item in sharp {
        keyed.push((sort_key(topo, item.0)?, item));
    }
    keyed.sort_by(|a, b| a.0.cmp(&b.0));
    let sharp: Vec<_> = keyed.into_iter().map(|(_, item)| item).collect();

    let selection = recipe.selection;
    let in_region = |pair: [FaceClass; 2]| match selection.region {
        Region::Any => true,
        Region::Boss => pair.contains(&FaceClass::BossWall),
        Region::BlockTop => pair.contains(&FaceClass::BlockTop),
        Region::Outer => {
            pair.contains(&FaceClass::RunOuter) || pair.contains(&FaceClass::BranchOuter)
        }
        Region::Bore => pair.contains(&FaceClass::RunBore) || pair.contains(&FaceClass::BranchBore),
    };
    let is_seam = |pair: [FaceClass; 2]| match (&recipe.part, selection.region) {
        (Part::BlockBoss { block, boss }, _) => {
            pair.contains(&FaceClass::BossWall)
                && (pair.contains(&FaceClass::BlockSide)
                    // The foot ring, where a taller boss stands on the top.
                    || (pair.contains(&FaceClass::BlockTop) && boss.height > block.size[2]))
        }
        (Part::PipeTee(_), Region::Bore) => pair == [FaceClass::RunBore, FaceClass::BranchBore],
        (Part::PipeTee(_), _) => pair == [FaceClass::RunOuter, FaceClass::BranchOuter],
    };
    let feature_face = match (&recipe.part, selection.region) {
        (Part::BlockBoss { .. }, Region::BlockTop) => FaceClass::BlockTop,
        (Part::BlockBoss { .. }, _) => FaceClass::BossWall,
        (Part::PipeTee(_), Region::Bore) => FaceClass::BranchBore,
        (Part::PipeTee(_), _) => FaceClass::BranchOuter,
    };
    let pick = |count: usize| selection.pick as usize % count.max(1);

    let chosen: Vec<usize> = match selection.kind {
        SelectionKind::OneEdge => {
            let candidates: Vec<usize> = (0..sharp.len())
                .filter(|&i| in_region(sharp[i].2))
                .collect();
            candidates
                .get(pick(candidates.len()))
                .copied()
                .into_iter()
                .collect()
        }
        SelectionKind::AllSeams => (0..sharp.len()).filter(|&i| is_seam(sharp[i].2)).collect(),
        SelectionKind::Feature => (0..sharp.len())
            .filter(|&i| sharp[i].2.contains(&feature_face))
            .collect(),
        SelectionKind::TangentChain => {
            let candidates: Vec<usize> = (0..sharp.len())
                .filter(|&i| in_region(sharp[i].2))
                .collect();
            // Each candidate's G1 continuations at its two ends.
            let mut by_vertex: BTreeMap<VertexId, Vec<usize>> = BTreeMap::new();
            for &i in &candidates {
                let data = topo.edge(sharp[i].0)?;
                by_vertex.entry(data.start()).or_default().push(i);
                by_vertex.entry(data.end()).or_default().push(i);
            }
            let continuation =
                |i: usize, vertex: VertexId| -> Result<Option<usize>, OperationsError> {
                    let Some(own) = tangent_from(topo, sharp[i].0, vertex)? else {
                        return Ok(None);
                    };
                    let mut found = None;
                    for &j in by_vertex.get(&vertex).map_or(&[][..], Vec::as_slice) {
                        if j == i {
                            continue;
                        }
                        if let Some(other) = tangent_from(topo, sharp[j].0, vertex)?
                        // Leaving the vertex in opposite directions.
                        && angle(own, other.map(|x| -x)) <= 1e-3
                        {
                            if found.is_some() {
                                return Ok(None);
                            }
                            found = Some(j);
                        }
                    }
                    Ok(found)
                };
            let mut starts = Vec::new();
            for &i in &candidates {
                let data = topo.edge(sharp[i].0)?;
                if continuation(i, data.start())?.is_some()
                    || continuation(i, data.end())?.is_some()
                {
                    starts.push(i);
                }
            }
            let Some(&start) = starts.get(pick(starts.len())) else {
                return Err(BuildFailure::Selection(format!(
                    "{} has no edge with a tangent continuation",
                    selection.region.name()
                )));
            };
            let mut chain = BTreeSet::from([start]);
            let mut frontier = vec![start];
            while let Some(i) = frontier.pop() {
                let data = topo.edge(sharp[i].0)?;
                for vertex in [data.start(), data.end()] {
                    if let Some(j) = continuation(i, vertex)?
                        && chain.insert(j)
                    {
                        frontier.push(j);
                    }
                }
            }
            chain.into_iter().collect()
        }
    };
    if chosen.is_empty() {
        return Err(BuildFailure::Selection(format!(
            "{} selects no sharp edge",
            selection.label()
        )));
    }
    Ok(Selected {
        edges: chosen.iter().map(|&i| sharp[i].0).collect(),
        faces: chosen.iter().map(|&i| sharp[i].1).collect(),
    })
}

/// What the blend call returned.
pub struct Blended {
    /// The result solid.
    pub solid: SolidId,
    /// Selected edges the engine reported failed although it returned a
    /// solid (a partial result passed off as complete).
    pub failed: usize,
    /// The engine that built it.
    pub engine: String,
}

fn closed(topo: &Topology, solid: SolidId) -> bool {
    topo.solid(solid)
        .and_then(|data| topo.shell(data.outer_shell()))
        .is_ok_and(|shell| remus_topology::validation::validate_shell_closed(shell, topo).is_ok())
}

/// Apply the blend exactly as the WASM bindings do.
///
/// `fillet`: drop tangent and degenerate edges (`filter_filletable_edges`),
/// refuse an empty remainder, then `fillet_cascade` (walking engine, then
/// the rolling-ball rebuild), which is transactional.
///
/// `chamfer`: the planar bevel, accepted only with a closed shell, else
/// the arena restored and `chamfer_v2` with equal setbacks, accepted only
/// with a closed shell.
///
/// # Errors
///
/// The kernel's refusal; the input is left as the route leaves it.
pub fn apply_blend(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    op: Op,
    value: f64,
) -> Result<Blended, OperationsError> {
    match op {
        Op::Fillet => {
            let edges = filter_filletable_edges(topo, solid, edges)?;
            if edges.is_empty() {
                return Err(OperationsError::InvalidInput {
                    reason: "no filletable edges in the selection (tangent and degenerate edges are skipped)".into(),
                });
            }
            let result: BlendResult = fillet_cascade(topo, solid, &edges, value)?;
            Ok(Blended {
                solid: result.solid,
                failed: result.failed.len(),
                engine: format!("{:?}", result.engine),
            })
        }
        Op::Chamfer => {
            let snapshot = topo.clone();
            if let Ok((result, _)) = planar_chamfer_with_origins(topo, solid, edges, value)
                && closed(topo, result)
            {
                return Ok(Blended {
                    solid: result,
                    failed: 0,
                    engine: "PlanarBevel".into(),
                });
            }
            topo.restore_preserving_handle_slots(&snapshot);
            match chamfer_v2(topo, solid, edges, value, value) {
                Ok(result) if closed(topo, result.solid) => Ok(Blended {
                    solid: result.solid,
                    failed: result.failed.len(),
                    engine: format!("{:?}", result.engine),
                }),
                Ok(_) => {
                    topo.restore_preserving_handle_slots(&snapshot);
                    Err(OperationsError::InvalidInput {
                        reason: "chamfer produced an open shell".into(),
                    })
                }
                Err(error) => {
                    topo.restore_preserving_handle_slots(&snapshot);
                    Err(error)
                }
            }
        }
    }
}
