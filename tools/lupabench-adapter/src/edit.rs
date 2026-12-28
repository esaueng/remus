//! Change a finished body by its faces: a shell, or an edit that moves,
//! deletes or resizes some of them.
//!
//! The faces come from [`crate::select`], where adjoining faces on one
//! surface are one. Each change is Remus's own operation for it:
//!
//! - `shell` hollows the body.
//! - `move_faces` moves the whole feature when the faces are all of a
//!   feature that moves across its axis, and otherwise the planes, each
//!   along its normal, or the cylinder.
//! - `delete_faces` takes the faces away with the rounds beside them, as the
//!   format asks.
//! - `resize_hole`, `resize_fillet` and `resize_chamfer` go from one named
//!   hole, round or chamfer to the next.
//!
//! An edit of several features is made one after another. Remus makes a new
//! body each time, so the faces still to come are found again by their
//! surface and their place on it.

use std::collections::{BTreeMap, BTreeSet};

use remus_heal::analysis::surface::surfaces_equivalent;
use remus_math::context::OperationContext;
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::blend_cluster::resize_band_through_group;
use remus_operations::feature_model::{
    BlendFeature, Feature, FeatureEdit, FeatureEditSpec, FeatureExpectation, FeatureReading,
    Parameter, edit_feature, feature_at,
};
use remus_operations::multi_move::{move_faces_multi, move_faces_rigid};
use remus_operations::push_pull;
use remus_operations::resize_blend::resize_blend_with_quality;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use crate::copies::Blend;
use crate::protocol::P3;
use crate::replay::{Refusal, check, vec};
use crate::select::{
    SAME_SURFACE, SMOOTH_ANGLE, angle, carrier, face_centre, outward, whole_faces,
};

/// Moves shorter than this go nowhere, millimetres.
const STILL: f64 = 1e-9;
/// Moves longer than this are refused, millimetres.
const FARTHEST: f64 = 1e6;
/// Directions within this of square or parallel are so, as a sine.
const SQUARE: f64 = 1e-9;
/// Directions of planes and edges within this are the same, as a sine or a
/// difference of cosines.
const ALIKE: f64 = 1e-6;

/// Hollow `body`, leaving a wall of `thickness` inside all faces but `open`.
pub fn shell(
    topo: &mut Topology,
    body: SolidId,
    thickness: f64,
    open: &[Vec<FaceId>],
) -> Result<SolidId, Refusal> {
    let stage = "shell";
    // Remus puts the wall outside for a thickness below zero.
    size(thickness, stage)?;
    let open: Vec<FaceId> = open.iter().flatten().copied().collect();
    if open.len() == faces_of(topo, body, stage)?.len() {
        return Err(Refusal::adapter(stage, "every face is open"));
    }
    remus_operations::shell_op::shell(topo, body, thickness, &open)
        .map_err(|e| Refusal::kernel(stage, e))
}

/// A radius, a distance or a thickness has to be above zero.
fn size(value: f64, stage: &str) -> Result<(), Refusal> {
    if value.is_finite() && value > 0.0 {
        Ok(())
    } else {
        Err(Refusal::adapter(stage, "the size is not above zero"))
    }
}

fn faces_of(topo: &Topology, body: SolidId, stage: &str) -> Result<Vec<FaceId>, Refusal> {
    solid_faces(topo, body).map_err(|e| Refusal::adapter(stage, e))
}

/// Whether `face` only slides along its own surface when it goes `by`.
fn slides(topo: &Topology, face: FaceId, by: Vec3) -> bool {
    let Ok(face) = topo.face(face) else {
        return false;
    };
    match carrier(face.surface()) {
        Some(FaceSurface::Plane { normal, .. }) => {
            normal.dot(by).abs() <= SQUARE * by.length() * normal.length()
        }
        Some(FaceSurface::Cylinder(c)) => c.axis().cross(by).length() <= SQUARE * by.length(),
        _ => false,
    }
}

/// The feature that `face` is part of.
fn feature(
    topo: &Topology,
    body: SolidId,
    face: FaceId,
    stage: &str,
) -> Result<FeatureReading, Refusal> {
    feature_at(topo, body, face).map_err(|e| Refusal::kernel(stage, e))
}

/// Move the named faces with their surfaces by the vector `by`.
pub fn move_faces(
    topo: &mut Topology,
    context: &OperationContext,
    body: SolidId,
    named: &[Vec<FaceId>],
    by: P3,
) -> Result<SolidId, Refusal> {
    let stage = "move_faces";
    let by = vec(by);
    if by.length() <= STILL {
        return Err(Refusal::adapter(stage, "the faces move nowhere"));
    }
    if by.length() > FARTHEST {
        return Err(Refusal::adapter(
            stage,
            "the faces move by more than a kilometre",
        ));
    }
    let moving: BTreeSet<FaceId> = named
        .iter()
        .flatten()
        .copied()
        .filter(|&face| !slides(topo, face, by))
        .collect();
    if moving.is_empty() {
        return Ok(body);
    }
    if let Some(whole) = Features::read(topo, body, &moving, by)? {
        return whole.moved(topo, context, body, by);
    }
    let faces: Vec<FaceId> = moving.into_iter().collect();
    let mut distances = Vec::with_capacity(faces.len());
    for &face in &faces {
        if let Some(normal) = topo
            .face(face)
            .map_err(|e| Refusal::adapter(stage, e))?
            .effective_plane_normal()
        {
            distances.push(normal.dot(by) / normal.length());
        }
    }
    if distances.len() < faces.len() {
        let by = across(topo, &faces, by);
        let shift = Mat4::translation(by.x(), by.y(), by.z());
        return move_faces_rigid(topo, body, &faces, &shift).map_err(|e| Refusal::kernel(stage, e));
    }
    planes(topo, body, &faces, &distances, stage)
}

/// What of `by` moves cylinders that all run the same way, which is what is
/// square to them. All of it for other faces.
fn across(topo: &Topology, faces: &[FaceId], by: Vec3) -> Vec3 {
    let axis = |&face: &FaceId| match carrier(topo.face(face).ok()?.surface()) {
        Some(FaceSurface::Cylinder(cylinder)) => cylinder.axis().normalize().ok(),
        _ => None,
    };
    match faces.first().and_then(axis) {
        Some(first)
            if faces.iter().all(|face| {
                axis(face).is_some_and(|other| first.cross(other).length() <= SQUARE)
            }) =>
        {
            by - first * first.dot(by)
        }
        _ => by,
    }
}

/// Move planes along their normals, each by its own distance. A chamfer
/// beside one stays on its surface, as the format asks for every face that
/// is not named.
fn planes(
    topo: &mut Topology,
    body: SolidId,
    faces: &[FaceId],
    distances: &[f64],
    stage: &str,
) -> Result<SolidId, Refusal> {
    let refused = |e| Refusal::kernel(stage, e);
    if on_one_plane(topo, faces) {
        return plane(topo, body, faces, distances[0]).map_err(refused);
    }
    match move_faces_multi(topo, body, faces, distances) {
        // Only a move of one plane can answer this, so they go one by one.
        Err(OperationsError::AmbiguousRimChamfer(_)) => {}
        moved => return moved.map_err(refused),
    }
    let mut left: Vec<(Landmark, FaceId, f64)> = Vec::with_capacity(faces.len());
    for (&face, &by) in faces.iter().zip(distances) {
        left.push((Landmark::of(topo, &[face], stage)?, face, by));
    }
    let mut body = body;
    while let Some(&(_, first, by)) = left.first() {
        let (now, later): (Vec<_>, Vec<_>) = left
            .into_iter()
            .partition(|&(_, face, _)| on_one_plane(topo, &[first, face]));
        let faces: Vec<FaceId> = now.iter().map(|&(_, face, _)| face).collect();
        body = plane(topo, body, &faces, by).map_err(refused)?;
        left = later;
        for (mark, face, _) in &mut left {
            *face = mark.find(topo, body, stage)?;
        }
    }
    Ok(body)
}

/// Move the faces of one plane along its normal.
fn plane(
    topo: &mut Topology,
    body: SolidId,
    faces: &[FaceId],
    by: f64,
) -> Result<SolidId, OperationsError> {
    match push_pull::move_faces(topo, body, faces, by) {
        // Remus asks what a slanted face beside them is. A draft keeps its
        // plane.
        Err(OperationsError::AmbiguousRimChamfer(_)) => {
            let options = push_pull::MoveFacesOptions::new()
                .with_ambiguous_rim(push_pull::AmbiguousRimResolution::TreatAsDraft);
            push_pull::move_faces_with_options(topo, body, faces, by, options)
                .map(|moved| moved.solid)
        }
        moved => moved,
    }
}

/// Whether all of `faces` lie on one plane and look the same way.
fn on_one_plane(topo: &Topology, faces: &[FaceId]) -> bool {
    let plane = |face: FaceId| {
        let face = topo.face(face).ok()?;
        Some((face.surface(), face.effective_plane_normal()?))
    };
    let mut planes = faces.iter().map(|&face| plane(face));
    let Some(Some((first, up))) = planes.next() else {
        return false;
    };
    planes.all(|other| {
        other.is_some_and(|(surface, normal)| {
            normal.dot(up) > 0.0 && surfaces_equivalent(first, surface, &SAME_SURFACE)
        })
    })
}

/// Features that move as a whole. Remus moves one square to its axis. What
/// `by` goes along the axis matters only to the floor of a blind hole, or
/// the top of a boss, which moves first as the plane that it is.
struct Features {
    /// A wall of each.
    walls: Vec<FaceId>,
    /// Their floors and tops, with how far each goes outwards.
    ends: Vec<(FaceId, f64)>,
}

/// The axis of a hole or a boss, or the way a pocket was extruded.
fn direction(reading: &FeatureReading) -> Option<Vec3> {
    match &reading.feature {
        Feature::Axial(axial) => axial.direction.normalize().ok(),
        Feature::Prismatic(prismatic) => prismatic.direction.normalize().ok(),
        Feature::Blend(_) | Feature::Faces(_) => None,
    }
}

impl Features {
    /// The features that `moving` is made of. `None` when some feature is
    /// there only in part, or a cone goes along the axis.
    fn read(
        topo: &Topology,
        body: SolidId,
        moving: &BTreeSet<FaceId>,
        by: Vec3,
    ) -> Result<Option<Self>, Refusal> {
        let mut left = moving.clone();
        let mut whole = Self {
            walls: Vec::new(),
            ends: Vec::new(),
        };
        while let Some(&seed) = left.first() {
            let reading = feature(topo, body, seed, "move_faces")?;
            let Some(axis) = direction(&reading) else {
                return Ok(None);
            };
            let along = axis * axis.dot(by);
            let walls: Vec<FaceId> = reading
                .faces
                .iter()
                .copied()
                .filter(|&face| !slides(topo, face, by - along))
                .collect();
            if walls.is_empty() || !walls.iter().all(|face| left.contains(face)) {
                return Ok(None);
            }
            let ends: Vec<FaceId> = reading
                .faces
                .iter()
                .copied()
                .filter(|&face| left.contains(&face) && !slides(topo, face, along))
                .collect();
            for &face in &ends {
                let normal = topo
                    .face(face)
                    .ok()
                    .and_then(remus_topology::face::Face::effective_plane_normal);
                let Some(normal) = normal else {
                    return Ok(None);
                };
                whole.ends.push((face, normal.dot(along) / normal.length()));
            }
            whole.walls.push(walls[0]);
            left.retain(|face| !walls.contains(face) && !ends.contains(face));
        }
        Ok(Some(whole))
    }

    fn moved(
        self,
        topo: &mut Topology,
        context: &OperationContext,
        mut body: SolidId,
        by: Vec3,
    ) -> Result<SolidId, Refusal> {
        let stage = "move_faces";
        let mut walls = self.walls;
        if !self.ends.is_empty() {
            let marks = walls
                .iter()
                .map(|&wall| Landmark::of(topo, &[wall], stage))
                .collect::<Result<Vec<_>, _>>()?;
            let (ends, distances): (Vec<_>, Vec<_>) = self.ends.into_iter().unzip();
            body = planes(topo, body, &ends, &distances, stage)?;
            walls = marks
                .iter()
                .map(|mark| mark.find(topo, body, stage))
                .collect::<Result<_, _>>()?;
        }
        let places: Vec<Vec<FaceId>> = walls.into_iter().map(|wall| vec![wall]).collect();
        in_turn(topo, context, body, &places, stage, |topo, body, face| {
            let reading = feature(topo, body, face, stage)?;
            let axis = direction(&reading)
                .ok_or_else(|| Refusal::adapter(stage, "a feature is no longer one"))?;
            let translation = by - axis * axis.dot(by);
            edited(topo, body, face, FeatureEdit::Move { translation })
                .map_err(|e| Refusal::kernel(stage, e))
        })
    }
}

/// Edit the feature that `face` is part of.
fn edited(
    topo: &mut Topology,
    body: SolidId,
    face: FaceId,
    edit: FeatureEdit,
) -> Result<SolidId, OperationsError> {
    let reading = feature_at(topo, body, face)?;
    let spec = FeatureEditSpec {
        face,
        expect: FeatureExpectation::of(&reading),
        edit,
    };
    edit_feature(topo, body, &spec).map(|result| result.solid)
}

/// The surface of a face and its place on it, to find it by in another body.
struct Landmark {
    surface: FaceSurface,
    centre: Point3,
}

impl Landmark {
    fn of(topo: &Topology, faces: &[FaceId], stage: &str) -> Result<Self, Refusal> {
        let surface = faces
            .first()
            .and_then(|&face| topo.face(face).ok())
            .and_then(|face| carrier(face.surface()))
            .ok_or_else(|| Refusal::adapter(stage, "a named face is freeform"))?;
        Ok(Self {
            surface,
            centre: face_centre(topo, faces)?,
        })
    }

    /// The face of `body` on this surface nearest to this place.
    fn find(&self, topo: &Topology, body: SolidId, stage: &str) -> Result<FaceId, Refusal> {
        let mut nearest: Option<(f64, FaceId)> = None;
        for group in whole_faces(topo, body)? {
            let Some(&first) = group.first() else {
                continue;
            };
            let surface = topo
                .face(first)
                .map_err(|e| Refusal::adapter(stage, e))?
                .surface();
            if carrier(surface)
                .is_some_and(|surface| surfaces_equivalent(&self.surface, &surface, &SAME_SURFACE))
            {
                let away = (face_centre(topo, &group)? - self.centre).length();
                if nearest.is_none_or(|(least, _)| away < least) {
                    nearest = Some((away, first));
                }
            }
        }
        nearest
            .map(|(_, face)| face)
            .ok_or_else(|| Refusal::adapter(stage, "an edit before it took a named face away"))
    }
}

/// Make one `edit` after another, each at one of `places`, the faces of
/// which are those of `body`.
fn in_turn(
    topo: &mut Topology,
    context: &OperationContext,
    body: SolidId,
    places: &[Vec<FaceId>],
    stage: &str,
    mut edit: impl FnMut(&mut Topology, SolidId, FaceId) -> Result<SolidId, Refusal>,
) -> Result<SolidId, Refusal> {
    let landmarks = if places.len() > 1 {
        places
            .iter()
            .map(|faces| Landmark::of(topo, faces, stage))
            .collect::<Result<Vec<_>, _>>()?
    } else {
        Vec::new()
    };
    let mut result = body;
    for (index, faces) in places.iter().enumerate() {
        check(context)?;
        let face = if index == 0 {
            faces.first().copied()
        } else {
            Some(landmarks[index].find(topo, result, stage)?)
        };
        if let Some(face) = face {
            result = edit(topo, result, face)?;
        }
    }
    Ok(result)
}

/// Give each named cylinder this radius.
pub fn resize_holes(
    topo: &mut Topology,
    context: &OperationContext,
    body: SolidId,
    named: &[Vec<FaceId>],
    radius: f64,
) -> Result<SolidId, Refusal> {
    let stage = "resize_hole";
    size(radius, stage)?;
    let beside = Beside::read(topo, body, stage)?;
    for group in named {
        let wall = topo
            .face(group[0])
            .map_err(|e| Refusal::adapter(stage, e))?;
        if !matches!(carrier(wall.surface()), Some(FaceSurface::Cylinder(_))) {
            return Err(Refusal::adapter(stage, "a named face is no cylinder"));
        }
        if round(topo, body, &beside, group[0], stage)?.is_some() {
            return Err(Refusal::adapter(stage, "a named face is a round"));
        }
    }
    in_turn(topo, context, body, named, stage, |topo, body, face| {
        let wall = topo.face(face).map_err(|e| Refusal::adapter(stage, e))?;
        if let Some(FaceSurface::Cylinder(c)) = carrier(wall.surface())
            && (c.radius() - radius).abs() <= STILL
        {
            return Ok(body);
        }
        push_pull::resize_cylindrical_face(topo, body, face, radius)
            .map_err(|e| Refusal::kernel(stage, e))
    })
}

/// Which faces of a body share an edge.
struct Beside {
    around: BTreeMap<FaceId, BTreeSet<(FaceId, EdgeId)>>,
}

impl Beside {
    fn read(topo: &Topology, body: SolidId, stage: &str) -> Result<Self, Refusal> {
        let lost = |e| Refusal::adapter(stage, e);
        let mut along: BTreeMap<EdgeId, BTreeSet<FaceId>> = BTreeMap::new();
        for id in faces_of(topo, body, stage)? {
            let face = topo.face(id).map_err(lost)?;
            for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                for used in topo.wire(wire).map_err(lost)?.edges() {
                    along.entry(used.edge()).or_default().insert(id);
                }
            }
        }
        let mut around: BTreeMap<FaceId, BTreeSet<(FaceId, EdgeId)>> = BTreeMap::new();
        for (edge, faces) in along {
            for &one in &faces {
                for &other in faces.iter().filter(|&&other| other != one) {
                    around.entry(one).or_default().insert((other, edge));
                }
            }
        }
        Ok(Self { around })
    }

    fn of(&self, face: FaceId) -> impl Iterator<Item = (FaceId, EdgeId)> + '_ {
        self.around.get(&face).into_iter().flatten().copied()
    }
}

/// Whether two faces run into each other smoothly at the middle of `edge`.
fn smooth(topo: &Topology, a: FaceId, b: FaceId, edge: EdgeId) -> Result<bool, Refusal> {
    let lost = |e| Refusal::adapter("select", e);
    let edge = topo.edge(edge).map_err(lost)?;
    let p0 = topo.vertex(edge.start()).map_err(lost)?.point();
    let p1 = topo.vertex(edge.end()).map_err(lost)?.point();
    let (t0, t1) = edge.domain_with_endpoints(p0, p1);
    let middle = edge
        .curve()
        .evaluate_with_endpoints(f64::midpoint(t0, t1), p0, p1);
    Ok(angle(outward(topo, a, middle)?, outward(topo, b, middle)?) <= SMOOTH_ANGLE)
}

/// A round or a chamfer that a named face is part of.
struct Whole {
    faces: BTreeSet<FaceId>,
    size: f64,
    /// The others that it meets at its corners. Remus reads them all as one
    /// feature.
    others: BTreeSet<FaceId>,
    /// Whether it meets one of these without a ball between them, as beside
    /// an edge that stayed sharp.
    mitred: bool,
}

impl Whole {
    /// All faces of what Remus read at `face` into which it runs on smoothly,
    /// up to the balls at its corners.
    fn read(
        topo: &Topology,
        beside: &Beside,
        face: FaceId,
        reading: &FeatureReading,
        size: f64,
    ) -> Result<Self, Refusal> {
        let ball = |face: FaceId| {
            topo.face(face)
                .is_ok_and(|face| matches!(face.surface(), FaceSurface::Sphere(_)))
        };
        let mut others: BTreeSet<FaceId> = reading
            .faces
            .iter()
            .copied()
            .filter(|&member| member != face && !ball(member))
            .collect();
        let mut faces = BTreeSet::from([face]);
        let mut ahead = vec![face];
        while let Some(at) = ahead.pop() {
            for (next, edge) in beside.of(at) {
                if others.contains(&next) && smooth(topo, at, next, edge)? {
                    others.remove(&next);
                    faces.insert(next);
                    ahead.push(next);
                }
            }
        }
        let mitred = faces
            .iter()
            .any(|&at| beside.of(at).any(|(next, _)| others.contains(&next)));
        Ok(Self {
            faces,
            size,
            others,
            mitred,
        })
    }
}

/// Whether the faces beside a round would meet in an edge without it. The
/// round end of a slot runs smoothly into two walls that never do.
fn meet(topo: &Topology, blend: &BlendFeature) -> bool {
    let normals: Vec<Option<Vec3>> = blend
        .supports
        .iter()
        .map(|&face| topo.face(face).ok()?.effective_plane_normal())
        .collect();
    match normals[..] {
        [Some(a), Some(b)] => a.cross(b).length() > SQUARE,
        _ => true,
    }
}

/// The round that `face` is part of, if it is one: all faces into which it
/// runs on smoothly up to the balls at its corners, or everything that meets
/// at such a ball when `face` is one.
fn round(
    topo: &Topology,
    body: SolidId,
    beside: &Beside,
    face: FaceId,
    stage: &str,
) -> Result<Option<Whole>, Refusal> {
    let surface = topo
        .face(face)
        .map_err(|e| Refusal::adapter(stage, e))?
        .surface();
    if matches!(surface, FaceSurface::Plane { .. } | FaceSurface::Cone(_)) {
        return Ok(None);
    }
    let reading = feature(topo, body, face, stage)?;
    let Feature::Blend(blend) = &reading.feature else {
        return Ok(None);
    };
    if blend.chamfer || !meet(topo, blend) {
        return Ok(None);
    }
    Whole::read(topo, beside, face, &reading, blend.radius).map(Some)
}

/// Take the named faces away with the rounds beside them, and close the gap.
pub fn delete_faces(
    topo: &mut Topology,
    body: SolidId,
    named: &[Vec<FaceId>],
) -> Result<SolidId, Refusal> {
    let stage = "delete_faces";
    let beside = Beside::read(topo, body, stage)?;
    let mut gone: BTreeSet<FaceId> = BTreeSet::new();
    for &face in named.iter().flatten() {
        if let Some(whole) = round(topo, body, &beside, face, stage)? {
            gone.extend(whole.faces);
            continue;
        }
        gone.insert(face);
        for (next, edge) in beside.of(face) {
            if !gone.contains(&next)
                && smooth(topo, face, next, edge)?
                && let Some(whole) = round(topo, body, &beside, next, stage)?
            {
                gone.extend(whole.faces);
            }
        }
    }
    let gone: Vec<FaceId> = gone.into_iter().collect();
    remus_operations::delete_faces::delete_faces(topo, body, &gone)
        .map(|result| result.solid)
        .map_err(|e| Refusal::kernel(stage, e))
}

/// Make each named round or chamfer again with another size.
pub fn resize_blends(
    topo: &mut Topology,
    context: &OperationContext,
    body: SolidId,
    named: &[Vec<FaceId>],
    blend: Blend,
) -> Result<SolidId, Refusal> {
    let (stage, wanted) = match blend {
        Blend::Fillet(radius) => ("resize_fillet", radius),
        Blend::Chamfer(distance) => ("resize_chamfer", distance),
    };
    size(wanted, stage)?;
    let beside = Beside::read(topo, body, stage)?;
    if matches!(blend, Blend::Chamfer(_))
        && named
            .iter()
            .any(|group| bevel(topo, body, &beside, group[0], stage).is_err())
        && let Some(result) = resize_flats(topo, body, &beside, named, wanted)?
    {
        return Ok(result);
    }
    let mut places: Vec<Vec<FaceId>> = Vec::new();
    let mut seen: BTreeSet<FaceId> = BTreeSet::new();
    let mut others: BTreeSet<FaceId> = BTreeSet::new();
    for group in named {
        let whole = match blend {
            Blend::Fillet(_) => round(topo, body, &beside, group[0], stage)?
                .ok_or_else(|| Refusal::adapter(stage, "a named face is no round"))?,
            Blend::Chamfer(_) => bevel(topo, body, &beside, group[0], stage)?,
        };
        others.extend(&whole.others);
        if !seen.contains(&group[0]) {
            places.push(group.clone());
        }
        seen.extend(whole.faces);
    }
    // Remus's usual way gives all rounds that meet at a corner the new radius.
    let some = !others.is_subset(&seen);
    in_turn(topo, context, body, &places, stage, |topo, body, face| {
        let beside = Beside::read(topo, body, stage)?;
        let whole = match blend {
            Blend::Fillet(_) => round(topo, body, &beside, face, stage)?
                .ok_or_else(|| Refusal::adapter(stage, "a named face is no round"))?,
            Blend::Chamfer(_) => bevel(topo, body, &beside, face, stage)?,
        };
        let size = whole.size;
        if (size - wanted).abs() <= STILL {
            return Ok(body);
        }
        match blend {
            Blend::Fillet(_) if whole.mitred => Err(Refusal::adapter(
                stage,
                "Remus would put a ball where this round and the next one run on until they meet",
            )),
            Blend::Fillet(_) if some => resize_band_through_group(topo, body, face, size, wanted)
                .map_err(|e| Refusal::kernel(stage, e))?
                .map(|resized| resized.solid)
                .ok_or_else(|| {
                    Refusal::kernel(stage, "the rounds that meet here are no blend group")
                }),
            Blend::Fillet(_) => resize_blend_with_quality(topo, body, face, size, wanted)
                .map(|resized| resized.result.solid)
                .map_err(|e: OperationsError| Refusal::kernel(stage, e)),
            Blend::Chamfer(_) => {
                let edit = FeatureEdit::SetParameter {
                    parameter: Parameter::Distance,
                    value: wanted,
                };
                edited(topo, body, face, edit).map_err(|e| Refusal::kernel(stage, e))
            }
        }
    })
}

/// The chamfer that `face` is part of.
fn bevel(
    topo: &Topology,
    body: SolidId,
    beside: &Beside,
    face: FaceId,
    stage: &str,
) -> Result<Whole, Refusal> {
    let reading = feature(topo, body, face, stage)?;
    match &reading.feature {
        Feature::Blend(blend) if blend.chamfer => {
            Whole::read(topo, beside, face, &reading, blend.radius)
        }
        _ => Err(Refusal::adapter(stage, "a named face is no chamfer")),
    }
}

/// Give flat chamfers another size by moving their planes. `None` when one of
/// them is no flat chamfer. This is for what Remus does not read as a
/// chamfer, such as one with a hole in it.
fn resize_flats(
    topo: &mut Topology,
    body: SolidId,
    beside: &Beside,
    named: &[Vec<FaceId>],
    wanted: f64,
) -> Result<Option<SolidId>, Refusal> {
    let mut faces = Vec::new();
    let mut distances = Vec::new();
    for group in named {
        let Some(flat) = Flat::read(topo, beside, group) else {
            return Ok(None);
        };
        faces.extend(group.iter().copied());
        distances.resize(faces.len(), flat.way(wanted));
    }
    if distances.iter().all(|by| by.abs() <= STILL) {
        return Ok(Some(body));
    }
    planes(topo, body, &faces, &distances, "resize_chamfer").map(Some)
}

/// A plane that cuts off, or fills, the edge between two others as far from
/// it on one as on the other.
struct Flat {
    /// How far the edge lies in front of the plane; negative behind it.
    height: f64,
    /// That height for a chamfer of one millimetre.
    slope: f64,
}

impl Flat {
    /// Read the faces of one plane, by the planes that meet them in lines.
    /// The walls of a slot in a chamfer lie as its own two planes do, but
    /// closer together.
    fn read(topo: &Topology, beside: &Beside, faces: &[FaceId]) -> Option<Self> {
        let plane = |face: FaceId| {
            let normal = topo.face(face).ok()?.effective_plane_normal()?;
            normal.normalize().ok()
        };
        let up = plane(*faces.first()?)?;
        let at = face_centre(topo, faces).ok()?;
        let mut walls: Vec<(Vec3, Point3, Vec3)> = Vec::new();
        for &face in faces {
            for (next, id) in beside.of(face) {
                if faces.contains(&next) {
                    continue;
                }
                // A chamfer that goes on around a corner is more than a plane.
                if smooth(topo, face, next, id).ok()? {
                    return None;
                }
                let edge = topo.edge(id).ok()?;
                let start = topo.vertex(edge.start()).ok()?.point();
                let along = topo.vertex(edge.end()).ok()?.point() - start;
                if matches!(edge.curve(), EdgeCurve::Line)
                    && let (Some(normal), Ok(along)) = (plane(next), along.normalize())
                {
                    walls.push((normal, start, along));
                }
            }
        }
        let mut widest: Option<Self> = None;
        for (index, &(a, p, along)) in walls.iter().enumerate() {
            for &(b, q, _) in &walls[index + 1..] {
                let Ok(edge) = a.cross(b).normalize() else {
                    continue;
                };
                if edge.cross(along).length() > ALIKE
                    || (a.dot(up) - b.dot(up)).abs() > ALIKE
                    || a.dot(up) <= ALIKE
                {
                    continue;
                }
                // From `p` in the plane of `a` to the plane of `b`.
                let slip = edge.cross(a);
                let sharp = p + slip * ((q - p).dot(b) / slip.dot(b));
                let height = (sharp - at).dot(up);
                if widest
                    .as_ref()
                    .is_none_or(|other| height.abs() > other.height.abs())
                {
                    widest = Some(Self {
                        height,
                        slope: slip.dot(up).abs(),
                    });
                }
            }
        }
        widest
    }

    /// How far the plane goes outwards to make a chamfer of `size`.
    fn way(&self, size: f64) -> f64 {
        self.height - (size * self.slope).copysign(self.height)
    }
}
