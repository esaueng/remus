//! Trim membership of a point on a sphere face bounded by circular arcs that
//! lie on the sphere, whatever the number of supporting circles (RFC 0008 F2).
//!
//! The cap, great-circle and two-plane paths each take a restricted family; a
//! patch cut by three or more circles, which need not be convex (a sphere
//! protruding through several faces of a box), fell through to a chorded 3D
//! polygon projected onto one plane, which does not bound a strongly curved
//! patch.
//!
//! The face lies on one side of every one of its loops: the left for boolean
//! results, the right for some analytic shortcuts (the box-sphere octant),
//! since no rule fixes a winding. A consistently oriented shell has one side
//! throughout, so the side is measured exactly on a planar face of the same
//! shell sharing an edge, where the loop's vector area against the plane
//! normal gives it. With no planar neighbour any planar face of the same shell
//! tells it, and in a shell with none (a cluster of balls) its corners do: read
//! on the wrong side, two faces run on through each other past the end of an
//! edge they share. Splines are read where no closed form tells: one that is
//! exactly a plane as a plane, any other at its corners.
//!
//! A face asked about in a body ([`BodyShells`]) is read by the shell of that
//! body that holds it and nothing else in the arena, and on the left, the side
//! every producer winds, where the shell says nothing: a lens of two balls with
//! its loops turned round is, number for number, the union of its two balls. Two
//! parts of a split body may share edges, or the very face, and wind opposite
//! ways, so another body's faces are no evidence for this one. A face asked
//! about alone is read off whatever flat face in the arena shares an edge with
//! it, so its answer is no body's: ask with the body wherever one is known.
//!
//! Sides are read the way the shell validator reads orientation: a reversed
//! face traverses each loop edge the other way and turns its normal over, and
//! the two flips cancel. So the side a face lies on is the same on its stored
//! loop looking down its stored surface normal (the outward sphere normal, a
//! plane's stored normal) whether or not it is reversed. Reading the
//! neighbour's loop against its effective normal and flipping the sphere's
//! side for a reversed face, as this did first, turned the side over whenever
//! exactly one of the two faces was reversed: every patch of a sphere cut out
//! of a box read inside out, and a point in the cut-away ball read as
//! material (remus#2305).
//!
//! From the query point, walk a great circle and find the first boundary arc
//! it crosses: the point is inside exactly when the walk leaves the face
//! there. Every crossing is a closed-form circle-circle event on the sphere,
//! so no chord approximates the boundary. A walk that meets a vertex, touches
//! an arc tangentially or starts on the boundary proves nothing and the next
//! direction is tried; when every direction fails the test declines and the
//! caller keeps its previous path.

use std::sync::OnceLock;

use remus_geometry::convert::certified_plane::certify_affine_nurbs_plane;
use remus_math::compact_sort::CompactSort;
use remus_math::det_hash::{DetHashMap, DetHashSet};
use remus_math::nurbs::projection::project_point_to_surface;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::surfaces::SphericalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::adjacency::AdjacencyIndex;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::loop_area::loop_area;
use remus_topology::solid::SolidId;
use remus_topology::sphere_trim::SphereTrim;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, WireId};

use crate::CheckError;

/// The least sine of a corner's turn, or between the two faces at an edge,
/// that tells a side.
const CLEAR_SINE: f64 = 1e-3;

#[derive(Debug, Clone)]
pub(super) struct SphereArcTrim(SphereTrim);

impl SphereArcTrim {
    pub(super) fn build(
        topo: &Topology,
        face_id: FaceId,
        sphere: &SphericalSurface,
        body: Option<&BodyShells>,
    ) -> Result<Option<Self>, CheckError> {
        let face = topo.face(face_id)?;
        // Only look for a neighbouring plane after qualifying every arc.
        let Some(trim) = SphereTrim::build(topo, face, sphere, true)? else {
            return Ok(None);
        };
        let Some(left) = winds_left(topo, face_id, body)? else {
            return Ok(None);
        };
        Ok(Some(Self(trim.with_shell_side(left))))
    }

    pub(super) fn contains(&self, point: Point3) -> Option<bool> {
        self.0.contains(point)
    }
}

/// Whether a face lies left of its stored loops looking down its stored surface
/// normal, in `body` where one is named ([`BodyShells::winds_left`]), else as
/// [`lone_face_winds_left`] reads it.
pub(super) fn winds_left(
    topo: &Topology,
    face_id: FaceId,
    body: Option<&BodyShells>,
) -> Result<Option<bool>, CheckError> {
    match body {
        Some(body) => body.winds_left(topo, face_id).map(Some),
        None => lone_face_winds_left(topo, face_id),
    }
}

/// Whether a face asked about with no body lies left of its stored loops: as
/// [`lone_face_side`] tells, and on the left in a shell where nothing does;
/// `None` for a face of no shell.
fn lone_face_winds_left(topo: &Topology, face_id: FaceId) -> Result<Option<bool>, CheckError> {
    Ok(match lone_face_side(topo, face_id)? {
        LoneSide::Told(left) => Some(left),
        LoneSide::Untold => Some(true),
        LoneSide::NoShell => None,
    })
}

/// Whether a face asked about with no body lies left of its stored loops, where
/// the faces about it tell: `None` where nothing does.
///
/// Read off the first shell that holds it, as [`BodyShells::told_left`] reads a
/// body's. A face of another shell that lies on one of its edges, as a sheet
/// laid against a body does, may wind the other way and is not asked.
///
/// It looks through all the topology's shells, so ask only where the answer
/// decides something, and a body's own ([`BodyShells`]) where one is known.
///
/// # Errors
/// Returns an error when a topology lookup fails.
pub fn lone_face_told_left(topo: &Topology, face_id: FaceId) -> Result<Option<bool>, CheckError> {
    let mut shells = topo.shells().iter().map(|(_, shell)| shell.faces());
    match shells.find(|faces| faces.contains(&face_id)) {
        Some(faces) => BodyShells::of_faces(faces).told_left(topo, face_id),
        None => Ok(None),
    }
}

/// What the faces about a lone face say of its side.
enum LoneSide {
    Told(bool),
    /// Its shell says nothing.
    Untold,
    NoShell,
}

fn lone_face_side(topo: &Topology, face_id: FaceId) -> Result<LoneSide, CheckError> {
    let edges = boundary_edges(topo, face_id)?;
    crate::perf::add_shell_side_steps(topo.faces().len());
    for (other, face) in topo.faces().iter() {
        if other != face_id
            && let Some(left) = flat_face_side(topo, face, Some(&edges), false)?
        {
            return Ok(LoneSide::Told(left));
        }
    }
    let Some((_, shell)) = topo
        .shells()
        .iter()
        .find(|(_, shell)| shell.faces().contains(&face_id))
    else {
        return Ok(LoneSide::NoShell);
    };
    for &other in shell.faces() {
        if let Some(left) = flat_face_side(topo, topo.face(other)?, None, false)? {
            return Ok(LoneSide::Told(left));
        }
    }
    Ok(corners_wind_left(topo, shell.faces(), false)?.map_or(LoneSide::Untold, LoneSide::Told))
}

/// The shells of one body, for telling which side of its stored loops each of
/// its faces lies on.
///
/// Made once for an operation on a body and asked about every face of it: a
/// shell is read when a face of it is first asked about, and nothing outside
/// the body ever is. It is good for one state of the topology.
#[derive(Debug, Clone)]
pub struct BodyShells {
    of: Body,
    shells: OnceLock<Shells>,
}

#[derive(Debug, Clone)]
enum Body {
    Solid(SolidId),
    /// Faces wound alike, whatever shell they are part of.
    Faces(Vec<FaceId>),
    /// A solid whose sphere faces' sides are known, in the faces' order.
    Told(SolidId, Box<[(FaceId, bool)]>),
}

/// A body's shells and the lumps of each, with the lump and the shell that hold
/// a face: the same one for a shell of one lump, and the first for a face of
/// several shells.
#[derive(Debug, Clone)]
struct Shells {
    parts: Vec<(Vec<FaceId>, OnceLock<Flats>)>,
    of: DetHashMap<FaceId, [usize; 2]>,
}

impl BodyShells {
    /// The outer and inner shells of `solid`.
    #[must_use]
    pub const fn of_solid(solid: SolidId) -> Self {
        Self {
            of: Body::Solid(solid),
            shells: OnceLock::new(),
        }
    }

    /// One shell of `faces`: a sheet, or a part of a shell that is asked about
    /// by itself.
    #[must_use]
    pub fn of_faces(faces: &[FaceId]) -> Self {
        Self {
            of: Body::Faces(faces.to_vec()),
            shells: OnceLock::new(),
        }
    }

    /// `solid` with the sides of the sphere faces among its `faces` told now, and
    /// nothing kept but these: for a context that outlives one operation and
    /// answers for its size. A solid without a sphere face is not read at all.
    pub(crate) fn told(topo: &Topology, solid: SolidId, faces: &[FaceId]) -> Self {
        let whole = Self::of_solid(solid);
        let mut sides: Vec<(FaceId, bool)> = faces
            .iter()
            .filter(|&&face| {
                topo.face(face)
                    .is_ok_and(|face| matches!(face.surface(), FaceSurface::Sphere(_)))
            })
            .filter_map(|&face| Some((face, whole.winds_left(topo, face).ok()?)))
            .collect();
        sides.compact_sort_by_key(|&(face, _)| face);
        Self {
            of: Body::Told(solid, sides.into_boxed_slice()),
            shells: OnceLock::new(),
        }
    }

    /// Bytes held beside the value itself, as they stand: the shells read so far
    /// are among them.
    pub(crate) fn heap_bytes(&self) -> usize {
        let named = match &self.of {
            Body::Solid(_) => 0,
            Body::Faces(faces) => vec_bytes(faces),
            Body::Told(_, sides) => size_of_val(&**sides),
        };
        self.shells.get().map_or(named, |read| {
            let parts = read.parts.iter().map(|(faces, flats)| {
                let on = flats.get().map_or(0, |flats| {
                    let on = flats.on.values().map(vec_bytes).sum::<usize>();
                    vec_bytes(&flats.loops) + map_bytes(&flats.on) + on
                });
                vec_bytes(faces) + on
            });
            named + vec_bytes(&read.parts) + map_bytes(&read.of) + parts.sum::<usize>()
        })
    }

    /// Whether `face` lies left of its stored loops looking down its stored
    /// surface normal: as [`Self::told_left`] tells, else as the flat faces and
    /// corners of the other lumps of its shell do, and on the left where nothing
    /// does.
    ///
    /// # Errors
    /// Returns an error when a topology lookup fails.
    pub fn winds_left(&self, topo: &Topology, face: FaceId) -> Result<bool, CheckError> {
        if let Body::Told(solid, sides) = &self.of {
            return match sides.binary_search_by_key(&face, |&(face, _)| face) {
                Ok(at) => Ok(sides[at].1),
                Err(_) => Self::of_solid(*solid).winds_left(topo, face),
            };
        }
        if let Some(left) = self.told_left(topo, face)? {
            return Ok(left);
        }
        let shells = self.shells(topo)?;
        let left = match shells.of.get(&face) {
            Some(&[lump, shell]) if lump != shell => {
                let (faces, flats) = shells.part(topo, shell);
                flats.tell(topo, faces, &boundary_edges(topo, face)?)?
            }
            _ => None,
        };
        Ok(left.unwrap_or(true))
    }

    /// Whether `face` lies left of its stored loops looking down its stored
    /// surface normal, where the lump that holds it says: `None` where nothing
    /// there does, and for a face of none of the shells.
    ///
    /// A lump is the faces of a shell that hang together by edges two of them
    /// share. Bodies joined without touching end up in one shell, each wound as
    /// it was, so one lump is no evidence for another.
    ///
    /// # Errors
    /// Returns an error when a topology lookup fails.
    pub fn told_left(&self, topo: &Topology, face: FaceId) -> Result<Option<bool>, CheckError> {
        let shells = self.shells(topo)?;
        let Some(&[lump, _]) = shells.of.get(&face) else {
            return Ok(None);
        };
        let (faces, flats) = shells.part(topo, lump);
        let told = flats.tell(topo, faces, &boundary_edges(topo, face)?)?;
        if told.is_some() {
            return Ok(told);
        }
        if let Some(&known) = flats.walls.get() {
            return Ok(known);
        }
        let found = walls_tell(topo, faces)?;
        Ok(*flats.walls.get_or_init(|| found))
    }

    /// Whether the faces are those of a solid, not a sheet or loose faces.
    #[must_use]
    pub const fn is_solid(&self) -> bool {
        matches!(self.of, Body::Solid(_) | Body::Told(..))
    }

    fn shells(&self, topo: &Topology) -> Result<&Shells, CheckError> {
        if let Some(shells) = self.shells.get() {
            return Ok(shells);
        }
        let read = self.read(topo)?;
        Ok(self.shells.get_or_init(|| read))
    }

    fn read(&self, topo: &Topology) -> Result<Shells, CheckError> {
        let mut read = Shells {
            parts: Vec::new(),
            of: DetHashMap::default(),
        };
        match &self.of {
            Body::Solid(solid) | Body::Told(solid, _) => {
                let solid = topo.solid(*solid)?;
                for &shell in std::iter::once(&solid.outer_shell()).chain(solid.inner_shells()) {
                    read.add(topo, topo.shell(shell)?.faces())?;
                }
            }
            Body::Faces(faces) => read.add(topo, faces)?,
        }
        Ok(read)
    }
}

impl Shells {
    /// The faces of a lump or a shell, and what the flat ones among them say.
    fn part(&self, topo: &Topology, part: usize) -> (&[FaceId], &Flats) {
        let (faces, flats) = &self.parts[part];
        (faces, flats.get_or_init(|| Flats::of(topo, faces)))
    }

    /// Add a shell of `faces`, and its lumps where it has more than one.
    fn add(&mut self, topo: &Topology, faces: &[FaceId]) -> Result<(), CheckError> {
        crate::perf::add_shell_side_steps(faces.len());
        let shell = self.parts.len();
        self.parts.push((faces.to_vec(), OnceLock::new()));
        let beside = AdjacencyIndex::build_from_faces(topo, faces)?;
        let mut seen = DetHashSet::default();
        for &first in faces {
            if !seen.insert(first) {
                continue;
            }
            let mut lump = vec![first];
            let mut next = 0;
            while let Some(&face) = lump.get(next) {
                let others = beside.neighbors_of_face(face).iter().copied();
                lump.extend(others.filter(|&other| seen.insert(other)));
                next += 1;
            }
            let whole = lump.len() == faces.len();
            let part = if whole { shell } else { self.parts.len() };
            for &face in &lump {
                self.of.entry(face).or_insert([part, shell]);
            }
            if !whole {
                self.parts.push((lump, OnceLock::new()));
            }
        }
        Ok(())
    }
}

fn vec_bytes<T>(of: &Vec<T>) -> usize {
    of.capacity() * size_of::<T>()
}

/// What a hash table of this capacity allocates: an eighth of its slots stay
/// empty, and each has a control byte.
fn map_bytes<K, V>(of: &DetHashMap<K, V>) -> usize {
    of.capacity().div_ceil(7) * 8 * (size_of::<(K, V)>() + 1)
}

/// Every edge of a face's wires.
fn boundary_edges(topo: &Topology, face_id: FaceId) -> Result<Vec<EdgeId>, CheckError> {
    let face = topo.face(face_id)?;
    let mut edges = Vec::new();
    for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        edges.extend(topo.wire(wire)?.edges().iter().map(OrientedEdge::edge));
    }
    Ok(edges)
}

/// The loops of the planes and splines among faces wound alike, in the faces'
/// order and each face's, by the edges they use.
#[derive(Debug, Clone)]
struct Flats {
    loops: Vec<FlatLoop>,
    on: DetHashMap<EdgeId, Vec<usize>>,
    /// What the faces tell apart from the edges asked about, without splines
    /// and with them.
    told: [OnceLock<Option<bool>>; 2],
    /// What the walls of cylinders and cones among them tell.
    walls: OnceLock<Option<bool>>,
}

/// A loop of a plane or spline, read once however many faces lie on it.
#[derive(Debug, Clone)]
struct FlatLoop {
    face: FaceId,
    wire: WireId,
    outer: bool,
    spline: bool,
    /// The side the face lies on of it, where it tells one.
    side: OnceLock<Option<bool>>,
}

impl FlatLoop {
    fn side(&self, topo: &Topology) -> Result<Option<bool>, CheckError> {
        if let Some(&side) = self.side.get() {
            return Ok(side);
        }
        let side = match flat_normal(topo.face(self.face)?.surface()) {
            Some(normal) => planar_loop_side(topo, self.wire, self.outer, normal)?,
            None => None,
        };
        Ok(*self.side.get_or_init(|| side))
    }
}

impl Flats {
    fn of(topo: &Topology, faces: &[FaceId]) -> Self {
        let mut loops = Vec::new();
        let mut on: DetHashMap<EdgeId, Vec<usize>> = DetHashMap::default();
        let mut steps = faces.len();
        for &face_id in faces {
            let Ok(face) = topo.face(face_id) else {
                continue;
            };
            let spline = match face.surface() {
                FaceSurface::Plane { .. } => false,
                FaceSurface::Nurbs(_) => true,
                FaceSurface::Cylinder(_)
                | FaceSurface::Cone(_)
                | FaceSurface::Sphere(_)
                | FaceSurface::Torus(_) => continue,
            };
            for (number, wire) in std::iter::once(face.outer_wire())
                .chain(face.inner_wires().iter().copied())
                .enumerate()
            {
                let k = loops.len();
                loops.push(FlatLoop {
                    face: face_id,
                    wire,
                    outer: number == 0,
                    spline,
                    side: OnceLock::new(),
                });
                let uses = topo.wire(wire).map_or(&[][..], |wire| wire.edges());
                steps += uses.len();
                for used in uses {
                    let beside = on.entry(used.edge()).or_default();
                    if beside.last() != Some(&k) {
                        beside.push(k);
                    }
                }
            }
        }
        crate::perf::add_shell_side_steps(steps);
        Self {
            loops,
            on,
            told: [OnceLock::new(), OnceLock::new()],
            walls: OnceLock::new(),
        }
    }

    /// The side the flat faces and corners tell the faces lie on of their stored
    /// loops; `None` where they say nothing.
    ///
    /// Read off the first planar face on one of `edges`: its stored loop's
    /// vector area points along its stored plane normal exactly when an outer
    /// loop winds the face on its left (an inner loop the other way). The stored
    /// normal, not the effective one: a reversed plane traverses its loop the
    /// other way too (see the module documentation). With no such face, read off
    /// any planar face, else off the corners, then the same way round off spline
    /// faces. Whether anything is said does not depend on `edges`.
    fn tell(
        &self,
        topo: &Topology,
        faces: &[FaceId],
        edges: &[EdgeId],
    ) -> Result<Option<bool>, CheckError> {
        for (splines, told) in [false, true].into_iter().zip(&self.told) {
            if let Some(left) = self.tell_beside(topo, edges, splines)? {
                return Ok(Some(left));
            }
            let anywhere = if let Some(&known) = told.get() {
                known
            } else {
                let found = tell_anywhere(topo, faces, splines)?;
                *told.get_or_init(|| found)
            };
            if anywhere.is_some() {
                return Ok(anywhere);
            }
        }
        Ok(None)
    }

    /// The side the first flat loop on one of `edges` tells.
    fn tell_beside(
        &self,
        topo: &Topology,
        edges: &[EdgeId],
        splines: bool,
    ) -> Result<Option<bool>, CheckError> {
        let on_edges = edges.iter().filter_map(|edge| self.on.get(edge));
        let mut found: Vec<usize> = on_edges.flatten().copied().collect();
        found.compact_sort_unstable();
        found.dedup();
        crate::perf::add_shell_side_steps(found.len());
        for k in found {
            let flat = &self.loops[k];
            if flat.spline == splines
                && let Some(left) = flat.side(topo)?
            {
                return Ok(Some(left));
            }
        }
        Ok(None)
    }
}

/// The side the first flat face tells, else the corners.
fn tell_anywhere(
    topo: &Topology,
    faces: &[FaceId],
    splines: bool,
) -> Result<Option<bool>, CheckError> {
    crate::perf::add_shell_side_steps(faces.len());
    for &face in faces {
        if let Some(left) = flat_face_side(topo, topo.face(face)?, None, splines)? {
            return Ok(Some(left));
        }
    }
    corners_wind_left(topo, faces, splines)
}

/// The side the walls of cylinders and cones lie on of their loops, each in its
/// own chart, where that is clear and none says otherwise: all that tells of a
/// pin between two ball caps.
fn walls_tell(topo: &Topology, faces: &[FaceId]) -> Result<Option<bool>, CheckError> {
    crate::perf::add_shell_side_steps(faces.len());
    let mut told = None;
    for &face in faces {
        let left = crate::properties::face_integrator::wall_lies_left(topo, face)?;
        if left.is_some() && told.is_some() && left != told {
            return Ok(None);
        }
        told = told.or(left);
    }
    Ok(told)
}

/// The side a flat face lies on of its loops, read off the first that tells:
/// a plane, or with `splines` a spline that is exactly one. With `on` only the
/// loops that use one of those edges are read.
fn flat_face_side(
    topo: &Topology,
    face: &Face,
    on: Option<&[EdgeId]>,
    splines: bool,
) -> Result<Option<bool>, CheckError> {
    let flat = match face.surface() {
        FaceSurface::Plane { .. } => !splines,
        FaceSurface::Nurbs(_) => splines,
        FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => false,
    };
    if !flat {
        return Ok(None);
    }
    let mut normal = None;
    for (k, wire) in std::iter::once(face.outer_wire())
        .chain(face.inner_wires().iter().copied())
        .enumerate()
    {
        if let Some(edges) = on {
            let uses = topo.wire(wire)?.edges();
            crate::perf::add_shell_side_steps(uses.len());
            if !uses.iter().any(|used| edges.contains(&used.edge())) {
                continue;
            }
        }
        let normal = match normal {
            Some(normal) => normal,
            None => match flat_normal(face.surface()) {
                Some(found) => *normal.insert(found),
                None => return Ok(None),
            },
        };
        if let Some(left) = planar_loop_side(topo, wire, k == 0, normal)? {
            return Ok(Some(left));
        }
    }
    Ok(None)
}

/// The stored normal of a plane, or of a spline that is exactly one.
fn flat_normal(surface: &FaceSurface) -> Option<Vec3> {
    match surface {
        FaceSurface::Plane { normal, .. } => Some(*normal),
        FaceSurface::Nurbs(spline) => {
            certify_affine_nurbs_plane(spline, Tolerance::new().linear).map(|plane| plane.normal())
        }
        FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => None,
    }
}

/// The side `faces` lie on of their stored loops, read off the first corner
/// that tells: two faces that share an edge and cross at an angle cannot both
/// fill more than half a turn at its end, as both would then hold the edge's
/// run beyond it, where their surfaces go through each other. Where both loops
/// turn right there, the faces lie on their right, and where both turn left,
/// on their left. Every corner of three faces has such a pair. `None` where no
/// corner is sharp enough, or its edges or faces are of a kind that is not
/// read; a spline face only with `splines`.
fn corners_wind_left(
    topo: &Topology,
    faces: &[FaceId],
    splines: bool,
) -> Result<Option<bool>, CheckError> {
    // Per edge and end of it: the first face's loop turn and normal there.
    let mut turns: DetHashMap<(EdgeId, bool), (f64, Vec3)> = DetHashMap::default();
    for &face in faces {
        let face = topo.face(face)?;
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let edges = topo.wire(wire)?.edges();
            for (i, &into) in edges.iter().enumerate() {
                let out_of = edges[(i + 1) % edges.len()];
                let Some((at, arriving)) = run(topo, into, true)? else {
                    continue;
                };
                let Some((_, leaving)) = run(topo, out_of, false)? else {
                    continue;
                };
                let normal = match face.surface() {
                    FaceSurface::Nurbs(spline) if splines => {
                        let edge = topo.edge(into.edge())?;
                        let corner = topo.vertex(into.oriented_end(edge))?;
                        spline_normal(spline, corner)
                    }
                    surface => closed_form_normal(surface, at),
                };
                let Some(normal) = normal else {
                    continue;
                };
                let turn = arriving.cross(leaving).dot(normal);
                if turn.abs() < CLEAR_SINE {
                    continue;
                }
                for end in [
                    (into.edge(), into.is_forward()),
                    (out_of.edge(), !out_of.is_forward()),
                ] {
                    let Some((other, across)) = turns.insert(end, (turn, normal)) else {
                        continue;
                    };
                    if (other > 0.0) == (turn > 0.0) && across.cross(normal).length() >= CLEAR_SINE
                    {
                        return Ok(Some(turn > 0.0));
                    }
                }
            }
        }
    }
    Ok(None)
}

/// Where a loop's use of an edge ends, or else begins, and the way it runs
/// there; `None` for a spline, which may turn off at the end of its trim into
/// a stretch the edge does not use.
fn run(
    topo: &Topology,
    oriented: OrientedEdge,
    ending: bool,
) -> Result<Option<(Point3, Vec3)>, CheckError> {
    let edge = topo.edge(oriented.edge())?;
    if matches!(edge.curve(), EdgeCurve::NurbsCurve(_)) {
        return Ok(None);
    }
    let start = topo.vertex(edge.start())?.point();
    let end = topo.vertex(edge.end())?.point();
    let Ok((t0, t1)) = edge.strict_domain() else {
        return Ok(None);
    };
    let last = ending == oriented.is_forward();
    let (at, t) = if last { (end, t1) } else { (start, t0) };
    let along = edge.curve().tangent_with_endpoints(t, start, end);
    let onward = if (t1 > t0) == oriented.is_forward() {
        along
    } else {
        -along
    };
    Ok(onward.normalize().ok().map(|onward| (at, onward)))
}

/// The stored normal of a surface that has one at every point near it.
fn closed_form_normal(surface: &FaceSurface, at: Point3) -> Option<Vec3> {
    let normal = match surface {
        FaceSurface::Plane { normal, .. } => *normal,
        FaceSurface::Sphere(sphere) => at - sphere.center(),
        FaceSurface::Cylinder(cylinder) => {
            let out = at - cylinder.origin();
            out - cylinder.axis() * out.dot(cylinder.axis())
        }
        FaceSurface::Cone(_) | FaceSurface::Torus(_) | FaceSurface::Nurbs(_) => return None,
    };
    normal.normalize().ok()
}

/// The stored normal of a spline at the foot of a corner on it; `None` where
/// the corner is off the spline or on a crease of it.
fn spline_normal(spline: &NurbsSurface, corner: &Vertex) -> Option<Vec3> {
    let near = corner.tolerance().max(Tolerance::new().linear);
    let foot = project_point_to_surface(spline, corner.point(), Tolerance::new().linear).ok()?;
    let creased = |knots: &[f64], degree: usize, at: f64| {
        let (first, last) = (knots[degree], knots[knots.len() - 1 - degree]);
        let hair = 1e-9 * (last - first);
        let inside = at - first > hair && last - at > hair;
        inside
            && knots
                .iter()
                .filter(|&&knot| (knot - at).abs() <= hair)
                .count()
                >= degree
    };
    if foot.distance > near
        || creased(spline.knots_u(), spline.degree_u(), foot.u)
        || creased(spline.knots_v(), spline.degree_v(), foot.v)
    {
        return None;
    }
    spline.normal(foot.u, foot.v).ok()
}

/// Whether a planar face lies left of one of its loops looking down its
/// stored `normal`; `None` for a loop that encloses nothing but tolerance.
fn planar_loop_side(
    topo: &Topology,
    wire: WireId,
    outer: bool,
    normal: Vec3,
) -> Result<Option<bool>, CheckError> {
    crate::perf::add_shell_side_steps(topo.wire(wire)?.edges().len());
    if let Some(area) = loop_area(topo, wire)? {
        return Ok(area.turns_left_about(normal).map(|left| left == outer));
    }
    let along = crate::util::polygon_normal(&crate::util::wire_polygon(topo, wire)?).dot(normal);
    // An edge does not state its part of its curve: read off samples. A
    // degenerate loop's Newell normal is a placeholder.
    Ok((along.abs() >= 0.5).then_some((along > 0.0) == outer))
}
