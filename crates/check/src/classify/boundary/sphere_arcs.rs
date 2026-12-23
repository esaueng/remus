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
//! shell sharing an edge, where the loop's Newell normal against the plane
//! normal gives it. With no planar neighbour any planar face of the same shell
//! tells it, and in a shell with none (a cluster of balls) its corners do: read
//! on the wrong side, two faces run on through each other past the end of an
//! edge they share. Splines are read where no closed form tells: one that is
//! exactly a plane as a plane, any other at its corners.
//!
//! One rule says whose shells count. A face of a given body is read by that
//! body's own shells and nothing else in the arena, and on the left, the side
//! every producer winds, where they say nothing: a lens of two balls with its
//! loops turned round is, number for number, the union of its two balls. Two
//! parts of a split body may share edges, or the very face, and wind opposite
//! ways, so another body's faces are no evidence for this one.
//!
//! Only a face asked about with no body named may be read by whatever shells
//! hold it, where those that say something agree; else by the first flat face
//! on one of its edges anywhere in the arena; and then, in a shell, on the
//! left. A face of no shell with no such neighbour declines.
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

use std::cell::{OnceCell, RefCell};
use std::rc::Rc;

use remus_geometry::convert::certified_plane::certify_affine_nurbs_plane;
use remus_math::compact_sort::CompactSort;
use remus_math::det_hash::DetHashMap;
use remus_math::nurbs::projection::project_point_to_surface;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::surfaces::SphericalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::ShellId;
use remus_topology::sphere_trim::SphereTrim;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, WireId};
use remus_topology::{CacheIdentity, Topology};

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
        asked: &[FaceId],
    ) -> Result<Option<Self>, CheckError> {
        let face = topo.face(face_id)?;
        // Only look for a neighbouring plane after qualifying every arc.
        let Some(trim) = SphereTrim::build(topo, face, sphere, true)? else {
            return Ok(None);
        };
        let Some(left) = shell_winds_left_in(topo, face_id, asked)? else {
            return Ok(None);
        };
        Ok(Some(Self(trim.with_shell_side(left))))
    }

    pub(super) fn contains(&self, point: Point3) -> Option<bool> {
        self.0.contains(point)
    }
}

/// Whether faces around `face_id` lie left of their stored loops looking down
/// their stored surface normals: [`shell_winds_left_in`] with no body named.
///
/// # Errors
/// Returns an error when a topology lookup fails.
pub fn shell_winds_left(topo: &Topology, face_id: FaceId) -> Result<Option<bool>, CheckError> {
    shell_winds_left_in(topo, face_id, &[])
}

/// Whether faces around `face_id` lie left of their stored loops looking down
/// their stored surface normals, in the body with the faces `asked` (empty where
/// no body is meant).
///
/// In a body its own shell tells, the one that holds the face and whose faces
/// stand in `asked` as one run, or the `asked` faces themselves where no shell
/// does (part of a shell, or a list in another order); where that says nothing
/// the answer is the left. No other shell or face of the topology has a say.
///
/// With no body named, every shell that holds the face does. Where they differ,
/// or none says anything, the first flat face in the topology that shares an
/// edge with this one tells, then the answer is the left for a face of some
/// shell and `None` for a face of none. A face of two bodies that lie on its two
/// sides has no answer of its own: ask with the body.
///
/// # Errors
/// Returns an error when a topology lookup fails.
pub fn shell_winds_left_in(
    topo: &Topology,
    face_id: FaceId,
    asked: &[FaceId],
) -> Result<Option<bool>, CheckError> {
    let evidence = Evidence::of(topo);
    let edges = boundary_edges(topo, face_id)?;
    let holders = evidence.holders(face_id);
    if !asked.is_empty() {
        let mut own: Option<(ShellId, usize)> = None;
        for &shell in holders {
            let faces = topo.shell(shell)?.faces();
            if own.is_none_or(|(_, most)| faces.len() > most) && is_run_of(faces, asked) {
                own = Some((shell, faces.len()));
            }
        }
        let told = match own {
            Some((shell, _)) => evidence.shell(topo, shell)?.tell(topo, &edges)?,
            None => evidence.part(topo, asked).tell(topo, &edges)?,
        };
        return Ok(Some(told.unwrap_or(true)));
    }
    let mut told = None;
    for &shell in holders {
        let Some(left) = evidence.shell(topo, shell)?.tell(topo, &edges)? else {
            continue;
        };
        if told.is_some_and(|other| other != left) {
            told = None;
            break;
        }
        told = Some(left);
    }
    for splines in [false, true] {
        if told.is_none() {
            told = evidence.arena(topo).tell_beside(topo, &edges, splines)?;
        }
    }
    Ok(told.or_else(|| (!holders.is_empty()).then_some(true)))
}

/// Whether `faces` stand in `asked` as one run, as the faces of each shell do
/// in a body's list; a shell of another body made of the same faces is the same
/// run, so nothing outside `asked` can change what is read.
fn is_run_of(faces: &[FaceId], asked: &[FaceId]) -> bool {
    faces.first().is_some_and(|first| {
        faces.len() <= asked.len()
            && asked
                .iter()
                .position(|face| face == first)
                .is_some_and(|at| asked[at..].starts_with(faces))
    })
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

/// Topologies whose [`Evidence`] a thread keeps.
const KEPT: usize = 4;

thread_local! {
    static EVIDENCE: RefCell<Vec<(CacheIdentity, Rc<Evidence>)>> =
        const { RefCell::new(Vec::new()) };
}

/// What may tell the side of a face in one state of a topology. Only which
/// shells hold which face is read for all of it; the flat faces are looked up
/// for one shell at a time, once a face of it is asked about.
struct Evidence {
    /// The shells that hold each face, face by face: those of face `k` are
    /// `held[starts[k]..starts[k + 1]]`.
    starts: Vec<usize>,
    held: Vec<ShellId>,
    shells: RefCell<DetHashMap<ShellId, Rc<Flats>>>,
    /// The part of a shell asked about last.
    part: RefCell<Option<Rc<Flats>>>,
    arena: OnceCell<Flats>,
}

impl Evidence {
    /// The evidence in `topo` as it stands: kept while its cache identity, which
    /// every change moves on, stays the same.
    fn of(topo: &Topology) -> Rc<Self> {
        if topo.is_cache_poisoned() {
            return Rc::new(Self::read(topo));
        }
        let identity = topo.cache_identity();
        EVIDENCE.with_borrow_mut(|kept| {
            if let Some((_, evidence)) = kept.iter().find(|(of, _)| *of == identity) {
                return Rc::clone(evidence);
            }
            kept.retain(|(of, _)| of.lineage != identity.lineage);
            if kept.len() == KEPT {
                kept.remove(0);
            }
            let evidence = Rc::new(Self::read(topo));
            kept.push((identity, Rc::clone(&evidence)));
            evidence
        })
    }

    fn read(topo: &Topology) -> Self {
        let mut starts = vec![0; 2];
        for (_, shell) in topo.shells().iter() {
            for face in shell.faces() {
                if starts.len() < face.index() + 2 {
                    starts.resize(face.index() + 2, 0);
                }
                starts[face.index() + 1] += 1;
            }
        }
        for k in 1..starts.len() {
            starts[k] += starts[k - 1];
        }
        let total = starts[starts.len() - 1];
        crate::perf::add_shell_side_steps(starts.len() + total);
        let mut held = Vec::new();
        if let Some((first, _)) = topo.shells().iter().next() {
            held.resize(total, first);
        }
        let mut next = starts.clone();
        for (id, shell) in topo.shells().iter() {
            for face in shell.faces() {
                held[next[face.index()]] = id;
                next[face.index()] += 1;
            }
        }
        Self {
            starts,
            held,
            shells: RefCell::default(),
            part: RefCell::default(),
            arena: OnceCell::new(),
        }
    }

    fn holders(&self, face: FaceId) -> &[ShellId] {
        match self.starts.get(face.index()..=face.index() + 1) {
            Some(&[start, end]) => &self.held[start..end],
            _ => &[],
        }
    }

    fn shell(&self, topo: &Topology, id: ShellId) -> Result<Rc<Flats>, CheckError> {
        if let Some(flats) = self.shells.borrow().get(&id) {
            return Ok(Rc::clone(flats));
        }
        let flats = Rc::new(Flats::of(topo, topo.shell(id)?.faces().to_vec()));
        self.shells.borrow_mut().insert(id, Rc::clone(&flats));
        Ok(flats)
    }

    fn part(&self, topo: &Topology, faces: &[FaceId]) -> Rc<Flats> {
        let mut last = self.part.borrow_mut();
        if let Some(flats) = last.as_ref().filter(|flats| flats.faces == faces) {
            return Rc::clone(flats);
        }
        Rc::clone(last.insert(Rc::new(Flats::of(topo, faces.to_vec()))))
    }

    fn arena(&self, topo: &Topology) -> &Flats {
        self.arena
            .get_or_init(|| Flats::of(topo, topo.faces().iter().map(|(id, _)| id).collect()))
    }
}

/// Faces wound alike, and the planes and splines among them by the edges they
/// are on, in the faces' order.
struct Flats {
    faces: Vec<FaceId>,
    on: DetHashMap<EdgeId, Vec<usize>>,
    /// What they tell apart from the edges asked about, without splines and
    /// with them.
    told: [OnceCell<Option<bool>>; 2],
}

impl Flats {
    fn of(topo: &Topology, faces: Vec<FaceId>) -> Self {
        let mut on: DetHashMap<EdgeId, Vec<usize>> = DetHashMap::default();
        let mut steps = faces.len();
        for (k, &face) in faces.iter().enumerate() {
            let Ok(face) = topo.face(face) else {
                continue;
            };
            match face.surface() {
                FaceSurface::Plane { .. } | FaceSurface::Nurbs(_) => {}
                FaceSurface::Cylinder(_)
                | FaceSurface::Cone(_)
                | FaceSurface::Sphere(_)
                | FaceSurface::Torus(_) => continue,
            }
            for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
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
            faces,
            on,
            told: [OnceCell::new(), OnceCell::new()],
        }
    }

    /// The side the faces tell they lie on of their stored loops; `None` where
    /// they say nothing.
    ///
    /// Read off the first planar face on one of `edges`: its stored loop's
    /// Newell normal points along its stored plane normal exactly when an outer
    /// loop winds the face on its left (an inner loop the other way). The stored
    /// normal, not the effective one: a reversed plane traverses its loop the
    /// other way too (see the module documentation). With no such face, read off
    /// any planar face, else off the corners, and only then the same way round
    /// off spline faces. Whether anything is said does not depend on `edges`.
    fn tell(&self, topo: &Topology, edges: &[EdgeId]) -> Result<Option<bool>, CheckError> {
        for (splines, told) in [false, true].into_iter().zip(&self.told) {
            if let Some(left) = self.tell_beside(topo, edges, splines)? {
                return Ok(Some(left));
            }
            let anywhere = match told.get() {
                Some(&known) => known,
                None => *told.get_or_init({
                    let found = self.tell_anywhere(topo, splines)?;
                    move || found
                }),
            };
            if anywhere.is_some() {
                return Ok(anywhere);
            }
        }
        Ok(None)
    }

    /// The side the first flat face on one of `edges` tells.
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
            let face = topo.face(self.faces[k])?;
            if let Some(left) = flat_face_side(topo, face, Some(edges), splines)? {
                return Ok(Some(left));
            }
        }
        Ok(None)
    }

    /// The side the first flat face tells, else the corners.
    fn tell_anywhere(&self, topo: &Topology, splines: bool) -> Result<Option<bool>, CheckError> {
        crate::perf::add_shell_side_steps(self.faces.len());
        for &face in &self.faces {
            if let Some(left) = flat_face_side(topo, topo.face(face)?, None, splines)? {
                return Ok(Some(left));
            }
        }
        corners_wind_left(topo, &self.faces, splines)
    }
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
        if let Some(edges) = on
            && !topo
                .wire(wire)?
                .edges()
                .iter()
                .any(|oriented| edges.contains(&oriented.edge()))
        {
            continue;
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
/// stored `normal`; `None` for a loop with no extent.
fn planar_loop_side(
    topo: &Topology,
    wire: WireId,
    outer: bool,
    normal: Vec3,
) -> Result<Option<bool>, CheckError> {
    let along = crate::util::polygon_normal(&crate::util::wire_polygon(topo, wire)?).dot(normal);
    // A degenerate loop's Newell normal is a placeholder.
    Ok((along.abs() >= 0.5).then_some((along > 0.0) == outer))
}
