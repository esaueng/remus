//! Find the edges a fillet or chamfer names, and the faces a shell or an edit
//! names.
//!
//! A history names edges by geometry, never by a kernel's own order or
//! handles, so the adapter reads the body the way `lupabench.history/2`
//! describes it:
//!
//! - Adjoining faces on one surface count as one face, and adjoining edges
//!   on one curve between the same faces as one edge, however a boolean
//!   split them. A seam is therefore never an edge.
//! - Only sharp edges can be named: those whose two faces meet more than
//!   [`SMOOTH_ANGLE`] from smooth at the middle of the edge.
//! - A selector that names nothing, or whose answer is a near tie that
//!   another kernel could break the other way, is refused at the `select`
//!   stage. So is any selector on a body where a short piece lies on each of
//!   two walls that are not on each other. The adapter never picks for
//!   itself.
//! - A blend carries on along every edge that continues a named one with a
//!   turn of at most [`SMOOTH_ANGLE`].
//!
//! Lines and circles are measured to rounding; the length and centre of any
//! other edge come from an extrapolated polyline. Two spline faces count as
//! one surface when they are equal or Remus recognizes both as the same
//! plane, cylinder, cone, sphere or torus. Pieces cut from a free-form
//! spline stay apart.

use std::collections::{BTreeMap, BTreeSet};

use remus_check::classify::PreparedFaceTrim;
use remus_check::distance::point_to_edge;
use remus_check::properties::PropertiesOptions;
use remus_check::properties::face_integrator::integrate_face;
use remus_geometry::convert::{RecognizedSurface, recognize_surface};
use remus_heal::analysis::surface::surfaces_equivalent;
use remus_math::surfaces::{ConicalSurface, CylindricalSurface, SphericalSurface, ToroidalSurface};
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::VertexId;

use crate::measure::solid_box;
use crate::protocol::{EdgeSelector, FaceSelector, P3};
use crate::replay::{Refusal, SKETCH_TOLERANCE};

/// Faces meeting, or edges turning, by no more than this are smooth,
/// radians.
pub const SMOOTH_ANGLE: f64 = 0.1;
/// Lengths that differ by no more than this are a tie, millimetres.
const TIE: f64 = 1e-6;
/// A candidate behind the best by more than [`TIE`] but less than this could
/// be ordered differently by another kernel, millimetres.
const CLEAR: f64 = 1e-4;
/// Directions within this of each other are one, radians.
const PARALLEL: f64 = 1e-6;
/// How close two surfaces must be to count as one. Looser than the kernel's
/// default because a recognized spline's axis and angle are fitted.
pub(crate) const SAME_SURFACE: Tolerance = Tolerance {
    linear: 1e-6,
    angular: 1e-9,
    relative: 1e-10,
};
/// How far from the origin a body may reach along any axis for its faces to
/// be told apart, millimetres. Up to here its coordinates are rounded by far
/// less than [`TIE`]. Far beyond, a flat wall and a slightly bent one can
/// have the same coordinates.
const REACH: f64 = 1e6;
/// Steps along each edge of a face when asking whether it lies on another
/// face's surface.
const BOUNDARY_SAMPLES: u32 = 8;
/// Chords per spline edge for its length and centre (then twice as many, to
/// extrapolate from).
const CHORDS: u32 = 512;

fn refuse(error: impl std::fmt::Display) -> Refusal {
    Refusal::adapter("select", error)
}

/// The sets of a disjoint-set forest over `0..n`.
struct Sets(Vec<usize>);

impl Sets {
    fn new(n: usize) -> Self {
        Self((0..n).collect())
    }

    fn root(&mut self, mut i: usize) -> usize {
        while self.0[i] != i {
            self.0[i] = self.0[self.0[i]];
            i = self.0[i];
        }
        i
    }

    fn join(&mut self, a: usize, b: usize) {
        let (a, b) = (self.root(a), self.root(b));
        self.0[a.max(b)] = a.min(b);
    }
}

/// One edge of the kernel's body, read once.
struct Piece {
    id: EdgeId,
    /// Its vertices, where parameter `domain.0` and `domain.1` lie.
    ends: [VertexId; 2],
    points: [Point3; 2],
    domain: (f64, f64),
    length: f64,
    centre: Point3,
}

impl Piece {
    fn read(topo: &Topology, id: EdgeId) -> Result<Self, Refusal> {
        let edge = topo.edge(id).map_err(refuse)?;
        let (start, end) = (edge.start(), edge.end());
        let p0 = topo.vertex(start).map_err(refuse)?.point();
        let p1 = topo.vertex(end).map_err(refuse)?.point();
        let domain = edge.domain_with_endpoints(p0, p1);
        let at = |t: f64| edge.curve().evaluate_with_endpoints(t, p0, p1);
        let (length, centre) = match edge.curve() {
            EdgeCurve::Line => ((p1 - p0).length(), p0 + (p1 - p0) * 0.5),
            EdgeCurve::Circle(c) => {
                // An arc's centroid lies on its bisector, at sin(h)/h of the
                // radius for a half-angle h.
                let half = (domain.1 - domain.0).abs() / 2.0;
                let ratio = if half < 1e-8 { 1.0 } else { half.sin() / half };
                let middle = at(f64::midpoint(domain.0, domain.1));
                (
                    2.0 * half * c.radius(),
                    c.center() + (middle - c.center()) * ratio,
                )
            }
            EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_)
            | EdgeCurve::NurbsCurve(_) => {
                let chords = |n: u32| {
                    let (mut length, mut moment) = (0.0, Vec3::new(0.0, 0.0, 0.0));
                    let mut last = at(domain.0);
                    for i in 1..=n {
                        let t =
                            (domain.1 - domain.0).mul_add(f64::from(i) / f64::from(n), domain.0);
                        let next = at(t);
                        let chord = (next - last).length();
                        length += chord;
                        moment += ((last - p0) + (next - p0)) * (0.5 * chord);
                        last = next;
                    }
                    (length, moment)
                };
                // The error of a polyline falls with the square of its
                // chords, so two of them give the limit.
                let ((l1, m1), (l2, m2)) = (chords(CHORDS), chords(2 * CHORDS));
                let length = (4.0 * l2 - l1) / 3.0;
                (length, p0 + (m2 * 4.0 - m1) * (1.0 / (3.0 * length)))
            }
        };
        // A curve may run against its edge.
        let forward = (at(domain.0) - p0).length() <= (at(domain.0) - p1).length();
        let ends = if forward { [start, end] } else { [end, start] };
        Ok(Self {
            id,
            ends,
            points: [p0, p1],
            domain,
            length,
            centre,
        })
    }

    fn curve<'a>(&self, topo: &'a Topology) -> Result<&'a EdgeCurve, Refusal> {
        Ok(topo.edge(self.id).map_err(refuse)?.curve())
    }

    /// The point a `fraction` of the way along, by parameter.
    fn at(&self, topo: &Topology, fraction: f64) -> Result<Point3, Refusal> {
        let t = (self.domain.1 - self.domain.0).mul_add(fraction, self.domain.0);
        let [p0, p1] = self.points;
        Ok(self.curve(topo)?.evaluate_with_endpoints(t, p0, p1))
    }

    /// The unit direction in which the edge leaves its end `side`.
    fn leaving(&self, topo: &Topology, side: usize) -> Result<Vec3, Refusal> {
        let t = [self.domain.0, self.domain.1][side];
        let [p0, p1] = self.points;
        let tangent = self
            .curve(topo)?
            .tangent_with_endpoints(t, p0, p1)
            .normalize()
            .map_err(refuse)?;
        let along = if self.domain.1 >= self.domain.0 {
            tangent
        } else {
            -tangent
        };
        Ok(if side == 0 { along } else { -along })
    }

    /// Its direction when it is straight.
    fn straight(&self, topo: &Topology) -> Result<Option<Vec3>, Refusal> {
        let span = self.points[1] - self.points[0];
        let straight = match self.curve(topo)? {
            EdgeCurve::Line => true,
            EdgeCurve::NurbsCurve(c) => span.normalize().is_ok_and(|d| {
                c.control_points()
                    .iter()
                    .all(|p| (*p - self.points[0]).cross(d).length() <= SKETCH_TOLERANCE)
            }),
            EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => false,
        };
        Ok(if straight {
            span.normalize().ok()
        } else {
            None
        })
    }

    /// The distance from `p`.
    fn distance(&self, topo: &Topology, p: Point3) -> Result<f64, Refusal> {
        // Exact for lines and circles; other curves are searched.
        if let Ok((distance, _)) = point_to_edge(topo, p, self.id) {
            return Ok(distance);
        }
        let gap = |fraction: f64| Ok::<_, Refusal>((self.at(topo, fraction)? - p).length());
        let step = 1.0 / f64::from(CHORDS);
        let mut best = (f64::INFINITY, 0.0);
        for i in 0..=CHORDS {
            let fraction = f64::from(i) * step;
            let distance = gap(fraction)?;
            if distance < best.0 {
                best = (distance, fraction);
            }
        }
        let (mut lo, mut hi) = ((best.1 - step).max(0.0), (best.1 + step).min(1.0));
        for _ in 0..80 {
            let third = (hi - lo) / 3.0;
            if gap(lo + third)? <= gap(hi - third)? {
                hi -= third;
            } else {
                lo += third;
            }
        }
        Ok(gap(f64::midpoint(lo, hi))?.min(best.0))
    }
}

/// The outward unit normal of `face` at `p`, a point on it.
pub(crate) fn outward(topo: &Topology, face: FaceId, p: Point3) -> Result<Vec3, Refusal> {
    let face = topo.face(face).map_err(refuse)?;
    let normal = match face.surface() {
        FaceSurface::Plane { normal, .. } => *normal,
        surface => {
            let (u, v) = surface
                .project_point(p)
                .ok_or_else(|| refuse("a point of an edge does not project onto its face"))?;
            surface.normal(u, v)
        }
    };
    let normal = normal.normalize().map_err(refuse)?;
    Ok(if face.is_reversed() { -normal } else { normal })
}

pub(crate) fn angle(a: Vec3, b: Vec3) -> f64 {
    a.cross(b).length().atan2(a.dot(b))
}

/// The surface a spline face really lies on, when it is one of the simple
/// ones: a revolve by part of a turn, for one, keeps its cones as splines.
pub(crate) fn carrier(surface: &FaceSurface) -> Option<FaceSurface> {
    let FaceSurface::Nurbs(spline) = surface else {
        return Some(surface.clone());
    };
    match recognize_surface(spline, SKETCH_TOLERANCE) {
        RecognizedSurface::Plane { normal, d } => Some(FaceSurface::Plane { normal, d }),
        RecognizedSurface::Cylinder {
            origin,
            axis,
            radius,
        } => CylindricalSurface::new(origin, axis, radius)
            .ok()
            .map(FaceSurface::Cylinder),
        RecognizedSurface::Sphere { center, radius } => SphericalSurface::new(center, radius)
            .ok()
            .map(FaceSurface::Sphere),
        RecognizedSurface::Cone {
            apex,
            axis,
            half_angle,
        } => ConicalSurface::new(apex, axis, half_angle)
            .ok()
            .map(FaceSurface::Cone),
        RecognizedSurface::Torus {
            center,
            axis,
            major_radius,
            minor_radius,
        } => ToroidalSurface::with_axis(center, major_radius, minor_radius, axis)
            .ok()
            .map(FaceSurface::Torus),
        RecognizedSurface::NotRecognized => None,
    }
}

/// Whether two surfaces are both cylinders or cones, turned about one axis.
fn coaxial(a: &FaceSurface, b: &FaceSurface) -> bool {
    let axis = |surface: &FaceSurface| match surface {
        FaceSurface::Cylinder(c) => Some((c.origin(), c.axis())),
        FaceSurface::Cone(c) => Some((c.apex(), c.axis())),
        _ => None,
    };
    let (Some((p, d)), Some((q, e))) = (axis(a), axis(b)) else {
        return false;
    };
    d.dot(e).abs() > 1.0 - SAME_SURFACE.angular && (q - p).cross(d).length() < SAME_SURFACE.linear
}

/// A face and the surface it lies on, when that is one of the simple ones.
struct Lying {
    face: FaceId,
    carrier: Option<FaceSurface>,
    /// Its first vertex in space, from which a plane is measured. Where Remus
    /// measures it from depends on where the outline starts, and with it the
    /// rounding.
    corner: Point3,
}

impl Lying {
    fn read(topo: &Topology, face: FaceId) -> Result<Self, Refusal> {
        let lying = topo.face(face).map_err(refuse)?;
        let mut corner: Option<Point3> = None;
        for wire in std::iter::once(lying.outer_wire()).chain(lying.inner_wires().iter().copied()) {
            for used in topo.wire(wire).map_err(refuse)?.edges() {
                // Both ends, since an edge may be used against its direction.
                let edge = topo.edge(used.edge()).map_err(refuse)?;
                for end in [edge.start(), edge.end()] {
                    let p = topo.vertex(end).map_err(refuse)?.point();
                    if corner.is_none_or(|first| in_order(p, first).is_lt()) {
                        corner = Some(p);
                    }
                }
            }
        }
        Ok(Self {
            face,
            carrier: carrier(lying.surface()),
            // Only a closed surface could have no edges, and no plane is one.
            corner: corner.unwrap_or(Point3::new(0.0, 0.0, 0.0)),
        })
    }

    /// How far `p` lies from `carrier`, the surface of this face.
    fn off(&self, carrier: &FaceSurface, p: Point3) -> f64 {
        if let FaceSurface::Plane { normal, .. } = carrier {
            return (p - self.corner).dot(*normal).abs() / normal.length();
        }
        carrier
            .project_point(p)
            .and_then(|(u, v)| carrier.evaluate(u, v))
            .map_or(f64::INFINITY, |on| (on - p).length())
    }

    /// Whether the boundary of `face` lies on `carrier`, the surface of this
    /// one, to [`TIE`]. A straight edge lies on a plane when its ends do; any
    /// other is looked at in [`BOUNDARY_SAMPLES`] steps.
    fn bears(&self, topo: &Topology, carrier: &FaceSurface, face: FaceId) -> Result<bool, Refusal> {
        let flat = matches!(carrier, FaceSurface::Plane { .. });
        let on = |p: Point3| self.off(carrier, p) <= TIE;
        let face = topo.face(face).map_err(refuse)?;
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for used in topo.wire(wire).map_err(refuse)?.edges() {
                let edge = topo.edge(used.edge()).map_err(refuse)?;
                let p0 = topo.vertex(edge.start()).map_err(refuse)?.point();
                let p1 = topo.vertex(edge.end()).map_err(refuse)?.point();
                let held = if flat && matches!(edge.curve(), EdgeCurve::Line) {
                    on(p0) && on(p1)
                } else {
                    let (t0, t1) = edge.domain_with_endpoints(p0, p1);
                    (0..=BOUNDARY_SAMPLES).all(|i| {
                        let t = (t1 - t0).mul_add(f64::from(i) / f64::from(BOUNDARY_SAMPLES), t0);
                        on(edge.curve().evaluate_with_endpoints(t, p0, p1))
                    })
                };
                if !held {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// Whether the surface of this face holds `other` to [`TIE`].
    ///
    /// Two planes that differ, or two cylinders or cones about one axis, meet
    /// in no more than a line or a circle, so one that holds the boundary of
    /// a face holds the face. Any other two surfaces must be equal to begin
    /// with.
    fn holds(&self, topo: &Topology, other: &Self) -> Result<bool, Refusal> {
        let surface = |face: FaceId| topo.face(face).map(Face::surface).map_err(refuse);
        if let (FaceSurface::Nurbs(a), FaceSurface::Nurbs(b)) =
            (surface(self.face)?, surface(other.face)?)
            && a == b
        {
            return Ok(true);
        }
        let (Some(a), Some(b)) = (&self.carrier, &other.carrier) else {
            return Ok(false);
        };
        let planes = matches!(
            (a, b),
            (FaceSurface::Plane { .. }, FaceSurface::Plane { .. })
        );
        let alike = planes || coaxial(a, b) || surfaces_equivalent(a, b, &SAME_SURFACE);
        Ok(alike && self.bears(topo, a, other.face)?)
    }
}

/// The faces that count as one, given the pairs that go on from each other
/// across an edge.
///
/// Faces are one when the surface of one of them holds them all to [`TIE`].
/// Their directions at the edge would not tell, since two walls that bend by
/// less than can be measured there still part further along. The surface of
/// any of them will do, because that of a very short piece says little about
/// a long one.
///
/// So each face's surface holds a group, and the largest groups are the
/// faces the format means, whatever order Remus lists them in. Where two of
/// those overlap, a short piece lies on each of two walls that are not on
/// each other. The format does not say which it belongs to, and the edges
/// and their centres depend on it, so such a body is refused.
fn one_surface(
    topo: &Topology,
    faces: &[FaceId],
    pairs: &BTreeSet<(usize, usize)>,
) -> Result<Sets, Refusal> {
    let lying = faces
        .iter()
        .map(|&face| Lying::read(topo, face))
        .collect::<Result<Vec<_>, _>>()?;
    let mut beside = vec![Vec::new(); faces.len()];
    for &(a, b) in pairs {
        beside[a].push(b);
        beside[b].push(a);
    }
    let mut held = BTreeSet::new();
    for (index, one) in lying.iter().enumerate() {
        let mut group = BTreeSet::from([index]);
        let mut ahead = vec![index];
        while let Some(at) = ahead.pop() {
            for &next in &beside[at] {
                if !group.contains(&next) && one.holds(topo, &lying[next])? {
                    group.insert(next);
                    ahead.push(next);
                }
            }
        }
        held.insert(group);
    }

    // Largest first, a group is either inside one already taken or new.
    let mut held: Vec<BTreeSet<usize>> = held.into_iter().collect();
    held.sort_by_key(|group| std::cmp::Reverse(group.len()));
    let mut sets = Sets::new(faces.len());
    let mut taken: Vec<Option<usize>> = vec![None; faces.len()];
    for (number, group) in held.iter().enumerate() {
        let owners: BTreeSet<Option<usize>> = group.iter().map(|&face| taken[face]).collect();
        match owners.iter().copied().collect::<Vec<_>>()[..] {
            [None] => {}
            // Every face a group has taken is in it, so this one is inside.
            [Some(_)] => continue,
            _ => {
                return Err(refuse(
                    "ambiguous: a face lies on each of two others that are not on one surface",
                ));
            }
        }
        let mut members = group.iter().copied();
        if let Some(first) = members.next() {
            taken[first] = Some(number);
            for face in members {
                taken[face] = Some(number);
                sets.join(first, face);
            }
        }
    }
    Ok(sets)
}

/// One sharp edge: the pieces the kernel keeps it in.
struct Sharp {
    /// Indices into [`Body::pieces`].
    pieces: Vec<usize>,
    /// The faces it lies between, as indices of face groups.
    between: Vec<usize>,
    centre: Point3,
    /// The directions it runs in, see [`directions`].
    directions: Vec<Vec3>,
}

/// A body's faces and sharp edges, as selectors see them.
struct Body {
    pieces: Vec<Piece>,
    /// The faces on each surface.
    groups: Vec<Vec<FaceId>>,
    edges: Vec<Sharp>,
}

impl Body {
    /// A body whose faces can be told apart.
    fn within_reach(topo: &Topology, solid: SolidId) -> Result<Self, Refusal> {
        // The box as it is reported, the reach of the body to within rounding.
        let reach = solid_box(topo, solid).map_err(refuse)?;
        if reach.min.iter().chain(&reach.max).any(|c| c.abs() > REACH) {
            return Err(refuse(format!(
                "the body reaches more than {REACH} mm from the origin, too far to tell its faces apart"
            )));
        }
        Self::read(topo, solid)
    }

    fn read(topo: &Topology, solid: SolidId) -> Result<Self, Refusal> {
        let faces = solid_faces(topo, solid).map_err(refuse)?;
        let mut around: BTreeMap<EdgeId, BTreeSet<usize>> = BTreeMap::new();
        for (index, &face) in faces.iter().enumerate() {
            let face = topo.face(face).map_err(refuse)?;
            for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                for used in topo.wire(wire).map_err(refuse)?.edges() {
                    around.entry(used.edge()).or_default().insert(index);
                }
            }
        }

        let mut pieces = Vec::new();
        let mut going_on = BTreeSet::new();
        for id in solid_edges(topo, solid).map_err(refuse)? {
            let piece = Piece::read(topo, id)?;
            // A pole or apex kept as an edge has no length and no middle.
            if piece.length <= SKETCH_TOLERANCE {
                continue;
            }
            let beside: Vec<usize> = around.get(&id).into_iter().flatten().copied().collect();
            for (i, &a) in beside.iter().enumerate() {
                for &b in &beside[i + 1..] {
                    let p = piece.at(topo, 0.5)?;
                    if angle(outward(topo, faces[a], p)?, outward(topo, faces[b], p)?)
                        <= SMOOTH_ANGLE
                    {
                        going_on.insert((a, b));
                    }
                }
            }
            pieces.push(piece);
        }
        let mut same_surface = one_surface(topo, &faces, &going_on)?;
        let mut numbers = BTreeMap::new();
        let mut groups: Vec<Vec<FaceId>> = Vec::new();
        let mut group_of = Vec::with_capacity(faces.len());
        for (index, &face) in faces.iter().enumerate() {
            let number = *numbers.entry(same_surface.root(index)).or_insert_with(|| {
                groups.push(Vec::new());
                groups.len() - 1
            });
            groups[number].push(face);
            group_of.push(number);
        }

        // Edges on one curve between the same faces are one edge. Two
        // surfaces that cross meet along a single smooth curve near any
        // point of it, so edges between the same two that carry on from each
        // other lie on one curve, whatever form the kernel keeps them in.
        let between: Vec<BTreeSet<usize>> = pieces
            .iter()
            .map(|piece| {
                around
                    .get(&piece.id)
                    .into_iter()
                    .flatten()
                    .map(|&face| group_of[face])
                    .collect()
            })
            .collect();
        let mut meeting: BTreeMap<VertexId, Vec<(usize, usize)>> = BTreeMap::new();
        for (index, piece) in pieces.iter().enumerate() {
            if between[index].len() > 1 {
                for side in 0..2 {
                    meeting
                        .entry(piece.ends[side])
                        .or_default()
                        .push((index, side));
                }
            }
        }
        let mut same_edge = Sets::new(pieces.len());
        for ends in meeting.values() {
            for (i, &(a, side_a)) in ends.iter().enumerate() {
                for &(b, side_b) in &ends[i + 1..] {
                    if a != b
                        && between[a] == between[b]
                        && angle(
                            pieces[a].leaving(topo, side_a)?,
                            -pieces[b].leaving(topo, side_b)?,
                        ) <= SMOOTH_ANGLE
                    {
                        same_edge.join(a, b);
                    }
                }
            }
        }
        let mut whole: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for index in 0..pieces.len() {
            if between[index].len() > 1 {
                whole.entry(same_edge.root(index)).or_default().push(index);
            }
        }

        let mut edges = Vec::new();
        for members in whole.into_values() {
            // Measured in an order of their own, not in the kernel's.
            let mut ordered = members.clone();
            ordered.sort_by(|&a, &b| in_order(pieces[a].centre, pieces[b].centre));
            let (middle, fraction) = middle(topo, &pieces, &ordered)?;
            let piece = &pieces[middle];
            let p = piece.at(topo, fraction)?;
            let beside: Vec<usize> = around[&piece.id].iter().copied().collect();
            // Where more than two faces meet the body pinches itself: never
            // smooth.
            if let [a, b] = beside[..]
                && angle(outward(topo, faces[a], p)?, outward(topo, faces[b], p)?) <= SMOOTH_ANGLE
            {
                continue;
            }
            let length: f64 = ordered.iter().map(|&m| pieces[m].length).sum();
            let origin = piece.centre;
            let moment = ordered
                .iter()
                .map(|&m| (pieces[m].centre - origin) * pieces[m].length)
                .fold(Vec3::new(0.0, 0.0, 0.0), |a, b| a + b);
            edges.push(Sharp {
                centre: origin + moment * (1.0 / length),
                directions: directions(topo, &pieces, &ordered)?,
                between: between[middle].iter().copied().collect(),
                pieces: members,
            });
        }
        Ok(Self {
            pieces,
            groups,
            edges,
        })
    }

    /// The edges one selector names.
    fn named(&self, topo: &Topology, selector: &EdgeSelector) -> Result<BTreeSet<usize>, Refusal> {
        let found: BTreeSet<usize> = match selector {
            EdgeSelector::All => (0..self.edges.len()).collect(),
            EdgeSelector::Through { point } => {
                let p = position(point)?;
                let mut found = BTreeSet::new();
                for (index, edge) in self.edges.iter().enumerate() {
                    for &piece in &edge.pieces {
                        if self.pieces[piece].distance(topo, p)? <= TIE {
                            found.insert(index);
                        }
                    }
                }
                only_one(found)?
            }
            EdgeSelector::Nearest { point } => {
                let p = position(point)?;
                let reach: Vec<f64> = self
                    .edges
                    .iter()
                    .map(|edge| -(edge.centre - p).length())
                    .collect();
                only_one(farthest(&reach)?)?
            }
            EdgeSelector::Parallel { direction } => {
                let d = unit(direction)?;
                let mut found = BTreeSet::new();
                for (index, edge) in self.edges.iter().enumerate() {
                    let along = |run: &&Vec3| run.cross(d).length() <= PARALLEL;
                    let count = edge.directions.iter().filter(along).count();
                    if count > 0 && count < edge.directions.len() {
                        return Err(refuse(
                            "ambiguous: an edge in pieces is parallel to the direction only in part",
                        ));
                    }
                    if count > 0 {
                        found.insert(index);
                    }
                }
                found
            }
            EdgeSelector::Extreme { direction } => {
                let d = unit(direction)?;
                let reach: Vec<f64> = self
                    .edges
                    .iter()
                    .map(|edge| along(edge.centre, d))
                    .collect();
                farthest(&reach)?
            }
            EdgeSelector::Face { direction } => {
                let d = unit(direction)?;
                let faces = farthest(&self.reach(topo, d)?)?;
                self.edges
                    .iter()
                    .enumerate()
                    .filter(|(_, edge)| edge.between.iter().any(|face| faces.contains(face)))
                    .map(|(index, _)| index)
                    .collect()
            }
        };
        if found.is_empty() {
            return Err(refuse(format!("{selector:?} names no sharp edge")));
        }
        Ok(found)
    }

    /// The faces one selector names, as indices of face groups.
    fn named_faces(
        &self,
        topo: &Topology,
        selector: &FaceSelector,
    ) -> Result<BTreeSet<usize>, Refusal> {
        let found = match selector {
            FaceSelector::Through { point } => {
                let p = position(point)?;
                let mut found = BTreeSet::new();
                for (index, group) in self.groups.iter().enumerate() {
                    for &face in group {
                        if passes_through(topo, face, p)? {
                            found.insert(index);
                            break;
                        }
                    }
                }
                if found.len() > 1 {
                    return Err(refuse(format!(
                        "ambiguous: the point names {} faces",
                        found.len()
                    )));
                }
                found
            }
            FaceSelector::Extreme { direction } => farthest(&self.reach(topo, unit(direction)?)?)?,
        };
        if found.is_empty() {
            return Err(refuse(format!("{selector:?} names no face")));
        }
        Ok(found)
    }

    /// How far the centre of each face lies along `d`.
    fn reach(&self, topo: &Topology, d: Vec3) -> Result<Vec<f64>, Refusal> {
        self.groups
            .iter()
            .map(|group| Ok(along(face_centre(topo, group)?, d)))
            .collect()
    }

    /// The ends of sharp edges at each vertex: which edge, and the direction
    /// it leaves in.
    fn meeting(&self, topo: &Topology) -> Result<Vec<Vec<(usize, Vec3)>>, Refusal> {
        let mut meeting: BTreeMap<VertexId, Vec<(usize, Vec3)>> = BTreeMap::new();
        for (index, edge) in self.edges.iter().enumerate() {
            for &piece in &edge.pieces {
                for side in 0..2 {
                    meeting
                        .entry(self.pieces[piece].ends[side])
                        .or_default()
                        .push((index, self.pieces[piece].leaving(topo, side)?));
                }
            }
        }
        Ok(meeting.into_values().collect())
    }

    /// `chosen` and every sharp edge that carries on from one of them.
    fn carried_on(
        &self,
        meeting: &[Vec<(usize, Vec3)>],
        chosen: &BTreeSet<usize>,
    ) -> BTreeSet<usize> {
        let mut runs = Sets::new(self.edges.len());
        for ends in meeting {
            for (i, &(a, da)) in ends.iter().enumerate() {
                for &(b, db) in &ends[i + 1..] {
                    if carries_on(da, db) {
                        runs.join(a, b);
                    }
                }
            }
        }
        let roots: BTreeSet<usize> = chosen.iter().map(|&edge| runs.root(edge)).collect();
        (0..self.edges.len())
            .filter(|&edge| roots.contains(&runs.root(edge)))
            .collect()
    }
}

/// Whether edges that leave a vertex in the directions `a` and `b` are one
/// run through it.
fn carries_on(a: Vec3, b: Vec3) -> bool {
    angle(a, -b) <= SMOOTH_ANGLE
}

/// Whether two of the `chosen` edges turn a corner at a vertex where another
/// sharp edge stays as it is.
fn corner_beside_a_sharp_edge(ends: &[(usize, Vec3)], chosen: &BTreeSet<usize>) -> bool {
    let (blended, sharp): (Vec<_>, Vec<_>) =
        ends.iter().partition(|(edge, _)| chosen.contains(edge));
    !sharp.is_empty()
        && blended
            .iter()
            .enumerate()
            .any(|(i, &&(_, a))| blended[i + 1..].iter().any(|&&(_, b)| !carries_on(a, b)))
}

/// By `x`, then `y`, then `z`.
fn in_order(a: Point3, b: Point3) -> std::cmp::Ordering {
    a.x()
        .total_cmp(&b.x())
        .then(a.y().total_cmp(&b.y()))
        .then(a.z().total_cmp(&b.z()))
}

/// The directions in which the edge made of `members` runs: none when any of
/// them is curved, and one when all lie on the line from end to end to
/// [`TIE`]. Otherwise it is a chain with slight bends, which runs in the
/// direction of each of them and in that from end to end.
fn directions(topo: &Topology, pieces: &[Piece], members: &[usize]) -> Result<Vec<Vec3>, Refusal> {
    let mut runs = Vec::with_capacity(members.len() + 1);
    let mut ends: BTreeMap<VertexId, (usize, Point3)> = BTreeMap::new();
    for &m in members {
        let Some(along) = pieces[m].straight(topo)? else {
            return Ok(Vec::new());
        };
        runs.push(along);
        let edge = topo.edge(pieces[m].id).map_err(refuse)?;
        for (vertex, point) in [edge.start(), edge.end()].into_iter().zip(pieces[m].points) {
            ends.entry(vertex).or_insert((0, point)).0 += 1;
        }
    }
    if members.len() == 1 {
        return Ok(runs);
    }
    let mut open: Vec<Point3> = ends
        .values()
        .filter_map(|&(count, point)| (count == 1).then_some(point))
        .collect();
    // From the same end wherever the outline starts, for the same rounding.
    open.sort_by(|&a, &b| in_order(a, b));
    if let [a, b] = open[..] {
        let whole = (b - a).normalize().map_err(refuse)?;
        let on_it = |&(_, p): &(usize, Point3)| (p - a).cross(whole).length() <= TIE;
        if ends.values().all(on_it) {
            return Ok(vec![whole]);
        }
        runs.push(whole);
    }
    Ok(runs)
}

/// The piece that holds the middle of the edge made of `members`, and how
/// far along that piece it lies.
fn middle(topo: &Topology, pieces: &[Piece], members: &[usize]) -> Result<(usize, f64), Refusal> {
    let mut ends: BTreeMap<VertexId, usize> = BTreeMap::new();
    for &m in members {
        for end in pieces[m].ends {
            *ends.entry(end).or_default() += 1;
        }
    }
    // An open edge is walked from one of its ends, a closed one from any
    // vertex: the first of them in space, so that it is always the same.
    let open = ends.values().any(|&count| count == 1);
    let mut starts = Vec::new();
    for (&vertex, &count) in &ends {
        if !open || count == 1 {
            starts.push((topo.vertex(vertex).map_err(refuse)?.point(), vertex));
        }
    }
    let mut at = starts
        .into_iter()
        .min_by(|a, b| in_order(a.0, b.0))
        .map_or(pieces[members[0]].ends[0], |(_, vertex)| vertex);
    let mut left = members.iter().map(|&m| pieces[m].length).sum::<f64>() / 2.0;
    let mut ahead: Vec<usize> = members.to_vec();
    while let Some(position) = ahead.iter().position(|&m| pieces[m].ends.contains(&at)) {
        let m = ahead.remove(position);
        let piece = &pieces[m];
        let forward = piece.ends[0] == at;
        if left <= piece.length || ahead.is_empty() {
            let fraction = (left / piece.length).clamp(0.0, 1.0);
            return Ok((m, if forward { fraction } else { 1.0 - fraction }));
        }
        left -= piece.length;
        at = piece.ends[usize::from(forward)];
    }
    Ok((members[0], 0.5))
}

/// The centroid by area of the faces on one surface.
pub(crate) fn face_centre(topo: &Topology, faces: &[FaceId]) -> Result<Point3, Refusal> {
    let order = PropertiesOptions::default().gauss_order;
    let (mut area, mut moment) = (0.0, Vec3::new(0.0, 0.0, 0.0));
    for &face in faces {
        let part = integrate_face(topo, face, order).map_err(refuse)?;
        area += part.area;
        moment += Vec3::new(part.centroid_x, part.centroid_y, part.centroid_z);
    }
    if area.is_finite() && area > 0.0 {
        Ok(Point3::new(0.0, 0.0, 0.0) + moment * (1.0 / area))
    } else {
        Err(refuse(format!("a face of area {area}")))
    }
}

fn along(p: Point3, d: Vec3) -> f64 {
    (p - Point3::new(0.0, 0.0, 0.0)).dot(d)
}

fn position(p: &P3) -> Result<Point3, Refusal> {
    if p.iter().all(|c| c.is_finite()) {
        Ok(Point3::new(p[0], p[1], p[2]))
    } else {
        Err(refuse("a point that is not finite"))
    }
}

fn unit(d: &P3) -> Result<Vec3, Refusal> {
    let v = Vec3::new(d[0], d[1], d[2]);
    if (v.length() - 1.0).abs() <= PARALLEL {
        v.normalize().map_err(refuse)
    } else {
        Err(refuse(format!("direction {d:?} is not a unit vector")))
    }
}

/// The indices of the greatest values, ties included.
fn farthest(reach: &[f64]) -> Result<BTreeSet<usize>, Refusal> {
    let best = reach.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let mut found = BTreeSet::new();
    for (index, value) in reach.iter().enumerate() {
        let behind = best - value;
        if behind <= TIE {
            found.insert(index);
        } else if behind < CLEAR {
            return Err(refuse(format!(
                "ambiguous: a candidate is only {behind:e} mm behind the best"
            )));
        }
    }
    Ok(found)
}

fn only_one(found: BTreeSet<usize>) -> Result<BTreeSet<usize>, Refusal> {
    if found.len() > 1 {
        Err(refuse(format!(
            "ambiguous: the point names {} edges",
            found.len()
        )))
    } else {
        Ok(found)
    }
}

/// Whether `face` passes within [`TIE`] of `p`.
fn passes_through(topo: &Topology, face: FaceId, p: Point3) -> Result<bool, Refusal> {
    let lying = Lying::read(topo, face)?;
    let used = topo.face(face).map_err(refuse)?;
    let off = match &lying.carrier {
        Some(carrier) => lying.off(carrier, p),
        None => lying.off(used.surface(), p),
    };
    if off > TIE {
        return Ok(false);
    }
    // At an edge rounding decides on which side of it a point lies.
    for wire in std::iter::once(used.outer_wire()).chain(used.inner_wires().iter().copied()) {
        for edge in topo.wire(wire).map_err(refuse)?.edges() {
            if Piece::read(topo, edge.edge())?.distance(topo, p)? <= TIE {
                return Ok(true);
            }
        }
    }
    PreparedFaceTrim::new(topo, face)
        .and_then(|trim| trim.contains(p))
        .map_err(refuse)
}

/// The edges a blend is made on.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Selection {
    /// The kernel's edges.
    pub edges: Vec<EdgeId>,
    /// Whether two runs of the blend meet at a corner whose other edge stays
    /// sharp. Both then run on until they meet, with no rounding between
    /// them.
    pub mitred: bool,
}

/// The edges of `solid` that `selectors` name together, with every edge that
/// carries on from them.
///
/// # Errors
///
/// A refusal at the `select` stage when a selector names nothing or could
/// be read two ways, or when the body cannot be measured.
pub fn select(
    topo: &Topology,
    solid: SolidId,
    selectors: &[EdgeSelector],
) -> Result<Selection, Refusal> {
    if selectors.is_empty() {
        return Err(refuse("no edges are selected"));
    }
    let body = Body::within_reach(topo, solid)?;
    let mut chosen = BTreeSet::new();
    for selector in selectors {
        chosen.extend(body.named(topo, selector)?);
    }
    let meeting = body.meeting(topo)?;
    let chosen = body.carried_on(&meeting, &chosen);
    Ok(Selection {
        mitred: meeting
            .iter()
            .any(|ends| corner_beside_a_sharp_edge(ends, &chosen)),
        edges: chosen
            .iter()
            .flat_map(|&edge| &body.edges[edge].pieces)
            .map(|&piece| body.pieces[piece].id)
            .collect(),
    })
}

/// The faces of `solid` that `selectors` name together, those on one surface
/// as one: the kernel's faces of each. None when there is no selector.
///
/// # Errors
///
/// As [`select`].
pub fn select_faces(
    topo: &Topology,
    solid: SolidId,
    selectors: &[FaceSelector],
) -> Result<Vec<Vec<FaceId>>, Refusal> {
    if selectors.is_empty() {
        return Ok(Vec::new());
    }
    let body = Body::within_reach(topo, solid)?;
    let mut chosen = BTreeSet::new();
    for selector in selectors {
        chosen.extend(body.named_faces(topo, selector)?);
    }
    Ok(chosen
        .into_iter()
        .map(|group| body.groups[group].clone())
        .collect())
}

/// All faces of `solid`, those on one surface as one.
pub(crate) fn whole_faces(topo: &Topology, solid: SolidId) -> Result<Vec<Vec<FaceId>>, Refusal> {
    Ok(Body::read(topo, solid)?.groups)
}
