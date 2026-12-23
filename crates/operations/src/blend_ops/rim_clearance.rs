//! Clearance of a circular rim's band from the rest of the body.
//!
//! The rim builders measure the plate's other loops and the wall's length, so
//! a band that passes both joins its two supports cleanly. Neither says what
//! else lies near the rim: a pocket milled in from the side under a bore's
//! mouth, a shelf over a post's foot, or the band of another rim. The band
//! then runs through that face, and the shell still closes and validates.
//!
//! The material such a blend takes away or fills in is a ring. In the half
//! plane through the axis it lies between the rim's corner and the band: the
//! triangle under a chamfer's straight generator, and under a fillet's arc
//! the part of that triangle outside the ball. Nothing but the two supports
//! may reach into the ring. A face that does must cross the band, for the
//! rest of the ring's boundary lies in the supports, and a face lying wholly
//! inside would be loose in the body.
//!
//! The ring is searched for each face by halving cells: a cell whose ball the
//! face stays out of holds none of it, and a nearest point of the face inside
//! the ring is a crossing. A crossing is a point of the face itself, so a
//! blend is never refused on an estimate. A cell that stays unsettled down to
//! [`FINEST`] of the ring, as where a face only touches it, proves nothing;
//! see [`refuse_rim_band_crossings`] for when that is refused as well.
//!
//! A face that only touches the ring would take every query the search has and
//! still settle nothing. So a search that does not end at once also holds the
//! face against the ring in pieces, by the control points that bound them (see
//! [`cover`]). Where that proves that no point of the face lies inside, there
//! is no crossing left to search for.

mod cover;
#[cfg(test)]
mod cover_tests;

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_blend::BlendResult;
use remus_check::CheckError;
use remus_check::classify::BodyShells;
use remus_check::distance::face_bounds::{edge_span_bound, face_bound};
use remus_check::distance::{point_to_face, point_to_face_of};
use remus_math::aabb::Aabb3;
use remus_math::det_hash::DetHashMap;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::wire::OrientedEdge;

use crate::OperationsError;
use cover::Cover;

/// How far into the ring a point must lie to cross it, relative to the ring's
/// thinner side: past the rounding of a nearest point, far below any real
/// overlap.
const DEPTH: f64 = 1e-5;
/// The size, relative to the ring's thinner side, at which a cell is left
/// unsettled.
const FINEST: f64 = 1e-4;
/// Distance queries one face may take before it is left unsettled.
const QUERIES: usize = 1 << 13;
/// The queries at which a search is held against the face's cover.
const PROOFS: [usize; 3] = [4, 32, 256];
/// Two directions are the same axis within this sine.
const PARALLEL: f64 = 1e-9;

/// Refuse a result in which another face runs through a circular rim's band.
///
/// Every band is held to that. Around a cylinder, the band of a whole rim whose
/// contact runs outward by the cylinder's radius or more also has to be proven
/// clear: that range has no walker behind it, so a face that cannot be settled
/// refuses it. The band of a partial rim is not held to the second rule: the
/// faces it ends on lie against the ends of its ring and never settle.
///
/// # Errors
///
/// [`OperationsError::PostconditionFailed`] naming the face, or the error of a
/// failed topology lookup.
pub(super) fn refuse_rim_band_crossings(
    topo: &Topology,
    operation: &'static str,
    result: &BlendResult,
) -> Result<(), OperationsError> {
    let verdict = refuse_crossings(topo, operation, result, Covers::default());
    #[cfg(test)]
    cover_tests::compare(topo, operation, result);
    verdict
}

/// [`refuse_rim_band_crossings`] with the covers read so far.
fn refuse_crossings(
    topo: &Topology,
    operation: &'static str,
    result: &BlendResult,
    mut covers: Covers,
) -> Result<(), OperationsError> {
    let Some(origins) = &result.face_origins else {
        return Ok(());
    };
    let mut rings = Vec::new();
    for (band, bases) in &origins.created {
        let &[first, second] = bases.as_slice() else {
            continue;
        };
        for (plate, wall) in [(first, second), (second, first)] {
            for ring in Ring::all_of(topo, *band, plate, wall)? {
                // The supports as the result carries them.
                let supports: Vec<FaceId> = origins
                    .survived
                    .iter()
                    .filter(|(input, _)| *input == plate || *input == wall)
                    .map(|&(_, output)| output)
                    .collect();
                rings.push((*band, supports, ring));
            }
        }
    }
    if rings.is_empty() {
        return Ok(());
    }

    covers.body = Some(BodyShells::of_solid(result.solid));
    let mut faces = Vec::new();
    for face in solid_faces(topo, result.solid)? {
        faces.push((face, loose_bound(topo, face)?));
    }
    for (band, supports, ring) in rings {
        let ends = ends_of(topo, band, &supports, &faces)?;
        let Some(ring) = ring.between(topo, &ends, &mut covers) else {
            continue;
        };
        let bound = ring.bound();
        for (face, face_bound) in &faces {
            if *face == band
                || supports.contains(face)
                || ends.contains(face)
                || face_bound.is_some_and(|b| !b.intersects(bound))
            {
                continue;
            }
            let must_be_clear = ring.wide && ring.sweep.is_none();
            let crossing = match ring.reached_by(topo, *face, must_be_clear, &mut covers) {
                Reach::Clear => continue,
                Reach::Unsettled if !must_be_clear => continue,
                Reach::Unsettled => "is not proven clear of",
                Reach::Crosses(_) => "runs through",
            };
            return Err(OperationsError::PostconditionFailed {
                operation,
                error_count: 1,
                summary: format!(
                    "face {} {crossing} the band of a circular rim",
                    face.index()
                ),
            });
        }
    }
    Ok(())
}

/// The covers of the faces read so far; `None` for one that has none.
#[derive(Default)]
struct Covers {
    /// The body whose faces are read.
    body: Option<BodyShells>,
    read: DetHashMap<FaceId, Option<Cover>>,
    /// Leave every face to the search, as if none could be read.
    #[cfg(test)]
    unread: bool,
}

impl Covers {
    /// Whether a query of `face` may answer with a point that crosses `ring`;
    /// `false` is proven, at the cost of at most about `effort` queries.
    fn may_enter(&mut self, topo: &Topology, face: FaceId, ring: &Ring, effort: usize) -> bool {
        #[cfg(test)]
        if self.unread {
            return true;
        }
        self.read
            .entry(face)
            .or_insert_with(|| Cover::of(topo, face).ok().flatten())
            .as_ref()
            .is_none_or(|cover| {
                let depth = DEPTH * ring.thinner_side();
                cover.may_enter(topo, self.body.as_ref(), ring, depth, effort)
            })
    }
}

/// The faces a band ends on: those that share an edge with it and are not its
/// supports. A whole rim's band has none.
fn ends_of(
    topo: &Topology,
    band: FaceId,
    supports: &[FaceId],
    faces: &[(FaceId, Option<Aabb3>)],
) -> Result<Vec<FaceId>, OperationsError> {
    let edges_of = |face: FaceId| -> Result<Vec<EdgeId>, OperationsError> {
        let face = topo.face(face)?;
        let mut edges = Vec::new();
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            edges.extend(topo.wire(wire)?.edges().iter().map(OrientedEdge::edge));
        }
        Ok(edges)
    };
    let own = edges_of(band)?;
    let mut ends = Vec::new();
    for &(face, _) in faces {
        if face != band
            && !supports.contains(&face)
            && edges_of(face)?.iter().any(|edge| own.contains(edge))
        {
            ends.push(face);
        }
    }
    Ok(ends)
}

/// The point of a face, of `body` where one is named, nearest to `point`, and
/// how far it is.
fn nearest(
    topo: &Topology,
    body: Option<&BodyShells>,
    point: Point3,
    face: FaceId,
) -> Result<Option<(f64, Point3)>, CheckError> {
    #[cfg(test)]
    cover_tests::count_query();
    match body {
        Some(body) => point_to_face_of(
            topo,
            body,
            point,
            face,
            remus_check::distance::DistanceOptions::default(),
        ),
        None => point_to_face(topo, point, face),
    }
}

/// What a search of a ring for one face found.
#[derive(Debug, Clone, Copy)]
enum Reach {
    /// The face stays out of the ring.
    Clear,
    /// This point of the face lies inside the ring.
    Crosses(Point3),
    /// Neither was shown.
    Unsettled,
}

/// A point of the half plane through the axis: out from the axis, along it.
type Meridian = [f64; 2];

/// The ring between a rim's corner and its band; see the module docs.
struct Ring {
    frame: Frame,
    /// The rim's corner and the band's contacts on the plate and the wall.
    corners: [Meridian; 3],
    /// A fillet's ball in the half plane.
    ball: Option<(Meridian, f64)>,
    /// Where the band starts and how far it turns, unless it is a full turn.
    sweep: Option<(f64, f64)>,
    /// The contact runs outward by the cylinder's radius or more.
    wide: bool,
}

/// A stretch of a band's boundary that runs round the axis at one distance
/// and height, whatever curve it is stored as.
struct Arc {
    at: Meridian,
    /// Where it starts, turning with the axis, and how far it goes.
    start: f64,
    sweep: f64,
}

impl Arc {
    /// `edge` as an arc about the axis, or `None` if it is anything else.
    fn of(topo: &Topology, edge: EdgeId, frame: &Frame) -> Result<Option<Self>, OperationsError> {
        const STEPS: u32 = 16;
        let edge = topo.edge(edge)?;
        let Ok((t0, t1)) = edge.strict_domain() else {
            return Ok(None);
        };
        let start = topo.vertex(edge.start())?.point();
        let end = topo.vertex(edge.end())?.point();
        let place = |i: u32| {
            let t = t0 + (t1 - t0) * f64::from(i) / f64::from(STEPS);
            frame.read(edge.curve().evaluate_with_endpoints(t, start, end))
        };
        let (at, first) = place(0);
        let slack = 1e-6 * at[0];
        let mut turned = 0.0;
        let mut last = first;
        for i in 1..=STEPS {
            let (here, angle) = place(i);
            if (here[0] - at[0]).abs() > slack || (here[1] - at[1]).abs() > slack {
                return Ok(None);
            }
            turned += (angle - last + PI).rem_euclid(TAU) - PI;
            last = angle;
        }
        // A ruling lies in the half plane and turns through nothing.
        if turned.abs() * at[0] <= slack {
            return Ok(None);
        }
        Ok(Some(Self {
            at,
            start: if turned > 0.0 { first } else { last },
            sweep: turned.abs(),
        }))
    }

    /// The stretches of angle this arc shares with `other`; `None` stands for
    /// a full turn.
    fn shared(&self, other: &Self) -> Vec<Option<(f64, f64)>> {
        let full = TAU - 1e-9;
        if self.sweep >= full && other.sweep >= full {
            return vec![None];
        }
        // A full turn starts wherever the other one does.
        let start = |arc: &Self, against: &Self| {
            if arc.sweep >= full {
                against.start
            } else {
                arc.start
            }
        };
        let (a, b) = (start(self, other), start(other, self));
        let ahead = (b - a).rem_euclid(TAU);
        [ahead - TAU, ahead]
            .into_iter()
            .filter_map(|b| {
                let low = b.max(0.0);
                let high = (b + other.sweep).min(self.sweep);
                (high - low > 1e-9).then_some(Some((a + low, high - low)))
            })
            .collect()
    }
}

/// The axis, and the directions angles about it are measured from.
#[derive(Clone, Copy)]
struct Frame {
    origin: Point3,
    axis: Vec3,
    x: Vec3,
    y: Vec3,
}

impl Frame {
    /// Where a point lies in its half plane, and the angle of that.
    fn read(&self, p: Point3) -> (Meridian, f64) {
        let v = p - self.origin;
        let (cx, cy) = (self.x.dot(v), self.y.dot(v));
        ([cx.hypot(cy), self.axis.dot(v)], cy.atan2(cx))
    }
}

impl Ring {
    /// The rings of a band between a plane and a coaxial cylinder or cone, one
    /// for each unbroken stretch of it; none for any other band.
    fn all_of(
        topo: &Topology,
        band: FaceId,
        plate: FaceId,
        wall: FaceId,
    ) -> Result<Vec<Self>, OperationsError> {
        let FaceSurface::Plane { normal, d } = *topo.face(plate)?.surface() else {
            return Ok(Vec::new());
        };
        let wall_surface = topo.face(wall)?.surface().clone();
        let (origin, axis, x) = match &wall_surface {
            FaceSurface::Cylinder(c) => (c.origin(), c.axis(), c.x_axis()),
            FaceSurface::Cone(c) => (c.apex(), c.axis(), c.x_axis()),
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => return Ok(Vec::new()),
        };
        let band_face = topo.face(band)?;
        let (centre, band_axis) = match band_face.surface() {
            FaceSurface::Cone(c) => (c.apex(), c.axis()),
            FaceSurface::Torus(t) => (t.center(), t.z_axis()),
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Sphere(_) => return Ok(Vec::new()),
        };
        if axis.cross(normal).length() > PARALLEL || axis.cross(band_axis).length() > PARALLEL {
            return Ok(Vec::new());
        }
        let frame = Frame {
            origin,
            axis,
            x,
            y: axis.cross(x),
        };
        let plate_height = (d - normal.dot(origin - Point3::new(0.0, 0.0, 0.0))) / normal.dot(axis);

        // The contacts are the arcs the band's boundary makes about the axis:
        // those in the plate's plane and those off it. Only the arcs
        // themselves say how far off that is: a chamfer may be any amount
        // shallower than the rim is wide.
        let mut arcs = Vec::new();
        for used in topo.wire(band_face.outer_wire())?.edges() {
            arcs.extend(Arc::of(topo, used.edge(), &frame)?);
        }
        let off_plate = |arc: &Arc| (arc.at[1] - plate_height).abs();
        let farthest = arcs.iter().map(off_plate).fold(0.0, f64::max);
        let (on_plate, on_wall): (Vec<_>, Vec<_>) =
            arcs.iter().partition(|arc| off_plate(arc) < 0.5 * farthest);
        let mut rings = Vec::new();
        for (plate_arc, wall_arc) in on_plate
            .iter()
            .flat_map(|p| on_wall.iter().map(move |w| (p, w)))
        {
            let (on_plate, on_wall) = (plate_arc.at, wall_arc.at);
            let size = (on_plate[0] - on_wall[0]).hypot(on_plate[1] - on_wall[1]);
            if frame.read(centre).0[0] > 1e-6 * size {
                continue;
            }
            let corner = if let FaceSurface::Cone(c) = &wall_surface {
                let (sin, cos) = c.half_angle().sin_cos();
                [plate_height.abs() * cos / sin, plate_height]
            } else {
                [on_wall[0], plate_height]
            };
            let ball = if let FaceSurface::Torus(t) = band_face.surface() {
                Some((
                    [t.major_radius(), frame.read(t.center()).0[1]],
                    t.minor_radius(),
                ))
            } else {
                None
            };
            let outward = on_plate[0] - corner[0];
            for sweep in plate_arc.shared(wall_arc) {
                rings.push(Self {
                    frame,
                    corners: [corner, on_plate, on_wall],
                    ball,
                    sweep,
                    wide: matches!(wall_surface, FaceSurface::Cylinder(_)) && outward >= corner[0],
                });
            }
        }
        Ok(rings)
    }

    /// The length of the band across its supports.
    fn size(&self) -> f64 {
        let [_, p, q] = self.corners;
        (p[0] - q[0]).hypot(p[1] - q[1])
    }

    /// The shorter of the ring's two sides on the supports. A chamfer's may
    /// be far shorter than its band, and nothing in the ring is thicker.
    fn thinner_side(&self) -> f64 {
        let [corner, p, q] = self.corners;
        let side = |end: Meridian| (end[0] - corner[0]).hypot(end[1] - corner[1]);
        side(p).min(side(q))
    }

    fn range(&self, coordinate: usize) -> (f64, f64) {
        let values = self.corners.map(|c| c[coordinate]);
        (
            values.iter().copied().fold(f64::INFINITY, f64::min),
            values.iter().copied().fold(f64::NEG_INFINITY, f64::max),
        )
    }

    /// The box of the ring's whole turn. A circle about the axis reaches out by
    /// its radius times the sine of the axis's angle to a coordinate, so the
    /// box is no taller than the ring where the axis runs along one. That sine
    /// is read across the axis: taken from the cosine along it, it would round
    /// to nothing for an axis that is all but upright.
    fn bound(&self) -> Aabb3 {
        let (_, out) = self.range(0);
        let (low, high) = self.range(1);
        let Frame { origin, axis, x, y } = self.frame;
        let reach = Vec3::new(
            out * x.x().hypot(y.x()),
            out * x.y().hypot(y.y()),
            out * x.z().hypot(y.z()),
        );
        Aabb3::from_points(
            [low, high]
                .map(|s| origin + axis * s)
                .into_iter()
                .flat_map(|p| [p - reach, p + reach]),
        )
    }

    fn point(&self, [out, along]: Meridian, angle: f64) -> Point3 {
        let (sin, cos) = angle.sin_cos();
        let Frame { origin, axis, x, y } = self.frame;
        origin + axis * along + (x * cos + y * sin) * out
    }

    /// Signed depth of a half-plane point in the ring's section, positive
    /// inside. It changes no faster than the point moves.
    fn section_depth(&self, p: Meridian) -> f64 {
        let [a, b, c] = self.corners;
        let turn = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
        let mut depth = f64::INFINITY;
        for (from, to) in [(a, b), (b, c), (c, a)] {
            let (ux, uy) = (to[0] - from[0], to[1] - from[1]);
            let side = ux * (p[1] - from[1]) - uy * (p[0] - from[0]);
            depth = depth.min(side * turn.signum() / ux.hypot(uy));
        }
        if let Some((centre, radius)) = self.ball {
            depth = depth.min((p[0] - centre[0]).hypot(p[1] - centre[1]) - radius);
        }
        depth
    }

    /// Signed depth of a point of space in the ring.
    fn depth(&self, p: Point3) -> f64 {
        let ([out, along], angle) = self.frame.read(p);
        let mut depth = self.section_depth([out, along]);
        if let Some((start, sweep)) = self.sweep {
            // Inside the wedge, the distance to the nearer of its two ends.
            let from = (angle - start).rem_euclid(TAU);
            let left = sweep - from;
            let quarter = FRAC_PI_2;
            depth = depth.min(if left < 0.0 {
                -out
            } else {
                out * from.min(quarter).sin().min(left.min(quarter).sin())
            });
        }
        depth
    }

    /// The depth in the ring no point of a piece exceeds, from the control
    /// points whose hull holds the piece.
    ///
    /// Each of the ring's sides bounds the depth, and each is read so that it
    /// is greatest at a control point: heights are linear, the distance from
    /// the axis is convex, and it is no less than its part along any one
    /// direction, which is linear.
    fn reach_of(&self, points: &[Point3]) -> f64 {
        let Frame { origin, axis, x, y } = self.frame;
        let read: Vec<[f64; 3]> = points
            .iter()
            .map(|&p| {
                let v = p - origin;
                [x.dot(v), y.dot(v), axis.dot(v)]
            })
            .collect();
        let greatest =
            |of: &dyn Fn(&[f64; 3]) -> f64| read.iter().map(of).fold(f64::NEG_INFINITY, f64::max);
        let (ex, ey) = read
            .iter()
            .fold((0.0, 0.0), |(ex, ey), p| (ex + p[0], ey + p[1]));
        let length = f64::hypot(ex, ey);
        let (ex, ey) = if length > 0.0 {
            (ex / length, ey / length)
        } else {
            (1.0, 0.0)
        };
        let most_out = |p: &[f64; 3]| p[0].hypot(p[1]);
        let least_out = |p: &[f64; 3]| ex * p[0] + ey * p[1];

        let [a, b, c] = self.corners;
        let turn = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
        let mut reach = f64::INFINITY;
        for (from, to) in [(a, b), (b, c), (c, a)] {
            let (ux, uy) = (to[0] - from[0], to[1] - from[1]);
            let scale = turn.signum() / ux.hypot(uy);
            let (up, out) = (ux * scale, -uy * scale);
            reach = reach.min(greatest(&|p| {
                let distance = if out < 0.0 { least_out(p) } else { most_out(p) };
                up * (p[2] - from[1]) + out * (distance - from[0])
            }));
        }
        if let Some((centre, radius)) = self.ball {
            let low = -greatest(&|p| -least_out(p));
            let across = (greatest(&most_out) - centre[0])
                .abs()
                .max((low.max(0.0) - centre[0]).abs());
            let along = greatest(&|p| (p[2] - centre[1]).abs());
            reach = reach.min(across.hypot(along) - radius);
        }
        if let Some((start, sweep)) = self.sweep {
            // How far a point lies past each of the wedge's two ends. In a
            // wedge of at most half a turn neither is less than the depth
            // where the depth is positive; a wider one leaves out only what
            // lies behind both.
            let (sin, cos) = start.sin_cos();
            let after = greatest(&|p| cos * p[1] - sin * p[0]);
            let (sin, cos) = (start + sweep).sin_cos();
            let before = greatest(&|p| sin * p[0] - cos * p[1]);
            if sweep <= PI {
                reach = reach.min(after.min(before).max(0.0));
            } else if after <= 0.0 && before <= 0.0 {
                reach = reach.min(0.0);
            }
        }
        reach
    }

    /// What reading a point in the ring's frame may be out by.
    fn rounding(&self) -> f64 {
        let Frame { origin, .. } = self.frame;
        let size = [origin.x(), origin.y(), origin.z(), self.range(0).1]
            .into_iter()
            .chain(self.corners.map(|corner| corner[1]))
            .fold(0.0_f64, |size, x| size.max(x.abs()));
        64.0 * f64::EPSILON * size
    }

    /// The ring as far as the faces it ends on leave it, or `None` when they
    /// leave nothing.
    ///
    /// The contacts say how far a partial rim's band turns, but the face that
    /// closes its end need not lie in a half plane through the axis: another
    /// round there bulges into the ring's last few degrees. The ring stops
    /// short of the farthest such a face reaches.
    fn between(mut self, topo: &Topology, ends: &[FaceId], covers: &mut Covers) -> Option<Self> {
        const STEPS: f64 = 64.0;
        let Some((mut start, mut sweep)) = self.sweep else {
            return Some(self);
        };
        let step = sweep / STEPS;
        for &end in ends {
            while let Reach::Crosses(at) = self.reached_by(topo, end, false, covers) {
                let from = (self.frame.read(at).1 - start).rem_euclid(TAU);
                if from < sweep * 0.5 {
                    start += from + step;
                    sweep -= from + step;
                } else {
                    sweep = from - step;
                }
                if sweep <= step {
                    return None;
                }
                self.sweep = Some((start, sweep));
            }
        }
        Some(self)
    }

    /// Search the ring for `face`.
    ///
    /// A search that does not end at once is held against the face's cover,
    /// each time with effort in step with the queries taken so far. Once no
    /// query can answer with a crossing, nothing is left to find but whether
    /// the face is clear, and only `must_be_clear` asks that: the first cell
    /// left unsettled then answers it.
    fn reached_by(
        &self,
        topo: &Topology,
        face: FaceId,
        must_be_clear: bool,
        covers: &mut Covers,
    ) -> Reach {
        let size = self.size();
        let thin = self.thinner_side();
        let (out_low, out_high) = self.range(0);
        let (along_low, along_high) = self.range(1);
        // One look from the middle settles a face far from the whole ring.
        let middle = self.frame.origin + self.frame.axis * along_low.midpoint(along_high);
        let whole = out_high.hypot((along_high - along_low) * 0.5);
        if let Ok(Some((distance, _))) = nearest(topo, covers.body.as_ref(), middle, face)
            && distance > whole
        {
            return Reach::Clear;
        }

        // Cells are boxes in (out, along, angle): their middles and half
        // sizes. The first ones are about as long as the ring is wide.
        let (start, sweep) = self.sweep.unwrap_or((0.0, TAU));
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let count = (sweep * out_high / size).ceil().clamp(4.0, 64.0) as u32;
        let step = sweep / f64::from(count);
        let half = [
            (out_high - out_low) * 0.5,
            (along_high - along_low) * 0.5,
            step * 0.5,
        ];
        let mut cells: Vec<([f64; 3], [f64; 3])> = (0..count)
            .map(|i| {
                let angle = start + step * (f64::from(i) + 0.5);
                (
                    [
                        out_low.midpoint(out_high),
                        along_low.midpoint(along_high),
                        angle,
                    ],
                    half,
                )
            })
            .collect();
        let mut unsettled = false;
        let mut may_cross = true;
        let mut queries = 0;
        while let Some((at, half)) = cells.pop() {
            // The section's own depth says whether the cell holds any ring.
            let section = [at[0], at[1]];
            if self.section_depth(section) < -half[0].hypot(half[1]) {
                continue;
            }
            // The cell lies in the ball of this radius about its middle.
            let around = (at[0] + half[0]) * half[2];
            let radius = half[0].hypot(half[1]).hypot(around);
            queries += 1;
            if queries > QUERIES {
                return Reach::Unsettled;
            }
            if may_cross && PROOFS.contains(&queries) {
                may_cross = covers.may_enter(topo, face, self, queries);
                if !may_cross && (unsettled || !must_be_clear) {
                    return Reach::Unsettled;
                }
            }
            match nearest(topo, covers.body.as_ref(), self.point(section, at[2]), face) {
                Ok(Some((distance, nearest))) => {
                    if self.depth(nearest) > DEPTH * thin {
                        return Reach::Crosses(nearest);
                    }
                    if distance > radius {
                        continue;
                    }
                }
                Ok(None) => continue,
                // This one point could not be read; its neighbours may be.
                Err(_) => {}
            }
            if radius < FINEST * thin {
                if !may_cross {
                    return Reach::Unsettled;
                }
                unsettled = true;
                continue;
            }
            // Halve the cell across its longest side.
            let longest = [half[0], half[1], around]
                .iter()
                .enumerate()
                .max_by(|a, b| a.1.total_cmp(b.1))
                .map_or(0, |(i, _)| i);
            for side in [-0.5, 0.5] {
                let (mut at, mut half) = (at, half);
                at[longest] += side * half[longest];
                half[longest] *= 0.5;
                cells.push((at, half));
            }
        }
        if unsettled {
            Reach::Unsettled
        } else {
            Reach::Clear
        }
    }
}

/// A box a face lies in, or `None` when none is known.
///
/// [`face_bound`] leaves cylinders and cones without one, because it also has
/// to hold every point a carrier projection accepts. The face itself lies on
/// its carrier between the heights its edges reach.
pub fn loose_bound(topo: &Topology, face: FaceId) -> Result<Option<Aabb3>, OperationsError> {
    let bound = face_bound(topo, face)?;
    if bound.prunable {
        return Ok(Some(bound.aabb));
    }
    let data = topo.face(face)?;
    // The carrier's radius: a fixed part, and what it gains along the axis.
    let (origin, axis, fixed, gain) = match data.surface() {
        FaceSurface::Cylinder(c) => (c.origin(), c.axis(), c.radius(), 0.0),
        FaceSurface::Cone(c) => {
            let (sin, cos) = c.half_angle().sin_cos();
            (c.apex(), c.axis(), 0.0, cos / sin)
        }
        FaceSurface::Plane { .. }
        | FaceSurface::Nurbs(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => return Ok(None),
    };
    let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
    for wire in std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied()) {
        for used in topo.wire(wire)?.edges() {
            let edge = edge_span_bound(topo, used.edge())?;
            if !edge.is_prunable() {
                return Ok(None);
            }
            let (min, max) = (edge.aabb().min, edge.aabb().max);
            for x in [min.x(), max.x()] {
                for y in [min.y(), max.y()] {
                    for z in [min.z(), max.z()] {
                        let along = axis.dot(Point3::new(x, y, z) - origin);
                        low = low.min(along);
                        high = high.max(along);
                    }
                }
            }
        }
    }
    let radius = fixed + gain * low.abs().max(high.abs());
    if !(low <= high && radius.is_finite()) {
        return Ok(None);
    }
    let ends = [low, high].map(|along| origin + axis * along);
    Ok(Some(Aabb3::from_points(ends).expanded(radius)))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn arc(start: f64, sweep: f64) -> Arc {
        Arc {
            at: [1.0, 0.0],
            start,
            sweep,
        }
    }

    /// The shared stretches as (start in [0, 2π), sweep), in order.
    fn shared(a: &Arc, b: &Arc) -> Vec<(f64, f64)> {
        let mut found: Vec<_> = a
            .shared(b)
            .into_iter()
            .map(|s| s.map_or((0.0, TAU), |(from, sweep)| (from.rem_euclid(TAU), sweep)))
            .collect();
        found.sort_by(|a, b| a.0.total_cmp(&b.0));
        found
    }

    /// The box is a first look that drops faces unread, so it may not lose any
    /// of the ring. Tilted by 1e-8, an axis has a component that rounds to one
    /// while the ring still leaves its plane by a hundred-millionth of its
    /// radius.
    #[test]
    fn the_box_of_a_ring_holds_its_whole_turn() {
        let (inner, outer, deep) = (2e5, 5e5, -3.0);
        for tilt in [0.0, 1e-12, 1e-9, 1e-8, 2e-8, 1e-6, 1e-3, 0.7, 1.5, PI] {
            let (sin, cos) = f64::sin_cos(tilt);
            // The z axis tilted in the xz plane, then the same for the others.
            for turn in 0..3 {
                let place = |[a, b, c]: [f64; 3]| match turn {
                    0 => Vec3::new(a, b, c),
                    1 => Vec3::new(c, a, b),
                    _ => Vec3::new(b, c, a),
                };
                let (axis, x) = (place([sin, 0.0, cos]), place([cos, 0.0, -sin]));
                let ring = Ring {
                    frame: Frame {
                        origin: Point3::new(3.0, -4.0, 5.0),
                        axis,
                        x,
                        y: axis.cross(x),
                    },
                    corners: [[inner, 0.0], [outer, 0.0], [inner, deep]],
                    ball: None,
                    sweep: None,
                    wide: true,
                };
                let bound = ring.bound();
                let points = ring.corners.into_iter().flat_map(|corner| {
                    let ring = &ring;
                    (0..64).map(move |i| ring.point(corner, TAU * f64::from(i) / 64.0))
                });
                let reached = Aabb3::from_points(points);
                // Rounding at this radius, a millionth of the ring's depth.
                let slack = 1e-9;
                assert!(
                    bound.expanded(slack).contains_point(reached.min)
                        && bound.expanded(slack).contains_point(reached.max),
                    "tilt {tilt}, turn {turn}: {bound:?} does not hold {reached:?}"
                );
            }
        }
    }

    #[test]
    fn arcs_share_the_angles_both_of_them_cover() {
        for (a, b, want) in [
            // Two full turns, wherever each starts.
            (arc(0.3, TAU), arc(2.0, TAU), vec![(0.0, TAU)]),
            // A full turn and a part of one, across the seam of the angle.
            (arc(1.0, TAU), arc(6.0, 1.0), vec![(6.0, 1.0)]),
            // One within the other, and an overlap at one end.
            (arc(0.5, 2.0), arc(1.0, 0.5), vec![(1.0, 0.5)]),
            (arc(6.0, 1.0), arc(0.2, 1.0), vec![(0.2, 7.0 - TAU - 0.2)]),
            // Two long arcs meet at both ends.
            (
                arc(0.0, 5.0),
                arc(4.0, 4.0),
                vec![(0.0, 8.0 - TAU), (4.0, 1.0)],
            ),
            // Apart, and touching at one angle only.
            (arc(0.0, 1.0), arc(2.0, 1.0), vec![]),
            (arc(0.0, 1.0), arc(1.0, 1.0), vec![]),
        ] {
            for (a, b) in [(&a, &b), (&b, &a)] {
                let found = shared(a, b);
                assert_eq!(found.len(), want.len(), "{found:?}, not {want:?}");
                for (found, want) in found.iter().zip(&want) {
                    assert!(
                        (found.0 - want.0).abs() < 1e-12 && (found.1 - want.1).abs() < 1e-12,
                        "{found:?}, not {want:?}"
                    );
                }
            }
        }
    }
}
