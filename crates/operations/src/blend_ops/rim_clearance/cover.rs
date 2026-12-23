//! A face's points as pieces, to prove that none of them lies in a ring.
//!
//! The search of a ring asks `point_to_face` for a point of the face inside
//! it. Where a face only touches the ring, as the faces a band ends on do,
//! no such point exists and no number of queries shows it: the search spends
//! its whole budget on the contact. A [`Cover`] settles that from the other
//! side. It holds every point a query may answer with, as rational Bézier
//! nets: the edges and vertices, and as much of the carrier as the face can
//! reach. How deep a piece lies in the ring is at most what its control
//! points say (`Ring::reach_of`), so a piece they keep out needs no query,
//! and the others are halved. A piece of a carrier that no edge comes near
//! lies wholly on the face or wholly off it, and one query of one of its
//! points tells which.
//!
//! Why each carrier's nets leave no point of a face out:
//!
//! - A coordinate that is linear on a plane, and the height along the axis of
//!   a cylinder, have no greatest value inside a face, only on its edges. So
//!   the edges' extent is the face's. An edge may lie off the carrier within
//!   its tolerance, and the extent is widened by that.
//! - On a cone the same holds but for the apex, which a face can hold with no
//!   edge near it: a cap is bounded by one rim. The heights then run on to
//!   the apex (see [`holds_apex`]).
//! - A sphere's pole, or the far side of a sphere or torus with no edge but a
//!   seam, is held because the whole carrier is. So is a NURBS surface,
//!   closed or collapsed at a pole or not.
//!
//! No tolerance may decide what is left out. A face or ring about as small as
//! its tolerance has no side to be told by it, so whatever is chosen (a
//! cone's nappe, whether a wire winds round its axis, a plane's directions)
//! is chosen from what was measured before any widening, and where that does
//! not decide it there is no cover, or the cover holds both answers.
//!
//! [`Cover::may_enter`] answers `false` only when every piece is kept out.
//! `true` is no finding: the face may cross, or the proof ran out of steps.

use std::f64::consts::{FRAC_PI_2, TAU};

use remus_check::classify::BodyShells;
use remus_check::util::cone_face_may_hold_apex;
use remus_math::surfaces::ConicalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::{FaceId, FaceSurface};

use super::{Ring, nearest};
use crate::OperationsError;
use crate::distance::exact_trim::{
    Axes, Bounds, Frame, Patch, Piece, edge_pieces, face_edges, halve_patch, homogeneous,
    projected, quarters, surface_patches, tube,
};

/// Halvings a proof may take in place of one query. A query of a plane costs
/// about as much as this many, and one of a NURBS face far more.
const HALVINGS: usize = 16;

/// Distinct knots nearer than this are not told apart when a NURBS curve or
/// surface is cut into Bézier pieces (which compares knots to `1e-15`), and
/// the span between them, however long, may be lost.
const KNOTS_APART: f64 = 1e-14;

/// What is known of a piece.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Sheet {
    /// All of it is on the face.
    On,
    /// A piece of the carrier, which the face may leave out.
    Carrier,
}

/// Pieces that together hold every point a query of one face may answer with.
pub(super) struct Cover {
    face: FaceId,
    frame: Frame,
    pieces: Vec<(Patch, Sheet)>,
    /// The boxes of the boundary's pieces.
    boundary: Vec<Bounds>,
    /// How far an edge may lie from the carrier.
    slack: f64,
    /// Rounding of the nets and of the shift out of their frame.
    rounding: f64,
}

impl Cover {
    /// The cover of `face`, or `None` when its boundary or its carrier cannot
    /// be read as nets.
    pub(super) fn of(topo: &Topology, face: FaceId) -> Result<Option<Self>, OperationsError> {
        let frame = Frame::of(topo, &[face])?;
        let mut slack = Tolerance::new().linear;
        let mut edges: Vec<Piece> = Vec::new();
        for edge in face_edges(topo, face)? {
            let data = topo.edge(edge)?;
            if let EdgeCurve::NurbsCurve(curve) = data.curve()
                && !told_apart(curve.knots())
            {
                return Ok(None);
            }
            let Some(read) = edge_pieces(topo, edge, &frame)? else {
                return Ok(None);
            };
            edges.extend(read);
            let mut tolerance = 0.0_f64;
            for vertex in [data.start(), data.end()] {
                let vertex = topo.vertex(vertex)?;
                tolerance = tolerance.max(vertex.tolerance());
                // A sewn vertex may lie off its curve.
                edges.push(vec![homogeneous(frame.local(vertex.point()), 1.0)]);
            }
            // An edge may state less than its vertices do.
            slack = slack
                .max(data.effective_tolerance(tolerance))
                .max(tolerance);
        }
        let Some(carrier) = carrier_pieces(topo, face, &frame, &edges, slack)? else {
            return Ok(None);
        };
        let mut boundary = Vec::with_capacity(edges.len());
        for edge in &edges {
            let Some(bounds) = Bounds::of(edge) else {
                return Ok(None);
            };
            boundary.push(bounds);
        }
        let size = edges
            .iter()
            .chain(carrier.iter().flatten())
            .flatten()
            .map(|&p| (projected(p) - Point3::new(0.0, 0.0, 0.0)).length())
            .fold(0.0, f64::max);
        let pieces = edges
            .into_iter()
            .map(|edge| (vec![edge], Sheet::On))
            .chain(carrier.into_iter().map(|patch| (patch, Sheet::Carrier)))
            .collect();
        let rounding = frame.error + 1e-12 * size;
        Ok(Some(Self {
            face,
            rounding,
            frame,
            pieces,
            boundary,
            slack: 4.0 * (slack + rounding),
        }))
    }

    /// Whether a query of the face may answer with a point deeper than
    /// `depth` in `ring`; `false` is proven. The proof takes at most `effort`
    /// queries and [`HALVINGS`] times as many halvings.
    pub(super) fn may_enter(
        &self,
        topo: &Topology,
        body: Option<&BodyShells>,
        ring: &Ring,
        depth: f64,
        effort: usize,
    ) -> bool {
        let depth = depth - self.rounding - ring.rounding();
        // Of a ring no thicker than the rounding nothing can be told.
        if depth.is_nan() || depth <= 0.0 {
            return true;
        }
        let mut halvings = HALVINGS * effort;
        let mut queries = effort;
        let mut stack = self.pieces.clone();
        while let Some((net, mut sheet)) = stack.pop() {
            let mut points: Vec<Point3> = Vec::with_capacity(net.len() * 3);
            points.extend(
                net.iter()
                    .flatten()
                    .map(|&p| self.frame.global(projected(p))),
            );
            if ring.reach_of(&points) <= depth {
                continue;
            }
            // A net's first and last control points are points of the piece.
            let corner = points[0];
            let far = points[points.len() - 1];
            if sheet == Sheet::Carrier {
                let Some(bounds) = Bounds::of(net.iter().flatten()) else {
                    return true;
                };
                if queries > 1 && self.boundary.iter().all(|b| b.gap(&bounds) > self.slack) {
                    queries -= 2;
                    // One of them may be an apex or a pole, where a trim is
                    // hardest to read, so both must be off the face.
                    let off = |point| {
                        nearest(topo, body, point, self.face)
                            .map(|found| found.is_none_or(|(distance, _)| distance > self.slack))
                    };
                    match off(corner).and_then(|first| Ok(first && off(far)?)) {
                        Ok(true) => continue,
                        Ok(false) => sheet = Sheet::On,
                        Err(_) => return true,
                    }
                }
            }
            if halvings == 0
                || points.len() == 1
                || (sheet == Sheet::On && ring.depth(corner) > depth)
            {
                return true;
            }
            halvings -= 1;
            let (a, b) = halve_patch(&net);
            stack.push((a, sheet));
            stack.push((b, sheet));
        }
        false
    }

    /// Whether a point lies in the box of one of the pieces.
    #[cfg(test)]
    pub(super) fn holds(&self, point: Point3) -> bool {
        let point = self.frame.local(point);
        self.pieces.iter().any(|(net, _)| {
            Bounds::of(net.iter().flatten())
                .is_some_and(|bounds| bounds.distance_to(point) <= self.rounding)
        })
    }
}

/// Whether no two distinct knots are too near to cut a curve between them.
fn told_apart(knots: &[f64]) -> bool {
    knots
        .windows(2)
        .all(|pair| pair[1].to_bits() == pair[0].to_bits() || pair[1] - pair[0] >= KNOTS_APART)
}

/// Whether a cone face may hold its apex with no edge there. `false` is
/// proven: it has one wire, which does not wind round the axis and keeps
/// farther than `margin` from it, so that no edge within its tolerance
/// winds either. A NURBS edge is only sampled for that, so a face with one is
/// taken to hold its apex; so is one with inner wires, as nothing says which
/// of them is the rim.
fn holds_apex(
    topo: &Topology,
    face: FaceId,
    axes: &Axes,
    edges: &[Piece],
    margin: f64,
) -> Result<bool, OperationsError> {
    let data = topo.face(face)?;
    if !data.inner_wires().is_empty() {
        return Ok(true);
    }
    for used in topo.wire(data.outer_wire())?.edges() {
        if matches!(topo.edge(used.edge())?.curve(), EdgeCurve::NurbsCurve(_)) {
            return Ok(true);
        }
    }
    if edges.iter().any(|piece| from_axis(axes, piece) <= margin) {
        return Ok(true);
    }
    Ok(cone_face_may_hold_apex(topo, face).unwrap_or(true))
}

/// A distance from the axis that no point of a piece comes nearer than: the
/// least its control points reach along one direction square to the axis.
fn from_axis(axes: &Axes, piece: &Piece) -> f64 {
    let flat: Vec<[f64; 2]> = piece
        .iter()
        .map(|&p| axes.local(projected(p)))
        .map(|[x, y, _]| [x, y])
        .collect();
    let (x, y) = flat
        .iter()
        .fold((0.0, 0.0), |(x, y), p| (x + p[0], y + p[1]));
    let length = f64::hypot(x, y);
    if length > 0.0 {
        flat.iter()
            .map(|p| (x / length).mul_add(p[0], y / length * p[1]))
            .fold(f64::INFINITY, f64::min)
    } else {
        0.0
    }
}

/// The straight meridians of a cone, between heights from its apex, that hold
/// a face with these edges, or `None` when they do not tell which side of the
/// apex the face lies on.
///
/// The side is read from the edges' heights as they are. A face that keeps
/// within `slack` of the apex, or passes it by more on both sides, has none.
/// One that comes that near only at one end, as where it is pointed, is held
/// a little way past the apex too: two nets, for one across the apex would
/// join the sides.
fn cone_heights(
    topo: &Topology,
    face: FaceId,
    axes: &Axes,
    frame: &Frame,
    edges: &[Piece],
    slack: f64,
) -> Result<Option<Vec<(f64, f64)>>, OperationsError> {
    let Some((low, high)) = extent(edges, |p| axes.local(p)[2]) else {
        return Ok(None);
    };
    let apex = (axes.origin - Point3::new(0.0, 0.0, 0.0)).length();
    let size = edges
        .iter()
        .flatten()
        .map(|&p| (projected(p) - axes.origin).length())
        .fold(apex, f64::max);
    let margin = slack + 2.0 * frame.error + 1e-12 * size;
    let side = match (low < -margin, high > margin) {
        (false, true) => 1.0,
        (true, false) => -1.0,
        (true, true) | (false, false) => return Ok(None),
    };
    let (near, far) = if side > 0.0 {
        (low, high)
    } else {
        (-high, -low)
    };
    let (near, far) = (near - margin, far + margin);
    let heights = if near <= 0.0 {
        vec![(0.0, far), (near, 0.0)]
    } else if holds_apex(topo, face, axes, edges, margin)? {
        vec![(0.0, far)]
    } else {
        vec![(near, far)]
    };
    Ok(Some(
        heights
            .into_iter()
            .map(|(from, to)| (side * from, side * to))
            .collect(),
    ))
}

/// Nets that hold as much of a carrier as a face with these edges can reach:
/// the rectangle about them in a plane, the band between their heights on a
/// cylinder or cone (see [`cone_heights`]), and all of any other carrier. The
/// edges lie within `slack` of the carrier.
fn carrier_pieces(
    topo: &Topology,
    face: FaceId,
    frame: &Frame,
    edges: &[Piece],
    slack: f64,
) -> Result<Option<Vec<Patch>>, OperationsError> {
    let surface = topo.face(face)?.surface();
    if let FaceSurface::Cone(cone) = surface {
        return cone_nets(topo, face, cone, frame, edges, slack);
    }
    Ok(carrier_nets(surface, frame, edges, slack))
}

/// [`carrier_pieces`] of a cone.
fn cone_nets(
    topo: &Topology,
    face: FaceId,
    cone: &ConicalSurface,
    frame: &Frame,
    edges: &[Piece],
    slack: f64,
) -> Result<Option<Vec<Patch>>, OperationsError> {
    let Some(axes) = Axes::new(frame.local(cone.apex()), cone.axis()) else {
        return Ok(None);
    };
    let (sin, cos) = cone.half_angle().sin_cos();
    let end = |height: f64| [cos / sin * height, height, 1.0];
    Ok(
        cone_heights(topo, face, &axes, frame, edges, slack)?.map(|heights| {
            let meridians: Vec<_> = heights
                .into_iter()
                .map(|(from, to)| vec![end(from), end(to)])
                .collect();
            turned(&axes, &meridians)
        }),
    )
}

/// Meridians turned all the way round an axis, a quarter at a time.
fn turned(axes: &Axes, meridians: &[Vec<[f64; 3]>]) -> Vec<Patch> {
    quarters(0.0, TAU)
        .into_iter()
        .flat_map(|turn| meridians.iter().map(move |m| axes.revolve(m, turn)))
        .collect()
}

/// [`carrier_pieces`] of any carrier but a cone, which has none here.
fn carrier_nets(
    surface: &FaceSurface,
    frame: &Frame,
    edges: &[Piece],
    slack: f64,
) -> Option<Vec<Patch>> {
    let extent = |coordinate: &dyn Fn(Point3) -> f64| {
        extent(edges, coordinate).map(|(low, high)| (low - slack, high + slack))
    };
    match surface {
        FaceSurface::Plane { normal, d } => {
            let origin = frame.origin - Point3::new(0.0, 0.0, 0.0);
            let foot = Point3::new(0.0, 0.0, 0.0) + *normal * (d - normal.dot(origin));
            // Along the longest straight edge, so a rectangle is its own.
            let along = edges
                .iter()
                .filter(|edge| edge.len() == 2)
                .map(|edge| projected(edge[1]) - projected(edge[0]))
                .max_by(|a, b| a.length_squared().total_cmp(&b.length_squared()));
            let mut axes = Axes::new(foot, *normal)?;
            // An edge as short as its tolerance may stand on the plane, and
            // then gives no direction in it.
            let along = along
                .and_then(|x| x.normalize().ok())
                .filter(|x| axes.z.dot(*x).abs() < 0.5);
            if let Some(x) = along {
                axes.y = axes.z.cross(x).normalize().ok()?;
                axes.x = axes.y.cross(axes.z);
            }
            let xs = extent(&|p| axes.local(p)[0])?;
            let ys = extent(&|p| axes.local(p)[1])?;
            let at = |x: f64, y: f64| homogeneous(foot + axes.x * x + axes.y * y, 1.0);
            Some(vec![vec![
                vec![at(xs.0, ys.0), at(xs.0, ys.1)],
                vec![at(xs.1, ys.0), at(xs.1, ys.1)],
            ]])
        }
        FaceSurface::Cylinder(c) => {
            let axes = Axes::new(frame.local(c.origin()), c.axis())?;
            let (low, high) = extent(&|p| axes.local(p)[2])?;
            let end = |height: f64| [c.radius(), height, 1.0];
            Some(turned(&axes, &[vec![end(low), end(high)]]))
        }
        FaceSurface::Cone(_) => None,
        FaceSurface::Sphere(s) => {
            let arcs: Vec<_> = quarters(-FRAC_PI_2, FRAC_PI_2)
                .into_iter()
                .map(|arc| tube(0.0, s.radius(), arc).to_vec())
                .collect();
            let axes = Axes::new(frame.local(s.center()), s.z_axis())?;
            Some(turned(&axes, &arcs))
        }
        FaceSurface::Torus(t) => {
            let arcs: Vec<_> = quarters(0.0, TAU)
                .into_iter()
                .map(|arc| tube(t.major_radius(), t.minor_radius(), arc).to_vec())
                .collect();
            let axes = Axes::new(frame.local(t.center()), t.z_axis())?;
            Some(turned(&axes, &arcs))
        }
        FaceSurface::Nurbs(surface) => (told_apart(surface.knots_u())
            && told_apart(surface.knots_v()))
        .then(|| surface_patches(surface, frame))?,
    }
}

/// The least and greatest of a coordinate over the pieces' control points,
/// between which it stays on the pieces themselves.
fn extent(pieces: &[Piece], coordinate: impl Fn(Point3) -> f64) -> Option<(f64, f64)> {
    let (low, high) = pieces
        .iter()
        .flatten()
        .map(|&p| coordinate(projected(p)))
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), x| {
            (low.min(x), high.max(x))
        });
    (low <= high && low.is_finite() && high.is_finite()).then_some((low, high))
}
