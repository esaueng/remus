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
//! [`Cover::may_enter`] answers `false` only when every piece is kept out.
//! `true` is no finding: the face may cross, or the proof ran out of steps.

use std::f64::consts::{FRAC_PI_2, TAU};

use remus_check::util::cone_face_may_hold_apex;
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
            slack = slack.max(data.effective_tolerance(tolerance));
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
        ring: &Ring,
        depth: f64,
        effort: usize,
    ) -> bool {
        let depth = depth - self.rounding - ring.rounding();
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
                        nearest(topo, point, self.face)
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

/// Whether a cone face may hold its apex with no edge there. `false` is
/// proven: its outer wire does not wind round the axis. A NURBS edge is only
/// sampled for that, so a face with one is taken to hold it.
fn holds_apex(topo: &Topology, face: FaceId) -> Result<bool, OperationsError> {
    for used in topo.wire(topo.face(face)?.outer_wire())?.edges() {
        if matches!(topo.edge(used.edge())?.curve(), EdgeCurve::NurbsCurve(_)) {
            return Ok(true);
        }
    }
    Ok(cone_face_may_hold_apex(topo, face).unwrap_or(true))
}

/// Nets that hold as much of a carrier as a face with these edges can reach:
/// the rectangle about them in a plane, the band between their heights on a
/// cylinder or cone, on to the apex where the face may hold it, and all of
/// any other carrier. The edges lie within `slack` of the carrier.
fn carrier_pieces(
    topo: &Topology,
    face: FaceId,
    frame: &Frame,
    edges: &[Piece],
    slack: f64,
) -> Result<Option<Vec<Patch>>, OperationsError> {
    let surface = topo.face(face)?.surface();
    let apex = matches!(surface, FaceSurface::Cone(_)) && holds_apex(topo, face)?;
    Ok(carrier_nets(surface, frame, edges, slack, apex))
}

/// [`carrier_pieces`] of a face that holds its carrier's apex if `apex`.
fn carrier_nets(
    surface: &FaceSurface,
    frame: &Frame,
    edges: &[Piece],
    slack: f64,
    apex: bool,
) -> Option<Vec<Patch>> {
    let extent = |coordinate: &dyn Fn(Point3) -> f64| {
        extent(edges, coordinate).map(|(low, high)| (low - slack, high + slack))
    };
    let turned = |axes: &Axes, meridians: &[Vec<[f64; 3]>]| -> Vec<Patch> {
        quarters(0.0, TAU)
            .into_iter()
            .flat_map(|turn| meridians.iter().map(move |m| axes.revolve(m, turn)))
            .collect()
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
            if let Some(x) = along.and_then(|x| x.normalize().ok()) {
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
        FaceSurface::Cone(c) => {
            let axes = Axes::new(frame.local(c.apex()), c.axis())?;
            let (low, high) = extent(&|p| axes.local(p)[2])?;
            // Heights are measured from the apex, and a face keeps to one
            // side of it: a net across it would join the two.
            let (low, high) = if low >= -2.0 * slack {
                (if apex { 0.0 } else { low.max(0.0) }, high)
            } else if high <= 2.0 * slack {
                (low, if apex { 0.0 } else { high.min(0.0) })
            } else {
                return None;
            };
            let (sin, cos) = c.half_angle().sin_cos();
            let end = |height: f64| [cos / sin * height, height, 1.0];
            Some(turned(&axes, &[vec![end(low), end(high)]]))
        }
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
        FaceSurface::Nurbs(surface) => surface_patches(surface, frame),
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
