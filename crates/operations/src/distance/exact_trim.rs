//! A face's trim as exact boundary pieces.
//!
//! Boundary edges are cut into rational Bézier pieces (lines, and arcs of
//! circles and ellipses as exact rational quadratics), each of which lies in
//! the hull of its control points, and a NURBS carrier into Bézier patches.
//! What is read from them is proven on those hulls, never on samples.
//!
//! Which side of a face's trim a point of a plane or cylinder lies on is
//! decided against the boundary pieces themselves, never a sampled polygon
//! (whose chords cut slivers off every curved rim): a path from the point
//! along the carrier to infinity (a ray in the plane; on a cylinder the
//! ruling, or an arc of the circle through the point and then the ruling
//! there, for a point on a periodic seam whose rims hold a vertex on its own
//! ruling) is crossed by the boundary an odd number of times exactly when
//! the point is on the face, and each piece's crossings with each leg of the
//! path are counted by halving it until its control points lie wholly on one
//! side of the leg's plane, wholly outside the leg's region, or wholly inside
//! it with its two end points certified on opposite sides or the same side. A
//! path passing within the faces' tolerance of a boundary vertex, or a piece
//! not settled within [`MAX_DEPTH`] halvings, leaves the point unread. Other
//! carriers are not read so.
//!
//! Control nets are read with their weights scaled so the largest is one, and
//! a net whose smallest scaled weight is below [`MIN_WEIGHT`] is not read: a
//! weight so small that `w·P` loses its digits would move the hull. Every
//! point, net and carrier is read in a [`Frame`] at a vertex of the part, so
//! a box's rounding allowance follows the part's size, not its distance from
//! the origin; the rounding of that shift is added to every face's slack.

use std::f64::consts::FRAC_PI_2;

use remus_math::compact_sort::CompactSort;
use remus_math::det_hash::DetHashSet;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::face::{FaceId, FaceSurface};

use crate::OperationsError;

/// Halvings any one piece may take before it is left undecided.
pub const MAX_DEPTH: usize = 60;

/// The smallest weight of a control net, once its largest is scaled to one,
/// that is still read.
const MIN_WEIGHT: f64 = 1e-150;

/// The rounding allowance of a box, relative to its largest coordinate (and
/// at least one).
const PAD: f64 = 1e-12;

/// A homogeneous control point `(w·P, w)`.
pub type Homogeneous = [f64; 4];

/// A rational Bézier curve piece.
pub type Piece = Vec<Homogeneous>;

/// A rational Bézier patch, rows along `u`.
pub type Patch = Vec<Vec<Homogeneous>>;

/// Coordinates relative to a vertex of the part.
pub struct Frame {
    pub origin: Point3,
    /// A bound on what the shift moves a point by in rounding: a few units
    /// in the last place of the origin's largest coordinate.
    pub error: f64,
}

impl Frame {
    pub fn of(topo: &Topology, faces: &[FaceId]) -> Result<Self, OperationsError> {
        let edge = match faces.first() {
            Some(&face) => face_edges(topo, face)?.first().copied(),
            None => None,
        };
        let origin = match edge {
            Some(edge) => topo.vertex(topo.edge(edge)?.start())?.point(),
            None => Point3::new(0.0, 0.0, 0.0),
        };
        Ok(Self::at(origin))
    }

    pub fn at(origin: Point3) -> Self {
        let magnitude = [origin.x(), origin.y(), origin.z()]
            .into_iter()
            .fold(0.0_f64, |m, x| m.max(x.abs()));
        Self {
            origin,
            error: 8.0 * f64::EPSILON * magnitude,
        }
    }

    pub fn local(&self, point: Point3) -> Point3 {
        let v = point - self.origin;
        Point3::new(v.x(), v.y(), v.z())
    }

    pub fn global(&self, point: Point3) -> Point3 {
        self.origin + position(point)
    }
}

/// The work one proof may take.
pub struct Budget {
    left: usize,
    limit: usize,
    /// What a spent budget leaves unproven, to begin the error it returns.
    unproven: &'static str,
}

impl Budget {
    pub const fn new(limit: usize, unproven: &'static str) -> Self {
        Self {
            left: limit,
            limit,
            unproven,
        }
    }

    /// Charge one step.
    ///
    /// # Errors
    ///
    /// Returns [`OperationsError::InvalidInput`] once the budget is spent.
    pub fn spend(&mut self) -> Result<(), OperationsError> {
        if self.left == 0 {
            return Err(OperationsError::InvalidInput {
                reason: format!("{} within {} steps", self.unproven, self.limit),
            });
        }
        self.left -= 1;
        Ok(())
    }
}

/// An axis-aligned box about a control net, padded for rounding.
#[derive(Clone, Copy)]
pub struct Bounds {
    lo: [f64; 3],
    hi: [f64; 3],
}

impl Bounds {
    /// The box of the projected control points, or `None` when a weight is not
    /// positive and finite or a coordinate is not finite.
    pub fn of<'a>(points: impl IntoIterator<Item = &'a Homogeneous>) -> Option<Self> {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        let mut any = false;
        for point in points {
            let w = point[3];
            if !(w.is_finite() && w > 0.0) {
                return None;
            }
            for k in 0..3 {
                let x = point[k] / w;
                if !x.is_finite() {
                    return None;
                }
                lo[k] = lo[k].min(x);
                hi[k] = hi[k].max(x);
            }
            any = true;
        }
        if !any {
            return None;
        }
        let magnitude = (0..3).fold(1.0_f64, |m, k| m.max(lo[k].abs()).max(hi[k].abs()));
        let pad = PAD * magnitude;
        for k in 0..3 {
            lo[k] -= pad;
            hi[k] += pad;
        }
        Some(Self { lo, hi })
    }

    pub fn centre(&self) -> Point3 {
        Point3::new(
            0.5 * (self.lo[0] + self.hi[0]),
            0.5 * (self.lo[1] + self.hi[1]),
            0.5 * (self.lo[2] + self.hi[2]),
        )
    }

    pub fn half_diagonal(&self) -> f64 {
        let d = Vec3::new(
            self.hi[0] - self.lo[0],
            self.hi[1] - self.lo[1],
            self.hi[2] - self.lo[2],
        );
        0.5 * d.length()
    }

    /// The distance from `point` to the box, zero inside it.
    pub fn distance_to(&self, point: Point3) -> f64 {
        let p = [point.x(), point.y(), point.z()];
        let mut sum = 0.0;
        for k in 0..3 {
            let gap = (self.lo[k] - p[k]).max(p[k] - self.hi[k]).max(0.0);
            sum += gap * gap;
        }
        sum.sqrt()
    }

    /// The distance between two boxes, zero when they overlap.
    pub fn gap(&self, other: &Self) -> f64 {
        let mut sum = 0.0;
        for k in 0..3 {
            let gap = (self.lo[k] - other.hi[k])
                .max(other.lo[k] - self.hi[k])
                .max(0.0);
            sum += gap * gap;
        }
        sum.sqrt()
    }
}

pub fn projected(point: Homogeneous) -> Point3 {
    Point3::new(
        point[0] / point[3],
        point[1] / point[3],
        point[2] / point[3],
    )
}

pub fn homogeneous(point: Point3, weight: f64) -> Homogeneous {
    [
        point.x() * weight,
        point.y() * weight,
        point.z() * weight,
        weight,
    ]
}

/// The factor that scales a net's largest weight to one, or `None` when a
/// weight is not positive and finite or the smallest scaled weight is below
/// [`MIN_WEIGHT`].
fn weight_scale<'a>(weights: impl IntoIterator<Item = &'a f64>) -> Option<f64> {
    let (mut least, mut most) = (f64::INFINITY, 0.0_f64);
    for &w in weights {
        if !(w.is_finite() && w > 0.0) {
            return None;
        }
        least = least.min(w);
        most = most.max(w);
    }
    // Each weight is divided by the largest, never multiplied by its
    // reciprocal, which overflows for subnormal weights.
    (most > 0.0 && least / most >= MIN_WEIGHT).then_some(most)
}

/// A point as a vector from the origin.
fn position(point: Point3) -> Vec3 {
    Vec3::new(point.x(), point.y(), point.z())
}

fn mix(p: Homogeneous, q: Homogeneous) -> Homogeneous {
    std::array::from_fn(|k| 0.5 * (p[k] + q[k]))
}

/// A Bézier piece split at `t` in `(0, 1)`, by de Casteljau's triangle.
fn split_at(piece: &[Homogeneous], t: f64) -> (Piece, Piece) {
    let mut row = piece.to_vec();
    let mut left = Vec::with_capacity(row.len());
    let mut right = Vec::with_capacity(row.len());
    left.push(row[0]);
    right.push(row[row.len() - 1]);
    while row.len() > 1 {
        row = row
            .windows(2)
            .map(|pair| std::array::from_fn(|k| (1.0 - t).mul_add(pair[0][k], t * pair[1][k])))
            .collect();
        left.push(row[0]);
        right.push(row[row.len() - 1]);
    }
    right.reverse();
    (left, right)
}

/// The two halves of a Bézier piece, by de Casteljau's triangle at its middle.
pub fn halve(piece: &[Homogeneous]) -> (Piece, Piece) {
    let mut row = piece.to_vec();
    let mut left = Vec::with_capacity(row.len());
    let mut right = Vec::with_capacity(row.len());
    left.push(row[0]);
    right.push(row[row.len() - 1]);
    while row.len() > 1 {
        row = row.windows(2).map(|pair| mix(pair[0], pair[1])).collect();
        left.push(row[0]);
        right.push(row[row.len() - 1]);
    }
    right.reverse();
    (left, right)
}

/// The two halves of a patch across the direction its net is longer in.
pub fn halve_patch(patch: &Patch) -> (Patch, Patch) {
    let rows = patch.len();
    let cols = patch.first().map_or(0, Vec::len);
    let along = |a: Homogeneous, b: Homogeneous| (projected(a) - projected(b)).length();
    let mut u_extent = 0.0_f64;
    for j in 0..cols {
        let mut length = 0.0;
        for i in 1..rows {
            length += along(patch[i - 1][j], patch[i][j]);
        }
        u_extent = u_extent.max(length);
    }
    let mut v_extent = 0.0_f64;
    for row in patch {
        let mut length = 0.0;
        for j in 1..cols {
            length += along(row[j - 1], row[j]);
        }
        v_extent = v_extent.max(length);
    }
    if (u_extent >= v_extent && rows > 1) || cols < 2 {
        let mut low = vec![Vec::with_capacity(cols); rows];
        let mut high = vec![Vec::with_capacity(cols); rows];
        for j in 0..cols {
            let column: Piece = patch.iter().map(|row| row[j]).collect();
            let (a, b) = halve(&column);
            for i in 0..rows {
                low[i].push(a[i]);
                high[i].push(b[i]);
            }
        }
        (low, high)
    } else {
        let mut low = Vec::with_capacity(rows);
        let mut high = Vec::with_capacity(rows);
        for row in patch {
            let (a, b) = halve(row);
            low.push(a);
            high.push(b);
        }
        (low, high)
    }
}

/// A NURBS surface as its Bézier patches in `frame`, or `None` when it cannot
/// be cut into patches with positive weights.
pub fn surface_patches(
    surface: &remus_math::nurbs::surface::NurbsSurface,
    frame: &Frame,
) -> Option<Vec<Patch>> {
    // Weights scaled before knot insertion, which forms `w·P` itself.
    let scale = weight_scale(surface.weights().iter().flatten())?;
    let scaled = remus_math::nurbs::surface::NurbsSurface::new(
        surface.degree_u(),
        surface.degree_v(),
        surface.knots_u().to_vec(),
        surface.knots_v().to_vec(),
        surface.control_points().to_vec(),
        surface
            .weights()
            .iter()
            .map(|row| row.iter().map(|&w| w / scale).collect())
            .collect(),
    )
    .ok()?;
    let patches = remus_math::nurbs::decompose::surface_to_bezier_patches(&scaled).ok()?;
    let mut out = Vec::with_capacity(patches.len());
    for patch in patches {
        let points = patch.surface.control_points();
        let weights = patch.surface.weights();
        let scale = weight_scale(weights.iter().flatten())?;
        let net: Patch = points
            .iter()
            .zip(weights)
            .map(|(row, ws)| {
                row.iter()
                    .zip(ws)
                    .map(|(&p, &w)| homogeneous(frame.local(p), w / scale))
                    .collect()
            })
            .collect();
        Bounds::of(net.iter().flatten())?;
        out.push(net);
    }
    Some(out)
}

/// `(low, high)` in equal parts of at most a quarter turn.
#[allow(
    clippy::cast_precision_loss,
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss
)]
pub fn quarters(low: f64, high: f64) -> Vec<(f64, f64)> {
    let count = ((high - low) / FRAC_PI_2 - 1e-12).ceil().max(1.0) as usize;
    let step = (high - low) / count as f64;
    (0..count)
        .map(|k| {
            (
                step.mul_add(k as f64, low),
                step.mul_add((k + 1) as f64, low),
            )
        })
        .collect()
}

/// An axis and two unit vectors square to it.
#[derive(Clone, Copy)]
pub struct Axes {
    pub origin: Point3,
    pub x: Vec3,
    pub y: Vec3,
    pub z: Vec3,
}

/// A point `(distance from the axis, height, weight)` of a meridian.
pub type Meridian = [f64; 3];

impl Axes {
    pub fn new(origin: Point3, axis: Vec3) -> Option<Self> {
        let z = axis.normalize().ok()?;
        let helper = if z.x().abs() < 0.6 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        let x = z.cross(helper).normalize().ok()?;
        Some(Self {
            origin,
            x,
            y: z.cross(x),
            z,
        })
    }

    /// Components along `x`, `y` and the axis.
    pub fn local(&self, p: Point3) -> [f64; 3] {
        let d = p - self.origin;
        [d.dot(self.x), d.dot(self.y), d.dot(self.z)]
    }

    pub fn at(&self, angle: f64, radius: f64, height: f64) -> Point3 {
        let (sin, cos) = angle.sin_cos();
        self.origin + (self.x * cos + self.y * sin) * radius + self.z * height
    }

    /// The meridian's rational Bézier control points turned about the axis
    /// from `low` to `high`, at most a quarter turn: an exact patch of the
    /// surface of revolution.
    pub fn revolve(&self, meridian: &[Meridian], (low, high): (f64, f64)) -> Patch {
        let middle = f64::midpoint(low, high);
        let shrink = (0.5 * (high - low)).cos();
        meridian
            .iter()
            .map(|&[radius, height, weight]| {
                vec![
                    homogeneous(self.at(low, radius, height), weight),
                    homogeneous(self.at(middle, radius / shrink, height), weight * shrink),
                    homogeneous(self.at(high, radius, height), weight),
                ]
            })
            .collect()
    }
}

/// The control points of a meridian's circular arc about `(major, 0)`.
pub fn tube(major: f64, minor: f64, (low, high): (f64, f64)) -> [Meridian; 3] {
    let shrink = (0.5 * (high - low)).cos();
    let at = |angle: f64, radius: f64, weight: f64| {
        let (sin, cos) = angle.sin_cos();
        [radius.mul_add(cos, major), radius * sin, weight]
    };
    [
        at(low, minor, 1.0),
        at(f64::midpoint(low, high), minor / shrink, shrink),
        at(high, minor, 1.0),
    ]
}

/// The edges of a face's wires, each use listed.
pub fn face_edge_uses(topo: &Topology, face: FaceId) -> Result<Vec<EdgeId>, OperationsError> {
    let data = topo.face(face)?;
    let mut uses = Vec::new();
    for &wire in std::iter::once(&data.outer_wire()).chain(data.inner_wires()) {
        uses.extend(
            topo.wire(wire)?
                .edges()
                .iter()
                .map(remus_topology::OrientedEdge::edge),
        );
    }
    Ok(uses)
}

/// The distinct edges of a face's wires.
pub fn face_edges(topo: &Topology, face: FaceId) -> Result<Vec<EdgeId>, OperationsError> {
    let mut seen = DetHashSet::default();
    Ok(face_edge_uses(topo, face)?
        .into_iter()
        .filter(|&edge| seen.insert(edge))
        .collect())
}

/// An edge over exactly its trim as rational Bézier pieces in `frame`, or
/// `None` when it
/// cannot be read so (parabolas, hyperbolas, NURBS with a weight that is not
/// positive or too small, or without a trim).
pub fn edge_pieces(
    topo: &Topology,
    edge: EdgeId,
    frame: &Frame,
) -> Result<Option<Vec<Piece>>, OperationsError> {
    let data = topo.edge(edge)?;
    let start = frame.local(topo.vertex(data.start())?.point());
    let end = frame.local(topo.vertex(data.end())?.point());
    let conic = |centre: Point3, u: Vec3, v: Vec3| -> Option<Vec<Piece>> {
        let (t0, t1) = data.strict_domain().ok()?;
        let (t0, t1) = (t0.min(t1), t0.max(t1));
        let span = t1 - t0;
        if !(span.is_finite() && span > 0.0) {
            return None;
        }
        // Arcs of at most a quarter turn, each an exact rational quadratic.
        let count = (span / FRAC_PI_2).ceil().max(1.0);
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let segments = count as usize;
        let at = |t: f64| centre + u * t.cos() + v * t.sin();
        let mut pieces = Vec::with_capacity(segments);
        #[allow(clippy::cast_precision_loss)]
        for s in 0..segments {
            let a = t0 + span * (s as f64) / count;
            let b = t0 + span * ((s + 1) as f64) / count;
            let m = 0.5 * (a + b);
            let weight = (0.5 * (b - a)).cos();
            let middle = centre + (u * m.cos() + v * m.sin()) * (1.0 / weight);
            pieces.push(vec![
                homogeneous(at(a), 1.0),
                homogeneous(middle, weight),
                homogeneous(at(b), 1.0),
            ]);
        }
        Some(pieces)
    };
    let pieces = match data.curve() {
        EdgeCurve::Line => Some(vec![vec![homogeneous(start, 1.0), homogeneous(end, 1.0)]]),
        EdgeCurve::Circle(c) => conic(
            frame.local(c.center()),
            c.u_axis() * c.radius(),
            c.v_axis() * c.radius(),
        ),
        EdgeCurve::Ellipse(e) => conic(
            frame.local(e.center()),
            e.u_axis() * e.semi_major(),
            e.v_axis() * e.semi_minor(),
        ),
        EdgeCurve::NurbsCurve(curve) => data.strict_domain().ok().and_then(|(t0, t1)| {
            let (t0, t1) = (t0.min(t1), t0.max(t1));
            // Weights scaled before knot insertion, which forms `w·P` itself.
            let scale = weight_scale(curve.weights())?;
            let scaled = remus_math::nurbs::curve::NurbsCurve::new(
                curve.degree(),
                curve.knots().to_vec(),
                curve.control_points().to_vec(),
                curve.weights().iter().map(|&w| w / scale).collect(),
            )
            .ok()?;
            let segments = remus_math::nurbs::decompose::curve_to_bezier_segments(&scaled).ok()?;
            let mut pieces = Vec::with_capacity(segments.len());
            for segment in segments {
                let knots = segment.knots();
                let (a, b) = (knots[0], knots[knots.len() - 1]);
                // The part of the segment within the trim, exactly.
                let (lo, hi) = (a.max(t0), b.min(t1));
                if !(lo < hi && b > a) {
                    continue;
                }
                let scale = weight_scale(segment.weights())?;
                let mut piece: Piece = segment
                    .control_points()
                    .iter()
                    .zip(segment.weights())
                    .map(|(&p, &w)| homogeneous(frame.local(p), w / scale))
                    .collect();
                if lo > a {
                    piece = split_at(&piece, (lo - a) / (b - a)).1;
                }
                if hi < b {
                    piece = split_at(&piece, (hi - lo) / (b - lo)).0;
                }
                Bounds::of(&piece)?;
                pieces.push(piece);
            }
            (!pieces.is_empty()).then_some(pieces)
        }),
        EdgeCurve::Parabola(_) | EdgeCurve::Hyperbola(_) => None,
    };
    Ok(pieces)
}

/// An input face read for clearance: its carrier and its boundary (every
/// edge but its own periodic seams).
pub struct FaceContext {
    pub carrier: Carrier,
    /// `None` when a boundary edge cannot be read: nothing is then proven
    /// off the face by its boundary.
    pub boundary: Option<Vec<Piece>>,
    /// The boundary's vertices and its edges' end points: a ray passing
    /// nearer one than `slack` may slip between two edges.
    pub corners: Vec<Point3>,
    /// How near the face counts as meeting it: four times the largest
    /// tolerance of its edges and vertices, and at least the linear
    /// tolerance, plus four times the frame's shift error.
    pub slack: f64,
    /// The frame's shift error.
    pub shift: f64,
}

/// A face's carrier, as far as clearance reads it.
pub enum Carrier {
    Plane {
        normal: Vec3,
        d: f64,
    },
    Cylinder {
        origin: Point3,
        axis: Vec3,
        radius: f64,
    },
    Sphere {
        centre: Point3,
        radius: f64,
    },
    Cone {
        apex: Point3,
        axis: Vec3,
        cos: f64,
        sin: f64,
    },
    Torus {
        centre: Point3,
        axis: Vec3,
        major: f64,
        minor: f64,
    },
    Nurbs(Vec<Patch>),
    Unread,
}

impl FaceContext {
    pub fn read(topo: &Topology, face: FaceId, frame: &Frame) -> Result<Self, OperationsError> {
        let data = topo.face(face)?;
        let carrier = match data.surface() {
            FaceSurface::Plane { normal, d } => Carrier::Plane {
                normal: *normal,
                d: d - normal.dot(position(frame.origin)),
            },
            FaceSurface::Cylinder(c) => Carrier::Cylinder {
                origin: frame.local(c.origin()),
                axis: c.axis(),
                radius: c.radius(),
            },
            FaceSurface::Sphere(s) => Carrier::Sphere {
                centre: frame.local(s.center()),
                radius: s.radius(),
            },
            FaceSurface::Cone(c) => Carrier::Cone {
                apex: frame.local(c.apex()),
                axis: c.axis(),
                cos: c.half_angle().cos(),
                sin: c.half_angle().sin(),
            },
            FaceSurface::Torus(t) => Carrier::Torus {
                centre: frame.local(t.center()),
                axis: t.z_axis(),
                major: t.major_radius(),
                minor: t.minor_radius(),
            },
            FaceSurface::Nurbs(surface) => {
                surface_patches(surface, frame).map_or(Carrier::Unread, Carrier::Nurbs)
            }
        };
        let mut uses = face_edge_uses(topo, face)?;
        // Ties only between equal handles.
        uses.compact_sort_unstable_by_key(|edge| edge.index());
        let mut boundary = Some(Vec::new());
        let mut corners = Vec::new();
        let mut slack = remus_math::tolerance::Tolerance::new().linear;
        for (index, &edge) in uses.iter().enumerate() {
            let repeated =
                (index > 0 && uses[index - 1] == edge) || uses.get(index + 1) == Some(&edge);
            let data = topo.edge(edge)?;
            let vertex_tol = topo
                .vertex(data.start())?
                .tolerance()
                .max(topo.vertex(data.end())?.tolerance());
            slack = slack.max(data.effective_tolerance(vertex_tol));
            if repeated {
                continue;
            }
            corners.push(frame.local(topo.vertex(data.start())?.point()));
            corners.push(frame.local(topo.vertex(data.end())?.point()));
            match (edge_pieces(topo, edge, frame)?, &mut boundary) {
                (Some(pieces), Some(list)) => {
                    let ends = pieces
                        .first()
                        .and_then(|p| p.first())
                        .into_iter()
                        .chain(pieces.last().and_then(|p| p.last()));
                    corners.extend(ends.map(|&p| projected(p)));
                    list.extend(pieces);
                }
                _ => boundary = None,
            }
        }
        Ok(Self {
            carrier,
            boundary,
            corners,
            slack: 4.0 * (slack + frame.error),
            shift: frame.error,
        })
    }

    /// A lower bound on the distance from `point` to the carrier; zero when
    /// none is known. The distance from the axis and along it move no more
    /// than the point does, so the distance to a surface of revolution's
    /// meridian in that half-plane bounds the distance to the surface.
    pub fn distance(&self, point: Point3) -> f64 {
        let meridian = |origin: Point3, axis: Vec3| -> Option<(f64, f64)> {
            let axis = axis.normalize().ok()?;
            let v = point - origin;
            let h = v.dot(axis);
            let radial = v - axis * h;
            Some((h, radial.length()))
        };
        let bound = match &self.carrier {
            Carrier::Plane { normal, d } => {
                let length = normal.length();
                (length > 0.0).then(|| (normal.dot(position(point)) - d).abs() / length)
            }
            Carrier::Cylinder {
                origin,
                axis,
                radius,
            } => meridian(*origin, *axis).map(|(_, rho)| (rho - radius).abs()),
            Carrier::Sphere { centre, radius } => Some(((point - *centre).length() - radius).abs()),
            // Both generator lines through the apex hold every meridian.
            Carrier::Cone {
                apex,
                axis,
                cos,
                sin,
            } => meridian(*apex, *axis).map(|(h, rho)| {
                rho.mul_add(*cos, -h * sin)
                    .abs()
                    .min(rho.mul_add(*cos, h * sin).abs())
            }),
            Carrier::Torus {
                centre,
                axis,
                major,
                minor,
            } => meridian(*centre, *axis).map(|(h, rho)| ((rho - major).hypot(h) - minor).abs()),
            Carrier::Nurbs(_) | Carrier::Unread => None,
        };
        bound
            .filter(|d| d.is_finite())
            .map_or(0.0, |d| (d * (1.0 - 1e-12)).max(0.0))
    }

    /// The nearest point of the carrier, for carriers a ball meets in one
    /// connected patch (planes, cylinders).
    pub fn project(&self, point: Point3) -> Option<Point3> {
        match &self.carrier {
            Carrier::Plane { normal, d } => {
                let length2 = normal.dot(*normal);
                (length2 > 0.0)
                    .then(|| point - *normal * ((normal.dot(position(point)) - d) / length2))
            }
            Carrier::Cylinder {
                origin,
                axis,
                radius,
            } => {
                let axis = axis.normalize().ok()?;
                let v = point - *origin;
                let h = v.dot(axis);
                let radial = (v - axis * h).normalize().ok()?;
                Some(*origin + axis * h + radial * *radius)
            }
            _ => None,
        }
    }

    /// Whether `point`, on a plane or cylinder carrier, lies on the face,
    /// read by the parity of a path's crossings with the boundary pieces
    /// (see the module documentation); `None` when no path settles it.
    pub fn contains_exactly(
        &self,
        point: Point3,
        budget: &mut Budget,
    ) -> Result<Option<bool>, OperationsError> {
        let Some(boundary) = &self.boundary else {
            return Ok(None);
        };
        let paths: Vec<Vec<Leg>> = match &self.carrier {
            Carrier::Plane { normal, .. } => {
                let Ok(n) = normal.normalize() else {
                    return Ok(None);
                };
                let helper = if n.x().abs() <= n.y().abs() && n.x().abs() <= n.z().abs() {
                    Vec3::new(1.0, 0.0, 0.0)
                } else if n.y().abs() <= n.z().abs() {
                    Vec3::new(0.0, 1.0, 0.0)
                } else {
                    Vec3::new(0.0, 0.0, 1.0)
                };
                let Ok(d1) = n.cross(helper).normalize() else {
                    return Ok(None);
                };
                let d2 = n.cross(d1);
                [d1, -d1, d2, -d2]
                    .into_iter()
                    .map(|d| vec![Leg::ray(point, d, d.cross(n), None)])
                    .collect()
            }
            Carrier::Cylinder { origin, axis, .. } => {
                let Ok(a) = axis.normalize() else {
                    return Ok(None);
                };
                let v = point - *origin;
                let height = v.dot(a);
                let radial = v - a * height;
                let rho = radial.length();
                let Ok(out) = radial.normalize() else {
                    return Ok(None);
                };
                let along = a.cross(out);
                let mut paths = Vec::new();
                // The ruling first; then round the circle through the point
                // by a turn and up or down the ruling there, for a point
                // whose own ruling holds a boundary vertex (a periodic
                // seam's, on a rim).
                for turn in [0.0_f64, 0.5, -0.5, 1.5, -1.5] {
                    let (sin, cos) = turn.sin_cos();
                    let out_there = out * cos + along * sin;
                    let there = *origin + a * height + out_there * rho;
                    for d in [a, -a] {
                        let ruling =
                            Leg::ray(there, d, d.cross(out_there), Some((*origin, out_there)));
                        if turn == 0.0 {
                            paths.push(vec![ruling]);
                            continue;
                        }
                        let sense = turn.signum();
                        let arc = Leg {
                            at: point,
                            normal: a,
                            within: vec![
                                (*origin, along * sense),
                                (*origin, a.cross(out_there) * -sense),
                            ],
                        };
                        paths.push(vec![arc, ruling]);
                    }
                }
                paths
            }
            _ => return Ok(None),
        };
        'paths: for path in paths {
            for leg in &path {
                if self
                    .corners
                    .iter()
                    .any(|&corner| leg.near(corner, self.slack))
                {
                    continue 'paths;
                }
            }
            let mut inside = false;
            for leg in &path {
                for piece in boundary {
                    match piece_parity(piece.clone(), leg, 4.0 * self.shift, budget, 0)? {
                        Some(odd) => inside ^= odd,
                        None => continue 'paths,
                    }
                }
            }
            return Ok(Some(inside));
        }
        Ok(None)
    }

    /// Whether some boundary edge may come within `radius` of `centre`.
    pub fn boundary_near(
        &self,
        centre: Point3,
        radius: f64,
        budget: &mut Budget,
    ) -> Result<bool, OperationsError> {
        let Some(boundary) = &self.boundary else {
            return Ok(true);
        };
        for piece in boundary {
            if piece_near(piece.clone(), centre, radius, budget, 0)? {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// Whether a boundary piece crosses a leg of a path an odd number of times;
/// `None` when that is not settled. Within the leg's region, a curve from one
/// end to the other crosses the leg's plane an odd number of times, counted
/// with multiplicity, exactly when its two ends are on opposite sides, and a
/// tangency (an even multiplicity) does not move a point in or out. `floor`
/// is added to every sign's allowance.
fn piece_parity(
    piece: Piece,
    leg: &Leg,
    floor: f64,
    budget: &mut Budget,
    depth: usize,
) -> Result<Option<bool>, OperationsError> {
    budget.spend()?;
    let mut magnitude = std::iter::once(leg.at)
        .chain(leg.within.iter().map(|&(at, _)| at))
        .flat_map(|p| [p.x().abs(), p.y().abs(), p.z().abs()])
        .fold(1.0_f64, f64::max);
    let mut points = Vec::with_capacity(piece.len());
    for &control in &piece {
        if !(control[3].is_finite() && control[3] > 0.0) {
            return Ok(None);
        }
        let p = projected(control);
        if !(p.x().is_finite() && p.y().is_finite() && p.z().is_finite()) {
            return Ok(None);
        }
        magnitude = magnitude.max(p.x().abs()).max(p.y().abs()).max(p.z().abs());
        points.push(p);
    }
    let (Some(&first), Some(&last)) = (points.first(), points.last()) else {
        return Ok(Some(false));
    };
    // Ten rounding allowances: the dot products' own rounding is far less.
    let pad = 10.0 * PAD * magnitude + floor;
    let across = |p: Point3| (p - leg.at).dot(leg.normal);
    if points.iter().all(|&p| across(p) > pad)
        || points.iter().all(|&p| across(p) < -pad)
        || leg
            .within
            .iter()
            .any(|&(at, dir)| points.iter().all(|&p| (p - at).dot(dir) < -pad))
    {
        return Ok(Some(false));
    }
    if leg
        .within
        .iter()
        .all(|&(at, dir)| points.iter().all(|&p| (p - at).dot(dir) > pad))
        && across(first).abs() > pad
        && across(last).abs() > pad
    {
        return Ok(Some((across(first) > 0.0) != (across(last) > 0.0)));
    }
    if depth >= MAX_DEPTH {
        return Ok(None);
    }
    let (a, b) = halve(&piece);
    let Some(a) = piece_parity(a, leg, floor, budget, depth + 1)? else {
        return Ok(None);
    };
    Ok(piece_parity(b, leg, floor, budget, depth + 1)?.map(|b| a ^ b))
}

/// A leg of a path along a carrier: the part of the plane through `at` with
/// the normal `normal` within every half-space `(x - p)·d > 0` of `within`,
/// where it meets the carrier. A ray along a plane, a ruling (on the side of
/// the axis it is on) or an arc of a cylinder's circle.
struct Leg {
    at: Point3,
    normal: Vec3,
    within: Vec<(Point3, Vec3)>,
}

impl Leg {
    /// The ray from `at` along `direction`, in the plane with the normal
    /// `normal`, on a cylinder on the `out` side of the axis through
    /// `origin`.
    fn ray(at: Point3, direction: Vec3, normal: Vec3, side: Option<(Point3, Vec3)>) -> Self {
        Self {
            at,
            normal,
            within: std::iter::once((at, direction)).chain(side).collect(),
        }
    }

    /// Whether `point` lies within `slack` of the leg.
    fn near(&self, point: Point3, slack: f64) -> bool {
        (point - self.at).dot(self.normal).abs() <= slack
            && self
                .within
                .iter()
                .all(|&(at, dir)| (point - at).dot(dir) >= -slack)
    }
}

/// Whether a boundary piece may come within `radius` of `centre`: true as
/// soon as a point of it does, false once its hull is farther, and true when
/// it is halved down to an eighth of the radius without either.
fn piece_near(
    piece: Piece,
    centre: Point3,
    radius: f64,
    budget: &mut Budget,
    depth: usize,
) -> Result<bool, OperationsError> {
    budget.spend()?;
    let (Some(&first), Some(&last)) = (piece.first(), piece.last()) else {
        return Ok(false);
    };
    if (projected(first) - centre).length() <= radius
        || (projected(last) - centre).length() <= radius
    {
        return Ok(true);
    }
    let Some(bounds) = Bounds::of(&piece) else {
        return Ok(true);
    };
    if bounds.distance_to(centre) > radius {
        return Ok(false);
    }
    if depth >= MAX_DEPTH || bounds.half_diagonal() <= radius / 8.0 {
        return Ok(true);
    }
    let (a, b) = halve(&piece);
    Ok(piece_near(a, centre, radius, budget, depth + 1)?
        || piece_near(b, centre, radius, budget, depth + 1)?)
}

#[cfg(test)]
pub mod tests;
