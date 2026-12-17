//! Clearance of a fillet band that runs out at both ends.
//!
//! A chain whose two faces are tangent at both of its end vertices (each half
//! of an equal-diameter pipe tee's seam) is built as one walked band from end
//! to end, a lune between its contacts. Nothing at its ends can stop it, so a
//! radius too large for the part shows only in where the band runs: through a
//! wall it should stay inside (a bore fillet of 11 on a wall 3 thick), or with
//! a contact past the end of its support (an outer fillet of 40 on a run 50
//! long). The band is accepted only once both are proven not to happen:
//!
//! * every contact edge lies inside the input face it rolls on: it meets no
//!   boundary edge of that face (its own periodic seam is no boundary), and
//!   a point of it (the middle, or the nearest to it a ray settles) lies on
//!   the face;
//! * every band face meets no other face of the input.
//!
//! Both are proven on convex hulls, never on samples. The band, its contacts
//! and every boundary edge are cut into rational Bézier pieces (lines, and
//! arcs of circles and ellipses as exact rational quadratics), each of which
//! lies in the hull of its control points, and pieces are halved until they
//! are shown apart:
//!
//! * a contact piece is clear when no boundary edge comes within its ball (the
//!   ball about its control box);
//! * a band piece is clear of a face when its ball misses the face's carrier
//!   (planes, cylinders, spheres, cones and tori, read by a lower bound on the
//!   distance to them), or when it misses the face's boundary and a point of
//!   the carrier in the ball lies off the face: a ball meets a plane or a
//!   cylinder in one connected patch, so a patch that holds no boundary point
//!   is all on the face or all off it. Against a NURBS face, the band's and the
//!   face's pieces are halved until their boxes are apart.
//!
//! Which side of a face's trim a carrier point lies on is decided against the
//! boundary pieces themselves, never a sampled polygon (whose chords cut
//! slivers off every curved rim): a path from the point along the carrier to
//! infinity (a ray in the plane; on a cylinder the ruling, or an arc of the
//! circle through the point and then the ruling there, for a point on a
//! periodic seam whose rims hold a vertex on its own ruling) is crossed by the
//! boundary an odd number of times exactly when the point is on the face, and
//! each piece's crossings with each leg of the path are counted by halving it
//! until its control points lie wholly on one side of the leg's plane, wholly
//! outside the leg's region, or wholly inside it with its two end points
//! certified on opposite sides or the same side. A path passing within the faces' tolerance
//! of a boundary vertex, or a piece not settled within [`MAX_DEPTH`] halvings,
//! leaves the point unread, and an unread point is never taken as off (or on)
//! the face. Other carriers are not read so.
//!
//! What is not proven within [`MAX_DEPTH`] halvings, or before a piece is
//! smaller than the faces' tolerance, or within [`WORK_LIMIT`] steps, is
//! refused. The only exception is a ball about each vertex the band runs out
//! to (an input vertex on the band and on both its supports), of radius
//! [`exempt_radius`]: there the band narrows to nothing between two tangent
//! faces, and every face meeting that vertex touches it.
//!
//! Control nets are read with their weights scaled so the largest is one, and
//! a net whose smallest scaled weight is below [`MIN_WEIGHT`] is not read: a
//! weight so small that `w·P` loses its digits would move the hull. Every
//! point, net and carrier is read relative to a vertex of the part, so a box's
//! rounding allowance follows the part's size, not its distance from the
//! origin; the rounding of that shift is added to every face's slack. Far
//! out, an allowance read from the coordinates themselves would outgrow the
//! ball about a run-out vertex, where the band's contacts close tangentially
//! onto the boundary and are proven clear of it only by small boxes.
//!
//! One reading rests on the kernel rather than on a proof: that the band and
//! its contacts lie on their surfaces (the walk's own tolerance).

use remus_math::compact_sort::CompactSort;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::VertexId;

use remus_blend::BlendResult;
use remus_math::det_hash::{DetHashMap, DetHashSet};

use crate::OperationsError;

/// Halvings any one piece may take before it is refused.
const MAX_DEPTH: usize = 60;
/// Pieces examined in one guard call before it refuses.
const WORK_LIMIT: usize = 1 << 22;
/// The smallest weight of a control net, once its largest is scaled to one,
/// that is still read.
const MIN_WEIGHT: f64 = 1e-150;
/// The rounding allowance of a box, relative to its largest coordinate (and
/// at least one).
const PAD: f64 = 1e-12;

/// A homogeneous control point `(w·P, w)`.
type Homogeneous = [f64; 4];
/// A rational Bézier curve piece.
type Piece = Vec<Homogeneous>;
/// A rational Bézier patch, rows along `u`.
type Patch = Vec<Vec<Homogeneous>>;

/// Refuse a fillet whose bands run out at both ends unless every band is
/// proven clear of the rest of the input and every contact inside its
/// support. See the module documentation.
///
/// # Errors
///
/// Returns [`OperationsError::InvalidInput`] naming the violation or what
/// could not be proven, or the error of a failed topology lookup.
#[allow(clippy::too_many_lines)]
pub(super) fn refuse_band_off_input(
    topo: &Topology,
    operation: &'static str,
    input: SolidId,
    result: &BlendResult,
    radius: f64,
) -> Result<(), OperationsError> {
    let refuse = |what: String| OperationsError::InvalidInput {
        reason: format!("{operation}: the radius {radius} {what}"),
    };
    let Some(origins) = &result.face_origins else {
        return Err(refuse(
            "band cannot be shown clear of the part: the build names no supports".to_owned(),
        ));
    };
    let input_faces = solid_faces(topo, input)?;
    let input_set: DetHashSet<FaceId> = input_faces.iter().copied().collect();
    let result_faces: DetHashSet<FaceId> = solid_faces(topo, result.solid)?.into_iter().collect();
    let bands: Vec<(FaceId, Vec<FaceId>)> = origins
        .created
        .iter()
        .filter(|(face, _)| result_faces.contains(face) && !input_set.contains(face))
        .cloned()
        .collect();
    let band_set: DetHashSet<FaceId> = bands.iter().map(|(face, _)| *face).collect();
    // Edges two built faces share join pieces of one band: no contact.
    let mut built_uses: DetHashMap<EdgeId, usize> = DetHashMap::default();
    for &(band, _) in &bands {
        for edge in face_edges(topo, band)? {
            *built_uses.entry(edge).or_default() += 1;
        }
    }
    let frame = Frame::of(topo, &input_faces)?;
    let mut contexts: DetHashMap<FaceId, FaceContext> = DetHashMap::default();
    for &face in &input_faces {
        contexts.insert(face, FaceContext::read(topo, face, &frame)?);
    }

    let mut budget = Budget { left: WORK_LIMIT };
    for (band, supports) in &bands {
        if supports.is_empty() || supports.iter().any(|face| !input_set.contains(face)) {
            return Err(refuse(format!(
                "band (face {}) cannot be shown clear of the part: its supports are not faces \
                 of the input",
                band.index()
            )));
        }
        // The run-out vertices: on the band, and on every one of its
        // supports. A vertex of one support only (where a contact meets a
        // cap) is no run-out, and is proven like any other point.
        let mut on_supports: Option<DetHashSet<VertexId>> = None;
        for &support in supports {
            let mut vertices = DetHashSet::default();
            for edge in face_edges(topo, support)? {
                let data = topo.edge(edge)?;
                vertices.insert(data.start());
                vertices.insert(data.end());
            }
            on_supports = Some(match on_supports {
                None => vertices,
                Some(common) => common.intersection(&vertices).copied().collect(),
            });
        }
        let run_outs = on_supports.unwrap_or_default();
        let mut centres: Vec<Point3> = Vec::new();
        let mut contacts: Vec<EdgeId> = Vec::new();
        for edge in face_edges(topo, *band)? {
            let data = topo.edge(edge)?;
            for vertex in [data.start(), data.end()] {
                if run_outs.contains(&vertex) {
                    let point = frame.local(topo.vertex(vertex)?.point());
                    if !centres.contains(&point) {
                        centres.push(point);
                    }
                }
            }
            if built_uses.get(&edge).copied().unwrap_or(0) < 2 {
                contacts.push(edge);
            }
        }
        let exempt = Exempt::new(centres, radius);

        // Contacts inside their supports.
        for &edge in &contacts {
            let Some(pieces) = edge_pieces(topo, edge, &frame)? else {
                return Err(refuse(format!(
                    "band leaves its support: its contact (edge {}) cannot be read",
                    edge.index()
                )));
            };
            let points: Vec<Point3> = edge_points(topo, edge)?
                .into_iter()
                .map(|p| frame.local(p))
                .collect();
            let middle = points[0];
            let Some(support) = supports
                .iter()
                .copied()
                .map(|face| (face, contexts[&face].distance(middle)))
                .min_by(|a, b| a.1.total_cmp(&b.1))
                .map(|(face, _)| face)
            else {
                continue;
            };
            let context = &contexts[&support];
            // Clear of the boundary (proven below), the contact is all on
            // the face or all off it: the first of its points a ray settles
            // says which. A point on a line of symmetry may have a boundary
            // vertex on every ray, so the middle is not the only one tried.
            let mut on_face = None;
            for &point in &points {
                if let Some(on_carrier) = context.project(point) {
                    on_face = context.contains_exactly(on_carrier, &mut budget)?;
                }
                if on_face.is_some() {
                    break;
                }
            }
            if on_face != Some(true) {
                let middle = frame.global(middle);
                let what = if on_face.is_some() {
                    "off"
                } else {
                    "not shown on"
                };
                return Err(refuse(format!(
                    "band leaves its support: its contact (edge {}) passes ({:.4}, {:.4}, \
                     {:.4}), {what} face {}",
                    edge.index(),
                    middle.x(),
                    middle.y(),
                    middle.z(),
                    support.index()
                )));
            }
            for piece in pieces {
                if let Some(point) =
                    contact_meets_boundary(piece, context, &exempt, &mut budget, 0)?
                {
                    let point = frame.global(point);
                    return Err(refuse(format!(
                        "band leaves its support: its contact (edge {}) is not proven clear of \
                         the boundary of face {} near ({:.4}, {:.4}, {:.4})",
                        edge.index(),
                        support.index(),
                        point.x(),
                        point.y(),
                        point.z()
                    )));
                }
            }
        }

        // The band clear of every other face.
        let FaceSurface::Nurbs(surface) = topo.face(*band)?.surface() else {
            return Err(refuse(format!(
                "band (face {}) cannot be shown clear of the part: it is not a NURBS face",
                band.index()
            )));
        };
        let patches = surface_patches(surface, &frame).ok_or_else(|| {
            refuse(format!(
                "band (face {}) cannot be shown clear of the part: its surface cannot be read",
                band.index()
            ))
        })?;
        for &face in &input_faces {
            if supports.contains(&face) || band_set.contains(&face) {
                continue;
            }
            let context = &contexts[&face];
            for patch in &patches {
                if let Some(point) =
                    band_meets_face(patch.clone(), context, &exempt, &mut budget, 0)?
                {
                    let point = frame.global(point);
                    return Err(refuse(format!(
                        "band runs through a face of the part: it is not proven clear of face {} \
                         near ({:.4}, {:.4}, {:.4})",
                        face.index(),
                        point.x(),
                        point.y(),
                        point.z()
                    )));
                }
            }
        }
    }
    Ok(())
}

/// The radius of the ball about each run-out vertex left unproven: a
/// ten-thousandth of the radius, and at least `4e-4`, well past the faces'
/// tolerance, where the band is far narrower than that.
fn exempt_radius(radius: f64) -> f64 {
    (1e-4 * radius.abs()).max(4e-4)
}

/// Coordinates relative to a vertex of the part.
struct Frame {
    origin: Point3,
    /// A bound on what the shift moves a point by in rounding: a few units
    /// in the last place of the origin's largest coordinate.
    error: f64,
}

impl Frame {
    fn of(topo: &Topology, faces: &[FaceId]) -> Result<Self, OperationsError> {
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

    fn at(origin: Point3) -> Self {
        let magnitude = [origin.x(), origin.y(), origin.z()]
            .into_iter()
            .fold(0.0_f64, |m, x| m.max(x.abs()));
        Self {
            origin,
            error: 8.0 * f64::EPSILON * magnitude,
        }
    }

    fn local(&self, point: Point3) -> Point3 {
        let v = point - self.origin;
        Point3::new(v.x(), v.y(), v.z())
    }

    fn global(&self, point: Point3) -> Point3 {
        self.origin + position(point)
    }
}

/// Work left in one guard call.
struct Budget {
    left: usize,
}

impl Budget {
    fn spend(&mut self) -> Result<(), OperationsError> {
        if self.left == 0 {
            return Err(OperationsError::InvalidInput {
                reason: format!(
                    "fillet: the band cannot be shown clear of the part within {WORK_LIMIT} steps"
                ),
            });
        }
        self.left -= 1;
        Ok(())
    }
}

/// Balls about the run-out vertices.
struct Exempt {
    centres: Vec<Point3>,
    radius: f64,
}

impl Exempt {
    fn new(centres: Vec<Point3>, radius: f64) -> Self {
        Self {
            centres,
            radius: exempt_radius(radius),
        }
    }

    fn covers(&self, bounds: &Bounds) -> bool {
        let (centre, half) = (bounds.centre(), bounds.half_diagonal());
        self.centres
            .iter()
            .any(|&v| (centre - v).length() + half <= self.radius)
    }
}

/// An axis-aligned box about a control net, padded for rounding.
#[derive(Clone, Copy)]
struct Bounds {
    lo: [f64; 3],
    hi: [f64; 3],
}

impl Bounds {
    /// The box of the projected control points, or `None` when a weight is not
    /// positive and finite or a coordinate is not finite.
    fn of<'a>(points: impl IntoIterator<Item = &'a Homogeneous>) -> Option<Self> {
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

    fn centre(&self) -> Point3 {
        Point3::new(
            0.5 * (self.lo[0] + self.hi[0]),
            0.5 * (self.lo[1] + self.hi[1]),
            0.5 * (self.lo[2] + self.hi[2]),
        )
    }

    fn half_diagonal(&self) -> f64 {
        let d = Vec3::new(
            self.hi[0] - self.lo[0],
            self.hi[1] - self.lo[1],
            self.hi[2] - self.lo[2],
        );
        0.5 * d.length()
    }

    /// The distance from `point` to the box, zero inside it.
    fn distance_to(&self, point: Point3) -> f64 {
        let p = [point.x(), point.y(), point.z()];
        let mut sum = 0.0;
        for k in 0..3 {
            let gap = (self.lo[k] - p[k]).max(p[k] - self.hi[k]).max(0.0);
            sum += gap * gap;
        }
        sum.sqrt()
    }

    /// The distance between two boxes, zero when they overlap.
    fn gap(&self, other: &Self) -> f64 {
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

fn projected(point: Homogeneous) -> Point3 {
    Point3::new(
        point[0] / point[3],
        point[1] / point[3],
        point[2] / point[3],
    )
}

fn homogeneous(point: Point3, weight: f64) -> Homogeneous {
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
fn halve(piece: &[Homogeneous]) -> (Piece, Piece) {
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
fn halve_patch(patch: &Patch) -> (Patch, Patch) {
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
fn surface_patches(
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

/// The edges of a face's wires, each use listed.
fn face_edge_uses(topo: &Topology, face: FaceId) -> Result<Vec<EdgeId>, OperationsError> {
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
fn face_edges(topo: &Topology, face: FaceId) -> Result<Vec<EdgeId>, OperationsError> {
    let mut seen = DetHashSet::default();
    Ok(face_edge_uses(topo, face)?
        .into_iter()
        .filter(|&edge| seen.insert(edge))
        .collect())
}

/// Interior points of an edge, at sixteenths of its trim, the middle first
/// and then outwards from it.
fn edge_points(topo: &Topology, edge: EdgeId) -> Result<Vec<Point3>, OperationsError> {
    let samples = super::sample_edge(topo, edge, 16)?;
    if samples.len() != 17 {
        return Err(OperationsError::InvalidInput {
            reason: format!("fillet: edge {} has no middle point", edge.index()),
        });
    }
    let mut order: Vec<usize> = (1..16).collect();
    order.compact_sort_unstable_by_key(|&i| (i.abs_diff(8), i));
    Ok(order.into_iter().map(|i| samples[i]).collect())
}

/// An edge over exactly its trim as rational Bézier pieces in `frame`, or
/// `None` when it
/// cannot be read so (parabolas, hyperbolas, NURBS with a weight that is not
/// positive or too small, or without a trim).
fn edge_pieces(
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
        let count = (span / std::f64::consts::FRAC_PI_2).ceil().max(1.0);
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
        EdgeCurve::Parabola(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::PerpendicularCylinderSection(_) => None,
    };
    Ok(pieces)
}

/// An input face read for clearance: its carrier and its boundary (every
/// edge but its own periodic seams).
struct FaceContext {
    carrier: Carrier,
    /// `None` when a boundary edge cannot be read: nothing is then proven
    /// off the face by its boundary.
    boundary: Option<Vec<Piece>>,
    /// The boundary's vertices and its edges' end points: a ray passing
    /// nearer one than `slack` may slip between two edges.
    corners: Vec<Point3>,
    /// How near the face counts as meeting it: four times the largest
    /// tolerance of its edges and vertices, and at least the linear
    /// tolerance, plus four times the frame's shift error.
    slack: f64,
    /// The frame's shift error.
    shift: f64,
}

/// A face's carrier, as far as clearance reads it.
enum Carrier {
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
    fn read(topo: &Topology, face: FaceId, frame: &Frame) -> Result<Self, OperationsError> {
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
    fn distance(&self, point: Point3) -> f64 {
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
    fn project(&self, point: Point3) -> Option<Point3> {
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
    fn contains_exactly(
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
    fn boundary_near(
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

/// A point near which a contact piece is not proven clear of the face's
/// boundary, or `None` when it is.
fn contact_meets_boundary(
    piece: Piece,
    face: &FaceContext,
    exempt: &Exempt,
    budget: &mut Budget,
    depth: usize,
) -> Result<Option<Point3>, OperationsError> {
    budget.spend()?;
    let Some(bounds) = Bounds::of(&piece) else {
        return Ok(piece.first().map(|&p| projected(p)));
    };
    if exempt.covers(&bounds) {
        return Ok(None);
    }
    let (centre, half) = (bounds.centre(), bounds.half_diagonal());
    if !face.boundary_near(centre, half + face.slack, budget)? {
        return Ok(None);
    }
    if depth >= MAX_DEPTH || half < face.slack {
        return Ok(Some(centre));
    }
    let (a, b) = halve(&piece);
    if let Some(point) = contact_meets_boundary(a, face, exempt, budget, depth + 1)? {
        return Ok(Some(point));
    }
    contact_meets_boundary(b, face, exempt, budget, depth + 1)
}

/// A point near which a band patch is not proven clear of the face, or
/// `None` when it is.
fn band_meets_face(
    patch: Patch,
    face: &FaceContext,
    exempt: &Exempt,
    budget: &mut Budget,
    depth: usize,
) -> Result<Option<Point3>, OperationsError> {
    budget.spend()?;
    let Some(bounds) = Bounds::of(patch.iter().flatten()) else {
        return Ok(patch
            .first()
            .and_then(|row| row.first())
            .map(|&p| projected(p)));
    };
    if exempt.covers(&bounds) {
        return Ok(None);
    }
    let (centre, half) = (bounds.centre(), bounds.half_diagonal());
    let reach = half + face.slack;
    match &face.carrier {
        Carrier::Nurbs(face_patches) => {
            let near: Vec<Patch> = face_patches
                .iter()
                .filter(|face_patch| {
                    Bounds::of(face_patch.iter().flatten())
                        .is_none_or(|other| other.gap(&bounds) <= face.slack)
                })
                .cloned()
                .collect();
            return pairs_meet(patch, near, face.slack, exempt, budget, depth);
        }
        Carrier::Unread => {}
        _ => {
            if face.distance(centre) > reach {
                return Ok(None);
            }
            // A ball meets a plane or cylinder in one connected patch:
            // holding no boundary point, it is all on the face or all off
            // it, and the carrier point nearest the centre (inside the ball)
            // says which.
            if let Some(on_carrier) = face.project(centre)
                && !face.boundary_near(centre, reach, budget)?
                && face.contains_exactly(on_carrier, budget)? == Some(false)
            {
                return Ok(None);
            }
        }
    }
    if depth >= MAX_DEPTH || half < face.slack {
        return Ok(Some(centre));
    }
    let (a, b) = halve_patch(&patch);
    if let Some(point) = band_meets_face(a, face, exempt, budget, depth + 1)? {
        return Ok(Some(point));
    }
    band_meets_face(b, face, exempt, budget, depth + 1)
}

/// A point near which a band patch is not proven clear of the given patches
/// of a NURBS face, or `None` when it is; the larger of each pair is halved.
fn pairs_meet(
    patch: Patch,
    others: Vec<Patch>,
    slack: f64,
    exempt: &Exempt,
    budget: &mut Budget,
    depth: usize,
) -> Result<Option<Point3>, OperationsError> {
    budget.spend()?;
    let Some(bounds) = Bounds::of(patch.iter().flatten()) else {
        return Ok(patch
            .first()
            .and_then(|row| row.first())
            .map(|&p| projected(p)));
    };
    if exempt.covers(&bounds) {
        return Ok(None);
    }
    let mut near: Vec<(Patch, Bounds)> = Vec::new();
    for other in others {
        let Some(other_bounds) = Bounds::of(other.iter().flatten()) else {
            return Ok(Some(bounds.centre()));
        };
        if other_bounds.gap(&bounds) > slack {
            continue;
        }
        near.push((other, other_bounds));
    }
    if near.is_empty() {
        return Ok(None);
    }
    let half = bounds.half_diagonal();
    let largest = near
        .iter()
        .map(|(_, b)| b.half_diagonal())
        .fold(0.0_f64, f64::max);
    if depth >= MAX_DEPTH || (half < slack && largest < slack) {
        return Ok(Some(bounds.centre()));
    }
    if half >= largest {
        let others: Vec<Patch> = near.into_iter().map(|(p, _)| p).collect();
        let (a, b) = halve_patch(&patch);
        if let Some(point) = pairs_meet(a, others.clone(), slack, exempt, budget, depth + 1)? {
            return Ok(Some(point));
        }
        return pairs_meet(b, others, slack, exempt, budget, depth + 1);
    }
    let mut halves = Vec::with_capacity(2 * near.len());
    for (other, other_bounds) in near {
        if other_bounds.half_diagonal() >= half {
            let (a, b) = halve_patch(&other);
            halves.push(a);
            halves.push(b);
        } else {
            halves.push(other);
        }
    }
    pairs_meet(patch, halves, slack, exempt, budget, depth + 1)
}

#[cfg(test)]
mod tests;
