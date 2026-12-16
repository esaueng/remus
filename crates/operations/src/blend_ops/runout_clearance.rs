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
//!   its middle point lies on the face;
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
//!   the carrier in the ball lies off the face: a ball meets a plane, cylinder
//!   or sphere in one connected patch, so a patch that holds no boundary point
//!   is all on the face or all off it. Against a NURBS face, the band's and the
//!   face's pieces are halved until their boxes are apart.
//!
//! What is not proven within [`MAX_DEPTH`] halvings, or before a piece is
//! smaller than the faces' tolerance, or within [`WORK_LIMIT`] steps, is
//! refused. The only exception is a ball about each vertex the band runs out
//! to (an input vertex on the band and on both its supports), of radius
//! [`exempt_radius`]: there the band narrows to nothing between two tangent
//! faces, and every face meeting that vertex touches it.
//!
//! Two readings rest on the kernel's own tools rather than on a proof: which
//! side of a face's trim a carrier point lies on (the trim classifier every
//! ray cast uses), and that the band and its contacts lie on their surfaces
//! (the walk's own tolerance).

use remus_math::compact_sort::CompactSort;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::VertexId;

use remus_blend::BlendResult;
use remus_check::classify::PreparedFaceTrim;
use remus_math::det_hash::{DetHashMap, DetHashSet};

use crate::OperationsError;

/// Halvings any one piece may take before it is refused.
const MAX_DEPTH: usize = 60;
/// Pieces examined in one guard call before it refuses.
const WORK_LIMIT: usize = 1 << 22;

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
    let mut contexts: DetHashMap<FaceId, FaceContext<'_>> = DetHashMap::default();
    for &face in &input_faces {
        contexts.insert(face, FaceContext::read(topo, face)?);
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
                    let point = topo.vertex(vertex)?.point();
                    if !centres.contains(&point) {
                        centres.push(point);
                    }
                }
            }
            if built_uses.get(&edge).copied().unwrap_or(0) < 2 {
                contacts.push(edge);
            }
        }
        let exempt = Exempt {
            centres,
            radius: exempt_radius(radius),
        };

        // Contacts inside their supports.
        for &edge in &contacts {
            let Some(pieces) = edge_pieces(topo, edge)? else {
                return Err(refuse(format!(
                    "band leaves its support: its contact (edge {}) cannot be read",
                    edge.index()
                )));
            };
            let middle = edge_middle(topo, edge)?;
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
            if context.contains_projection(middle) != Some(true) {
                return Err(refuse(format!(
                    "band leaves its support: its contact (edge {}) passes ({:.4}, {:.4}, \
                     {:.4}), off face {}",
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
        let patches = surface_patches(surface).ok_or_else(|| {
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
        let pad = 1e-12 * magnitude;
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

/// A point as a vector from the origin.
fn position(point: Point3) -> Vec3 {
    Vec3::new(point.x(), point.y(), point.z())
}

fn mix(p: Homogeneous, q: Homogeneous) -> Homogeneous {
    std::array::from_fn(|k| 0.5 * (p[k] + q[k]))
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

/// A NURBS surface as its Bézier patches, or `None` when it cannot be cut
/// into patches with positive weights.
fn surface_patches(surface: &remus_math::nurbs::surface::NurbsSurface) -> Option<Vec<Patch>> {
    let patches = remus_math::nurbs::decompose::surface_to_bezier_patches(surface).ok()?;
    let mut out = Vec::with_capacity(patches.len());
    for patch in patches {
        let points = patch.surface.control_points();
        let weights = patch.surface.weights();
        let net: Patch = points
            .iter()
            .zip(weights)
            .map(|(row, ws)| {
                row.iter()
                    .zip(ws)
                    .map(|(&p, &w)| homogeneous(p, w))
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

/// The point of an edge at the middle of its trim.
fn edge_middle(topo: &Topology, edge: EdgeId) -> Result<Point3, OperationsError> {
    let samples = super::sample_edge(topo, edge, 2)?;
    samples
        .get(1)
        .copied()
        .ok_or_else(|| OperationsError::InvalidInput {
            reason: format!("fillet: edge {} has no middle point", edge.index()),
        })
}

/// An edge as rational Bézier pieces whose hulls hold it over its trim, or
/// `None` when it cannot be read so (parabolas, hyperbolas, NURBS with a
/// weight that is not positive).
fn edge_pieces(topo: &Topology, edge: EdgeId) -> Result<Option<Vec<Piece>>, OperationsError> {
    let data = topo.edge(edge)?;
    let start = topo.vertex(data.start())?.point();
    let end = topo.vertex(data.end())?.point();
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
        EdgeCurve::Circle(c) => conic(c.center(), c.u_axis() * c.radius(), c.v_axis() * c.radius()),
        EdgeCurve::Ellipse(e) => conic(
            e.center(),
            e.u_axis() * e.semi_major(),
            e.v_axis() * e.semi_minor(),
        ),
        EdgeCurve::NurbsCurve(curve) => {
            let trim = data.strict_domain().ok();
            remus_math::nurbs::decompose::curve_to_bezier_segments(curve)
                .ok()
                .and_then(|segments| {
                    let mut pieces = Vec::with_capacity(segments.len());
                    for segment in segments {
                        let knots = segment.knots();
                        let (a, b) = (knots[0], knots[knots.len() - 1]);
                        // Whole segments meeting the trim: a superset of it.
                        if let Some((t0, t1)) = trim
                            && (b < t0.min(t1) || a > t0.max(t1))
                        {
                            continue;
                        }
                        let piece: Piece = segment
                            .control_points()
                            .iter()
                            .zip(segment.weights())
                            .map(|(&p, &w)| homogeneous(p, w))
                            .collect();
                        Bounds::of(&piece)?;
                        pieces.push(piece);
                    }
                    Some(pieces)
                })
        }
        EdgeCurve::Parabola(_) | EdgeCurve::Hyperbola(_) => None,
    };
    Ok(pieces)
}

/// An input face read for clearance: its carrier, its boundary (every edge
/// but its own periodic seams) and, lazily, its trim.
struct FaceContext<'a> {
    topo: &'a Topology,
    face: FaceId,
    carrier: Carrier,
    /// `None` when a boundary edge cannot be read: nothing is then proven
    /// off the face by its boundary.
    boundary: Option<Vec<Piece>>,
    /// How near the face counts as meeting it: four times the largest
    /// tolerance of its edges and vertices, and at least the linear
    /// tolerance.
    slack: f64,
    trim: std::cell::OnceCell<Option<PreparedFaceTrim<'a>>>,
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

impl<'a> FaceContext<'a> {
    fn read(topo: &'a Topology, face: FaceId) -> Result<Self, OperationsError> {
        let data = topo.face(face)?;
        let carrier = match data.surface() {
            FaceSurface::Plane { normal, d } => Carrier::Plane {
                normal: *normal,
                d: *d,
            },
            FaceSurface::Cylinder(c) => Carrier::Cylinder {
                origin: c.origin(),
                axis: c.axis(),
                radius: c.radius(),
            },
            FaceSurface::Sphere(s) => Carrier::Sphere {
                centre: s.center(),
                radius: s.radius(),
            },
            FaceSurface::Cone(c) => Carrier::Cone {
                apex: c.apex(),
                axis: c.axis(),
                cos: c.half_angle().cos(),
                sin: c.half_angle().sin(),
            },
            FaceSurface::Torus(t) => Carrier::Torus {
                centre: t.center(),
                axis: t.z_axis(),
                major: t.major_radius(),
                minor: t.minor_radius(),
            },
            FaceSurface::Nurbs(surface) => {
                surface_patches(surface).map_or(Carrier::Unread, Carrier::Nurbs)
            }
        };
        let mut uses = face_edge_uses(topo, face)?;
        // Ties only between equal handles.
        uses.compact_sort_unstable_by_key(|edge| edge.index());
        let mut boundary = Some(Vec::new());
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
            match (edge_pieces(topo, edge)?, &mut boundary) {
                (Some(pieces), Some(list)) => list.extend(pieces),
                _ => boundary = None,
            }
        }
        Ok(Self {
            topo,
            face,
            carrier,
            boundary,
            slack: 4.0 * slack,
            trim: std::cell::OnceCell::new(),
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
    /// connected patch (planes, cylinders, spheres).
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
            Carrier::Sphere { centre, radius } => {
                let out = (point - *centre).normalize().ok()?;
                Some(*centre + out * *radius)
            }
            _ => None,
        }
    }

    /// Whether the carrier point nearest `point` lies on the face; `None`
    /// when that cannot be read.
    fn contains_projection(&self, point: Point3) -> Option<bool> {
        let on_carrier = match &self.carrier {
            Carrier::Plane { .. } | Carrier::Cylinder { .. } | Carrier::Sphere { .. } => {
                self.project(point)?
            }
            _ => {
                let surface = self.topo.face(self.face).ok()?.surface();
                let (u, v) = surface.project_point(point)?;
                surface.evaluate(u, v)?
            }
        };
        let trim = self
            .trim
            .get_or_init(|| PreparedFaceTrim::new(self.topo, self.face).ok());
        trim.as_ref()?.contains(on_carrier).ok()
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
    face: &FaceContext<'_>,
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
    face: &FaceContext<'_>,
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
            // A ball meets a plane, cylinder or sphere in one connected
            // patch: holding no boundary point, it is all on the face or all
            // off it, and the carrier point nearest the centre (inside the
            // ball) says which.
            if face.project(centre).is_some()
                && !face.boundary_near(centre, reach, budget)?
                && face.contains_projection(centre) == Some(false)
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
