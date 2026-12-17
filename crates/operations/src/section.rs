// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Sectioning (slicing) solids with planes.
//!
//! Computes the cross-section of a solid at a given cutting plane,
//! producing face(s) representing the intersection.

#![allow(clippy::too_many_lines, clippy::doc_markdown)]

use std::f64::consts::{PI, TAU};

use remus_math::compact_sort::CompactSort;
use remus_math::curves::{Circle3D, Ellipse3D};
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire, WireId};

use remus_math::nurbs::intersection::IntersectionPoint;

use std::collections::{HashMap, HashSet};

use crate::boolean::face_polygon;
use crate::dot_normal_point;

// Finite-band certification stays private to the section module.

/// The closed-form curve a curved face's plane section lies on.
///
/// The arms still lay a section down as chords of its carrier (the clipping
/// to the face's trims works on them); a chord that carries one of these is
/// a sample of that exact curve, and [`assemble_wires`] turns each run of
/// them back into one circle or ellipse edge.
#[derive(Debug, Clone)]
enum Conic {
    Circle(Circle3D),
    Ellipse(Ellipse3D),
}

impl Conic {
    /// The circle or ellipse with the given centre, plane normal and
    /// semi-axes, `major_dir` being the direction of `semi_major`. Semi-axes
    /// that agree to `1e-12` relative are a circle of radius `semi_minor`:
    /// an ellipse that round has no stable major direction, and is the
    /// circle to well under the modeling tolerance.
    fn new(
        center: Point3,
        normal: Vec3,
        semi_major: f64,
        semi_minor: f64,
        major_dir: Vec3,
    ) -> Option<Self> {
        if !(semi_major.is_finite() && semi_minor.is_finite())
            || semi_major <= 0.0
            || semi_minor <= 0.0
        {
            return None;
        }
        if (semi_major - semi_minor).abs() <= 1e-12 * semi_major.max(semi_minor) {
            return Circle3D::new(center, normal, semi_minor)
                .ok()
                .map(Self::Circle);
        }
        let (a, b, dir) = if semi_major > semi_minor {
            (semi_major, semi_minor, major_dir)
        } else {
            (semi_minor, semi_major, normal.cross(major_dir))
        };
        Ellipse3D::new_with_ref(center, normal, a, b, dir)
            .ok()
            .map(Self::Ellipse)
    }

    fn evaluate(&self, t: f64) -> Point3 {
        match self {
            Self::Circle(c) => c.evaluate(t),
            Self::Ellipse(e) => e.evaluate(t),
        }
    }

    fn project(&self, point: Point3) -> f64 {
        match self {
            Self::Circle(c) => c.project(point),
            Self::Ellipse(e) => e.project(point),
        }
    }

    /// How far `point` is from the point of the curve at its own parameter:
    /// the radial distance on a circle, a like measure on an ellipse.
    fn offset(&self, point: Point3) -> f64 {
        (self.evaluate(self.project(point)) - point).length()
    }

    fn reversed(&self) -> Self {
        match self {
            Self::Circle(c) => Self::Circle(c.reversed()),
            Self::Ellipse(e) => Self::Ellipse(e.reversed()),
        }
    }

    fn edge_curve(&self) -> EdgeCurve {
        match self {
            Self::Circle(c) => EdgeCurve::Circle(c.clone()),
            Self::Ellipse(e) => EdgeCurve::Ellipse(e.clone()),
        }
    }

    /// Whether two carriers are one curve within the modeling tolerance,
    /// whichever way round each is traced: adjacent faces of one surface
    /// (a sphere's patches, a split cylinder wall) each bring their own.
    fn same_curve(&self, other: &Self, tol: Tolerance) -> bool {
        let parallel = |a: Vec3, b: Vec3| a.cross(b).length() <= tol.angular;
        let near = |a: f64, b: f64| (a - b).abs() <= tol.linear;
        match (self, other) {
            (Self::Circle(a), Self::Circle(b)) => {
                (a.center() - b.center()).length() <= tol.linear
                    && near(a.radius(), b.radius())
                    && parallel(a.normal(), b.normal())
            }
            (Self::Ellipse(a), Self::Ellipse(b)) => {
                (a.center() - b.center()).length() <= tol.linear
                    && near(a.semi_major(), b.semi_major())
                    && near(a.semi_minor(), b.semi_minor())
                    && parallel(a.normal(), b.normal())
                    && parallel(a.u_axis(), b.u_axis())
            }
            (Self::Circle(_), Self::Ellipse(_)) | (Self::Ellipse(_), Self::Circle(_)) => false,
        }
    }
}

/// What a section chord is a piece of.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Trace {
    /// The exact straight section of a planar face.
    Straight,
    /// A sample of the closed-form carrier with this index.
    Conic(usize),
    /// A sample of a section with no closed form here (a torus off its
    /// symmetry planes, a NURBS face, an open cone branch): the chord
    /// approximates it, and stays a line.
    Sampled,
}

/// One chord of the section, from `a` to `b`.
#[derive(Debug, Clone, Copy)]
struct Piece {
    a: Point3,
    b: Point3,
    trace: Trace,
}

/// The trace for chords on `conic`, filing it with the carriers unless an
/// equal curve is already there.
fn conic_trace(carriers: &mut Vec<Conic>, conic: Conic, tol: Tolerance) -> Trace {
    let index = carriers
        .iter()
        .position(|known| known.same_curve(&conic, tol))
        .unwrap_or_else(|| {
            carriers.push(conic);
            carriers.len() - 1
        });
    Trace::Conic(index)
}

/// The trace of one carrier polyline: the candidate conic that its first,
/// middle and last points lie on, or `Sampled` when none holds it.
/// [`assemble_wires`] checks every point it turns into an edge again.
fn polyline_trace(
    carriers: &mut Vec<Conic>,
    candidates: &[Conic],
    polyline: &[Point3],
    tol: Tolerance,
) -> Trace {
    let band = tol.linear * 100.0;
    let probes = [
        polyline.first(),
        polyline.get(polyline.len() / 2),
        polyline.last(),
    ];
    candidates
        .iter()
        .find(|conic| {
            probes
                .iter()
                .all(|p| p.is_some_and(|&p| conic.offset(p) <= band))
        })
        .map_or(Trace::Sampled, |conic| {
            conic_trace(carriers, conic.clone(), tol)
        })
}

/// The clipped chords of carrier `polylines` (each with its polyline's
/// index), as pieces carrying their polyline's trace.
fn traced(
    carriers: &mut Vec<Conic>,
    candidates: &[Conic],
    polylines: &[Vec<Point3>],
    clipped: Vec<(usize, Point3, Point3)>,
    tol: Tolerance,
) -> Vec<Piece> {
    let traces: Vec<Trace> = polylines
        .iter()
        .map(|polyline| polyline_trace(carriers, candidates, polyline, tol))
        .collect();
    clipped
        .into_iter()
        .map(|(k, a, b)| Piece {
            a,
            b,
            trace: traces[k],
        })
        .collect()
}

/// The circle a plane cuts a sphere in.
fn sphere_circle(
    sphere: &remus_math::surfaces::SphericalSurface,
    normal: Vec3,
    d: f64,
) -> Option<Conic> {
    let height = dot_normal_point(normal, sphere.center()) - d;
    let radius_squared = sphere.radius().mul_add(sphere.radius(), -(height * height));
    if radius_squared.is_nan() || radius_squared <= 0.0 {
        return None;
    }
    Circle3D::new(
        sphere.center() - normal * height,
        normal,
        radius_squared.sqrt(),
    )
    .ok()
    .map(Conic::Circle)
}

/// The circles a plane cuts a torus in on its two families of symmetry
/// planes: perpendicular to the axis (two concentric circles) and through
/// the axis (the two tube circles). Any other torus section is a quartic
/// with no conic pieces (the Villarceau planes aside), and stays sampled.
fn torus_circles(
    torus: &remus_math::surfaces::ToroidalSurface,
    normal: Vec3,
    d: f64,
) -> Vec<Conic> {
    // The same strictness as the conic arms: a plane this close to the
    // symmetry plane cuts the circle to 1e-12 of the torus's size.
    const ALIGNED: f64 = 1e-12;
    let (major, minor) = (torus.major_radius(), torus.minor_radius());
    let axis = torus.z_axis();
    let height = d - dot_normal_point(normal, torus.center());
    let circle = |center: Point3, radius: f64| {
        Circle3D::new(center, normal, radius)
            .ok()
            .map(Conic::Circle)
    };
    if normal.cross(axis).length() <= ALIGNED {
        // n = ±axis: the plane sits `height` along n from the centre.
        let half_squared = minor.mul_add(minor, -(height * height));
        if half_squared.is_nan() || half_squared <= 0.0 {
            return Vec::new();
        }
        let half = half_squared.sqrt();
        let center = torus.center() + normal * height;
        return [major + half, major - half]
            .into_iter()
            .filter(|&radius| radius > 0.0)
            .filter_map(|radius| circle(center, radius))
            .collect();
    }
    if normal.dot(axis).abs() <= ALIGNED && height.abs() <= ALIGNED * (major + minor) {
        // The plane holds the axis: the tube's circles sit on either side.
        let Ok(radial) = axis.cross(normal).normalize() else {
            return Vec::new();
        };
        return [radial, -radial]
            .into_iter()
            .filter_map(|side| circle(torus.center() + side * major, minor))
            .collect();
    }
    Vec::new()
}

/// Chain intersection curve points into consecutive segment pairs.
///
/// Instead of connecting only the first and last point (chord approximation),
/// this chains all intermediate points as individual segments, faithfully
/// tracing the actual intersection curve.
fn chain_curve_points(points: &[IntersectionPoint], segments: &mut Vec<(Point3, Point3)>) {
    if points.len() < 2 {
        return;
    }
    for pair in points.windows(2) {
        segments.push((pair[0].point, pair[1].point));
    }
}

/// The points of each carrier section curve, in order.
fn section_polylines(
    curves: &[remus_math::nurbs::intersection::IntersectionCurve],
) -> Vec<Vec<Point3>> {
    curves
        .iter()
        .map(|curve| curve.points.iter().map(|p| p.point).collect())
        .collect()
}

/// A cross-section result: one or more planar faces on the cutting plane.
#[derive(Debug)]
pub struct Section {
    /// The face IDs of the cross-section faces in the topology.
    pub faces: Vec<FaceId>,
}

/// Compute the cross-section of a solid with a plane.
///
/// The cutting plane is defined by a point on the plane and its normal.
/// Returns the cross-section as one or more planar faces lying on the
/// cutting plane. For a simple convex solid this is typically one face;
/// for solids with holes or disconnected volumes there may be multiple.
/// A plane that misses the solid entirely yields an empty face list
/// (a successful empty result, not an error).
///
/// # Algorithm
///
/// 1. For each face of the solid, compute the intersection with the
///    cutting plane (line segments for planar faces).
/// 2. Collect all intersection segments.
/// 3. Assemble segments into closed wires.
/// 4. Create planar faces from the wires.
///
/// # Errors
///
/// Returns an error if NURBS intersection computation fails, or if
/// intersection segments exist but cannot be assembled into a closed
/// cross-section wire. A plane parallel to a cylinder's axis (to within
/// `tol.linear` across the face) cuts it in exact straight rulings: two, or
/// none when it misses or touches (a line contact bounds no material),
/// clipped to the face's trims. Any other plane must cut a complete two-rim
/// cylindrical band in one contained loop; cuts through its rims return
/// `Unsupported` until authoritative cap clipping is available. A curved
/// section that leaves its face away from every boundary crossing, or a cone
/// face spanning its apex, returns `Unsupported`.
///
/// # Edge geometry
///
/// The wires keep the section's closed-form curves. A planar face
/// contributes straight `Line` edges, split where the plane crosses its
/// holes, and so does a cylinder cut parallel to its axis. A plane cuts a
/// sphere in a circle, a cylinder or cone (across every generator) in a
/// circle or ellipse, and a torus on its symmetry planes (square to its
/// axis, or through it) in circles: each such curve is one `Circle` or
/// `Ellipse` edge, closed on a single vertex with the trim `[0, 2π]` when
/// the face holds it whole, and an arc with its parameter span stored as the
/// edge's trim where the face's boundary clips it. `measure::face_area` of
/// such a face is its analytic area.
///
/// Sections with no closed form here stay sampled, as chords: a torus off
/// its symmetry planes, a NURBS face, and the open (parabola, hyperbola)
/// branches of a cone. Those chords are `Line` edges that only approximate
/// the section (64 to a turn of a torus tube), and nothing on the edge tells
/// them from the exact straight edges of a planar face: a caller that must
/// know whether a section is exact has to look at the faces the plane
/// crosses.
pub fn section(
    topo: &mut Topology,
    solid: SolidId,
    plane_point: Point3,
    plane_normal: Vec3,
) -> Result<Section, crate::OperationsError> {
    let tol = Tolerance::new();

    let normal = plane_normal.normalize()?;
    let d = dot_normal_point(normal, plane_point);

    let solid_data = topo.solid(solid)?;
    let all_shell_ids: Vec<_> = std::iter::once(solid_data.outer_shell())
        .chain(solid_data.inner_shells().iter().copied())
        .collect();

    let mut face_ids: Vec<FaceId> = Vec::new();
    for shell_id in &all_shell_ids {
        let shell = topo.shell(*shell_id)?;
        face_ids.extend_from_slice(shell.faces());
    }

    let mut segments: Vec<Piece> = Vec::new();
    // The closed-form curves the section's chords sample, by `Trace::Conic`.
    let mut carriers: Vec<Conic> = Vec::new();
    let pieces = |chords: Vec<(Point3, Point3)>, trace: Trace| {
        chords.into_iter().map(move |(a, b)| Piece { a, b, trace })
    };

    for &fid in &face_ids {
        let face = topo.face(fid)?;
        match face.surface() {
            FaceSurface::Plane {
                normal: face_normal,
                d: face_d,
            } => {
                let face_normal = *face_normal;
                let face_d = *face_d;

                let outline =
                    curved::laid_trim_polygon(topo, face.outer_wire(), Some((normal, d)), tol)?;
                let chords = match crossed_holes(topo, face, normal, plane_point, tol)? {
                    Some(holes) => planar_face_with_holes(
                        &outline,
                        &holes,
                        face_normal,
                        normal,
                        plane_point,
                        tol,
                    )?,
                    None => intersect_planar_face_with_plane(
                        &outline.iter().map(|&(p, _)| p).collect::<Vec<_>>(),
                        face_normal,
                        face_d,
                        normal,
                        d,
                        tol,
                    )
                    .into_iter()
                    .collect(),
                };
                segments.extend(pieces(chords, Trace::Straight));
            }
            FaceSurface::Nurbs(nurbs) => {
                let intersection_curves =
                    remus_math::nurbs::intersection::intersect_plane_nurbs(nurbs, normal, d, 50)?;
                let mut chords = Vec::new();
                for curve in &intersection_curves {
                    chain_curve_points(&curve.points, &mut chords);
                }
                segments.extend(pieces(chords, Trace::Sampled));
            }
            FaceSurface::Cylinder(cyl) => {
                let mut chords = Vec::new();
                let laid = cylinder::append_section(
                    topo,
                    fid,
                    face,
                    cyl,
                    plane_point,
                    normal,
                    tol,
                    &mut chords,
                )?;
                let trace = match laid {
                    cylinder::Laid::Loop(Some(conic)) => conic_trace(&mut carriers, conic, tol),
                    cylinder::Laid::Loop(None) => Trace::Sampled,
                    cylinder::Laid::Rulings => Trace::Straight,
                };
                segments.extend(pieces(chords, trace));
            }
            FaceSurface::Cone(cone) => {
                let loops = curved::cone_section(topo, fid, cone, normal, d)?;
                let candidates: Vec<Conic> =
                    curved::cone_conic(cone, normal, d).into_iter().collect();
                let clipped = curved::clip_loops(topo, fid, &loops, normal, d, tol)?;
                segments.extend(traced(&mut carriers, &candidates, &loops, clipped, tol));
            }
            FaceSurface::Sphere(sphere) => {
                let curves =
                    remus_math::analytic_intersection::intersect_plane_sphere(sphere, normal, d)?;
                let loops = section_polylines(&curves);
                let candidates: Vec<Conic> = sphere_circle(sphere, normal, d).into_iter().collect();
                let clipped = curved::clip_loops(topo, fid, &loops, normal, d, tol)?;
                segments.extend(traced(&mut carriers, &candidates, &loops, clipped, tol));
            }
            FaceSurface::Torus(torus) => {
                let curves =
                    remus_math::analytic_intersection::intersect_plane_torus(torus, normal, d)?;
                let loops = section_polylines(&curves);
                let candidates = torus_circles(torus, normal, d);
                let clipped = curved::clip_loops(topo, fid, &loops, normal, d, tol)?;
                segments.extend(traced(&mut carriers, &candidates, &loops, clipped, tol));
            }
        }
    }

    // Analytic faces can share a section curve across two oppositely-oriented
    // faces — e.g. a sphere's two hemispheres each yield the full equatorial
    // circle — emitting every segment twice in opposing directions. Left in
    // place, the wire assembler chains both copies into a single zero-area
    // double loop, so collapse coincident duplicates first.
    dedup_coincident_by(&mut segments, |piece| (piece.a, piece.b), tol);

    let straight =
        |chords: Vec<(Point3, Point3)>| -> Vec<Piece> { pieces(chords, Trace::Straight).collect() };

    // If no crossing segments were found, the cutting plane may be exactly
    // coplanar with one or more faces. In that case, extract the boundary
    // edges of those coplanar faces as the cross-section.
    if segments.is_empty() {
        segments = straight(extract_coplanar_boundary(topo, &face_ids, normal, d, tol)?);
    }

    // No crossing segments and no coplanar boundary across outer + inner
    // shells means the cutting plane lies wholly on one side of the solid:
    // a genuine miss. The empty set is a valid section, not an error.
    if segments.is_empty() {
        return Ok(Section { faces: Vec::new() });
    }

    let mut wires = assemble_wires(topo, &segments, &carriers, tol)?;

    // Fallback: if crossing-based segments didn't form closed wires,
    // try using coplanar face boundaries instead (handles the case where
    // the cutting plane exactly coincides with a face of the solid).
    if wires.is_empty() {
        let coplanar = straight(extract_coplanar_boundary(topo, &face_ids, normal, d, tol)?);
        if !coplanar.is_empty() {
            wires = assemble_wires(topo, &coplanar, &carriers, tol)?;
        }
    }

    if wires.is_empty() {
        return Err(crate::OperationsError::InvalidInput {
            reason: "no closed cross-section could be assembled".into(),
        });
    }

    // Group wires by containment: outer wires get their inner wires as holes.
    // Without this, a hollow shape's section would produce two separate faces
    // (outer rectangle + inner hole rectangle) instead of one face-with-hole.
    let groups = group_wires_by_containment(topo, &wires, normal);

    let mut result_faces = Vec::with_capacity(groups.len());
    for (outer, inners) in groups {
        let face = topo.add_face(Face::new(outer, inners, FaceSurface::Plane { normal, d }));
        result_faces.push(face);
    }

    Ok(Section {
        faces: result_faces,
    })
}

/// Group section wires by containment: each outer wire collects all wires that
/// are spatially inside it as inner (hole) wires. Returns `(outer, [inner])` tuples.
///
/// A wire is "inner" when it sits inside another wire (in the section plane) and
/// is not itself inside any wire that's already inside another. Two-level nesting
/// (holes within holes within holes) is collapsed into the outermost containment;
/// CAD sections don't typically produce deeper nesting.
fn group_wires_by_containment(
    topo: &Topology,
    wires: &[WireId],
    normal: Vec3,
) -> Vec<(WireId, Vec<WireId>)> {
    if wires.len() <= 1 {
        return wires.iter().map(|&w| (w, vec![])).collect();
    }

    // Each wire's outline: its vertices, straight edges and arcs. A wire of
    // one closed circle has a single vertex, so its vertex polygon alone
    // would neither contain anything nor have an area.
    let outlines: Vec<LoopOutline> = wires
        .iter()
        .map(|&wid| LoopOutline::of(topo, wid, normal))
        .collect();

    // For each wire, find the smallest wire that strictly contains it.
    // A wire with no strict container is itself an outer wire.
    let mut parent: Vec<Option<usize>> = vec![None; wires.len()];
    for (i, outline_i) in outlines.iter().enumerate() {
        // A loop that touches no other is wholly inside or wholly outside
        // each of them, so any point of it places it: its first vertex.
        let Some(&sample) = outline_i.polygon.first() else {
            continue;
        };
        let mut best_parent: Option<usize> = None;
        let mut best_area = f64::INFINITY;
        for (j, outline_j) in outlines.iter().enumerate() {
            if i == j {
                continue;
            }
            if outline_j.contains(sample, normal) {
                let area = outline_j.area(normal);
                if area < best_area {
                    best_area = area;
                    best_parent = Some(j);
                }
            }
        }
        parent[i] = best_parent;
    }

    // Build groups: each outer wire (no parent) collects its direct children.
    let mut groups: Vec<(WireId, Vec<WireId>)> = Vec::new();
    let mut group_of: std::collections::HashMap<usize, usize> = std::collections::HashMap::new();
    for (i, &wid) in wires.iter().enumerate() {
        if parent[i].is_none() {
            group_of.insert(i, groups.len());
            groups.push((wid, vec![]));
        }
    }
    for (i, &wid) in wires.iter().enumerate() {
        if let Some(p) = parent[i] {
            // Walk up to the outermost ancestor (in case of nested holes).
            let mut top = p;
            while let Some(next) = parent[top] {
                top = next;
            }
            if let Some(&group_idx) = group_of.get(&top) {
                groups[group_idx].1.push(wid);
            }
        }
    }

    groups
}

/// A circle or ellipse arc of a section wire, in the affine chart that maps
/// its curve to the unit circle: `chart(p) = ((p − c)·u / a, (p − c)·v / b)`.
struct OutlineArc {
    center: Point3,
    /// The curve's axes over their semi-axis lengths.
    u: Vec3,
    v: Vec3,
    /// The curve's axes times their semi-axis lengths.
    major: Vec3,
    minor: Vec3,
    /// The parameters the wire runs between, in the direction it runs.
    from: f64,
    to: f64,
    /// `+1` when the curve turns counter-clockwise about the section normal.
    turn: f64,
}

impl OutlineArc {
    fn chart(&self, p: Point3) -> (f64, f64) {
        let r = p - self.center;
        (r.dot(self.u), r.dot(self.v))
    }

    /// Whether the arc is its whole curve.
    fn is_full(&self) -> bool {
        (self.to - self.from).abs() >= TAU - 1e-9
    }

    /// The curve's tangent direction at parameter `t`.
    fn tangent(&self, t: f64) -> Vec3 {
        let (sin_t, cos_t) = t.sin_cos();
        self.minor * cos_t - self.major * sin_t
    }

    /// Whether the curve's point at parameter `t` is on the arc.
    fn holds(&self, t: f64) -> bool {
        let (low, span) = (self.from.min(self.to), (self.to - self.from).abs());
        self.is_full() || (t - low).rem_euclid(TAU) < span
    }

    /// How often the ray from `p` along `d` crosses the arc. In the chart
    /// the ray is still a ray and the curve the unit circle, so the
    /// crossings are the positive roots of a quadratic that fall in the
    /// arc's span; a ray that only touches the circle does not cross it.
    fn ray_crossings(&self, p: Point3, d: Vec3) -> usize {
        let (x, y) = self.chart(p);
        let (wx, wy) = (d.dot(self.u), d.dot(self.v));
        // a t² + 2 b t + c = 0.
        let a = wx.mul_add(wx, wy * wy);
        let b = x.mul_add(wx, y * wy);
        let c = x.mul_add(x, y * y) - 1.0;
        let discriminant = b.mul_add(b, -(a * c));
        if a <= 0.0 || discriminant.is_nan() || discriminant <= 0.0 {
            return 0;
        }
        // The cancellation-free pair of roots.
        let q = -(b + discriminant.sqrt().copysign(b));
        [q / a, c / q]
            .into_iter()
            .filter(|&t| t > 0.0 && self.holds(t.mul_add(wy, y).atan2(t.mul_add(wx, x))))
            .count()
    }

    /// The signed area between the arc and its chord, counter-clockwise
    /// about the section normal positive: `ab (θ − sin θ) / 2` for a span θ.
    fn segment_area(&self) -> f64 {
        let span = self.to - self.from;
        // |major × minor| = ab: the chart's area scale.
        self.turn * self.major.cross(self.minor).length() * 0.5 * (span - span.sin())
    }
}

/// The outline of a section wire: the polygon of its vertices, its straight
/// edges, and its circle and ellipse arcs.
struct LoopOutline {
    polygon: Vec<Point3>,
    /// The edges that run straight between their vertices (lines, and the
    /// chords of anything that is not a trimmed circle or ellipse).
    lines: Vec<(Point3, Point3)>,
    arcs: Vec<OutlineArc>,
}

impl LoopOutline {
    fn of(topo: &Topology, wire_id: WireId, normal: Vec3) -> Self {
        let mut outline = Self {
            polygon: Vec::new(),
            lines: Vec::new(),
            arcs: Vec::new(),
        };
        let Ok(wire) = topo.wire(wire_id) else {
            return outline;
        };
        for oe in wire.edges() {
            let Ok(edge) = topo.edge(oe.edge()) else {
                continue;
            };
            let (Ok(start), Ok(end)) = (topo.vertex(edge.start()), topo.vertex(edge.end())) else {
                continue;
            };
            let (start, end) = (start.point(), end.point());
            outline
                .polygon
                .push(if oe.is_forward() { start } else { end });
            let conic = match edge.curve() {
                EdgeCurve::Circle(c) => Some((
                    c.center(),
                    c.u_axis(),
                    c.v_axis(),
                    c.radius(),
                    c.radius(),
                    c.normal(),
                )),
                EdgeCurve::Ellipse(e) => Some((
                    e.center(),
                    e.u_axis(),
                    e.v_axis(),
                    e.semi_major(),
                    e.semi_minor(),
                    e.normal(),
                )),
                EdgeCurve::Line
                | EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_)
                | EdgeCurve::PerpendicularCylinderSection(_) => None,
            };
            // Every arc `loop_wire` lays down stores its span; an edge with
            // no authoritative one counts as its chord.
            let (Some((center, u, v, a, b, curve_normal)), Ok((t0, t1))) =
                (conic, edge.strict_domain())
            else {
                outline.lines.push((start, end));
                continue;
            };
            let (from, to) = if oe.is_forward() { (t0, t1) } else { (t1, t0) };
            outline.arcs.push(OutlineArc {
                center,
                u: u * (1.0 / a),
                v: v * (1.0 / b),
                major: u * a,
                minor: v * b,
                from,
                to,
                turn: curve_normal.dot(normal).signum(),
            });
        }
        outline
    }

    /// Whether `p` (in the section plane, off the outline) is inside it: the
    /// parity of the outline's crossings with a ray from `p`, counted on its
    /// own lines and arcs.
    ///
    /// The count is only fragile where the ray's line passes through a
    /// vertex or touches an arc's curve. Those are finitely many directions
    /// from `p` (one per vertex, two per curve `p` is outside of), so the
    /// ray is sent down the middle of the widest gap between them: with `n`
    /// of them it clears each by at least `π / 2n`, whatever the outline.
    /// (Reading the region as its vertex polygon plus its arcs' segments
    /// instead leaves the chords between those pieces, which are no part of
    /// the boundary, as lines where a point is placed by rounding: review
    /// findings on a lens and on a rounded triangle, each with a hole's seam
    /// on such a chord.)
    fn contains(&self, p: Point3, normal: Vec3) -> bool {
        let Ok(frame) = remus_math::frame::Frame3::from_normal(p, normal) else {
            return false;
        };
        // The critical directions, as angles of their lines in [0, π].
        let mut critical: Vec<f64> = Vec::with_capacity(self.polygon.len() + 2 * self.arcs.len());
        let mut avoid = |direction: Vec3| {
            let (x, y) = (direction.dot(frame.x), direction.dot(frame.y));
            if x != 0.0 || y != 0.0 {
                critical.push(y.atan2(x).rem_euclid(PI));
            }
        };
        for &vertex in &self.polygon {
            avoid(vertex - p);
        }
        for arc in &self.arcs {
            let (x, y) = arc.chart(p);
            let distance = x.hypot(y);
            if distance >= 1.0 {
                // The tangents from a point outside the unit circle touch
                // it acos(1/distance) either side of the point's direction.
                let (toward, half) = (y.atan2(x), (1.0 / distance).acos());
                avoid(arc.tangent(toward - half));
                avoid(arc.tangent(toward + half));
            }
        }
        critical.compact_sort_by(f64::total_cmp);
        let mut angle = 0.0;
        let mut widest = 0.0;
        for (k, &low) in critical.iter().enumerate() {
            let high = critical.get(k + 1).map_or(critical[0] + PI, |&next| next);
            if high - low > widest {
                widest = high - low;
                angle = low + 0.5 * (high - low);
            }
        }
        let (sin_a, cos_a) = angle.sin_cos();
        let d = frame.x * cos_a + frame.y * sin_a;

        let cross = |a: Vec3, b: Vec3| normal.dot(a.cross(b));
        let mut crossings = 0_usize;
        for &(a, b) in &self.lines {
            // The ends on opposite sides of the ray's line, and the meeting
            // point ahead of `p` along it.
            if (cross(d, a - p) > 0.0) != (cross(d, b - p) > 0.0)
                && cross(a - p, b - a) / cross(d, b - a) > 0.0
            {
                crossings += 1;
            }
        }
        for arc in &self.arcs {
            crossings += arc.ray_crossings(p, d);
        }
        crossings % 2 == 1
    }

    /// The unsigned area the outline encloses: its vertex polygon's signed
    /// area about the normal plus every arc's signed segment, exact for
    /// lines, circles and ellipses.
    fn area(&self, normal: Vec3) -> f64 {
        let polygon = self.polygon.first().map_or(0.0, |&origin| {
            let doubled = self
                .polygon
                .iter()
                .zip(self.polygon.iter().cycle().skip(1))
                .fold(Vec3::new(0.0, 0.0, 0.0), |sum, (&p, &q)| {
                    sum + (p - origin).cross(q - origin)
                });
            0.5 * doubled.dot(normal)
        });
        let segments: f64 = self.arcs.iter().map(OutlineArc::segment_area).sum();
        (polygon + segments).abs()
    }
}

/// Return whether two points coincide within the endpoint-matching tolerance.
fn coincident_points(a: Point3, b: Point3, endpoint_tol: f64) -> bool {
    (a.x() - b.x()).abs() <= endpoint_tol
        && (a.y() - b.y()).abs() <= endpoint_tol
        && (a.z() - b.z()).abs() <= endpoint_tol
}

type PointBucket = (u64, u64, u64);

/// Spatial index that assigns tolerance-coincident endpoints a stable ID.
///
/// The bucket coordinates deliberately remain floating-point bit patterns
/// rather than being cast to bounded integers. This keeps the index valid for
/// coordinates whose quotient by the tolerance is outside the `i64` range.
struct EndpointIndex {
    tolerance: f64,
    buckets: HashMap<PointBucket, Vec<(Point3, usize)>>,
    next_id: usize,
}

impl EndpointIndex {
    fn new(tolerance: f64) -> Self {
        Self {
            tolerance,
            buckets: HashMap::new(),
            next_id: 0,
        }
    }

    fn axis_bucket(value: f64, tolerance: f64) -> u64 {
        let scaled = (value / tolerance).floor();
        if scaled.is_finite() {
            scaled.to_bits()
        } else {
            // At this magnitude adjacent finite floats are much farther apart
            // than the modeling tolerance, so exact bits are sufficient.
            value.to_bits()
        }
    }

    fn bucket(&self, point: Point3) -> PointBucket {
        (
            Self::axis_bucket(point.x(), self.tolerance),
            Self::axis_bucket(point.y(), self.tolerance),
            Self::axis_bucket(point.z(), self.tolerance),
        )
    }

    fn id(&mut self, point: Point3) -> usize {
        let offsets = [-self.tolerance, 0.0, self.tolerance];
        for dx in offsets {
            for dy in offsets {
                for dz in offsets {
                    let nearby = Point3::new(point.x() + dx, point.y() + dy, point.z() + dz);
                    let bucket = self.bucket(nearby);
                    if let Some(entries) = self.buckets.get(&bucket)
                        && let Some((_, id)) = entries.iter().find(|(candidate, _)| {
                            coincident_points(point, *candidate, self.tolerance)
                        })
                    {
                        return *id;
                    }
                }
            }
        }

        let id = self.next_id;
        self.next_id += 1;
        self.buckets
            .entry(self.bucket(point))
            .or_default()
            .push((point, id));
        id
    }
}

fn endpoint_pair(index: &mut EndpointIndex, a: Point3, b: Point3) -> (usize, usize) {
    let a_id = index.id(a);
    let b_id = index.id(b);
    if a_id <= b_id {
        (a_id, b_id)
    } else {
        (b_id, a_id)
    }
}

/// Collapse geometrically-coincident segments, ignoring orientation.
///
/// A section curve shared by two oppositely-oriented faces is emitted once in
/// each direction (see the sphere-hemisphere case at the call site). Comparing
/// unordered endpoints keeps a single copy without quantizing absolute world
/// coordinates into a bounded integer type.
/// Distinct polygon edges share at most one endpoint, so real edges of the
/// section outline are never merged. The first of each set of coincident
/// segments (by its two `ends`) is the one kept.
fn dedup_coincident_by<T>(
    segments: &mut Vec<T>,
    ends: impl Fn(&T) -> (Point3, Point3),
    tol: Tolerance,
) {
    let endpoint_tol = tol.linear * 10.0;
    let mut endpoint_index = EndpointIndex::new(endpoint_tol);
    let mut seen = HashSet::with_capacity(segments.len());
    segments.retain(|segment| {
        let (a, b) = ends(segment);
        seen.insert(endpoint_pair(&mut endpoint_index, a, b))
    });
}

/// [`dedup_coincident_by`] over bare endpoint pairs.
#[cfg(test)]
fn dedup_coincident_segments(segments: &mut Vec<(Point3, Point3)>, tol: Tolerance) {
    dedup_coincident_by(segments, |&segment| segment, tol);
}

/// Extract boundary edges of faces coplanar with the cutting plane.
///
/// For each coplanar face, its edges are boundary edges if they are not shared
/// with another coplanar face. These boundary edges form the cross-section
/// outline where the solid meets the cutting plane.
fn extract_coplanar_boundary(
    topo: &Topology,
    face_ids: &[FaceId],
    cut_normal: Vec3,
    cut_d: f64,
    tol: Tolerance,
) -> Result<Vec<(Point3, Point3)>, crate::OperationsError> {
    // Use a relaxed tolerance for coplanar detection to handle
    // floating-point precision differences across platforms (e.g. WASM).
    let coplanar_tol = tol.linear * 100.0;

    let mut coplanar_faces = Vec::new();
    for &fid in face_ids {
        let verts = face_polygon(topo, fid)?;
        if verts.len() >= 3
            && verts
                .iter()
                .all(|v| (dot_normal_point(cut_normal, *v) - cut_d).abs() < coplanar_tol)
        {
            coplanar_faces.push(fid);
        }
    }

    if coplanar_faces.is_empty() {
        return Ok(Vec::new());
    }

    // Collect all edges of coplanar faces, matching their endpoints within the
    // modeling tolerance.
    // An edge shared by two coplanar faces appears twice and is internal.
    // An edge appearing once is a boundary edge.
    let endpoint_tol = tol.linear * 10.0;
    let mut endpoint_index = EndpointIndex::new(endpoint_tol);
    let mut edge_counts: HashMap<(usize, usize), (Point3, Point3, usize)> = HashMap::new();

    for &fid in &coplanar_faces {
        let verts = face_polygon(topo, fid)?;
        let n = verts.len();
        for i in 0..n {
            let a = verts[i];
            let b = verts[(i + 1) % n];
            let key = endpoint_pair(&mut endpoint_index, a, b);
            edge_counts
                .entry(key)
                .and_modify(|(_, _, count)| *count += 1)
                .or_insert((a, b, 1));
        }
    }

    // Boundary edges appear exactly once.
    let boundary: Vec<(Point3, Point3)> = edge_counts
        .into_iter()
        .filter(|(_, (_, _, count))| *count == 1)
        .map(|(_, (a, b, _))| (a, b))
        .collect();

    Ok(boundary)
}

/// Intersect a planar face polygon with a cutting plane.
///
/// Returns the line segment (if any) where the cutting plane crosses
/// the face polygon. Uses the Sutherland-Hodgman approach: classify
/// each vertex as above/below the plane, find edge crossings.
fn intersect_planar_face_with_plane(
    verts: &[Point3],
    _face_normal: Vec3,
    _face_d: f64,
    cut_normal: Vec3,
    cut_d: f64,
    tol: Tolerance,
) -> Option<(Point3, Point3)> {
    let n = verts.len();
    if n < 3 {
        return None;
    }

    let dists: Vec<f64> = verts
        .iter()
        .map(|v| dot_normal_point(cut_normal, *v) - cut_d)
        .collect();

    // If all vertices lie on the cutting plane the face is coplanar —
    // the cross-section boundary comes from adjacent faces, not this one.
    // Use a relaxed tolerance (100× linear) for cross-platform consistency.
    let coplanar_tol = tol.linear * 100.0;
    if dists.iter().all(|d| d.abs() < coplanar_tol) {
        return None;
    }

    let mut crossings = Vec::new();

    for i in 0..n {
        let j = (i + 1) % n;
        let di = dists[i];
        let dj = dists[j];

        if di.abs() < tol.linear {
            crossings.push(verts[i]);
            continue;
        }

        // Check for sign change (edge crosses plane).
        if (di > tol.linear && dj < -tol.linear) || (di < -tol.linear && dj > tol.linear) {
            let t = di / (di - dj);
            let pi = verts[i];
            let pj = verts[j];
            let ix = Point3::new(
                (pj.x() - pi.x()).mul_add(t, pi.x()),
                (pj.y() - pi.y()).mul_add(t, pi.y()),
                (pj.z() - pi.z()).mul_add(t, pi.z()),
            );
            crossings.push(ix);
        }
    }

    let mut unique = Vec::new();
    for p in &crossings {
        if !unique
            .iter()
            .any(|q: &Point3| (*p - *q).length_squared() < tol.linear * tol.linear)
        {
            unique.push(*p);
        }
    }

    if unique.len() >= 2 {
        Some((unique[0], unique[1]))
    } else {
        None
    }
}

/// A trim polygon with what laid each vertex down.
type LaidPolygon = Vec<(Point3, curved::Laid)>;

/// The hole polygons of a planar face that the cutting plane crosses (see
/// [`polygon_crossings`]), laid down as [`curved::trim_polygon`] lays its
/// outline, or `None` when it crosses none: the face's section is then the
/// one chord of its outline.
fn crossed_holes(
    topo: &Topology,
    face: &Face,
    normal: Vec3,
    plane_point: Point3,
    tol: Tolerance,
) -> Result<Option<Vec<LaidPolygon>>, crate::OperationsError> {
    let d = dot_normal_point(normal, plane_point);
    let mut holes = Vec::new();
    for &wire in face.inner_wires() {
        let polygon = curved::laid_trim_polygon(topo, wire, Some((normal, d)), tol)?;
        if polygon_crossings(&polygon, normal, plane_point, tol)
            .is_none_or(|crossings| !crossings.is_empty())
        {
            holes.push(polygon);
        }
    }
    Ok((!holes.is_empty()).then_some(holes))
}

/// The rounding, relative to `Σ |nᵢ|·(|pᵢ| + |qᵢ|)`, that the signed
/// distance `n·p − n·q` of a vertex `p` exactly on the plane through `q`
/// can carry: a few ulps of each product and sum, and of the unit normal's
/// own rounding, each of its components to a few ulps, which tilts the
/// plane by `δn·(p − q)`. A coordinate the normal does not weight adds
/// none. Past it a vertex is truly off the plane; within it, which side a
/// vertex is on is noise.
const SIGNED_DISTANCE_ROUNDOFF: f64 = 16.0 * f64::EPSILON;

/// Where the cutting plane crosses one closed trim polygon laid down by
/// [`curved::laid_trim_polygon`], whose runs of vertices near the plane
/// already stand for the crossings they hold. A vertex within `tol.linear`
/// of the plane is on it, the test [`intersect_planar_face_with_plane`]
/// applies.
///
/// Between vertices strictly on opposite sides the crossing is interpolated.
/// A run of vertices on the plane between opposite sides is one crossing,
/// its first vertex. A run between vertices on one side is two crossings,
/// its first and last vertex, when those lie more than `tol.linear` apart
/// and the trim really reaches past the plane between them: both are exact
/// roots of a curved trim (a bore the plane crosses between two of its
/// samples, as the wall beside it sees from the same roots), or every
/// vertex of the run lies beyond the plane by more than the rounding of its
/// signed distance (a hole's corners just past it; see
/// [`SIGNED_DISTANCE_ROUNDOFF`]). Any other such run touches the plane
/// without crossing it: a trim's corners or a straight stretch of it on
/// the cutting line, or just short of it, or a tangency. A closed polygon
/// so has an even number of crossings. A crossing at a vertex is that
/// vertex, as the faces beside it see it.
///
/// `None` when a run between opposite sides spans more than `tol.linear`:
/// the trim runs along the cutting line there, and which of its ends bounds
/// the material is not decided here. A polygon wholly on the plane has no
/// crossings.
fn polygon_crossings(
    laid: &[(Point3, curved::Laid)],
    normal: Vec3,
    plane_point: Point3,
    tol: Tolerance,
) -> Option<Vec<Point3>> {
    let d = dot_normal_point(normal, plane_point);
    // The rounding a signed distance can carry at `p`, componentwise.
    let roundoff = |p: Point3| {
        SIGNED_DISTANCE_ROUNDOFF
            * (0..3)
                .map(|i| normal.0[i].abs() * (p.0[i].abs() + plane_point.0[i].abs()))
                .sum::<f64>()
    };
    let polygon: Vec<Point3> = laid.iter().map(|&(p, _)| p).collect();
    let signed: Vec<f64> = polygon
        .iter()
        .map(|&p| dot_normal_point(normal, p) - d)
        .collect();
    let near = |i: usize| signed[i].abs() < tol.linear;
    let n = polygon.len();
    // Walk from a vertex off the plane, so no run wraps past the end.
    let Some(start) = (0..n).find(|&i| !near(i)) else {
        return Some(Vec::new());
    };
    let mut crossings = Vec::new();
    let mut run: Vec<usize> = Vec::new();
    let mut before = start;
    for k in 1..=n {
        let i = (start + k) % n;
        if near(i) {
            run.push(i);
            continue;
        }
        let opposite = (signed[before] > 0.0) != (signed[i] > 0.0);
        if let (Some(&first), Some(&last)) = (run.first(), run.last()) {
            if opposite {
                let span = run
                    .iter()
                    .map(|&j| (polygon[j] - polygon[first]).length())
                    .fold(0.0_f64, f64::max);
                if span > tol.linear {
                    return None;
                }
                crossings.push(polygon[first]);
            } else if (polygon[last] - polygon[first]).length() > tol.linear {
                // Exact roots of a curved trim are on the plane, the trim
                // between them on its far side; any other vertex crosses
                // only if it lies past the plane by more than the rounding
                // of its signed distance, which a vertex exactly on the
                // plane can pick up from the plane's point and normal.
                let roots =
                    laid[first].1 == curved::Laid::Root && laid[last].1 == curved::Laid::Root;
                let beyond = run.iter().all(|&j| {
                    signed[j].abs() > roundoff(polygon[j])
                        && (signed[j] > 0.0) != (signed[before] > 0.0)
                });
                if roots || beyond {
                    crossings.extend([polygon[first], polygon[last]]);
                }
            }
        } else if opposite {
            let (di, dj) = (signed[before], signed[i]);
            let t = di / (di - dj);
            let (pi, pj) = (polygon[before], polygon[i]);
            crossings.push(Point3::new(
                (pj.x() - pi.x()).mul_add(t, pi.x()),
                (pj.y() - pi.y()).mul_add(t, pi.y()),
                (pj.z() - pi.z()).mul_add(t, pi.z()),
            ));
        }
        run.clear();
        before = i;
    }
    Some(crossings)
}

/// The section chords of a planar face whose holes the cutting plane
/// crosses: the crossings of its outline and holes ([`polygon_crossings`])
/// in order along the cutting line, each consecutive pair bounding a stretch
/// of the face. A face in the cutting plane (its outline within the relaxed
/// coplanar band of [`intersect_planar_face_with_plane`]) contributes none.
///
/// # Errors
///
/// `Unsupported` when a trim runs along the cutting line between its two
/// sides, or the crossings do not pair up.
fn planar_face_with_holes(
    outline: &[(Point3, curved::Laid)],
    holes: &[LaidPolygon],
    face_normal: Vec3,
    normal: Vec3,
    plane_point: Point3,
    tol: Tolerance,
) -> Result<Vec<(Point3, Point3)>, crate::OperationsError> {
    let d = dot_normal_point(normal, plane_point);
    let refuse = |reason: &str| crate::OperationsError::Unsupported {
        operation: "section",
        reason: reason.into(),
    };
    let coplanar_tol = tol.linear * 100.0;
    if outline.len() < 3
        || outline
            .iter()
            .all(|&(v, _)| (dot_normal_point(normal, v) - d).abs() < coplanar_tol)
    {
        return Ok(Vec::new());
    }
    let Ok(direction) = normal.cross(face_normal).normalize() else {
        return Ok(Vec::new());
    };
    let mut crossings = Vec::new();
    for polygon in std::iter::once(outline).chain(holes.iter().map(Vec::as_slice)) {
        crossings.extend(
            polygon_crossings(polygon, normal, plane_point, tol).ok_or_else(|| {
                refuse("planar face section along a trim lying on the cutting line")
            })?,
        );
    }
    if crossings.len() % 2 != 0 {
        return Err(refuse(
            "planar face section whose outline and hole crossings do not pair up",
        ));
    }
    let origin = outline[0].0;
    crossings.compact_sort_by(|a, b| {
        direction
            .dot(*a - origin)
            .total_cmp(&direction.dot(*b - origin))
    });
    Ok(crossings
        .chunks_exact(2)
        .map(|pair| (pair[0], pair[1]))
        .filter(|&(a, b)| (b - a).length() > tol.linear)
        .collect())
}

/// Assemble intersection segments into closed wires.
///
/// Chains segments endpoint-to-endpoint using spatial proximity,
/// producing one or more closed wires. Each run of chords on one closed-form
/// carrier becomes a single circle or ellipse edge carrying its parameter
/// span (see [`loop_wire`]); straight pieces and sampled chords stay lines.
fn assemble_wires(
    topo: &mut Topology,
    segments: &[Piece],
    carriers: &[Conic],
    tol: Tolerance,
) -> Result<Vec<WireId>, crate::OperationsError> {
    if segments.is_empty() {
        return Ok(vec![]);
    }

    let mut remaining: Vec<Piece> = segments.to_vec();
    let mut wires = Vec::new();
    // Carriers already laid down as one whole closed edge.
    let mut closed_carriers: HashSet<usize> = HashSet::new();

    // Chaining tolerance must be tight enough to keep separate loops apart
    // (e.g., the outer perimeter and the inner hole of a hollow shape) while
    // still tolerating the small endpoint drift produced by tessellated NURBS
    // intersections. `tol.linear * 1000` (≈ 1e-4) balances both.
    //
    // Earlier this defaulted to 50% of the average segment length, which for
    // a hollow 20×20 box section was ≈ 15 — wildly generous, bridging the
    // outer and inner wires into one self-intersecting polygon.
    let chain_tol = tol.linear * 1000.0;

    while !remaining.is_empty() {
        let first = remaining.remove(0);
        let mut chain: Vec<Point3> = vec![first.a, first.b];
        // `traces[i]` is what the chord from `chain[i]` to the next point is.
        let mut traces: Vec<Trace> = vec![first.trace];

        let mut changed = true;
        while changed {
            changed = false;
            let chain_end = chain[chain.len() - 1];
            let threshold_sq = chain_tol * chain_tol;

            let mut best_idx = None;
            let mut best_dist = threshold_sq;
            let mut best_forward = true;

            for i in 0..remaining.len() {
                let Piece { a, b, .. } = remaining[i];
                let dist_a = (a - chain_end).length_squared();
                let dist_b = (b - chain_end).length_squared();

                if dist_a < best_dist {
                    best_dist = dist_a;
                    best_idx = Some(i);
                    best_forward = true;
                }
                if dist_b < best_dist {
                    best_dist = dist_b;
                    best_idx = Some(i);
                    best_forward = false;
                }
            }

            if let Some(idx) = best_idx {
                let Piece { a, b, trace } = remaining.remove(idx);
                chain.push(if best_forward { b } else { a });
                traces.push(trace);
                changed = true;
            }
        }

        if chain.len() < 3 {
            continue;
        }

        let start = chain[0];
        let end = chain[chain.len() - 1];
        let closed = (start - end).length_squared() < chain_tol * chain_tol;

        if !closed {
            continue;
        }

        if chain.len() > 3 {
            chain.pop();
        } else {
            // Two chords there and back: the third point stays, and the
            // edge from it to the first is the gap that closes them.
            traces.push(Trace::Straight);
        }

        if let Some(wire) = loop_wire(topo, &chain, &traces, carriers, &mut closed_carriers, tol)? {
            wires.push(wire);
        }
    }

    Ok(wires)
}

/// The parameter `conic` starts the run of `points` at and the signed span
/// it turns through to the last of them, when the run is an arc of it:
/// every point within `band` of the curve, the parameter moving one way at
/// every step, and never past a full turn.
fn conic_span(conic: &Conic, points: &[Point3], band: f64) -> Option<(f64, f64)> {
    if points.len() < 2 || points.iter().any(|&p| conic.offset(p) > band) {
        return None;
    }
    let start = conic.project(points[0]);
    let mut at = start;
    let mut span = 0.0_f64;
    for &p in &points[1..] {
        let t = conic.project(p);
        // The step the short way round: no chord of a section subtends
        // more than half a turn of its carrier.
        let step = (t - at + PI).rem_euclid(TAU) - PI;
        if step == 0.0 || (span != 0.0 && (step > 0.0) != (span > 0.0)) {
            return None;
        }
        span += step;
        at = t;
    }
    (span.abs() <= TAU + 1e-9).then_some((start, span))
}

/// The wire of one closed chain of section chords: `points[i]` to the next
/// point (the last to the first) is `traces[i]`.
///
/// A run of chords on one carrier is one circle or ellipse edge, trimmed to
/// the parameters of the run's ends and traced the way the chain runs (the
/// curve reversed where the chain runs clockwise about its normal, so every
/// edge is used forward). A chain that is all one carrier is that curve
/// whole: one closed edge on one vertex, laid down once however many faces
/// brought it (`closed_carriers`).
///
/// Straight pieces are line edges. So is every sampled chord, and every
/// chord of a run that fails [`conic_span`]: those lines only approximate
/// the section, as all of its curved pieces used to. Nothing on the edge
/// says so. The one field that could, its tolerance, is capped at
/// `DEFAULT_MAX_ENTITY_TOLERANCE` (the arena document refuses more), far
/// under a chord's sagitta, so a stored value would understate the error.
fn loop_wire(
    topo: &mut Topology,
    points: &[Point3],
    traces: &[Trace],
    carriers: &[Conic],
    closed_carriers: &mut HashSet<usize>,
    tol: Tolerance,
) -> Result<Option<WireId>, crate::OperationsError> {
    // How far a chain point may sit from the curve it is trimmed to: the
    // band `extract_coplanar_boundary` and the in-plane tests of this module
    // use. The carrier's own samples are on it to rounding; a run's ends are
    // crossings with the face's trims, on it to the tolerance those trims
    // were built at.
    let band = tol.linear * 100.0;
    let n = points.len();
    let point = |i: usize| points[i % n];

    if let Trace::Conic(k) = traces[0]
        && traces.iter().all(|&trace| trace == traces[0])
    {
        let ring: Vec<Point3> = (0..=n).map(point).collect();
        if conic_span(&carriers[k], &ring, band)
            .is_some_and(|(_, span)| (span.abs() - TAU).abs() <= 1e-9)
        {
            if !closed_carriers.insert(k) {
                return Ok(None);
            }
            // The seam goes where the chain starts on a circle; an ellipse
            // keeps its own, at the end of its major axis.
            let curve = match &carriers[k] {
                Conic::Circle(c) => Circle3D::new_with_ref(
                    c.center(),
                    c.normal(),
                    c.radius(),
                    points[0] - c.center(),
                )
                .map_or_else(|_| carriers[k].clone(), Conic::Circle),
                Conic::Ellipse(_) => carriers[k].clone(),
            };
            let vertex = topo.add_vertex(Vertex::new(curve.evaluate(0.0), tol.linear));
            let mut edge = Edge::new(vertex, vertex, curve.edge_curve());
            edge.set_trim(Some((0.0, TAU)));
            let edge = topo.add_edge(edge);
            let wire = Wire::new(vec![OrientedEdge::new(edge, true)], true)
                .map_err(crate::OperationsError::Topology)?;
            return Ok(Some(topo.add_wire(wire)));
        }
    }

    // Start where the trace changes, so no run wraps past the end; a chain
    // of one trace throughout is a single run from its first point.
    let first = (0..n)
        .find(|&i| traces[i] != traces[(i + n - 1) % n])
        .unwrap_or(0);
    let mut vertices: Vec<Option<VertexId>> = vec![None; n];
    let mut vertex = |topo: &mut Topology, i: usize| {
        *vertices[i % n]
            .get_or_insert_with(|| topo.add_vertex(Vertex::new(points[i % n], tol.linear)))
    };
    // One edge run per maximal block of equal traces, read from `first`
    // round the chain. Each block is non-empty, so the walk always ends.
    let rotated: Vec<Trace> = traces[first..]
        .iter()
        .chain(&traces[..first])
        .copied()
        .collect();
    let mut oriented_edges = Vec::new();
    let mut cursor = first;
    for chunk in rotated.chunk_by(|a, b| a == b) {
        let (begin, length, trace) = (cursor, chunk.len(), chunk[0]);
        cursor += length;

        if let Trace::Conic(k) = trace {
            let run: Vec<Point3> = (begin..=begin + length).map(point).collect();
            // A whole chain that is not a full turn of its carrier (the
            // check above) is no arc of it either.
            if length < n
                && let Some((start, span)) = conic_span(&carriers[k], &run, band)
                && span.abs() < TAU - 1e-9
            {
                // Traced the other way round, the curve's parameter runs
                // backwards: `reversed().evaluate(t) = evaluate(−t)`.
                let (curve, from) = if span > 0.0 {
                    (carriers[k].clone(), start)
                } else {
                    (carriers[k].reversed(), -start)
                };
                let to = from + span.abs();
                let (v0, v1) = (vertex(topo, begin), vertex(topo, begin + length));
                // The ends are trims' crossings, not the curve's own points:
                // each vertex covers its distance from the trimmed curve.
                for (v, on_curve) in [(v0, curve.evaluate(from)), (v1, curve.evaluate(to))] {
                    let gap = (topo.vertex(v)?.point() - on_curve).length();
                    if gap > topo.vertex(v)?.tolerance() {
                        topo.vertex_mut(v)?
                            .set_tolerance(gap)
                            .map_err(crate::OperationsError::Topology)?;
                    }
                }
                let mut edge = Edge::new(v0, v1, curve.edge_curve());
                edge.set_trim(Some((from, to)));
                oriented_edges.push(OrientedEdge::new(topo.add_edge(edge), true));
                continue;
            }
        }

        for j in begin..begin + length {
            let (v0, v1) = (vertex(topo, j), vertex(topo, j + 1));
            let edge = topo.add_edge(Edge::new(v0, v1, EdgeCurve::Line));
            oriented_edges.push(OrientedEdge::new(edge, true));
        }
    }

    let wire = Wire::new(oriented_edges, true).map_err(crate::OperationsError::Topology)?;
    Ok(Some(topo.add_wire(wire)))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use std::f64::consts::FRAC_PI_2;

    use remus_math::vec::{Point3, Vec3};
    use remus_topology::Topology;
    use remus_topology::test_utils::make_unit_cube_manifold;

    use super::*;

    /// The edges of a wire, in order.
    fn wire_edges(topo: &Topology, wire: WireId) -> Vec<&Edge> {
        topo.wire(wire)
            .unwrap()
            .edges()
            .iter()
            .map(|oriented| topo.edge(oriented.edge()).unwrap())
            .collect()
    }

    /// The single closed edge of a one-edge wire, with its vertex.
    fn closed_edge(topo: &Topology, wire: WireId) -> (&Edge, Point3) {
        let edges = wire_edges(topo, wire);
        assert_eq!(edges.len(), 1, "a whole conic is one closed edge");
        let edge = edges[0];
        assert_eq!(edge.start(), edge.end(), "the edge closes on one vertex");
        let (t0, t1) = edge.strict_domain().unwrap();
        assert!(
            t0 == 0.0 && (t1 - TAU).abs() <= 4.0 * f64::EPSILON * TAU,
            "a closed conic edge spans its curve's own turn, got [{t0}, {t1}]"
        );
        (edge, topo.vertex(edge.start()).unwrap().point())
    }

    fn assert_relative(actual: f64, expected: f64, tolerance: f64, what: &str) {
        let error = (actual - expected).abs() / expected.abs();
        assert!(
            error <= tolerance,
            "{what}: expected {expected:.15}, got {actual:.15} (rel_err={error:.2e})"
        );
    }

    /// The face's display mesh fills its region: its triangles' area is the
    /// face's, short by no more than `DEFLECTION` along the curved boundary
    /// of length `curved`. A consumer checks a section the same way, so an
    /// arc traced the wrong way round (its complement) must not pass.
    fn assert_mesh_fills(topo: &Topology, face: FaceId, expected: f64, curved: f64) {
        const DEFLECTION: f64 = 1e-3;
        let mesh = crate::tessellate::tessellate(topo, face, DEFLECTION).unwrap();
        let area: f64 = mesh
            .indices
            .chunks_exact(3)
            .map(|t| {
                let at = |i: u32| mesh.positions[i as usize];
                0.5 * (at(t[1]) - at(t[0])).cross(at(t[2]) - at(t[0])).length()
            })
            .sum();
        assert!(
            (area - expected).abs() <= DEFLECTION * curved + 1e-9 * expected,
            "mesh area {area} against {expected}"
        );
    }

    fn translated(topo: &mut Topology, solid: SolidId, x: f64, y: f64, z: f64) -> SolidId {
        crate::transform::transform_solid(
            topo,
            solid,
            &remus_math::mat::Mat4::translation(x, y, z),
        )
        .unwrap();
        solid
    }

    #[test]
    fn section_cube_at_half_height() {
        let mut topo = Topology::new();
        let cube = make_unit_cube_manifold(&mut topo);

        // Cut with a horizontal plane at z=0.5.
        let result = section(
            &mut topo,
            cube,
            Point3::new(0.0, 0.0, 0.5),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();

        assert_eq!(
            result.faces.len(),
            1,
            "should produce one cross-section face"
        );

        // The cross section of a unit cube at z=0.5 should be a unit square.
        let area = crate::measure::face_area(&topo, result.faces[0], 0.1).unwrap();
        assert!(
            (area - 1.0).abs() < 1e-6,
            "cross-section area should be ~1.0, got {area}"
        );
    }

    #[test]
    fn dedup_preserves_large_coordinate_outline() {
        let x = 1.0e13;
        let mut segments = vec![
            (Point3::new(x, 0.0, 0.5), Point3::new(x + 1.0, 0.0, 0.5)),
            (
                Point3::new(x + 1.0, 0.0, 0.5),
                Point3::new(x + 1.0, 1.0, 0.5),
            ),
            (Point3::new(x + 1.0, 1.0, 0.5), Point3::new(x, 1.0, 0.5)),
            (Point3::new(x, 1.0, 0.5), Point3::new(x, 0.0, 0.5)),
        ];

        dedup_coincident_segments(&mut segments, Tolerance::new());

        assert_eq!(segments.len(), 4, "all distinct outline edges must remain");
    }

    #[test]
    fn dedup_scales_across_many_distinct_segments() {
        let mut segments: Vec<_> = (0..10_000)
            .map(|i| {
                let x = f64::from(i);
                (Point3::new(x, 0.0, 0.0), Point3::new(x, 0.5, 0.0))
            })
            .collect();
        segments.push((
            Point3::new(9_999.0, 0.5, 0.0),
            Point3::new(9_999.0, 0.0, 0.0),
        ));

        dedup_coincident_segments(&mut segments, Tolerance::new());

        assert_eq!(segments.len(), 10_000);
    }

    #[test]
    fn section_cube_at_quarter_height() {
        let mut topo = Topology::new();
        let cube = make_unit_cube_manifold(&mut topo);

        let result = section(
            &mut topo,
            cube,
            Point3::new(0.0, 0.0, 0.25),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();

        assert_eq!(result.faces.len(), 1);

        // Still a 1×1 square at any height for a cube.
        let area = crate::measure::face_area(&topo, result.faces[0], 0.1).unwrap();
        assert!(
            (area - 1.0).abs() < 1e-6,
            "cross-section area should be ~1.0, got {area}"
        );
    }

    #[test]
    fn section_cube_along_x() {
        let mut topo = Topology::new();
        let cube = make_unit_cube_manifold(&mut topo);

        // Cut with a vertical plane at x=0.5.
        let result = section(
            &mut topo,
            cube,
            Point3::new(0.5, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();

        assert_eq!(result.faces.len(), 1);

        // Cross-section of unit cube at x=0.5 is a 1×1 square in YZ.
        let area = crate::measure::face_area(&topo, result.faces[0], 0.1).unwrap();
        assert!(
            (area - 1.0).abs() < 1e-6,
            "cross-section area should be ~1.0, got {area}"
        );
    }

    /// Section a box-minus-sphere at z=0.
    ///
    /// Box is (0,0,0)-(20,20,20), sphere at origin r=12.
    /// At z=0, the sphere intersects the box creating a circular cutout.
    /// Cross-section = 20×20 rectangle minus circle of radius 12
    ///   (but sphere center is at origin and box starts at 0, so the
    ///   sphere only clips a quarter-circle at the z=0 face corner).
    ///
    /// The exact area depends on how much of the sphere lies within the
    /// box at this plane. At minimum, we verify the section succeeds and
    /// produces a face with positive area less than the full 20×20 = 400.
    #[test]
    fn section_after_boolean_cut() {
        let mut topo = Topology::new();
        let b = crate::primitives::make_box(&mut topo, 20.0, 20.0, 20.0).unwrap();
        let s = crate::primitives::make_sphere(&mut topo, 12.0, 16).unwrap();

        let solid =
            crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, b, s).unwrap();

        let sec = section(
            &mut topo,
            solid,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();

        assert!(!sec.faces.is_empty(), "should produce at least one face");

        // The cross-section area should be positive and less than the full
        // box face (400). The sphere removes a quarter-disc of radius 12
        // from the corner, so area ≈ 400 - π(144)/4 ≈ 400 - 113.1 ≈ 286.9.
        let total_area: f64 = sec
            .faces
            .iter()
            .map(|&fid| crate::measure::face_area(&topo, fid, 0.1).unwrap())
            .sum();
        assert!(
            total_area > 200.0,
            "section area should be > 200 (box face minus sphere), got {total_area:.2}"
        );
        assert!(
            total_area < 400.0,
            "section area should be < 400 (full box face), got {total_area:.2}"
        );
    }

    #[test]
    fn section_plane_misses_solid() {
        let mut topo = Topology::new();
        let cube = make_unit_cube_manifold(&mut topo);

        // Plane above the cube — misses entirely.
        let result = section(
            &mut topo,
            cube,
            Point3::new(0.0, 0.0, 5.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();
        assert!(
            result.faces.is_empty(),
            "plane above cube should produce an empty section"
        );
    }

    #[test]
    fn section_plane_flush_with_top_face() {
        let mut topo = Topology::new();
        let cube = make_unit_cube_manifold(&mut topo);

        // Plane coincident with the cube's top face at z=1 — the coplanar
        // boundary fallback must yield the face outline, not a miss.
        let result = section(
            &mut topo,
            cube,
            Point3::new(0.0, 0.0, 1.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();
        assert_eq!(
            result.faces.len(),
            1,
            "flush plane should yield the face outline"
        );
        let area = crate::measure::face_area(&topo, result.faces[0], 0.1).unwrap();
        assert!(
            (area - 1.0).abs() < 1e-6,
            "flush-face section area should be ~1.0, got {area}"
        );
    }

    #[test]
    fn section_extruded_box() {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_box(&mut topo, 2.0, 3.0, 4.0).unwrap();

        // Box extends from (0,0,0) to (2,3,4). Cut at z=2 (middle of the box).
        let result = section(
            &mut topo,
            solid,
            Point3::new(0.0, 0.0, 2.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();

        assert_eq!(result.faces.len(), 1);

        let area = crate::measure::face_area(&topo, result.faces[0], 0.1).unwrap();
        // 2×3 = 6
        assert!(
            (area - 6.0).abs() < 1e-6,
            "cross-section area should be ~6.0, got {area}"
        );
    }

    /// Diagonal section: plane x + y = 0.8, normal = (1,1,0).
    ///
    /// This plane intersects the unit cube at:
    ///   front (y=0): x=0.8 → line (0.8,0,0)-(0.8,0,1)
    ///   left (x=0): y=0.8 → line (0,0.8,0)-(0,0.8,1)
    ///   top (z=1): x+y=0.8 → line (0.8,0,1)-(0,0.8,1)
    ///   bottom (z=0): x+y=0.8 → line (0.8,0,0)-(0,0.8,0)
    ///
    /// The cross-section is a rectangle with:
    ///   width = distance between the two vertical lines
    ///         = |(0.8,0)-(0,0.8)| = √(0.64+0.64) = 0.8√2
    ///   height = 1.0 (z extent)
    ///   area = 0.8√2 ≈ 1.1314
    #[test]
    fn section_diagonal_plane() {
        let mut topo = Topology::new();
        let cube = make_unit_cube_manifold(&mut topo);

        let result = section(
            &mut topo,
            cube,
            Point3::new(0.4, 0.4, 0.5),
            Vec3::new(1.0, 1.0, 0.0),
        );

        assert!(
            result.is_ok(),
            "diagonal plane should intersect cube: {:?}",
            result.err()
        );
        let sec = result.unwrap();
        assert_eq!(sec.faces.len(), 1);

        // Area = width × height = 0.8√2 × 1.0 ≈ 1.1314
        let area = crate::measure::face_area(&topo, sec.faces[0], 0.01).unwrap();
        let expected = 0.8 * std::f64::consts::SQRT_2;
        let rel_err = (area - expected).abs() / expected;
        assert!(
            rel_err < 1e-4,
            "diagonal section area should be 0.8√2 ≈ {expected:.4}, got {area:.4} \
             (rel_err={rel_err:.2e})"
        );
    }

    /// Section of a cylinder at mid-height → circular cross-section.
    /// Cylinder r=5, h=10, section at z=5 → circle area = πr² = 25π ≈ 78.54.
    #[test]
    fn section_cylinder_at_midheight() {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_cylinder(&mut topo, 5.0, 10.0).unwrap();

        let result = section(
            &mut topo,
            solid,
            Point3::new(0.0, 0.0, 5.0),
            Vec3::new(0.0, 0.0, 1.0),
        );

        assert!(
            result.is_ok(),
            "section of cylinder should succeed: {:?}",
            result.err()
        );
        let sec = result.unwrap();
        assert_eq!(sec.faces.len(), 1, "cylinder section should be one disk");

        // The wall's section is its circle, not a 64-gon inscribed in it.
        let face = topo.face(sec.faces[0]).unwrap();
        assert!(face.inner_wires().is_empty());
        let (edge, vertex) = closed_edge(&topo, face.outer_wire());
        let EdgeCurve::Circle(circle) = edge.curve() else {
            panic!("expected a circle edge, got {}", edge.curve().type_tag());
        };
        assert!((circle.center() - Point3::new(0.0, 0.0, 5.0)).length() <= 1e-12);
        assert!((circle.radius() - 5.0).abs() <= 1e-12);
        assert!((circle.evaluate(0.0) - vertex).length() <= 1e-12);

        // Circle area = πr² = 25π ≈ 78.54, to rounding: the old 5% band
        // covered the polygon's chord sagitta, which is gone.
        let area = crate::measure::face_area(&topo, sec.faces[0], 0.01).unwrap();
        assert_relative(area, PI * 25.0, 1e-12, "cylinder section area");
    }

    /// The reported failing input: an 80×40×8 plate with two r=3 through
    /// holes, cut at mid-thickness. The holes are circles, so the face is
    /// 3200 − 18π, not 3200 less two 64-gons (3143.542127).
    #[test]
    fn section_plate_with_two_holes_keeps_circles() {
        let mut topo = Topology::new();
        let mut solid = crate::primitives::make_box(&mut topo, 80.0, 40.0, 8.0).unwrap();
        for x in [16.0, 64.0] {
            let hole = crate::primitives::make_cylinder(&mut topo, 3.0, 12.0).unwrap();
            let hole = translated(&mut topo, hole, x, 20.0, -2.0);
            solid = crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, solid, hole)
                .unwrap();
        }

        let sec = section(
            &mut topo,
            solid,
            Point3::new(0.0, 0.0, 4.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();
        assert_eq!(sec.faces.len(), 1, "one plate face with two holes");
        let face = topo.face(sec.faces[0]).unwrap();

        let outer = wire_edges(&topo, face.outer_wire());
        assert_eq!(outer.len(), 4, "the plate outline is four lines");
        assert!(
            outer
                .iter()
                .all(|edge| matches!(edge.curve(), EdgeCurve::Line))
        );

        assert_eq!(face.inner_wires().len(), 2, "both holes are inner wires");
        let mut centers = Vec::new();
        for &wire in face.inner_wires() {
            let (edge, _) = closed_edge(&topo, wire);
            let EdgeCurve::Circle(circle) = edge.curve() else {
                panic!("expected a circle edge, got {}", edge.curve().type_tag());
            };
            assert!(
                (circle.radius() - 3.0).abs() <= 1e-12,
                "{}",
                circle.radius()
            );
            centers.push(circle.center());
        }
        centers.sort_by(|a, b| a.x().total_cmp(&b.x()));
        assert!((centers[0] - Point3::new(16.0, 20.0, 4.0)).length() <= 1e-12);
        assert!((centers[1] - Point3::new(64.0, 20.0, 4.0)).length() <= 1e-12);

        let area = crate::measure::face_area(&topo, sec.faces[0], 0.01).unwrap();
        assert_relative(
            area,
            18.0f64.mul_add(-PI, 3200.0),
            1e-9,
            "plate section area",
        );
        assert_mesh_fills(&topo, sec.faces[0], 18.0f64.mul_add(-PI, 3200.0), 12.0 * PI);
    }

    /// A contained oblique cut of a cylinder is one ellipse: semi-minor the
    /// radius, semi-major the radius over the cosine of the tilt, along the
    /// axis's shadow in the plane.
    #[test]
    fn section_cylinder_oblique_is_an_ellipse() {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_cylinder(&mut topo, 5.0, 20.0).unwrap();
        let normal = Vec3::new(0.0, 1.0, 2.0).normalize().unwrap();

        let sec = section(&mut topo, solid, Point3::new(0.0, 0.0, 10.0), normal).unwrap();
        assert_eq!(sec.faces.len(), 1);
        let face = topo.face(sec.faces[0]).unwrap();
        let (edge, vertex) = closed_edge(&topo, face.outer_wire());
        let EdgeCurve::Ellipse(ellipse) = edge.curve() else {
            panic!("expected an ellipse edge, got {}", edge.curve().type_tag());
        };
        let major = 5.0 * 5.0f64.sqrt() / 2.0;
        assert!((ellipse.center() - Point3::new(0.0, 0.0, 10.0)).length() <= 1e-12);
        assert!((ellipse.semi_major() - major).abs() <= 1e-12);
        assert!((ellipse.semi_minor() - 5.0).abs() <= 1e-12);
        assert!((ellipse.evaluate(0.0) - vertex).length() <= 1e-12);
        // Every point of the edge is on the cylinder and in the plane.
        for k in 0..16 {
            let p = ellipse.evaluate(TAU * f64::from(k) / 16.0);
            assert!((p.x().hypot(p.y()) - 5.0).abs() <= 1e-12, "{p:?}");
            assert!(normal.dot(p - Point3::new(0.0, 0.0, 10.0)).abs() <= 1e-12);
        }

        let area = crate::measure::face_area(&topo, sec.faces[0], 0.01).unwrap();
        assert_relative(area, PI * major * 5.0, 1e-12, "oblique section area");
        assert_mesh_fills(&topo, sec.faces[0], PI * major * 5.0, TAU * major);
    }

    /// A frustum cut square to its axis is a circle; cut obliquely (clear of
    /// both caps) it is an ellipse, every point of it on the cone.
    #[test]
    fn section_cone_is_a_circle_or_an_ellipse() {
        // Radius 10 at z=0 down to 4 at z=12: r(z) = 10 − z/2.
        let radius_at = |z: f64| 10.0 - z / 2.0;

        let mut topo = Topology::new();
        let solid = crate::primitives::make_cone(&mut topo, 10.0, 4.0, 12.0).unwrap();
        let sec = section(
            &mut topo,
            solid,
            Point3::new(0.0, 0.0, 6.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();
        assert_eq!(sec.faces.len(), 1);
        let (edge, _) = closed_edge(&topo, topo.face(sec.faces[0]).unwrap().outer_wire());
        let EdgeCurve::Circle(circle) = edge.curve() else {
            panic!("expected a circle edge, got {}", edge.curve().type_tag());
        };
        assert!((circle.center() - Point3::new(0.0, 0.0, 6.0)).length() <= 1e-12);
        assert!(
            (circle.radius() - 7.0).abs() <= 1e-12,
            "{}",
            circle.radius()
        );
        let area = crate::measure::face_area(&topo, sec.faces[0], 0.01).unwrap();
        assert_relative(area, PI * 49.0, 1e-12, "cone circle section area");

        let mut topo = Topology::new();
        let solid = crate::primitives::make_cone(&mut topo, 10.0, 4.0, 12.0).unwrap();
        let normal = Vec3::new(0.2, 0.0, 1.0).normalize().unwrap();
        let through = Point3::new(0.0, 0.0, 6.0);
        let sec = section(&mut topo, solid, through, normal).unwrap();
        assert_eq!(sec.faces.len(), 1);
        let (edge, _) = closed_edge(&topo, topo.face(sec.faces[0]).unwrap().outer_wire());
        let EdgeCurve::Ellipse(ellipse) = edge.curve() else {
            panic!("expected an ellipse edge, got {}", edge.curve().type_tag());
        };
        for k in 0..32 {
            let p = ellipse.evaluate(TAU * f64::from(k) / 32.0);
            assert!(
                (p.x().hypot(p.y()) - radius_at(p.z())).abs() <= 1e-11,
                "{p:?} is off the cone"
            );
            assert!(
                normal.dot(p - through).abs() <= 1e-11,
                "{p:?} is off the plane"
            );
        }
        // The plane z = 6 − x/5 meets the generators in the x–z plane at
        // x = ±(10 − z/2): x = 70/9 and x = −70/11, the major axis's ends.
        let (near, far) = (70.0 / 9.0, -70.0 / 11.0);
        let major = (near - far) / 2.0 / normal.z();
        assert!((ellipse.semi_major() - major).abs() <= 1e-11);
        let area = crate::measure::face_area(&topo, sec.faces[0], 0.01).unwrap();
        assert_relative(
            area,
            PI * ellipse.semi_major() * ellipse.semi_minor(),
            1e-12,
            "cone ellipse section area",
        );
        assert_mesh_fills(
            &topo,
            sec.faces[0],
            PI * ellipse.semi_major() * ellipse.semi_minor(),
            TAU * ellipse.semi_major(),
        );
    }

    /// A section clipped by the face's trims is an arc carrying its span:
    /// a 20-cube less a sphere of radius 12 about its corner, cut at z=5,
    /// is the square less a quarter disc of radius √119.
    #[test]
    fn section_trimmed_sphere_is_a_circle_arc() {
        let mut topo = Topology::new();
        let b = crate::primitives::make_box(&mut topo, 20.0, 20.0, 20.0).unwrap();
        let s = crate::primitives::make_sphere(&mut topo, 12.0, 16).unwrap();
        let solid =
            crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, b, s).unwrap();

        let sec = section(
            &mut topo,
            solid,
            Point3::new(0.0, 0.0, 5.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();
        assert_eq!(sec.faces.len(), 1);
        let face = topo.face(sec.faces[0]).unwrap();
        assert!(face.inner_wires().is_empty());
        let edges = wire_edges(&topo, face.outer_wire());
        let arcs: Vec<&&Edge> = edges
            .iter()
            .filter(|edge| !matches!(edge.curve(), EdgeCurve::Line))
            .collect();
        assert_eq!(arcs.len(), 1, "the quarter circle is one edge");
        assert_eq!(edges.len(), 5, "four straight sides and the arc");
        let arc = arcs[0];
        let EdgeCurve::Circle(circle) = arc.curve() else {
            panic!("expected a circle arc, got {}", arc.curve().type_tag());
        };
        let radius = 119.0f64.sqrt();
        assert!((circle.center() - Point3::new(0.0, 0.0, 5.0)).length() <= 1e-12);
        assert!((circle.radius() - radius).abs() <= 1e-12);
        // The arc's stored span is the quarter turn between its vertices.
        let (t0, t1) = arc.strict_domain().unwrap();
        assert!(t1 > t0, "an arc edge runs forward along its curve");
        assert!((t1 - t0 - FRAC_PI_2).abs() <= 1e-9, "span {}", t1 - t0);
        let (start, end) = (
            topo.vertex(arc.start()).unwrap().point(),
            topo.vertex(arc.end()).unwrap().point(),
        );
        assert!((circle.evaluate(t0) - start).length() <= 1e-9);
        assert!((circle.evaluate(t1) - end).length() <= 1e-9);
        let mid = circle.evaluate(f64::midpoint(t0, t1));
        let diagonal = radius / 2.0f64.sqrt();
        assert!(
            (mid - Point3::new(diagonal, diagonal, 5.0)).length() <= 1e-9,
            "the arc is the quarter inside the box, not its complement: {mid:?}"
        );

        let area = crate::measure::face_area(&topo, sec.faces[0], 0.01).unwrap();
        assert_relative(
            area,
            (119.0 / 4.0f64).mul_add(-PI, 400.0),
            1e-9,
            "arc section area",
        );
        assert_mesh_fills(
            &topo,
            sec.faces[0],
            (119.0 / 4.0f64).mul_add(-PI, 400.0),
            FRAC_PI_2 * radius,
        );
    }

    /// A torus cut square to its axis is two concentric circles; off its
    /// symmetry planes the section has no closed form, and stays the chords
    /// it was.
    #[test]
    fn section_torus_is_circles_on_its_symmetry_plane_and_chords_off_it() {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_torus(&mut topo, 10.0, 3.0, 16).unwrap();
        let sec = section(
            &mut topo,
            solid,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();
        assert_eq!(sec.faces.len(), 1, "an annulus");
        let face = topo.face(sec.faces[0]).unwrap();
        assert_eq!(face.inner_wires().len(), 1);
        let radius = |wire| {
            let (edge, _) = closed_edge(&topo, wire);
            let EdgeCurve::Circle(circle) = edge.curve() else {
                panic!("expected a circle edge, got {}", edge.curve().type_tag());
            };
            assert!(circle.center().0.iter().all(|x| x.abs() <= 1e-12));
            circle.radius()
        };
        assert!((radius(face.outer_wire()) - 13.0).abs() <= 1e-12);
        assert!((radius(face.inner_wires()[0]) - 7.0).abs() <= 1e-12);
        let area = crate::measure::face_area(&topo, sec.faces[0], 0.01).unwrap();
        assert_relative(area, PI * (169.0 - 49.0), 1e-12, "torus annulus area");

        let mut topo = Topology::new();
        let solid = crate::primitives::make_torus(&mut topo, 10.0, 3.0, 16).unwrap();
        let sec = section(
            &mut topo,
            solid,
            Point3::new(0.0, 0.0, 0.5),
            Vec3::new(0.1, 0.0, 1.0),
        )
        .unwrap();
        assert!(!sec.faces.is_empty());
        for &fid in &sec.faces {
            let face = topo.face(fid).unwrap();
            for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                let edges = wire_edges(&topo, wire);
                assert!(edges.len() >= 32, "a sampled loop, {} chords", edges.len());
                for edge in edges {
                    assert!(matches!(edge.curve(), EdgeCurve::Line));
                    // No tolerance claim: a chord's sagitta is over the cap
                    // an arena document accepts.
                    assert_eq!(edge.tolerance(), None);
                }
            }
        }
    }

    /// The chords of `conic` from `from` over `span`, as section pieces.
    fn arc_pieces(conic: &Conic, trace: Trace, from: f64, span: f64, chords: u32) -> Vec<Piece> {
        let at = |k: u32| conic.evaluate(from + span * f64::from(k) / f64::from(chords));
        (0..chords)
            .map(|k| Piece {
                a: at(k),
                b: at(k + 1),
                trace,
            })
            .collect()
    }

    fn circle(radius: f64) -> Conic {
        Conic::Circle(
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), radius).unwrap(),
        )
    }

    /// A hole a hair inside its outline is still its hole: the outline's
    /// one-vertex circle is tested as a disc, not as its vertex polygon (or
    /// a polygon inscribed in it, which the hole's seam would fall outside
    /// of between two of its corners).
    #[test]
    fn a_circle_wire_contains_and_measures_as_a_disc() {
        let tol = Tolerance::new();
        let normal = Vec3::new(0.0, 0.0, 1.0);
        let carriers = vec![circle(10.0), circle(9.99), circle(2.0)];
        let mut pieces = Vec::new();
        // The hole's chords start half a chord round from the outline's.
        pieces.extend(arc_pieces(&carriers[0], Trace::Conic(0), 0.0, TAU, 64));
        pieces.extend(arc_pieces(
            &carriers[1],
            Trace::Conic(1),
            PI / 64.0,
            TAU,
            64,
        ));
        pieces.extend(arc_pieces(&carriers[2], Trace::Conic(2), 0.3, -TAU, 64));
        let mut topo = Topology::new();
        let wires = assemble_wires(&mut topo, &pieces, &carriers, tol).unwrap();
        assert_eq!(wires.len(), 3);
        for &wire in &wires {
            closed_edge(&topo, wire);
        }

        let outlines: Vec<LoopOutline> = wires
            .iter()
            .map(|&wire| LoopOutline::of(&topo, wire, normal))
            .collect();
        for (outline, radius) in outlines.iter().zip([10.0_f64, 9.99, 2.0]) {
            assert!((outline.area(normal) - PI * radius * radius).abs() <= 1e-12 * radius * radius);
            assert!(outline.contains(Point3::new(radius - 1e-6, 0.0, 0.0), normal));
            assert!(!outline.contains(Point3::new(radius + 1e-6, 0.0, 0.0), normal));
        }

        // Nested three deep: the smallest wire's parent is the middle one,
        // and both end up holes of the outermost.
        let groups = group_wires_by_containment(&topo, &wires, normal);
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].0, wires[0]);
        assert_eq!(groups[0].1.len(), 2);
    }

    /// A hole whose seam vertex lies on the chord between two arcs of its
    /// outline is still a hole. A lens has two vertices and no straight
    /// edge: read as its two arc segments, a point on the chord they share
    /// is in neither by its side of that chord, and the section of a lens
    /// with a cavity came back as two faces, the cavity filled. The chord
    /// is no part of the outline, and a ray from the seam crosses one arc.
    #[test]
    fn a_hole_on_the_chord_between_two_arcs_is_still_a_hole() {
        let tol = Tolerance::new();
        let normal = Vec3::new(0.0, 0.0, 1.0);
        let disc = |x: f64, y: f64, radius: f64, reference: Vec3| {
            Conic::Circle(
                Circle3D::new_with_ref(Point3::new(x, y, 0.0), normal, radius, reference).unwrap(),
            )
        };
        let (along_x, along_y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
        // Circles of radius 5 about (∓3, 0) meet at (0, ±4): the lens's two
        // arcs share the chord x = 0. The hole's seam, its parameter 0, is
        // the origin, on that chord.
        let carriers = vec![
            disc(-3.0, 0.0, 5.0, along_x),
            disc(3.0, 0.0, 5.0, along_x),
            disc(0.0, -0.25, 0.25, along_y),
        ];
        let half = 4.0f64.atan2(3.0);
        let mut pieces = arc_pieces(&carriers[0], Trace::Conic(0), -half, 2.0 * half, 32);
        pieces.extend(arc_pieces(
            &carriers[1],
            Trace::Conic(1),
            PI - half,
            2.0 * half,
            32,
        ));
        pieces.extend(arc_pieces(&carriers[2], Trace::Conic(2), 0.0, TAU, 64));
        let mut topo = Topology::new();
        let wires = assemble_wires(&mut topo, &pieces, &carriers, tol).unwrap();
        assert_eq!(wires.len(), 2, "the lens and the hole");
        assert_eq!(wire_edges(&topo, wires[0]).len(), 2, "the lens is two arcs");
        let (_, seam) = closed_edge(&topo, wires[1]);
        assert!(
            seam.x().abs() <= 1e-15 && seam.y().abs() <= 1e-15,
            "{seam:?}"
        );

        let lens = LoopOutline::of(&topo, wires[0], normal);
        let lens_area = 25.0 * (2.0 * half - (2.0 * half).sin());
        assert!((lens.area(normal) - lens_area).abs() <= 1e-12);
        // All along the chord, and either side of the lens's tips on it.
        for y in [-3.999, -2.0, 0.0, 1.0, 3.999] {
            assert!(lens.contains(Point3::new(0.0, y, 0.0), normal), "y = {y}");
        }
        for y in [-4.001, 4.001, 9.0] {
            assert!(!lens.contains(Point3::new(0.0, y, 0.0), normal), "y = {y}");
        }

        let groups = group_wires_by_containment(&topo, &wires, normal);
        assert_eq!(groups.len(), 1, "one face, not the lens and a filled hole");
        assert_eq!(groups[0], (wires[0], vec![wires[1]]));
        let face = topo.add_face(Face::new(
            groups[0].0,
            groups[0].1.clone(),
            FaceSurface::Plane { normal, d: 0.0 },
        ));
        let area = crate::measure::face_area(&topo, face, 0.01).unwrap();
        assert_relative(area, lens_area - PI * 0.0625, 1e-12, "lens less its hole");
    }

    /// A hole stays a hole when every simple point of it sits on a chord of
    /// its outline: a rounded triangle of three shallow arcs about a unit
    /// circle whose seam and third-points are where the three chords touch
    /// it. (Review finding: placing the hole by whichever of those points
    /// was clearest of the chords still read it as outside.)
    #[test]
    fn a_hole_touching_every_chord_of_a_rounded_triangle_is_still_a_hole() {
        let tol = Tolerance::new();
        let normal = Vec3::new(0.0, 0.0, 1.0);
        let toward = |k: u32| {
            let (sin_k, cos_k) = (0.06 + TAU * f64::from(k) / 3.0).sin_cos();
            Vec3::new(cos_k, sin_k, 0.0)
        };
        let origin = Point3::new(0.0, 0.0, 0.0);
        // Arc k is centred 0.01 behind the origin from q_k and runs between
        // the corners 2 from the origin at ±60° of q_k: its chord is the
        // tangent to the unit circle at q_k.
        let radius = 4.0201f64.sqrt();
        let half = 3.0f64.sqrt().atan2(1.01);
        let mut carriers: Vec<Conic> = (0..3)
            .map(|k| {
                Conic::Circle(
                    Circle3D::new_with_ref(origin - toward(k) * 0.01, normal, radius, toward(k))
                        .unwrap(),
                )
            })
            .collect();
        carriers.push(Conic::Circle(
            Circle3D::new_with_ref(origin, normal, 1.0, toward(0)).unwrap(),
        ));
        let mut pieces = Vec::new();
        for k in 0..3 {
            pieces.extend(arc_pieces(
                &carriers[k],
                Trace::Conic(k),
                -half,
                2.0 * half,
                32,
            ));
        }
        pieces.extend(arc_pieces(&carriers[3], Trace::Conic(3), 0.0, TAU, 64));
        let mut topo = Topology::new();
        let wires = assemble_wires(&mut topo, &pieces, &carriers, tol).unwrap();
        assert_eq!(wires.len(), 2, "the triangle and the hole");
        assert_eq!(wire_edges(&topo, wires[0]).len(), 3);
        closed_edge(&topo, wires[1]);

        let triangle = LoopOutline::of(&topo, wires[0], normal);
        for k in 0..3 {
            let on_chord = origin + toward(k);
            assert!(triangle.contains(on_chord, normal), "chord {k}");
            // Past the arc along the same direction: 0.01 + √4.0201 − 1
            // beyond the chord is the arc itself.
            assert!(triangle.contains(origin + toward(k) * 1.99, normal));
            assert!(!triangle.contains(origin + toward(k) * 2.02, normal));
        }
        let groups = group_wires_by_containment(&topo, &wires, normal);
        assert_eq!(groups.len(), 1, "one face with its hole");
        assert_eq!(groups[0], (wires[0], vec![wires[1]]));
    }

    /// Arcs bulging out of and into a wire's vertex polygon are added to
    /// and taken from it: a square with one side bowed out by a half disc
    /// and the opposite side bowed in by one.
    #[test]
    fn arcs_add_to_and_cut_from_the_vertex_polygon() {
        let tol = Tolerance::new();
        let normal = Vec3::new(0.0, 0.0, 1.0);
        // Parameter 0 along +x, so the arcs below start where they say.
        let half_disc = |x: f64| {
            Conic::Circle(
                Circle3D::new_with_ref(
                    Point3::new(x, 0.0, 0.0),
                    Vec3::new(0.0, 0.0, 1.0),
                    1.0,
                    Vec3::new(1.0, 0.0, 0.0),
                )
                .unwrap(),
            )
        };
        let carriers = vec![half_disc(1.0), half_disc(-1.0)];
        let line = |a: (f64, f64), b: (f64, f64)| Piece {
            a: Point3::new(a.0, a.1, 0.0),
            b: Point3::new(b.0, b.1, 0.0),
            trace: Trace::Straight,
        };
        let mut pieces = vec![
            line((-1.0, -1.0), (1.0, -1.0)),
            line((1.0, 1.0), (-1.0, 1.0)),
        ];
        // Out through x = 2 on the right, in through x = 0 on the left.
        pieces.extend(arc_pieces(
            &carriers[0],
            Trace::Conic(0),
            -FRAC_PI_2,
            PI,
            32,
        ));
        pieces.extend(arc_pieces(
            &carriers[1],
            Trace::Conic(1),
            FRAC_PI_2,
            -PI,
            32,
        ));
        let mut topo = Topology::new();
        let wires = assemble_wires(&mut topo, &pieces, &carriers, tol).unwrap();
        assert_eq!(wires.len(), 1);
        let edges = wire_edges(&topo, wires[0]);
        assert_eq!(edges.len(), 4, "two lines and two arcs");
        for edge in edges {
            if let EdgeCurve::Circle(_) = edge.curve() {
                let (t0, t1) = edge.strict_domain().unwrap();
                assert!((t1 - t0 - PI).abs() <= 1e-12, "half a turn, forward");
            }
        }

        let outline = LoopOutline::of(&topo, wires[0], normal);
        // The bulge and the bite cancel: the square's own area.
        assert!((outline.area(normal) - 4.0).abs() <= 1e-12);
        let inside = |x: f64, y: f64| outline.contains(Point3::new(x, y, 0.0), normal);
        assert!(inside(1.5, 0.0), "in the bulge, outside the square");
        assert!(!inside(-0.5, 0.0), "in the bite, inside the square");
        assert!(inside(0.5, 0.0));
        assert!(!inside(-1.5, 0.0));
        assert!(!inside(1.5, 0.9), "beside the bulge");
        // On the chords themselves, which are not the outline's boundary.
        assert!(inside(1.0, 0.0), "on the bulge's chord");
        assert!(inside(1.0, 0.5));
        assert!(!inside(-1.0, 0.0), "on the bite's chord");
        assert!(!inside(-1.0, -0.5));

        let face = topo.add_face(Face::new(
            wires[0],
            vec![],
            FaceSurface::Plane { normal, d: 0.0 },
        ));
        let area = crate::measure::face_area(&topo, face, 0.01).unwrap();
        assert!((area - 4.0).abs() <= 1e-12, "{area}");
        assert_mesh_fills(&topo, face, 4.0, TAU);
    }

    /// Two faces that bring the same whole circle with different chords
    /// (which the chord dedup cannot pair) still give one wire.
    #[test]
    fn a_whole_carrier_is_laid_down_once() {
        let carriers = vec![circle(3.0)];
        let mut pieces = arc_pieces(&carriers[0], Trace::Conic(0), 0.0, TAU, 64);
        pieces.extend(arc_pieces(&carriers[0], Trace::Conic(0), 0.4, -TAU, 48));
        let mut topo = Topology::new();
        let wires = assemble_wires(&mut topo, &pieces, &carriers, Tolerance::new()).unwrap();
        assert_eq!(wires.len(), 1);
        closed_edge(&topo, wires[0]);
    }

    /// Chords that claim a carrier they are not on fall back to lines
    /// instead of becoming an edge off its vertices.
    #[test]
    fn chords_off_their_carrier_stay_lines() {
        let carriers = vec![circle(3.0)];
        let pieces = arc_pieces(&circle(3.5), Trace::Conic(0), 0.0, TAU, 64);
        let mut topo = Topology::new();
        let wires = assemble_wires(&mut topo, &pieces, &carriers, Tolerance::new()).unwrap();
        assert_eq!(wires.len(), 1);
        let edges = wire_edges(&topo, wires[0]);
        assert_eq!(edges.len(), 64);
        assert!(
            edges
                .iter()
                .all(|edge| matches!(edge.curve(), EdgeCurve::Line))
        );
    }

    /// The same curve from two faces, traced either way round, is one
    /// carrier; a different radius or centre is not.
    #[test]
    fn carriers_are_filed_by_their_curve() {
        let tol = Tolerance::new();
        let mut carriers = Vec::new();
        let first = conic_trace(&mut carriers, circle(3.0), tol);
        assert_eq!(
            conic_trace(&mut carriers, circle(3.0).reversed(), tol),
            first
        );
        assert_ne!(conic_trace(&mut carriers, circle(3.0 + 1e-6), tol), first);
        assert_eq!(carriers.len(), 2);
    }

    /// `Conic::same_curve` matches identical and reversed carriers (including
    /// ellipses with flipped major-axis sign) and rejects single-parameter
    /// deviations on centre, semi-axes, plane normal, major-axis direction,
    /// and conic kind.
    #[test]
    fn conic_same_curve_distinguishes_circles_and_ellipses() {
        let tol = Tolerance::new();
        let center = Point3::new(1.0, 2.0, 3.0);
        let z = Vec3::new(0.0, 0.0, 1.0);
        let x = Vec3::new(1.0, 0.0, 0.0);
        let shift_in = Vec3::new(0.5 * tol.linear, 0.0, 0.0);
        let shift_out = Vec3::new(2.0 * tol.linear, 0.0, 0.0);
        let tilt = 10.0 * tol.angular;

        let make_circle =
            |c: Point3, n: Vec3, r: f64| Conic::Circle(Circle3D::new(c, n, r).unwrap());
        let base_circle = make_circle(center, z, 3.0);
        assert!(base_circle.same_curve(&base_circle, tol));
        assert!(base_circle.same_curve(&base_circle.reversed(), tol));
        assert!(base_circle.same_curve(&make_circle(center + shift_in, z, 3.0), tol));
        assert!(!base_circle.same_curve(&make_circle(center + shift_out, z, 3.0), tol));
        assert!(!base_circle.same_curve(&make_circle(center, z, 3.0 + 2.0 * tol.linear), tol));
        assert!(!base_circle.same_curve(
            &make_circle(center, Vec3::new(0.0, tilt.sin(), tilt.cos()), 3.0),
            tol,
        ));

        let make_ellipse = |c: Point3, n: Vec3, a: f64, b: f64, u: Vec3| {
            Conic::Ellipse(Ellipse3D::new_with_ref(c, n, a, b, u).unwrap())
        };
        let base_ellipse = make_ellipse(center, z, 5.0, 3.0, x);
        assert!(base_ellipse.same_curve(&base_ellipse, tol));
        assert!(base_ellipse.same_curve(&base_ellipse.reversed(), tol));
        assert!(base_ellipse.same_curve(&make_ellipse(center, z, 5.0, 3.0, -x), tol));
        assert!(base_ellipse.same_curve(&make_ellipse(center + shift_in, z, 5.0, 3.0, x), tol));
        assert!(!base_ellipse.same_curve(&make_ellipse(center + shift_out, z, 5.0, 3.0, x), tol));
        assert!(!base_ellipse.same_curve(
            &make_ellipse(center, z, 5.0 + 2.0 * tol.linear, 3.0, x),
            tol,
        ));
        assert!(!base_ellipse.same_curve(
            &make_ellipse(center, z, 5.0, 3.0 + 2.0 * tol.linear, x),
            tol,
        ));
        // Tilt normal around u_axis so u_axis stays parallel while normal differs.
        assert!(!base_ellipse.same_curve(
            &make_ellipse(center, Vec3::new(0.0, tilt.sin(), tilt.cos()), 5.0, 3.0, x),
            tol,
        ));
        // Rotate u_axis in-plane so normal stays identical while u_axis differs.
        assert!(!base_ellipse.same_curve(
            &make_ellipse(center, z, 5.0, 3.0, Vec3::new(tilt.cos(), tilt.sin(), 0.0)),
            tol,
        ));

        assert!(!base_circle.same_curve(&base_ellipse, tol));
        assert!(!base_ellipse.same_curve(&base_circle, tol));

        let mut carriers = Vec::new();
        let e0 = conic_trace(&mut carriers, base_ellipse.clone(), tol);
        assert_eq!(conic_trace(&mut carriers, base_ellipse.reversed(), tol), e0);
        assert_ne!(
            conic_trace(
                &mut carriers,
                make_ellipse(center + shift_out, z, 5.0, 3.0, x),
                tol
            ),
            e0,
        );
        assert_eq!(carriers.len(), 2);
    }

    /// Section of a sphere through its center → a disk bounded by the great
    /// circle. A bare sphere is two hemisphere faces that each yield the full
    /// equatorial circle, so the section must collapse the duplicate into one
    /// disk rather than a zero-area double loop (#860). r=12 at z=0 → πr² =
    /// 144π ≈ 452.39.
    #[test]
    fn section_sphere_through_center() {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_sphere(&mut topo, 12.0, 16).unwrap();

        let sec = section(
            &mut topo,
            solid,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();

        assert_eq!(sec.faces.len(), 1, "sphere section should be a single disk");

        // Both hemispheres bring the equator; it is one circle edge.
        let face = topo.face(sec.faces[0]).unwrap();
        assert!(face.inner_wires().is_empty());
        let (edge, _) = closed_edge(&topo, face.outer_wire());
        let EdgeCurve::Circle(circle) = edge.curve() else {
            panic!("expected a circle edge, got {}", edge.curve().type_tag());
        };
        assert!(circle.center().0.iter().all(|x| x.abs() <= 1e-12));
        assert!((circle.radius() - 12.0).abs() <= 1e-12);

        // To rounding: the old 5% band covered the chords' sagitta.
        let area = crate::measure::face_area(&topo, sec.faces[0], 0.01).unwrap();
        assert_relative(area, PI * 144.0, 1e-12, "sphere great-circle section area");
    }

    /// Section of a sphere off-center → a smaller disk. r=12 at z=5 →
    /// circle radius √(144−25)=√119, area = 119π ≈ 373.85.
    #[test]
    fn section_sphere_off_center() {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_sphere(&mut topo, 12.0, 16).unwrap();

        let sec = section(
            &mut topo,
            solid,
            Point3::new(0.0, 0.0, 5.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();

        assert_eq!(sec.faces.len(), 1, "sphere section should be a single disk");

        let (edge, _) = closed_edge(&topo, topo.face(sec.faces[0]).unwrap().outer_wire());
        let EdgeCurve::Circle(circle) = edge.curve() else {
            panic!("expected a circle edge, got {}", edge.curve().type_tag());
        };
        assert!((circle.center() - Point3::new(0.0, 0.0, 5.0)).length() <= 1e-12);
        assert!((circle.radius() - 119.0f64.sqrt()).abs() <= 1e-12);

        let area = crate::measure::face_area(&topo, sec.faces[0], 0.01).unwrap();
        assert_relative(area, PI * 119.0, 1e-12, "sphere off-center section area");
    }
}

#[cfg(test)]
#[path = "section/parallel_axis_tests.rs"]
mod parallel_axis_tests;

mod cylinder {
    //! Sections admitted only by authoritative finite cylindrical boundaries.

    use std::f64::consts::TAU;

    use remus_math::curves::Circle3D;
    use remus_math::surfaces::CylindricalSurface;
    use remus_math::tolerance::Tolerance;
    use remus_math::vec::{Point3, Vec3};
    use remus_topology::Topology;
    use remus_topology::edge::{EdgeCurve, EdgeDomainError};
    use remus_topology::face::{Face, FaceId};

    use crate::OperationsError;

    fn unsupported(reason: &str) -> OperationsError {
        OperationsError::Unsupported {
            operation: "section",
            reason: reason.into(),
        }
    }

    /// A complete two-rim band: its rims' levels along the axis, low then
    /// high, and their circles in the same order.
    struct Band {
        low: f64,
        high: f64,
        rims: [Circle3D; 2],
    }

    /// Recognize a periodic band bounded by two full circular rims and a paired
    /// axial seam. Closed endpoint identity alone does not certify a full turn:
    /// each authoritative circle span, carrier, endpoint and wire use is checked.
    fn axial_band(
        topo: &Topology,
        face: &Face,
        cylinder: &CylindricalSurface,
        tol: Tolerance,
    ) -> Result<Band, OperationsError> {
        let refuse =
            || unsupported("cylindrical section requires a complete two-rim band without holes");
        if !face.inner_wires().is_empty() {
            return Err(refuse());
        }
        let wire = topo.wire(face.outer_wire())?;
        let uses = wire.edges();
        if uses.len() != 4 || !wire.is_closed() {
            return Err(refuse());
        }
        let mut rims = Vec::new();
        let mut seam_uses = Vec::new();
        let mut winding = 0.0;
        for (i, oriented) in uses.iter().enumerate() {
            let edge = topo.edge(oriented.edge())?;
            let next = uses[(i + 1) % uses.len()];
            if oriented.oriented_end(edge) != next.oriented_start(topo.edge(next.edge())?) {
                return Err(refuse());
            }
            let start = topo.vertex(edge.start())?.point();
            let end = topo.vertex(edge.end())?.point();
            let (lo, hi) = crate::authoritative_edge_domain(edge, "cylindrical section boundary")?;
            if (edge.curve().evaluate_with_endpoints(lo, start, end) - start).length() > tol.linear
                || (edge.curve().evaluate_with_endpoints(hi, start, end) - end).length()
                    > tol.linear
            {
                return Err(refuse());
            }
            match edge.curve() {
                EdgeCurve::Circle(circle) => {
                    if edge.start() != edge.end()
                        || ((hi - lo).abs() - TAU).abs() > tol.angular
                        || !circle.radius().is_finite()
                        || circle.center().0.iter().any(|x| !x.is_finite())
                        || circle.normal().0.iter().any(|x| !x.is_finite())
                        || (circle.radius() - cylinder.radius()).abs() > tol.linear
                        || circle.normal().cross(cylinder.axis()).length() > tol.angular
                    {
                        return Err(refuse());
                    }
                    let delta = circle.center() - cylinder.origin();
                    let level = delta.dot(cylinder.axis());
                    if !level.is_finite() || (delta - cylinder.axis() * level).length() > tol.linear
                    {
                        return Err(refuse());
                    }
                    rims.push((edge.start(), level, circle));
                    winding += (hi - lo).signum()
                        * circle.normal().dot(cylinder.axis()).signum()
                        * if oriented.is_forward() { 1.0 } else { -1.0 };
                }
                EdgeCurve::Line => {
                    if edge.start() == edge.end()
                        || (end - start).cross(cylinder.axis()).length() > tol.linear
                    {
                        return Err(refuse());
                    }
                    seam_uses.push(*oriented);
                }
                EdgeCurve::Ellipse(_)
                | EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Parabola(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::PerpendicularCylinderSection(_) => return Err(refuse()),
            }
        }
        if rims.len() != 2
            || seam_uses.len() != 2
            || winding.abs() > tol.angular
            || seam_uses[0].edge() != seam_uses[1].edge()
            || seam_uses[0].is_forward() == seam_uses[1].is_forward()
        {
            return Err(refuse());
        }
        let seam = topo.edge(seam_uses[0].edge())?;
        if !rims.iter().any(|&(vertex, _, _)| vertex == seam.start())
            || !rims.iter().any(|&(vertex, _, _)| vertex == seam.end())
        {
            return Err(refuse());
        }
        if rims[1].1 < rims[0].1 {
            rims.swap(0, 1);
        }
        let (low, high) = (rims[0].1, rims[1].1);
        if high - low <= tol.linear {
            return Err(refuse());
        }
        Ok(Band {
            low,
            high,
            rims: [rims[0].2.clone(), rims[1].2.clone()],
        })
    }

    /// What [`append_section`] laid down.
    #[derive(Debug)]
    pub(super) enum Laid {
        /// Chords sampling one closed loop: the circle or ellipse they lie
        /// on, `None` when it has no stable closed form (or nothing was laid
        /// down, on a miss).
        Loop(Option<super::Conic>),
        /// The section of a plane parallel to the axis (see
        /// [`Parallel::side`]): straight rulings, or, where a plane within
        /// tolerance of parallel is also nearly tangent, chains of exact
        /// section points within `tol.linear` of the true curve.
        Rulings,
    }

    /// A plane nearly parallel to the axis in the carrier's own coordinates.
    /// On level `v` it is `R cos(u − φ) = c(v)`, `R` the radius times the
    /// normal's part square to the axis and `c(v) = offset − axial·v`
    /// linear in `v`, so it crosses that level's circle at `u = φ ± α`,
    /// `cos α = c/R`, a half-width `w(c) = (r/R)·√(R² − c²)` to either side
    /// of the axis's trace in the plane.
    struct Parallel<'a> {
        cylinder: &'a CylindricalSurface,
        amplitude: f64,
        offset: f64,
        axial: f64,
        phase: f64,
    }

    impl<'a> Parallel<'a> {
        /// Most chords one side of a section is laid down as.
        const MAX_CHORDS: usize = 4096;

        fn new(cylinder: &'a CylindricalSurface, normal: Vec3, plane_point: Point3) -> Self {
            let radial_x = cylinder.radius() * normal.dot(cylinder.x_axis());
            let radial_y = cylinder.radius() * normal.dot(cylinder.y_axis());
            Self {
                cylinder,
                amplitude: radial_x.hypot(radial_y),
                offset: normal.dot(plane_point - cylinder.origin()),
                axial: normal.dot(cylinder.axis()),
                phase: radial_y.atan2(radial_x),
            }
        }

        fn offset_at(&self, level: f64) -> f64 {
            self.axial.mul_add(-level, self.offset)
        }

        /// `√(R² − c²)`, factored to stay accurate as `|c|` nears `R`, and
        /// 0 past it.
        fn root(&self, c: f64) -> f64 {
            let (r, c) = (self.amplitude, c.abs());
            ((r - c) * (r + c)).max(0.0).sqrt()
        }

        /// Whether the plane crosses level `level`'s circle at two points
        /// more than `tol.linear` apart (`2r·sin α`), the distance the planar
        /// arm merges a trim's crossings at; else it misses or touches it.
        fn crosses(&self, level: f64, tol: Tolerance) -> bool {
            let c = self.offset_at(level).abs();
            self.amplitude > 0.0
                && c < self.amplitude
                && 2.0 * self.cylinder.radius() * (self.root(c) / self.amplitude) > tol.linear
        }

        /// The section point on level `level`, on `side` (±1) of the axis.
        fn point(&self, level: f64, side: f64) -> Point3 {
            let c = self.offset_at(level);
            let alpha = self.root(c).atan2(c);
            self.cylinder
                .evaluate(side.mul_add(alpha, self.phase), level)
        }

        /// An upper bound on how far the chord between the section points on
        /// levels `v0` and `v1` (one side) strays from the section between
        /// them, in the plane. Across the axis's trace the section is the arc
        /// `w(c)` of a circle of radius `R` scaled by `r/R`, the rest of the
        /// point linear in `v`, so the chord strays by that arc's height
        /// above it. A concave arc is farthest above its chord where its
        /// slope `−c/√(R² − c²)` equals the chord's, which is closed form.
        /// Exactly parallel (`c` constant) the chord is the section.
        fn sag(&self, v0: f64, v1: f64) -> f64 {
            let (c0, c1) = (self.offset_at(v0), self.offset_at(v1));
            let run = c1 - c0;
            if run == 0.0 || self.amplitude.is_nan() || self.amplitude <= 0.0 {
                return 0.0;
            }
            let (w0, w1) = (self.root(c0), self.root(c1));
            let slope = (w1 - w0) / run;
            let at = (-slope * self.amplitude / slope.hypot(1.0)).clamp(c0.min(c1), c0.max(c1));
            let above = self.root(at) - slope.mul_add(at - c0, w0);
            self.cylinder.radius() / self.amplitude * above.max(0.0)
        }

        /// One side of the section from `start` (on level `v0`) to `end` (on
        /// level `v1`): the single ruling when it is within `tol.linear` of
        /// the section, else exact section points between, halving each
        /// stretch until its chord is ([`Self::sag`]). A plane exactly
        /// parallel is one ruling; one only within tolerance of parallel and
        /// nearly tangent too bends measurably over the face, where its
        /// width changes fastest.
        ///
        /// # Errors
        ///
        /// `Unsupported` past [`Self::MAX_CHORDS`] chords, or where halving
        /// no longer separates the levels.
        #[allow(clippy::float_cmp)] // halving that returns an end has stalled.
        fn side(
            &self,
            side: f64,
            (v0, start): (f64, Point3),
            (v1, end): (f64, Point3),
            tol: Tolerance,
        ) -> Result<Vec<Point3>, OperationsError> {
            let refuse = || {
                unsupported(
                    "cylindrical section by a plane nearly parallel to the axis and nearly \
                     tangent, too curved to follow within the linear tolerance",
                )
            };
            let mut chain = vec![start];
            let mut from = v0;
            // Levels still to reach, the next one last.
            let mut pending = vec![(v1, end)];
            while let Some(&(to, point)) = pending.last() {
                if self.sag(from, to) <= tol.linear {
                    chain.push(point);
                    from = to;
                    pending.pop();
                    if chain.len() > Self::MAX_CHORDS {
                        return Err(refuse());
                    }
                    continue;
                }
                let mid = 0.5 * (from + to);
                if mid == from || mid == to || pending.len() > 64 {
                    return Err(refuse());
                }
                pending.push((mid, self.point(mid, side)));
            }
            Ok(chain)
        }
    }

    /// The section a plane parallel to the axis cuts the cylinder's carrier
    /// in between levels `low` and `high`, for clipping to a face's trims:
    /// two sides ([`Parallel::side`]), or none for a miss or a tangency (a
    /// line contact bounds no material). The caller has checked that the
    /// plane leaves the axis by at most `tol.linear` between the levels;
    /// each end is still solved on its own level, so every point lies on
    /// the plane. A plane that crosses one level's circle and not the
    /// other's (within tolerance of tangent, and of parallel) is refused.
    fn rulings(
        cylinder: &CylindricalSurface,
        normal: Vec3,
        plane_point: Point3,
        (low, high): (f64, f64),
        tol: Tolerance,
    ) -> Result<Vec<Vec<Point3>>, OperationsError> {
        let plane = Parallel::new(cylinder, normal, plane_point);
        match (plane.crosses(low, tol), plane.crosses(high, tol)) {
            (false, false) => Ok(Vec::new()),
            (true, true) => [-1.0, 1.0]
                .into_iter()
                .map(|side| {
                    plane.side(
                        side,
                        (low, plane.point(low, side)),
                        (high, plane.point(high, side)),
                        tol,
                    )
                })
                .collect(),
            _ => Err(unsupported(
                "cylindrical section by a plane parallel to the axis and tangent to it within \
                 tolerance at one end of the face only",
            )),
        }
    }

    /// The section a plane parallel to the axis cuts a two-rim band in, its
    /// two sides each from a crossing with the low rim to one with the high
    /// rim ([`Parallel::side`]), or none for a miss or a tangency (a line
    /// contact bounds no material).
    ///
    /// The crossings are the rim circles' own roots against the plane
    /// ([`super::curved::plane_roots`]), the closed form and the edge the
    /// planar face beside each rim (a cap, or the wall a hole pierces)
    /// crosses it by, so both faces end their sections at the same points
    /// and agree on whether the plane enters the material at all: a rim
    /// whose two crossings lie within `tol.linear` is touched, not crossed,
    /// the distance the planar arm merges a trim's crossings at. A plane
    /// that crosses one rim and not the other (within tolerance of tangent,
    /// and of parallel) is refused.
    fn band_rulings(
        band: &Band,
        cylinder: &CylindricalSurface,
        normal: Vec3,
        plane_point: Point3,
        tol: Tolerance,
    ) -> Result<Vec<Vec<Point3>>, OperationsError> {
        let d = crate::dot_normal_point(normal, plane_point);
        let crossings = |rim: &Circle3D| -> Result<Vec<Point3>, OperationsError> {
            let (roots, _) =
                super::curved::plane_roots(&EdgeCurve::Circle(rim.clone()), normal, d, None)?;
            Ok(match roots.as_slice() {
                &[(_, a), (_, b)] if (a - b).length() > tol.linear => vec![a, b],
                _ => Vec::new(),
            })
        };
        let (bottom, top) = (crossings(&band.rims[0])?, crossings(&band.rims[1])?);
        match (bottom.as_slice(), top.as_slice()) {
            ([], []) => Ok(Vec::new()),
            (&[a, b], &[c, e]) => {
                // Each rim crossing's side of the plane through the axis
                // (the one holding the normal) is the sign of its offset
                // across it, along the circle's tangent at the phase: the
                // two crossings of a rim sit symmetrically about that plane.
                let plane = Parallel::new(cylinder, normal, plane_point);
                let (sin_phase, cos_phase) = plane.phase.sin_cos();
                let across = cylinder.y_axis() * cos_phase - cylinder.x_axis() * sin_phase;
                let side = |p: Point3| (p - cylinder.origin()).dot(across);
                let (sa, sb, sc, se) = (side(a), side(b), side(c), side(e));
                if !(sa * sb < 0.0 && sc * se < 0.0) {
                    return Err(unsupported(
                        "cylindrical section by a plane parallel to the axis whose rim \
                         crossings do not lie on either side of it",
                    ));
                }
                let (a_top, b_top) = if (sa > 0.0) == (sc > 0.0) {
                    (c, e)
                } else {
                    (e, c)
                };
                let (low, high) = (band.low, band.high);
                let a_side = if sa > 0.0 { 1.0 } else { -1.0 };
                Ok(vec![
                    plane.side(a_side, (low, a), (high, a_top), tol)?,
                    plane.side(-a_side, (low, b), (high, b_top), tol)?,
                ])
            }
            _ => Err(unsupported(
                "cylindrical section by a plane parallel to the axis and tangent to it within \
                 tolerance at one rim only",
            )),
        }
    }

    /// Append the section of a cylindrical face: a contained plane/cylinder
    /// loop as chords (returning the circle or ellipse they sample), the
    /// exact rulings of a plane parallel to the axis, or nothing on a proven
    /// miss.
    ///
    /// A loop is admitted only on a complete two-rim band: the complete
    /// carrier's axial sinusoid is bounded analytically, and a sampled point
    /// or a midpoint cannot admit a loop crossing either authoritative rim.
    ///
    /// A plane is parallel to the axis when it leaves the axis by at most
    /// `tol.linear` across the face's levels. It cuts the carrier in 0, 1
    /// (tangent) or 2 rulings, solved in closed form ([`ruling_angles`]). On
    /// a two-rim band each ruling runs from rim to rim; on any other face the
    /// rulings are clipped to its trims like a curved face's section
    /// ([`super::curved::clip_loops`]).
    #[allow(
        clippy::too_many_arguments,
        clippy::cast_precision_loss,
        clippy::float_cmp
    )]
    pub(super) fn append_section(
        topo: &Topology,
        face_id: FaceId,
        face: &Face,
        cylinder: &CylindricalSurface,
        plane_point: Point3,
        normal: Vec3,
        tol: Tolerance,
        segments: &mut Vec<(Point3, Point3)>,
    ) -> Result<Laid, OperationsError> {
        if !cylinder.radius().is_finite()
            || cylinder.radius() <= 0.0
            || cylinder.origin().0.iter().any(|x| !x.is_finite())
            || cylinder.axis().0.iter().any(|x| !x.is_finite())
            || (cylinder.axis().length_squared() - 1.0).abs() > tol.angular
        {
            return Err(unsupported(
                "cylindrical section requires a finite unit-axis carrier",
            ));
        }
        let axial = normal.dot(cylinder.axis());
        let radial_x = cylinder.radius() * normal.dot(cylinder.x_axis());
        let radial_y = cylinder.radius() * normal.dot(cylinder.y_axis());
        let amplitude = radial_x.hypot(radial_y);
        let offset = normal.dot(plane_point - cylinder.origin());
        // Only an exactly zero axial component proves a miss of the entire
        // unbounded carrier. A merely small component can intersect far along
        // the axis, so it still needs authoritative finite-boundary evidence.
        if axial == 0.0 && offset.is_finite() && offset.abs() > amplitude + tol.linear {
            return Ok(Laid::Loop(None));
        }
        let band = match axial_band(topo, face, cylinder, tol) {
            Ok(band) => band,
            Err(not_a_band) => {
                return trimmed_rulings(
                    topo,
                    face_id,
                    face,
                    cylinder,
                    normal,
                    plane_point,
                    tol,
                    segments,
                )?
                .ok_or(not_a_band);
            }
        };
        let (low, high) = (band.low, band.high);
        let first = axial * low;
        let last = axial * high;
        if offset < first.min(last) - amplitude - tol.linear
            || offset > first.max(last) + amplitude + tol.linear
        {
            return Ok(Laid::Loop(None));
        }
        if axial.abs() * (high - low) <= tol.linear {
            for side in band_rulings(&band, cylinder, normal, plane_point, tol)? {
                segments.extend(side.windows(2).map(|w| (w[0], w[1])));
            }
            return Ok(Laid::Rulings);
        }
        if axial.abs() <= tol.angular {
            // Parallel to the axis to the angular tolerance, yet the band is
            // so long that the plane still leaves the axis by more than
            // `tol.linear` along it: no exact rulings, and no loop either.
            return Err(unsupported(
                "cylindrical section nearly parallel to the axis of a band too long to treat \
                 the plane as parallel",
            ));
        }
        let center = offset / axial;
        let extent = amplitude / axial.abs();
        if center - extent < low - tol.linear || center + extent > high + tol.linear {
            return Err(unsupported(
                "cylindrical section crossing a rim requires authoritative cap clipping",
            ));
        }
        let point_at = |angle: f64| {
            let (sine, cosine) = angle.sin_cos();
            let level = (offset - radial_x * cosine - radial_y * sine) / axial;
            cylinder.evaluate(angle, level)
        };
        // The loop is the ellipse centred where the axis meets the plane, its
        // minor semi-axis the radius and its major one the radius over the
        // cosine of the tilt, along the axis's direction in the plane (a
        // circle of the cylinder's radius when the plane is square to it).
        let conic = super::Conic::new(
            cylinder.origin() + cylinder.axis() * center,
            normal,
            cylinder.radius() / axial.abs(),
            cylinder.radius(),
            cylinder.axis() - normal * axial,
        );
        // The 64 chords sample that curve, with exact loop closure and
        // without the infinite-carrier helper's arbitrary |v| <= 100 cutoff;
        // the wire assembler turns them back into the one closed edge.
        let first = point_at(0.0);
        let mut previous = first;
        for i in 1..=64 {
            let next = if i == 64 {
                first
            } else {
                point_at(TAU * i as f64 / 64.0)
            };
            segments.push((previous, next));
            previous = next;
        }
        Ok(Laid::Loop(conic))
    }

    /// The rulings of a plane parallel to the axis on a cylindrical face
    /// that is no complete two-rim band (a split wall, a fillet band, a face
    /// with a hole or a bay), clipped to its trims. `None` when the plane is
    /// not parallel to the axis within `tol.linear` across the face's levels,
    /// or the face's trims are not authoritative: that section stays refused.
    ///
    /// The face's levels are bounded in closed form from its boundary edges
    /// ([`super::curved::axial_extent`]): on the carrier the level is linear
    /// in the surface parameters, so a bounded face reaches its extreme
    /// levels on its boundary. Each side of the section is laid down a
    /// little past them at both ends, so the clipping sees it leave the
    /// face, and is cut at the plane's crossings with the trims, keeping the
    /// pieces on the face.
    #[allow(clippy::too_many_arguments)]
    fn trimmed_rulings(
        topo: &Topology,
        face_id: FaceId,
        face: &Face,
        cylinder: &CylindricalSurface,
        normal: Vec3,
        plane_point: Point3,
        tol: Tolerance,
        segments: &mut Vec<(Point3, Point3)>,
    ) -> Result<Option<Laid>, OperationsError> {
        if !authoritative_trims(topo, face, tol)? {
            return Ok(None);
        }
        let Some((low, high)) =
            super::curved::axial_extent(topo, face_id, cylinder.origin(), cylinder.axis())?
        else {
            return Ok(None);
        };
        // How far the plane leaves the axis across the face's levels (NaN
        // for a degenerate plane or carrier, refused with the rest).
        let drift = normal.dot(cylinder.axis()).abs() * (high - low);
        if drift.is_nan() || drift > tol.linear {
            return Ok(None);
        }
        // Past the face's levels by the assembler's chaining distance: the
        // bound holds the face, so the rulings need only clear it, and
        // reaching no farther keeps a nearly tangent plane from touching
        // the carrier out there.
        let reach = 1e3 * tol.linear;
        let (low, high) = (low - reach, high + reach);
        let polylines = rulings(cylinder, normal, plane_point, (low, high), tol)?;
        if !polylines.is_empty() {
            let d = crate::dot_normal_point(normal, plane_point);
            let kept = super::curved::clip_loops(topo, face_id, &polylines, normal, d, tol)?;
            segments.extend(kept.into_iter().map(|(_, p, q)| (p, q)));
        }
        Ok(Some(Laid::Rulings))
    }

    /// Whether every boundary edge of `face` that stores a parameter domain
    /// stores a valid one whose ends evaluate to its vertices (within
    /// `tol.linear`): the evidence [`axial_band`] demands of a band's rims
    /// and seam, here of any trim the rulings are clipped to. An edge with
    /// no stored domain is read from its endpoints, as the clipping reads it.
    fn authoritative_trims(
        topo: &Topology,
        face: &Face,
        tol: Tolerance,
    ) -> Result<bool, OperationsError> {
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for oriented in topo.wire(wire)?.edges() {
                let edge = topo.edge(oriented.edge())?;
                let (lo, hi) = match edge.strict_domain() {
                    Ok(domain) => domain,
                    Err(EdgeDomainError::Missing { .. }) => continue,
                    Err(_) => return Ok(false),
                };
                let start = topo.vertex(edge.start())?.point();
                let end = topo.vertex(edge.end())?.point();
                let curve = edge.curve();
                if (curve.evaluate_with_endpoints(lo, start, end) - start).length() > tol.linear
                    || (curve.evaluate_with_endpoints(hi, start, end) - end).length() > tol.linear
                {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }
}

mod curved {
    //! Sections of sphere, cone and torus faces, clipped to the face's trims.
    //!
    //! The carrier's plane section is a set of polylines on the complete,
    //! untrimmed surface. A face is only a patch of it, so each sample is
    //! classified against the face's trims and the polylines are cut where
    //! they cross its boundary. The crossings are taken on the boundary
    //! polygons the planar neighbours section (`trim_polygon`), so a clipped
    //! arc ends exactly where the neighbouring face's segment does.

    use std::f64::consts::{PI, TAU};

    use remus_math::compact_sort::CompactSort;
    use remus_math::surfaces::ConicalSurface;
    use remus_math::tolerance::Tolerance;
    use remus_math::vec::{Point3, Vec3};
    use remus_topology::Topology;
    use remus_topology::edge::{Edge, EdgeCurve, EdgeDomainError};
    use remus_topology::face::FaceId;
    use remus_topology::wire::WireId;

    use crate::OperationsError;
    use crate::dot_normal_point;

    fn unsupported(reason: String) -> OperationsError {
        OperationsError::Unsupported {
            operation: "section",
            reason,
        }
    }

    /// Samples per full turn of a cone section, matching the sphere and
    /// cylinder arms.
    const CONE_SAMPLES: usize = 64;

    /// Samples across the stretch of a cone section branch within the face's
    /// generator distances.
    const FACE_SAMPLES: u32 = 32;

    /// The plane section of the cone nappe that holds `face`, as polylines on
    /// the complete nappe: one closed loop (last point repeating the first)
    /// for an ellipse or circle, open branches for a parabola or hyperbola,
    /// cut off well beyond the face so clipping still sees them leave it.
    pub(super) fn cone_section(
        topo: &Topology,
        face: FaceId,
        cone: &ConicalSurface,
        normal: Vec3,
        d: f64,
    ) -> Result<Vec<Vec<Point3>>, OperationsError> {
        // Generator distances of the face's boundary; a face on both nappes,
        // or touching the apex, has no single section branch.
        let mut reach: f64 = 0.0;
        let mut nearest = f64::INFINITY;
        let mut nappe: Option<bool> = None;
        for point in boundary_samples(topo, face)? {
            let (_, v) = cone.project_point(point);
            let height = cone.axis().dot(point - cone.apex());
            if height.abs() <= Tolerance::new().linear {
                return Err(unsupported(
                    "conical section of a face reaching its apex".into(),
                ));
            }
            if nappe.is_some_and(|above| above != (height > 0.0)) {
                return Err(unsupported("conical face spans both nappes".into()));
            }
            nappe = Some(height > 0.0);
            reach = reach.max(v.abs());
            nearest = nearest.min(v.abs());
        }
        let Some(above) = nappe else {
            return Ok(Vec::new());
        };
        // The samples locate the face but cannot bound it: a trim can bulge
        // far out between them, or dip to the apex and across onto the other
        // nappe. The branch reaches a closed-form bound, and every edge's
        // whole height range must stay clear of the apex on the sampled side.
        let mut bound = reach;
        for edge in boundary_edges(topo, face)? {
            bound = bound.max(edge.distance_bound(cone.apex())?);
            let (low, high) = edge.height_range(cone.apex(), cone.axis())?;
            let clear = Tolerance::new().linear;
            if (above && low <= clear) || (!above && high >= -clear) {
                return Err(unsupported(
                    "conical face whose trim reaches the apex or the other nappe".into(),
                ));
            }
        }
        let limit = 4.0 * bound;
        let apex_offset = d - dot_normal_point(normal, cone.apex());
        if apex_offset.abs() <= Tolerance::new().linear {
            return Err(unsupported(
                "conical section by a plane through the apex".into(),
            ));
        }
        // On longitude u the generator is g(u) = cos a·radial(u) + sin a·axis,
        // and the plane meets it at v = apex_offset / n·g(u), where
        // n·g(u) = R cos(u − φ) + C. The point is on the face's nappe and
        // within the limit exactly when s·n·g(u) ≥ m, for the sign s that
        // puts v on that nappe and m = |apex_offset| / limit: one closed-form
        // interval of u, so a branch narrower than any sampling is found.
        let (sin_a, cos_a) = cone.half_angle().sin_cos();
        let (nx, ny, nz) = (
            normal.dot(cone.x_axis()),
            normal.dot(cone.y_axis()),
            normal.dot(cone.axis()),
        );
        let amplitude = cos_a * nx.hypot(ny);
        let phase = ny.atan2(nx);
        let constant = sin_a * nz;
        let side = if (apex_offset > 0.0) == above {
            1.0
        } else {
            -1.0
        };
        let floor = apex_offset.abs() / limit;
        let point = |u: f64| {
            let (sin_u, cos_u) = u.sin_cos();
            let generator =
                (cone.x_axis() * cos_u + cone.y_axis() * sin_u) * cos_a + cone.axis() * sin_a;
            cone.apex() + generator * (apex_offset / normal.dot(generator))
        };
        #[allow(clippy::cast_precision_loss)]
        if amplitude <= f64::EPSILON * constant.abs().max(1.0) {
            if side * constant < floor {
                return Ok(Vec::new());
            }
            let mut ring: Vec<Point3> = (0..CONE_SAMPLES)
                .map(|i| point(TAU * i as f64 / CONE_SAMPLES as f64))
                .collect();
            ring.push(ring[0]);
            return Ok(vec![ring]);
        }
        // s·(R cos w + C) ≥ |apex_offset| / l, with w measured from the
        // side's crest, holds for |v| ≤ l: cos w ≥ cos_at(l).
        let cos_at = |l: f64| (apex_offset.abs() / l - side * constant) / amplitude;
        let threshold = cos_at(limit);
        if threshold >= 1.0 {
            return Ok(Vec::new());
        }
        let closed = threshold <= -1.0;
        let half_width = if closed { PI } else { threshold.acos() };
        let crest = if side > 0.0 { phase } else { phase + PI };
        #[allow(
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss,
            clippy::cast_precision_loss
        )]
        let steps = ((CONE_SAMPLES as f64 * half_width / PI).ceil() as usize).max(8);
        #[allow(clippy::cast_precision_loss)]
        let mut offsets: Vec<f64> = (0..=steps)
            .map(|k| half_width * (2.0 * k as f64 / steps as f64 - 1.0))
            .collect();
        // The face holds generator distances `nearest..=reach`, which on a
        // near-tangent plane is a stretch of the branch narrower than the
        // spacing above: sample it densely so the clipped section keeps its
        // shape. `cos_at` grows as `l` shrinks, so the band is
        // inner ≤ |w| ≤ outer, inside the branch.
        let near = cos_at(reach);
        if near < 1.0 {
            let outer = near.max(-1.0).acos();
            let far = cos_at(nearest);
            let inner = if far >= 1.0 {
                0.0
            } else {
                far.max(-1.0).acos()
            };
            for k in 0..=FACE_SAMPLES {
                let w = inner + (outer - inner) * f64::from(k) / f64::from(FACE_SAMPLES);
                offsets.extend([w, -w]);
            }
        }
        offsets.compact_sort_by(f64::total_cmp);
        offsets.dedup_by(|a, b| (*a - *b).abs() <= f64::EPSILON);
        let mut branch: Vec<Point3> = offsets.iter().map(|&w| point(crest + w)).collect();
        if closed {
            // −π and π are one longitude: close the loop exactly.
            branch.pop();
            branch.push(branch[0]);
        }
        Ok(vec![branch])
    }

    /// The circle or ellipse the plane `n·p = d` cuts the cone in, when it
    /// crosses every generator of one nappe. On longitude u the plane meets
    /// the generator where `n·g(u) = R cos(u − φ) + C` (see
    /// [`cone_section`]); the section is closed while `|C| > R`, and a
    /// parabola or hyperbola otherwise. A plane within `1e-6` (relative) of
    /// the parabola is left to the sampled branch: its ellipse's far end is
    /// that ill-conditioned.
    pub(super) fn cone_conic(cone: &ConicalSurface, normal: Vec3, d: f64) -> Option<super::Conic> {
        let apex_offset = d - dot_normal_point(normal, cone.apex());
        let (sin_a, cos_a) = cone.half_angle().sin_cos();
        let (nx, ny, nz) = (
            normal.dot(cone.x_axis()),
            normal.dot(cone.y_axis()),
            normal.dot(cone.axis()),
        );
        let amplitude = cos_a * nx.hypot(ny);
        let constant = sin_a * nz;
        if apex_offset.abs() <= Tolerance::new().linear || constant == 0.0 {
            return None;
        }
        if amplitude <= f64::EPSILON * constant.abs().max(1.0) {
            // Square to the axis: the circle at generator distance v.
            let v = apex_offset / constant;
            return remus_math::curves::Circle3D::new(
                cone.apex() + cone.axis() * (v * sin_a),
                normal,
                (v * cos_a).abs(),
            )
            .ok()
            .map(super::Conic::Circle);
        }
        if constant.abs() - amplitude < 1e-6 * constant.abs() {
            return None;
        }
        let point = |u: f64| {
            let (sin_u, cos_u) = u.sin_cos();
            let generator =
                (cone.x_axis() * cos_u + cone.y_axis() * sin_u) * cos_a + cone.axis() * sin_a;
            cone.apex() + generator * (apex_offset / normal.dot(generator))
        };
        // The plane through the axis and the normal mirrors the section, so
        // its major axis runs between the two generators in that plane.
        let phase = ny.atan2(nx);
        let (near, far) = (point(phase), point(phase + PI));
        let center = far + (near - far) * 0.5;
        // The minor axis is square to that mirror plane, so to the cone's
        // axis: along it the cone's form (w·A)² − |w|² sin²a falls from its
        // value at the centre by sin²a per unit squared.
        let w = center - cone.apex();
        let form = w
            .dot(cone.axis())
            .mul_add(w.dot(cone.axis()), -(w.length_squared() * sin_a * sin_a));
        if form.is_nan() || form <= 0.0 {
            return None;
        }
        super::Conic::new(
            center,
            normal,
            (near - far).length() * 0.5,
            form.sqrt() / sin_a.abs(),
            near - far,
        )
    }

    /// Points along every boundary edge of `face`.
    fn boundary_samples(topo: &Topology, face: FaceId) -> Result<Vec<Point3>, OperationsError> {
        let mut points = Vec::new();
        for edge in boundary_edges(topo, face)? {
            points.extend(edge.chain(8));
        }
        Ok(points)
    }

    /// One boundary edge of a face, with its endpoints and parameter range.
    struct BoundaryEdge {
        edge: Edge,
        start: Point3,
        end: Point3,
        range: (f64, f64),
    }

    impl BoundaryEdge {
        fn at(&self, s: f64) -> Point3 {
            let (t0, t1) = self.range;
            self.edge
                .curve()
                .evaluate_with_endpoints(t0 + (t1 - t0) * s, self.start, self.end)
        }

        /// An upper bound on the distance from `from` to any point of the
        /// edge: the farther end of a line; a conic's distance from its
        /// centre (or vertex) plus its largest offset over the trimmed
        /// range; a NURBS curve's farthest control point, its convex hull
        /// holding the curve when its weights are positive.
        fn distance_bound(&self, from: Point3) -> Result<f64, OperationsError> {
            let to = |p: Point3| (p - from).length();
            let (t0, t1) = self.range;
            let far = t0.abs().max(t1.abs());
            Ok(match self.edge.curve() {
                EdgeCurve::Line => to(self.start).max(to(self.end)),
                EdgeCurve::Circle(c) => to(c.center()) + c.radius(),
                EdgeCurve::Ellipse(e) => to(e.center()) + e.semi_major().max(e.semi_minor()),
                // Radial offset `r`, height along the small axis at most `R`.
                EdgeCurve::PerpendicularCylinderSection(s) => {
                    let d = s.data();
                    to(d.center) + d.small_radius.hypot(d.large_radius)
                }
                EdgeCurve::Parabola(p) => {
                    to(p.vertex()) + (far * far / (4.0 * p.focal_length().abs())).hypot(far)
                }
                EdgeCurve::Hyperbola(h) => {
                    to(h.center())
                        + (h.semi_major() * far.cosh()).hypot(h.semi_minor() * far.sinh())
                }
                EdgeCurve::NurbsCurve(n) => {
                    if !n.weights().iter().all(|&w| w > 0.0) {
                        return Err(unsupported(
                            "section of a NURBS trim without positive weights".into(),
                        ));
                    }
                    n.control_points()
                        .iter()
                        .map(|&p| to(p))
                        .fold(0.0, f64::max)
                }
            })
        }

        /// The control points (with weights) of a NURBS edge whose basis
        /// functions are nonzero over its range: the curve's convex hull
        /// there, and, the functions being independent, exact for planarity.
        fn range_hull(&self, nc: &remus_math::nurbs::curve::NurbsCurve) -> Vec<(Point3, f64)> {
            let (t0, t1) = (
                self.range.0.min(self.range.1),
                self.range.0.max(self.range.1),
            );
            let (knots, p) = (nc.knots(), nc.degree());
            nc.control_points()
                .iter()
                .zip(nc.weights())
                .enumerate()
                .filter(|&(i, _)| knots[i] < t1 && knots[i + p + 1] > t0)
                .map(|(_, (&q, &w))| (q, w))
                .collect()
        }

        /// Bounds on `axis·(p − apex)` over the whole edge: exact for a line
        /// (its ends) and over a conic's range or full turn, the control
        /// hull of the range for a NURBS curve.
        fn height_range(&self, apex: Point3, axis: Vec3) -> Result<(f64, f64), OperationsError> {
            let h = |p: Point3| axis.dot(p - apex);
            let (t0, t1) = (
                self.range.0.min(self.range.1),
                self.range.0.max(self.range.1),
            );
            let over = |values: &[f64]| {
                values
                    .iter()
                    .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &v| {
                        (lo.min(v), hi.max(v))
                    })
            };
            Ok(match self.edge.curve() {
                EdgeCurve::Line => over(&[h(self.start), h(self.end)]),
                EdgeCurve::Circle(c) => {
                    let amp = c.radius() * axis.dot(c.u_axis()).hypot(axis.dot(c.v_axis()));
                    (h(c.center()) - amp, h(c.center()) + amp)
                }
                EdgeCurve::Ellipse(e) => {
                    let amp = (e.semi_major() * axis.dot(e.u_axis()))
                        .hypot(e.semi_minor() * axis.dot(e.v_axis()));
                    (h(e.center()) - amp, h(e.center()) + amp)
                }
                // Whole loop: the radial circle's amplitude plus the
                // largest height along the small axis.
                EdgeCurve::PerpendicularCylinderSection(s) => {
                    let d = s.data();
                    let normal = d.small_axis.cross(d.large_axis);
                    let amp = d.small_radius.mul_add(
                        axis.dot(d.large_axis).hypot(axis.dot(normal)),
                        d.large_radius * axis.dot(d.small_axis).abs(),
                    );
                    (h(d.center) - amp, h(d.center) + amp)
                }
                EdgeCurve::Parabola(pb) => {
                    // h(t) = h₀ + q t² + l t, stationary at −l / 2q.
                    let (q, l) = (
                        axis.dot(pb.axis_dir()) / (4.0 * pb.focal_length()),
                        axis.dot(pb.u_axis()),
                    );
                    let at = |t: f64| (q * t).mul_add(t, l.mul_add(t, h(pb.vertex())));
                    let mut values = vec![at(t0), at(t1)];
                    // q = 0 puts the stationary point at ±∞ (or NaN), outside.
                    let t = -l / (2.0 * q);
                    if t > t0 && t < t1 {
                        values.push(at(t));
                    }
                    over(&values)
                }
                EdgeCurve::Hyperbola(hb) => {
                    // h(t) = h₀ + A cosh t + B sinh t, stationary where
                    // tanh t = −B / A.
                    let (a, b) = (
                        hb.semi_major() * axis.dot(hb.u_axis()),
                        hb.semi_minor() * axis.dot(hb.v_axis()),
                    );
                    let at = |t: f64| a.mul_add(t.cosh(), b.mul_add(t.sinh(), h(hb.center())));
                    let mut values = vec![at(t0), at(t1)];
                    if b.abs() < a.abs() {
                        let t = (-b / a).atanh();
                        if t > t0 && t < t1 {
                            values.push(at(t));
                        }
                    }
                    over(&values)
                }
                EdgeCurve::NurbsCurve(nc) => {
                    let hull = self.range_hull(nc);
                    if !hull.iter().all(|&(_, w)| w > 0.0) {
                        return Err(unsupported(
                            "section of a NURBS trim without positive weights".into(),
                        ));
                    }
                    let heights: Vec<f64> = hull.iter().map(|&(q, _)| h(q)).collect();
                    over(&heights)
                }
            })
        }

        /// The edge at `steps` equal parameter intervals.
        fn chain(&self, steps: u32) -> Vec<Point3> {
            (0..=steps)
                .map(|k| self.at(f64::from(k) / f64::from(steps)))
                .collect()
        }
    }

    /// The edge's authoritative parameter range, reconstructed from its
    /// endpoints only when it stores no trim.
    fn edge_range(edge: &Edge, start: Point3, end: Point3) -> Result<(f64, f64), OperationsError> {
        match edge.strict_domain() {
            Ok(range) => Ok(range),
            Err(EdgeDomainError::Missing { .. }) => {
                Ok(edge.curve().reconstruct_domain_from_endpoints(start, end))
            }
            Err(error) => Err(unsupported(format!(
                "section of a face whose edge has invalid parameter authority: {error}"
            ))),
        }
    }

    /// Samples per partial curved trim edge in [`trim_polygon`].
    const PARTIAL_EDGE_SAMPLES: u32 = 32;

    /// `wire_polygon`'s samples per closed curve edge (`CLOSED_CURVE_SAMPLES`
    /// in `boolean::types`); a test pins [`trim_polygon`] to it.
    const WIRE_POLYGON_SAMPLES: usize = 32;

    /// The polygon `section` crosses for a trim wire, shared by the planar
    /// and curved arms so that neighbouring faces cut their sections at the
    /// same points. It is [`crate::boolean::wire_polygon`] for lines and
    /// closed curves, but a partial curved edge is sampled along its curve
    /// instead of reduced to its endpoint chord: an arc whose ends lie on one
    /// side of the plane can still cross it twice. With a cutting `plane`,
    /// each curved edge also gains its crossings with it as vertices (see
    /// [`plane_roots`]), so a near-tangent plane crossing twice between two
    /// samples is still seen, at the curve rather than at a chord. Each run
    /// of vertices within `tol.linear` of the plane is then reduced to the
    /// crossings it stands for (see [`collapse_near_plane_runs`]).
    pub(super) fn trim_polygon(
        topo: &Topology,
        wire: WireId,
        plane: Option<(Vec3, f64)>,
        tol: Tolerance,
    ) -> Result<Vec<Point3>, OperationsError> {
        Ok(laid_trim_polygon(topo, wire, plane, tol)?
            .into_iter()
            .map(|(p, _)| p)
            .collect())
    }

    /// [`trim_polygon`] with what laid each vertex down.
    pub(super) fn laid_trim_polygon(
        topo: &Topology,
        wire: WireId,
        plane: Option<(Vec3, f64)>,
        tol: Tolerance,
    ) -> Result<Vec<(Point3, Laid)>, OperationsError> {
        let mut points: Vec<(Point3, Laid)> = Vec::new();
        for oriented in topo.wire(wire)?.edges() {
            let edge = topo.edge(oriented.edge())?;
            let closed = edge.start() == edge.end();
            let curve = edge.curve();
            // A NURBS edge's crossings are isolated over its own range only:
            // the rest of a longer curve must not refuse its section.
            let range = match curve {
                EdgeCurve::NurbsCurve(_) => {
                    let (start, end) = (
                        topo.vertex(edge.start())?.point(),
                        topo.vertex(edge.end())?.point(),
                    );
                    Some(edge_range(edge, start, end)?)
                }
                EdgeCurve::Line
                | EdgeCurve::Circle(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_)
                | EdgeCurve::PerpendicularCylinderSection(_) => None,
            };
            let (roots, periodic) = match plane {
                Some((normal, d)) => plane_roots(curve, normal, d, range)?,
                None => (Vec::new(), false),
            };
            // A closed NURBS edge is its whole curve only when its range is
            // the curve's domain; a stored subrange (one loop of a longer
            // curve) is sampled along that range like a partial edge.
            let whole = closed
                && match curve {
                    EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_) => true,
                    EdgeCurve::NurbsCurve(nc) => {
                        let vertex = topo.vertex(edge.start())?.point();
                        let (t0, t1) = edge_range(edge, vertex, vertex)?;
                        let (u0, u1) = nc.domain();
                        let eps = 1e-12 * (u1 - u0).abs();
                        (t0 - u0).abs() <= eps && (t1 - u1).abs() <= eps
                    }
                    EdgeCurve::Line
                    | EdgeCurve::Hyperbola(_)
                    | EdgeCurve::Parabola(_)
                    | EdgeCurve::PerpendicularCylinderSection(_) => false,
                };
            // Lines and whole closed curves as `wire_polygon` lays them down,
            // plus the roots in parameter order.
            if whole {
                let sampled = crate::boolean::sample_edge_curve(curve, WIRE_POLYGON_SAMPLES);
                // The samples' parameters, as `sample_edge_curve` spaces them.
                let (lo, span, divisor) = match curve {
                    EdgeCurve::NurbsCurve(nc) => {
                        let (u0, u1) = nc.domain();
                        let gap = (nc.evaluate(u0) - nc.evaluate(u1)).length();
                        let divisor = if gap < 1e-6 {
                            WIRE_POLYGON_SAMPLES
                        } else {
                            WIRE_POLYGON_SAMPLES - 1
                        };
                        (u0, u1 - u0, divisor)
                    }
                    EdgeCurve::Line
                    | EdgeCurve::Circle(_)
                    | EdgeCurve::Ellipse(_)
                    | EdgeCurve::Hyperbola(_)
                    | EdgeCurve::Parabola(_)
                    | EdgeCurve::PerpendicularCylinderSection(_) => {
                        (0.0, TAU, WIRE_POLYGON_SAMPLES)
                    }
                };
                #[allow(clippy::cast_precision_loss)]
                let mut run: Vec<(f64, (Point3, Laid))> = sampled
                    .into_iter()
                    .enumerate()
                    .map(|(i, p)| (lo + span * i as f64 / divisor as f64, (p, Laid::Sample)))
                    .chain(roots.iter().map(|&(t, p)| (t, (p, Laid::Root))))
                    .collect();
                // A periodic curve's samples start from the edge's own vertex,
                // where the wire's next edge begins, not from the curve's
                // parameter origin: else the polygon cuts across the rim from
                // its last sample to that vertex.
                if divisor == WIRE_POLYGON_SAMPLES {
                    let vertex = topo.vertex(edge.start())?.point();
                    let anchor = match curve {
                        EdgeCurve::Circle(c) => {
                            let r = vertex - c.center();
                            r.dot(c.v_axis()).atan2(r.dot(c.u_axis()))
                        }
                        EdgeCurve::Ellipse(e) => {
                            let r = vertex - e.center();
                            (r.dot(e.v_axis()) / e.semi_minor())
                                .atan2(r.dot(e.u_axis()) / e.semi_major())
                        }
                        EdgeCurve::PerpendicularCylinderSection(s) => s.angle_of(vertex),
                        EdgeCurve::Line
                        | EdgeCurve::NurbsCurve(_)
                        | EdgeCurve::Hyperbola(_)
                        | EdgeCurve::Parabola(_) => lo,
                    };
                    for entry in &mut run {
                        entry.0 = (entry.0 - anchor).rem_euclid(span);
                    }
                }
                run.compact_sort_by(|l, r| l.0.total_cmp(&r.0));
                if !oriented.is_forward() {
                    // Backwards round a periodic curve still starts from the
                    // edge's vertex (parameter 0 from the anchor): reversing
                    // the whole run would end on it instead, and the wire's
                    // previous edge would run to the rim's last sample, one
                    // chord off the vertex it really ends at.
                    let lead = if divisor == WIRE_POLYGON_SAMPLES {
                        run.iter().take_while(|entry| entry.0 == 0.0).count()
                    } else {
                        0
                    };
                    run[lead..].reverse();
                }
                points.extend(run.into_iter().map(|(_, p)| p));
                continue;
            }
            if matches!(curve, EdgeCurve::Line)
                || (closed && !matches!(curve, EdgeCurve::NurbsCurve(_)))
            {
                points.push((
                    topo.vertex(oriented.oriented_start(edge))?.point(),
                    Laid::Corner,
                ));
                continue;
            }
            let start = topo.vertex(edge.start())?.point();
            let end = topo.vertex(edge.end())?.point();
            let (t0, t1) = edge_range(edge, start, end)?;
            let n = PARTIAL_EDGE_SAMPLES;
            // Positions s along the edge from its start vertex (s = 0): the
            // traversal's first vertex itself, the curve's interior, and the
            // roots that fall strictly inside the trimmed range.
            let first = if oriented.is_forward() { 0.0 } else { 1.0 };
            let mut run: Vec<(f64, (Point3, Laid))> = vec![(
                first,
                (
                    topo.vertex(oriented.oriented_start(edge))?.point(),
                    Laid::Corner,
                ),
            )];
            run.extend((1..n).map(|k| {
                let s = f64::from(k) / f64::from(n);
                (
                    s,
                    (
                        edge.curve()
                            .evaluate_with_endpoints(t0 + (t1 - t0) * s, start, end),
                        Laid::Sample,
                    ),
                )
            }));
            for &(t, p) in &roots {
                // A periodic root's turn that lands in the range, as a
                // fraction of it.
                let t = if periodic {
                    t + ((t0.min(t1) - t) / TAU).ceil() * TAU
                } else {
                    t
                };
                let s = (t - t0) / (t1 - t0);
                if s > 0.0 && s < 1.0 && (p - start).length() > 0.0 && (p - end).length() > 0.0 {
                    run.push((s, (p, Laid::Root)));
                }
            }
            run.compact_sort_by(|l, r| l.0.total_cmp(&r.0));
            if !oriented.is_forward() {
                run.reverse();
            }
            points.extend(run.into_iter().map(|(_, p)| p));
        }
        Ok(match plane {
            Some((normal, d)) => {
                collapse_near_plane_runs(points, |p| dot_normal_point(normal, p) - d, tol.linear)
            }
            None => points,
        })
    }

    /// What laid a [`trim_polygon`] vertex down.
    #[derive(Debug, Clone, Copy, PartialEq, Eq)]
    pub(super) enum Laid {
        /// A trim vertex.
        Corner,
        /// A fixed sample of a curved edge.
        Sample,
        /// A crossing of the cutting plane (see [`plane_roots`]).
        Root,
    }

    /// The polygon with each cyclic run of vertices within `tol` of the
    /// plane (by `signed` distance) reduced to the crossings it stands for.
    /// Every vertex of a run counts as a crossing downstream, yet on a
    /// shallow crossing the run's vertices can lie well over `tol` apart, so
    /// one crossing would be counted twice:
    /// - a run holding a corner or a root drops its fixed samples, which
    ///   only see that crossing again;
    /// - a run between opposite sides is one crossing, so if it holds a
    ///   corner it drops its roots too. The corner is kept because every
    ///   face meeting at that vertex lays it down, while only the faces on
    ///   this edge lay down its root.
    ///
    /// A run between points on one side holds two crossings or none, and
    /// keeps its corners and roots; a run of samples alone (a tangency) is
    /// kept as laid.
    fn collapse_near_plane_runs(
        laid: Vec<(Point3, Laid)>,
        signed: impl Fn(Point3) -> f64,
        tol: f64,
    ) -> Vec<(Point3, Laid)> {
        let signed: Vec<f64> = laid.iter().map(|&(p, _)| signed(p)).collect();
        let near = |i: usize| signed[i].abs() < tol;
        // Walk from a point off the plane, so no run wraps past the end.
        let Some(start) = (0..laid.len()).find(|&i| !near(i)) else {
            return laid;
        };
        let n = laid.len();
        let mut keep = vec![true; n];
        let mut run = Vec::new();
        let mut before = start;
        for k in 1..=n {
            let i = (start + k) % n;
            if near(i) {
                run.push(i);
                continue;
            }
            let holds = |kind: Laid| run.iter().any(|&j| laid[j].1 == kind);
            let one_crossing = (signed[before] > 0.0) != (signed[i] > 0.0);
            let corner = holds(Laid::Corner);
            for &j in &run {
                keep[j] = match laid[j].1 {
                    Laid::Sample => !(corner || holds(Laid::Root)),
                    Laid::Root => !(corner && one_crossing),
                    Laid::Corner => true,
                };
            }
            run.clear();
            before = i;
        }
        laid.into_iter()
            .zip(keep)
            .filter_map(|(laid, keep)| keep.then_some(laid))
            .collect()
    }

    /// Where a trim curve crosses the plane `n·p = d`, as its own parameters
    /// with the points, and whether those parameters are periodic (in
    /// [0, 2π)). Conics are solved in closed form: `n·p(t) − d` is
    /// `C + A cos t + B sin t` on a circle or ellipse, a quadratic in `t` on
    /// a parabola and in `eᵗ` on a hyperbola. A NURBS curve's roots are
    /// isolated by subdivision, certified by its control points (see
    /// [`nurbs_roots`]). Tangencies give none: they do not cross.
    pub(super) fn plane_roots(
        curve: &EdgeCurve,
        normal: Vec3,
        d: f64,
        range: Option<(f64, f64)>,
    ) -> Result<(Vec<(f64, Point3)>, bool), OperationsError> {
        let signed = |p: Point3| dot_normal_point(normal, p) - d;
        let with_points = |ts: Vec<f64>, at: &dyn Fn(f64) -> Point3| -> Vec<(f64, Point3)> {
            ts.into_iter().map(|t| (t, at(t))).collect()
        };
        Ok(match curve {
            EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_) => {
                let (center, u, v) = match curve {
                    EdgeCurve::Circle(c) => {
                        (c.center(), c.u_axis() * c.radius(), c.v_axis() * c.radius())
                    }
                    EdgeCurve::Ellipse(e) => (
                        e.center(),
                        e.u_axis() * e.semi_major(),
                        e.v_axis() * e.semi_minor(),
                    ),
                    EdgeCurve::Line
                    | EdgeCurve::NurbsCurve(_)
                    | EdgeCurve::Hyperbola(_)
                    | EdgeCurve::Parabola(_)
                    | EdgeCurve::PerpendicularCylinderSection(_) => return Ok((Vec::new(), true)),
                };
                let (a, b, c) = (normal.dot(u), normal.dot(v), signed(center));
                let amplitude = a.hypot(b);
                let ratio = -c / amplitude;
                if amplitude <= f64::EPSILON * u.length().max(v.length()) || ratio.abs() >= 1.0 {
                    return Ok((Vec::new(), true));
                }
                let (phase, half) = (b.atan2(a), ratio.acos());
                let at = |t: f64| {
                    let (sin_t, cos_t) = t.sin_cos();
                    center + u * cos_t + v * sin_t
                };
                let ts = vec![
                    (phase - half).rem_euclid(TAU),
                    (phase + half).rem_euclid(TAU),
                ];
                (with_points(ts, &at), true)
            }
            EdgeCurve::Parabola(parabola) => {
                // p(t) = vertex + axis·t²/(4f) + u·t.
                let a2 = normal.dot(parabola.axis_dir()) / (4.0 * parabola.focal_length());
                let a1 = normal.dot(parabola.u_axis());
                let a0 = signed(parabola.vertex());
                let at = |t: f64| parabola.evaluate(t);
                (with_points(quadratic_roots(a2, a1, a0), &at), false)
            }
            EdgeCurve::Hyperbola(hyperbola) => {
                // p(t) = center + u·a·cosh t + v·b·sinh t; with e = eᵗ,
                // A cosh t + B sinh t + C = 0 is (A+B)e² + 2Ce + (A−B) = 0.
                let big_a = normal.dot(hyperbola.u_axis()) * hyperbola.semi_major();
                let big_b = normal.dot(hyperbola.v_axis()) * hyperbola.semi_minor();
                let c = signed(hyperbola.center());
                let ts = quadratic_roots(big_a + big_b, 2.0 * c, big_a - big_b)
                    .into_iter()
                    .filter(|&e| e > 0.0)
                    .map(f64::ln)
                    .collect();
                let at = |t: f64| hyperbola.evaluate(t);
                (with_points(ts, &at), false)
            }
            EdgeCurve::NurbsCurve(nc) => {
                let at = |t: f64| nc.evaluate(t);
                let range = range.unwrap_or_else(|| nc.domain());
                (with_points(nurbs_roots(nc, normal, d, range)?, &at), false)
            }
            // A quartic trim: its plane crossings are not solved here.
            EdgeCurve::PerpendicularCylinderSection(_) => {
                return Err(unsupported(
                    "section of a face trimmed by a perpendicular cylinder section".into(),
                ));
            }
            EdgeCurve::Line => (Vec::new(), false),
        })
    }

    /// The simple real roots of `a t² + b t + c` (one when it is linear);
    /// a double root, a tangency, gives none.
    fn quadratic_roots(a: f64, b: f64, c: f64) -> Vec<f64> {
        let scale = a.abs().max(b.abs()).max(c.abs());
        if scale == 0.0 {
            return Vec::new();
        }
        if a.abs() <= f64::EPSILON * scale {
            return if b.abs() > f64::EPSILON * scale {
                vec![-c / b]
            } else {
                Vec::new()
            };
        }
        let discriminant = b.mul_add(b, -4.0 * a * c);
        if discriminant <= f64::EPSILON * b.mul_add(b, (4.0 * a * c).abs()) {
            return Vec::new();
        }
        // The cancellation-free pair.
        let q = -0.5 * (b + b.signum() * discriminant.sqrt());
        if q == 0.0 {
            let root = (-c / a).sqrt();
            return vec![-root, root];
        }
        vec![q / a, c / q]
    }

    /// Simple roots of a NURBS curve against the plane, isolated by halving.
    /// With positive weights the curve lies in its control points' convex
    /// hull and crosses the plane no more often than they do (variation
    /// diminishing), so a span whose control points sit on one side has no
    /// root, and one with a single sign change and opposite-signed ends has
    /// exactly one, found by bisection. A span whose hull lies in the plane
    /// within tolerance (an in-plane stretch, or the neighbourhood of a
    /// tangency) is skipped. One still straddling it after `MAX_HALVINGS`
    /// halvings, the parameter's resolution, holds one root if its ends
    /// differ in sign and is refused otherwise; so is a curve whose weights
    /// do not certify this, or whose spans do not isolate within a budget.
    fn nurbs_roots(
        curve: &remus_math::nurbs::curve::NurbsCurve,
        normal: Vec3,
        d: f64,
        range: (f64, f64),
    ) -> Result<Vec<f64>, OperationsError> {
        const MAX_HALVINGS: usize = 52;
        // A bound on the spans examined: each root and tangency costs at most
        // MAX_HALVINGS pairs of them, so this is far above any real trim.
        const MAX_SPANS: usize = 1 << 14;
        let in_plane = Tolerance::new().linear;
        if curve.weights().iter().any(|&w| !(w.is_finite() && w > 0.0)) {
            return Err(unsupported(
                "section of a NURBS trim without positive weights".into(),
            ));
        }
        let signed = |p: Point3| dot_normal_point(normal, p) - d;
        let split = |c: &remus_math::nurbs::curve::NurbsCurve, t: f64| {
            remus_math::nurbs::knot_ops::curve_split(c, t)
                .map_err(|error| unsupported(format!("section of a NURBS trim: {error}")))
        };
        // Only the range is isolated: cut the curve down to it first.
        let (u0, u1) = curve.domain();
        let (t0, t1) = (range.0.min(range.1).max(u0), range.0.max(range.1).min(u1));
        let mut start = curve.clone();
        if t0 > u0 && t0 < u1 {
            start = split(&start, t0)?.1;
        }
        if t1 > start.domain().0 && t1 < start.domain().1 {
            start = split(&start, t1)?.0;
        }
        let mut roots = Vec::new();
        let mut stack = vec![(start, 0_usize)];
        let mut examined = 0_usize;
        while let Some((span, depth)) = stack.pop() {
            examined += 1;
            if examined > MAX_SPANS {
                return Err(unsupported(
                    "section of a NURBS trim whose crossings do not isolate".into(),
                ));
            }
            let distances: Vec<f64> = span.control_points().iter().map(|&p| signed(p)).collect();
            if distances.iter().all(|&x| x > 0.0) || distances.iter().all(|&x| x < 0.0) {
                continue;
            }
            // A span whose control hull lies in the plane is an in-plane
            // stretch of boundary, not a crossing: it never becomes
            // one-sided, so halving it would not end.
            if distances.iter().all(|&x| x.abs() <= in_plane) {
                continue;
            }
            let (lo, hi) = span.domain();
            let (f_lo, f_hi) = (signed(span.evaluate(lo)), signed(span.evaluate(hi)));
            let changes = distances
                .windows(2)
                .filter(|w| (w[0] > 0.0) != (w[1] > 0.0))
                .count();
            if changes == 1 && f_lo * f_hi < 0.0 {
                let (mut a, mut b, mut f_a) = (lo, hi, f_lo);
                for _ in 0..MAX_HALVINGS * 2 {
                    let m = 0.5 * (a + b);
                    if m <= a || m >= b {
                        break;
                    }
                    let f_m = signed(span.evaluate(m));
                    if (f_m > 0.0) == (f_a > 0.0) {
                        (a, f_a) = (m, f_m);
                    } else {
                        b = m;
                    }
                }
                roots.push(0.5 * (a + b));
                continue;
            }
            let mid = 0.5 * (lo + hi);
            if depth >= MAX_HALVINGS || mid <= lo || mid >= hi {
                // Halved to the last bit and still straddling the plane
                // beyond tolerance (a tangency's hull falls within it above):
                // ends of opposite sign hold an odd number of crossings, one
                // place for them all at this width; equal signs hold an
                // unresolved pair, refused rather than dropped.
                if f_lo * f_hi < 0.0 {
                    roots.push(mid);
                    continue;
                }
                return Err(unsupported(
                    "section of a NURBS trim with crossings closer than its parameter resolves"
                        .into(),
                ));
            }
            // A root on the split itself ends both halves at zero, which
            // neither half can certify: take it here.
            if signed(span.evaluate(mid)) == 0.0 {
                let step = (hi - lo) * 1e-9;
                if signed(span.evaluate(mid - step)) * signed(span.evaluate(mid + step)) < 0.0 {
                    roots.push(mid);
                }
            }
            let (left, right) = split(&span, mid)?;
            stack.push((left, depth + 1));
            stack.push((right, depth + 1));
        }
        Ok(roots)
    }

    /// Bounds on `axis·(p − origin)` over every boundary edge of `face`
    /// (see [`BoundaryEdge::height_range`]), or `None` for a face without
    /// finite boundary.
    pub(super) fn axial_extent(
        topo: &Topology,
        face: FaceId,
        origin: Point3,
        axis: Vec3,
    ) -> Result<Option<(f64, f64)>, OperationsError> {
        let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
        for edge in boundary_edges(topo, face)? {
            let (lo, hi) = edge.height_range(origin, axis)?;
            low = low.min(lo);
            high = high.max(hi);
        }
        Ok((low.is_finite() && high.is_finite() && low <= high).then_some((low, high)))
    }

    fn boundary_edges(topo: &Topology, face: FaceId) -> Result<Vec<BoundaryEdge>, OperationsError> {
        let face = topo.face(face)?;
        let mut edges = Vec::new();
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for oriented in topo.wire(wire)?.edges() {
                let edge = topo.edge(oriented.edge())?.clone();
                let start = topo.vertex(edge.start())?.point();
                let end = topo.vertex(edge.end())?.point();
                let range = edge_range(&edge, start, end)?;
                edges.push(BoundaryEdge {
                    edge,
                    start,
                    end,
                    range,
                });
            }
        }
        Ok(edges)
    }

    /// A boundary edge lying in the cutting plane, as a polyline.
    struct InPlaneEdge {
        chain: Vec<Point3>,
        closed: bool,
    }

    impl InPlaneEdge {
        fn new(chain: Vec<Point3>, tol: f64) -> Self {
            let closed = chain
                .first()
                .zip(chain.last())
                .is_some_and(|(a, b)| chain.len() > 2 && (*a - *b).length() <= tol);
            Self { chain, closed }
        }

        /// Arc-length positions along the polyline of its points within
        /// `band` of `x` (one per segment that near).
        fn positions(&self, band: f64, x: Point3) -> Vec<f64> {
            let mut at = 0.0;
            let mut found = Vec::new();
            for w in self.chain.windows(2) {
                let ab = w[1] - w[0];
                let length = ab.length();
                if segment_distance(x, w[0], w[1]) <= band {
                    let t = if length > 0.0 {
                        ((x - w[0]).dot(ab) / (length * length)).clamp(0.0, 1.0)
                    } else {
                        0.0
                    };
                    found.push(t.mul_add(length, at));
                }
                at += length;
            }
            found
        }

        fn length(&self) -> f64 {
            self.chain.windows(2).map(|w| (w[1] - w[0]).length()).sum()
        }
    }

    /// The boundary edges of `face` that lie in the plane, as polylines
    /// within an absolute sagitta of `100 × tol.linear` of their curves, and
    /// the largest sagitta reached. The bound is absolute so that scaling a
    /// body cannot widen it past the gap to another section loop; an edge
    /// that 2¹⁶ segments cannot resolve to it is refused.
    ///
    /// An edge is in the plane when every sample is within `tol.linear` of
    /// it, the tolerance its polygon's crossings are taken at. A rim further
    /// off is crossed nowhere, so the carrier section beside it is no part of
    /// it: its pieces are classified like any other.
    fn in_plane_edges(
        topo: &Topology,
        face: FaceId,
        normal: Vec3,
        d: f64,
        tol: Tolerance,
    ) -> Result<(Vec<InPlaneEdge>, f64), OperationsError> {
        const MAX_STEPS: u32 = 1 << 16;
        let coplanar_tol = tol.linear * 100.0;
        let mut edges = Vec::new();
        let mut sagitta: f64 = 0.0;
        let near = |p: Point3| (dot_normal_point(normal, p) - d).abs() < tol.linear;
        for edge in boundary_edges(topo, face)? {
            // A NURBS edge lies in the plane exactly when the control points
            // whose basis functions are nonzero over its range do (those
            // functions are independent there); samples alone can miss it
            // leaving the plane between them. Control points that only shape
            // the rest of a longer curve do not count.
            if let EdgeCurve::NurbsCurve(nc) = edge.edge.curve()
                && !edge.range_hull(nc).iter().all(|&(q, w)| w > 0.0 && near(q))
            {
                continue;
            }
            let mut steps = 32;
            let mut chain = edge.chain(steps);
            // Every sample and chord midpoint the refinement evaluates must
            // lie in the plane: a curve that leaves it between the coarse
            // samples is not in it.
            let in_plane = loop {
                let mids: Vec<Point3> = (0..steps)
                    .map(|k| edge.at((f64::from(k) + 0.5) / f64::from(steps)))
                    .collect();
                if !chain.iter().chain(&mids).all(|&p| near(p)) {
                    break false;
                }
                let deviation = mids
                    .iter()
                    .zip(chain.windows(2))
                    .map(|(&mid, w)| (mid - (w[0] + (w[1] - w[0]) * 0.5)).length())
                    .fold(0.0_f64, f64::max);
                if deviation <= coplanar_tol {
                    sagitta = sagitta.max(deviation);
                    break true;
                }
                if steps >= MAX_STEPS {
                    return Err(unsupported(format!(
                        "section along an in-plane boundary edge that {MAX_STEPS} segments \
                         resolve only to {deviation:e}"
                    )));
                }
                steps *= 2;
                chain = edge.chain(steps);
            };
            if in_plane {
                edges.push(InPlaneEdge::new(chain, tol.linear));
            }
        }
        Ok((edges, sagitta))
    }

    /// Where the cutting plane crosses the face's boundary polygons, by the
    /// same arithmetic the planar arm applies to the same polygons.
    fn boundary_crossings(
        topo: &Topology,
        face: FaceId,
        normal: Vec3,
        d: f64,
        tol: Tolerance,
    ) -> Result<Vec<Point3>, OperationsError> {
        let face = topo.face(face)?;
        let mut crossings = Vec::new();
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let polygon = trim_polygon(topo, wire, Some((normal, d)), tol)?;
            let dists: Vec<f64> = polygon
                .iter()
                .map(|v| dot_normal_point(normal, *v) - d)
                .collect();
            let n = polygon.len();
            for i in 0..n {
                let j = (i + 1) % n;
                let (di, dj) = (dists[i], dists[j]);
                if di.abs() < tol.linear {
                    crossings.push(polygon[i]);
                } else if (di > tol.linear && dj < -tol.linear)
                    || (di < -tol.linear && dj > tol.linear)
                {
                    let t = di / (di - dj);
                    let (pi, pj) = (polygon[i], polygon[j]);
                    crossings.push(Point3::new(
                        (pj.x() - pi.x()).mul_add(t, pi.x()),
                        (pj.y() - pi.y()).mul_add(t, pi.y()),
                        (pj.z() - pi.z()).mul_add(t, pi.z()),
                    ));
                }
            }
        }
        Ok(crossings)
    }

    /// [`clip_loops`], appending the kept pieces without their polylines.
    #[cfg(test)]
    pub(super) fn append_clipped(
        topo: &Topology,
        face: FaceId,
        polylines: &[Vec<Point3>],
        normal: Vec3,
        d: f64,
        tol: Tolerance,
        segments: &mut Vec<(Point3, Point3)>,
    ) -> Result<(), OperationsError> {
        let kept = clip_loops(topo, face, polylines, normal, d, tol)?;
        segments.extend(kept.into_iter().map(|(_, p, q)| (p, q)));
        Ok(())
    }

    /// Keep the parts of `polylines` (carrier section curves) that lie on
    /// `face`, ending each at the boundary crossing it leaves the face by.
    /// Each kept piece comes with the index of the polyline it is a part of.
    pub(super) fn clip_loops(
        topo: &Topology,
        face: FaceId,
        polylines: &[Vec<Point3>],
        normal: Vec3,
        d: f64,
        tol: Tolerance,
    ) -> Result<Vec<(usize, Point3, Point3)>, OperationsError> {
        let mut segments = Vec::new();
        if polylines.iter().all(|p| p.len() < 2) {
            return Ok(segments);
        }
        let crossings = boundary_crossings(topo, face, normal, d, tol)?;
        // Every crossing belongs to the chord nearest it. Each chord is cut
        // at its crossings and each piece kept by its own midpoint, so a
        // trimmed span or a hole narrower than one chord is not dropped or
        // bridged by classifying only the chord's ends.
        let (chords, cuts, component) = assign_crossings(polylines, &crossings, tol)?;
        // A piece running along a boundary edge that lies in the plane is the
        // face's own boundary, shared with its neighbour (and deduplicated);
        // it is kept without classifying a point on the trim itself. Both of
        // its ends (carrier samples or crossings) then lie on that edge's
        // curve, so within the edge polyline's sagitta of it. The band is
        // that absolute approximation error, not a fraction of a chord or of
        // the rim: on a slender torus the carrier's other loop runs closer
        // than either.
        let (in_plane, sagitta) = in_plane_edges(topo, face, normal, d, tol)?;
        let band = 2.0 * sagitta + tol.linear * 100.0;
        let along_one_edge = |p: Point3, q: Point3| along_one_edge(&in_plane, band, p, q);
        let surface = topo.face(face)?.surface();
        let on_face = |p: Point3| -> Result<bool, OperationsError> {
            let on_carrier = surface
                .project_point(p)
                .and_then(|(u, v)| surface.evaluate(u, v))
                .unwrap_or(p);
            Ok(remus_check::classify::surface_point_in_face(
                topo, face, on_carrier,
            )?)
        };
        for ((&(a, b), mut cut), &k) in chords.iter().zip(cuts).zip(&component) {
            cut.compact_sort_by(|l, r| l.0.total_cmp(&r.0));
            let points: Vec<Point3> = std::iter::once(a)
                .chain(cut.into_iter().map(|(_, x)| x))
                .chain(std::iter::once(b))
                .collect();
            for piece in points.windows(2) {
                let (p, q) = (piece[0], piece[1]);
                if (q - p).length() > tol.linear
                    && (along_one_edge(p, q) || on_face(p + (q - p) * 0.5)?)
                {
                    segments.push((k, p, q));
                }
            }
        }
        Ok(segments)
    }

    /// The chords of `polylines`, with each crossing filed against the chord
    /// it cuts (its parameter along the chord, and the point), and each
    /// chord's polyline.
    #[allow(clippy::type_complexity)]
    fn assign_crossings(
        polylines: &[Vec<Point3>],
        crossings: &[Point3],
        tol: Tolerance,
    ) -> Result<(Vec<(Point3, Point3)>, Vec<Vec<(f64, Point3)>>, Vec<usize>), OperationsError> {
        let mut chords: Vec<(Point3, Point3)> = Vec::new();
        let mut component: Vec<usize> = Vec::new();
        // Each chord's sagitta, from how far the polyline turns at its ends:
        // a chord of length L turning by θ per chord sits L·θ/8 from its arc,
        // doubled here for margin.
        let mut sagitta: Vec<f64> = Vec::new();
        for (k, polyline) in polylines.iter().enumerate() {
            let directions: Vec<Vec3> = polyline.windows(2).map(|w| w[1] - w[0]).collect();
            let closed = polyline.len() > 2
                && polyline
                    .first()
                    .zip(polyline.last())
                    .is_some_and(|(a, b)| (*a - *b).length() <= tol.linear);
            let n = directions.len();
            let turn = |i: usize, j: usize| {
                let (u, v) = (directions[i], directions[j]);
                v.cross(u).length().atan2(u.dot(v))
            };
            for (j, w) in polyline.windows(2).enumerate() {
                let before = if j > 0 {
                    turn(j - 1, j)
                } else if closed {
                    turn(n - 1, j)
                } else {
                    0.0
                };
                let after = if j + 1 < n {
                    turn(j, j + 1)
                } else if closed {
                    turn(j, 0)
                } else {
                    0.0
                };
                chords.push((w[0], w[1]));
                component.push(k);
                sagitta.push((w[1] - w[0]).length() * before.max(after) / 4.0);
            }
        }
        let mut cuts: Vec<Vec<(f64, Point3)>> = vec![Vec::new(); chords.len()];
        for &x in crossings {
            let distances: Vec<f64> = chords
                .iter()
                .map(|&(a, b)| segment_distance(x, a, b))
                .collect();
            let Some((i, &distance)) = distances
                .iter()
                .enumerate()
                .min_by(|l, r| l.1.total_cmp(r.1))
            else {
                continue;
            };
            let (a, b) = chords[i];
            let ab = b - a;
            let reach = ab.length().max(tol.linear * 1000.0);
            if distance > reach {
                continue;
            }
            // A crossing lies on its own component's curve, within a chord's
            // sagitta of that chord. If it is also within sagitta of another
            // component's chord, nearness cannot tell which curve it is on:
            // refuse rather than cut the wrong one.
            let ambiguous =
                distances
                    .iter()
                    .zip(&component)
                    .zip(&sagitta)
                    .any(|((&other, &k), &sag)| {
                        k != component[i] && other <= 2.0 * sag + tol.linear * 1000.0
                    });
            if ambiguous {
                return Err(unsupported(
                    "section crossing a trim within a chord of two carrier components".into(),
                ));
            }
            let along = (x - a).dot(ab) / ab.length_squared().max(f64::MIN_POSITIVE);
            cuts[i].push((along, x));
        }
        Ok((chords, cuts, component))
    }

    /// Whether a piece runs along one in-plane edge: both its ends lie
    /// within `band` of the same edge, at most twice the piece's length
    /// (plus the band's slack) apart along it, the short way round a closed
    /// edge. Ends on two different edges span the gap between them, and
    /// ends near the two ends of one edge that almost closes span the gap
    /// it leaves; a piece narrower than a chord would otherwise keep
    /// either. Shared vertices are crossings, so a piece never straddles
    /// two edges that meet.
    fn along_one_edge(in_plane: &[InPlaneEdge], band: f64, p: Point3, q: Point3) -> bool {
        // An arc is at most twice its chord while it turns under 3.79 rad;
        // a carrier piece turns far less.
        let reach = 2.0_f64.mul_add((q - p).length(), 2.0 * band);
        in_plane.iter().any(|edge| {
            let (at_p, at_q) = (edge.positions(band, p), edge.positions(band, q));
            let length = edge.length();
            at_p.iter().any(|&s| {
                at_q.iter().any(|&r| {
                    let apart = (r - s).abs();
                    let apart = if edge.closed {
                        apart.min(length - apart)
                    } else {
                        apart
                    };
                    apart <= reach
                })
            })
        })
    }

    fn segment_distance(p: Point3, a: Point3, b: Point3) -> f64 {
        let ab = b - a;
        let length_squared = ab.length_squared();
        let t = if length_squared > 0.0 {
            ((p - a).dot(ab) / length_squared).clamp(0.0, 1.0)
        } else {
            0.0
        };
        (p - (a + ab * t)).length()
    }

    #[cfg(test)]
    mod tests {
        #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

        use std::f64::consts::{PI, TAU};

        use remus_math::curves::{Circle3D, Hyperbola3D, Parabola3D};
        use remus_math::nurbs::curve::NurbsCurve;
        use remus_math::tolerance::Tolerance;
        use remus_math::vec::{Point3, Vec3};
        use remus_topology::Topology;
        use remus_topology::edge::{Edge, EdgeCurve};
        use remus_topology::explorer::solid_faces;
        use remus_topology::face::{Face, FaceSurface};
        use remus_topology::vertex::Vertex;
        use remus_topology::wire::{OrientedEdge, Wire};

        use super::{append_clipped, assign_crossings, cone_section, trim_polygon};
        use crate::primitives::make_cone;
        use crate::revolve::revolve;

        /// A vertical plane at distance `c = 1.999` from the axis of the
        /// frustum `ρ = 2 − z/3` meets its lateral face for
        /// `|u − φ| ≤ acos(c/2) ≈ 0.032`, narrower than the 2π/64 longitude
        /// spacing. Turned to `φ = π/64`, midway between two samples, no
        /// sample saw it and the branch was dropped. It must be found, and
        /// sampled on the face densely enough to keep its shape.
        #[test]
        fn cone_branch_between_longitude_samples_is_found() {
            let mut topo = Topology::new();
            let solid = make_cone(&mut topo, 2.0, 1.0, 3.0).unwrap();
            let face = solid_faces(&topo, solid)
                .unwrap()
                .into_iter()
                .find(|&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Cone(_)))
                .expect("a lateral face");
            let FaceSurface::Cone(cone) = topo.face(face).unwrap().surface().clone() else {
                panic!("a cone face");
            };
            let (c, phi) = (1.999, PI / 64.0);
            let normal = cone.x_axis() * phi.cos() + cone.y_axis() * phi.sin();
            assert!(normal.dot(cone.axis()).abs() < 1e-12);
            assert!(normal.dot(cone.apex() - Point3::new(0.0, 0.0, 0.0)).abs() < 1e-12);

            let branches = cone_section(&topo, face, &cone, normal, c).unwrap();
            let on_face = branches
                .iter()
                .flatten()
                .filter(|&&p| {
                    let (u, v) = cone.project_point(p);
                    (normal.dot(p - Point3::new(0.0, 0.0, 0.0)) - c).abs() < 1e-9
                        && (cone.evaluate(u, v) - p).length() < 1e-9
                        && remus_check::classify::surface_point_in_face(&topo, face, p).unwrap()
                })
                .count();
            assert!(on_face >= 16, "{on_face} branch samples on the face");
        }

        /// `append_clipped` on a slender torus band (`major`, r = 1,
        /// v ∈ [−π/3, π/3]) cut flush with its top rim at ρ = major + 0.5,
        /// given both carrier loops at that height. The other loop, at
        /// ρ = major − 0.5, runs 1 from the rim.
        fn clip_flush_with_slender_rim(
            major: f64,
        ) -> Result<Vec<(Point3, Point3)>, crate::OperationsError> {
            let mut topo = Topology::new();
            let h = (PI / 3.0).sin();
            let corner = |x: f64, z: f64| Point3::new(x, 0.0, z);
            let [a, b, c, d] = [
                corner(major - 2.0, -h),
                corner(major + 0.5, -h),
                corner(major + 0.5, h),
                corner(major - 2.0, h),
            ]
            .map(|p| topo.add_vertex(Vertex::new(p, 1e-7)));
            let tube = Circle3D::new_with_ref(
                Point3::new(major, 0.0, 0.0),
                Vec3::new(0.0, -1.0, 0.0),
                1.0,
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let mut line = |s, e| topo.add_edge(Edge::new(s, e, EdgeCurve::Line));
            let (bottom, top, inner) = (line(a, b), line(c, d), line(d, a));
            let arc = topo.add_edge(Edge::new(b, c, EdgeCurve::Circle(tube)));
            let edges = [bottom, arc, top, inner].map(|e| OrientedEdge::new(e, true));
            let wire = topo.add_wire(Wire::new(edges.to_vec(), true).unwrap());
            let profile = topo.add_face(Face::new(
                wire,
                vec![],
                FaceSurface::Plane {
                    normal: Vec3::new(0.0, -1.0, 0.0),
                    d: 0.0,
                },
            ));
            let solid = revolve(
                &mut topo,
                profile,
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                TAU,
            )
            .unwrap();
            let face = solid_faces(&topo, solid)
                .unwrap()
                .into_iter()
                .find(|&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Torus(_)))
                .expect("a torus band");

            let circle = |rho: f64| -> Vec<Point3> {
                (0..=128)
                    .map(|k| {
                        let u = TAU * f64::from(k) / 128.0;
                        Point3::new(rho * u.cos(), rho * u.sin(), h)
                    })
                    .collect()
            };
            let polylines = [circle(major + 0.5), circle(major - 0.5)];
            let mut segments = Vec::new();
            append_clipped(
                &topo,
                face,
                &polylines,
                Vec3::new(0.0, 0.0, 1.0),
                h,
                Tolerance::new(),
                &mut segments,
            )?;
            Ok(segments)
        }

        /// The torus band's profile face: a line, the tube arc from
        /// (3.5, −h) through (4, 0) to (3.5, h), and two lines back to
        /// (1, −h). The plane z = 0.5 crosses the arc inside, at
        /// x = 3 + √0.75, while both its ends lie above it at |z| = h: its
        /// end chord (x = 3.5) never crosses, so a section ended there; the
        /// chords of a sampled arc would end it a sagitta short.
        #[test]
        fn partial_arc_trims_are_crossed_where_the_arc_is() {
            let mut topo = Topology::new();
            let h = (PI / 3.0).sin();
            let corner = |x: f64, z: f64| Point3::new(x, 0.0, z);
            let [a, b, c, d] = [
                corner(1.0, -h),
                corner(3.5, -h),
                corner(3.5, h),
                corner(1.0, h),
            ]
            .map(|p| topo.add_vertex(Vertex::new(p, 1e-7)));
            let tube = Circle3D::new_with_ref(
                Point3::new(3.0, 0.0, 0.0),
                Vec3::new(0.0, -1.0, 0.0),
                1.0,
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let mut line = |s, e| topo.add_edge(Edge::new(s, e, EdgeCurve::Line));
            let (bottom, top, inner) = (line(a, b), line(c, d), line(d, a));
            let arc = topo.add_edge(Edge::new(b, c, EdgeCurve::Circle(tube)));
            let edges = [bottom, arc, top, inner].map(|e| OrientedEdge::new(e, true));
            let wire = topo.add_wire(Wire::new(edges.to_vec(), true).unwrap());

            let polygon = trim_polygon(
                &topo,
                wire,
                Some((Vec3::new(0.0, 0.0, 1.0), 0.5)),
                Tolerance::new(),
            )
            .unwrap();
            let (p, q) = super::super::intersect_planar_face_with_plane(
                &polygon,
                Vec3::new(0.0, -1.0, 0.0),
                0.0,
                Vec3::new(0.0, 0.0, 1.0),
                0.5,
                Tolerance::new(),
            )
            .expect("the plane crosses the profile");
            let (lo, hi) = (p.x().min(q.x()), p.x().max(q.x()));
            // The arc's crossing is a root of the circle itself, so exact.
            assert!((lo - 1.0).abs() < 1e-9, "inner end {lo}");
            assert!(
                (hi - (3.0 + 0.75_f64.sqrt())).abs() < 1e-9,
                "outer end {hi}, the arc crosses at {}",
                3.0 + 0.75_f64.sqrt()
            );
        }

        /// The planar arm's segment for the wire `curve` from `a` to `b`
        /// closed by a line, cut by `n·p = d`.
        fn cut_curve_and_chord(
            curve: EdgeCurve,
            a: Point3,
            b: Point3,
            normal: Vec3,
            d: f64,
        ) -> (Point3, Point3) {
            let mut topo = Topology::new();
            let (va, vb) = (
                topo.add_vertex(Vertex::new(a, 1e-7)),
                topo.add_vertex(Vertex::new(b, 1e-7)),
            );
            let arc = topo.add_edge(Edge::new(va, vb, curve));
            let back = topo.add_edge(Edge::new(vb, va, EdgeCurve::Line));
            let edges = [arc, back].map(|e| OrientedEdge::new(e, true));
            let wire = topo.add_wire(Wire::new(edges.to_vec(), true).unwrap());
            let polygon = trim_polygon(&topo, wire, Some((normal, d)), Tolerance::new()).unwrap();
            super::super::intersect_planar_face_with_plane(
                &polygon,
                normal,
                0.0,
                normal,
                d,
                Tolerance::new(),
            )
            .expect("the plane crosses the curve")
        }

        fn assert_ends_at(segment: (Point3, Point3), roots: [Point3; 2], what: &str) {
            let (p, q) = segment;
            let hit = |x: Point3| roots.iter().any(|&r| (x - r).length() < 1e-9);
            assert!(
                hit(p) && hit(q),
                "{what}: segment {p:?} → {q:?}, roots {roots:?}"
            );
        }

        /// The plane x = 1 − 5e-8 grazes the unit circle: it passes within
        /// `tol.linear` of the sample at (1, 0, 0) but crosses at
        /// y = ±√(1 − x²) ≈ ±3.2e-4, far from it. The sample is the roots'
        /// crossing seen again, so the segment must run root to root, on a
        /// closed circle trim (whose near-plane run wraps past its first
        /// sample) and on a partial arc alike.
        #[test]
        fn a_sample_grazing_the_plane_beside_its_roots_is_not_a_crossing() {
            let c: f64 = 1.0 - 5e-8;
            let x = Vec3::new(1.0, 0.0, 0.0);
            let y = (1.0 - c * c).sqrt();
            let roots = [Point3::new(c, -y, 0.0), Point3::new(c, y, 0.0)];
            let unit = Circle3D::new_with_ref(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                1.0,
                x,
            )
            .unwrap();

            let mut topo = Topology::new();
            let v = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
            let rim = topo.add_edge(Edge::new(v, v, EdgeCurve::Circle(unit.clone())));
            let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(rim, true)], true).unwrap());
            let polygon = trim_polygon(&topo, wire, Some((x, c)), Tolerance::new()).unwrap();
            let disc = super::super::intersect_planar_face_with_plane(
                &polygon,
                Vec3::new(0.0, 0.0, 1.0),
                0.0,
                x,
                c,
                Tolerance::new(),
            )
            .expect("the plane crosses the disc");
            assert_ends_at(disc, roots, "closed circle");

            assert_ends_at(
                cut_curve_and_chord(
                    EdgeCurve::Circle(unit),
                    Point3::new(0.0, -1.0, 0.0),
                    Point3::new(0.0, 1.0, 0.0),
                    x,
                    c,
                ),
                roots,
                "half circle",
            );
        }

        /// The plane x = 1 − 5e-8 passes within `tol.linear` of the corner
        /// A = (1, 0, 0), where an arc of the unit circle leaves for
        /// B = (0, 1, 0), and crosses the arc at y ≈ 3.2e-4.
        /// - Wire A → arc → B → (2, 2) → A: the run {A, root} lies between
        ///   the line arriving from x = 2 and the arc leaving towards x < 1,
        ///   so it is one crossing, kept as the corner. The segment runs
        ///   from A to the line B–(2, 2), not from A to the root.
        /// - Wire A → arc → B → A: the chord arrives from x < 1 too, so the
        ///   run holds two crossings (the sliver between chord and arc) and
        ///   keeps both.
        #[test]
        fn a_corner_grazing_the_plane_beside_a_root_is_one_crossing() {
            let c: f64 = 1.0 - 5e-8;
            let x = Vec3::new(1.0, 0.0, 0.0);
            let z = Vec3::new(0.0, 0.0, 1.0);
            let (a, b, q) = (
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
                Point3::new(2.0, 2.0, 0.0),
            );
            let unit = Circle3D::new_with_ref(Point3::new(0.0, 0.0, 0.0), z, 1.0, x).unwrap();

            let mut topo = Topology::new();
            let [va, vb, vq] = [a, b, q].map(|p| topo.add_vertex(Vertex::new(p, 1e-7)));
            let arc = topo.add_edge(Edge::new(va, vb, EdgeCurve::Circle(unit.clone())));
            let out = topo.add_edge(Edge::new(vb, vq, EdgeCurve::Line));
            let back = topo.add_edge(Edge::new(vq, va, EdgeCurve::Line));
            let edges = [arc, out, back].map(|e| OrientedEdge::new(e, true));
            let wire = topo.add_wire(Wire::new(edges.to_vec(), true).unwrap());
            let polygon = trim_polygon(&topo, wire, Some((x, c)), Tolerance::new()).unwrap();
            let segment = super::super::intersect_planar_face_with_plane(
                &polygon,
                z,
                0.0,
                x,
                c,
                Tolerance::new(),
            )
            .expect("the plane crosses the face");
            assert_ends_at(
                segment,
                [a, Point3::new(c, 1.0 + c / 2.0, 0.0)],
                "one crossing",
            );

            let root = Point3::new(c, (1.0 - c * c).sqrt(), 0.0);
            assert_ends_at(
                cut_curve_and_chord(EdgeCurve::Circle(unit), a, b, x, c),
                [a, root],
                "sliver",
            );
        }

        /// Parabola, hyperbola and NURBS trims, each dipping across the plane
        /// between two of its 32 samples (at ±1/32 of a span offset by half a
        /// sample) while every sample stays on one side: the segment must
        /// end at the curve's exact roots.
        #[test]
        fn non_circular_trims_are_crossed_between_their_samples() {
            let (t0, t1) = (-31.0 / 32.0, 33.0 / 32.0);
            // z = t²/4; samples at t = ±1/32 sit at 2.44e-4, the plane at
            // 1e-4 crosses at t = ±0.02.
            let parabola =
                Parabola3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
            let z = Vec3::new(0.0, 0.0, 1.0);
            assert_ends_at(
                cut_curve_and_chord(
                    EdgeCurve::Parabola(parabola.clone()),
                    parabola.evaluate(t0),
                    parabola.evaluate(t1),
                    z,
                    1e-4,
                ),
                [parabola.evaluate(-0.02), parabola.evaluate(0.02)],
                "parabola",
            );

            // Along u the hyperbola is cosh t: samples at cosh(1/32), the
            // plane at 1 + 2e-4 crosses at ±acosh(1 + 2e-4).
            let hyperbola = Hyperbola3D::new(Point3::new(0.0, 0.0, 0.0), z, 1.0, 1.0).unwrap();
            let u = hyperbola.u_axis();
            let root = (1.0 + 2e-4_f64).acosh();
            assert_ends_at(
                cut_curve_and_chord(
                    EdgeCurve::Hyperbola(hyperbola.clone()),
                    hyperbola.evaluate(t0),
                    hyperbola.evaluate(t1),
                    u,
                    1.0 + 2e-4,
                ),
                [hyperbola.evaluate(-root), hyperbola.evaluate(root)],
                "hyperbola",
            );

            // A quadratic Bezier with z(s) = 1 − 4s + 5s², least 0.2 at
            // s = 0.4, between the samples at 12/32 and 13/32 (z ≥ 0.2002):
            // z = 0.2001 crosses at s = (4 ± √0.002)/10.
            let bezier = NurbsCurve::new(
                2,
                vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                vec![
                    Point3::new(-1.0, 0.0, 1.0),
                    Point3::new(0.3, 0.0, -1.0),
                    Point3::new(1.0, 0.0, 2.0),
                ],
                vec![1.0; 3],
            )
            .unwrap();
            let s = |sign: f64| sign.mul_add(0.002_f64.sqrt(), 4.0) / 10.0;
            assert_ends_at(
                cut_curve_and_chord(
                    EdgeCurve::NurbsCurve(bezier.clone()),
                    bezier.evaluate(0.0),
                    bezier.evaluate(1.0),
                    z,
                    0.2001,
                ),
                [bezier.evaluate(s(-1.0)), bezier.evaluate(s(1.0))],
                "NURBS",
            );
        }

        /// A NURBS trim lying in the cutting plane: every control distance is
        /// zero, no span ever becomes one-sided, and halving went on towards
        /// 2⁵² spans. It is in-plane boundary, with no crossings to insert,
        /// and a wiggle that only grazes the plane within its budget still
        /// resolves.
        #[test]
        fn in_plane_nurbs_trim_terminates() {
            let bezier = NurbsCurve::new(
                3,
                vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
                vec![
                    Point3::new(0.0, 0.0, 0.0),
                    Point3::new(1.0, 2.0, 0.0),
                    Point3::new(2.0, -2.0, 0.0),
                    Point3::new(3.0, 0.0, 0.0),
                ],
                vec![1.0; 4],
            )
            .unwrap();
            let z = Vec3::new(0.0, 0.0, 1.0);
            let (roots, _) =
                super::plane_roots(&EdgeCurve::NurbsCurve(bezier.clone()), z, 0.0, None).unwrap();
            assert!(roots.is_empty(), "{roots:?}");
            // The same curve stood up in the plane y = 0 crosses it three
            // times, at s = 0, 1/2 and 1 of its parameter.
            let (roots, _) = super::plane_roots(
                &EdgeCurve::NurbsCurve(bezier),
                Vec3::new(0.0, 1.0, 0.0),
                0.0,
                None,
            )
            .unwrap();
            assert!(
                roots.iter().any(|&(t, _)| (t - 0.5).abs() < 1e-12),
                "{roots:?}"
            );
        }

        /// Two in-plane edges along one line with a gap of 0.03 between them:
        /// a piece from the end of one to the start of the other spans the
        /// gap, so it is not boundary (each end alone is near an edge); a
        /// piece along either edge is.
        #[test]
        fn a_piece_spanning_two_in_plane_edges_is_not_boundary() {
            let x = |v: f64| Point3::new(v, 0.0, 0.0);
            let in_plane = [
                super::InPlaneEdge::new(vec![x(0.0), x(1.0)], 1e-7),
                super::InPlaneEdge::new(vec![x(1.03), x(2.0)], 1e-7),
            ];
            let band = 1e-5;
            assert!(!super::along_one_edge(&in_plane, band, x(1.0), x(1.03)));
            assert!(super::along_one_edge(&in_plane, band, x(0.2), x(0.9)));
            assert!(super::along_one_edge(&in_plane, band, x(1.1), x(2.0)));
            assert!(!super::along_one_edge(
                &in_plane,
                band,
                x(0.5),
                Point3::new(0.6, 0.1, 0.0)
            ));
        }

        /// An in-plane arc of the unit circle leaving a 0.01 rad gap at angle
        /// 0: a piece across the gap has its ends at the arc's two ends, each
        /// on the edge but a whole turn apart along it, so it is not
        /// boundary. A piece along the arc is, and so is a piece across the
        /// seam of a closed rim.
        #[test]
        fn a_piece_across_the_gap_of_one_almost_closed_edge_is_not_boundary() {
            let at = |a: f64| Point3::new(a.cos(), a.sin(), 0.0);
            let arc = |from: f64, to: f64| -> Vec<Point3> {
                (0..=4096)
                    .map(|k| at((to - from).mul_add(f64::from(k) / 4096.0, from)))
                    .collect()
            };
            let band = 1e-5;
            let open = [super::InPlaneEdge::new(arc(0.005, TAU - 0.005), 1e-7)];
            assert!(!super::along_one_edge(
                &open,
                band,
                at(TAU - 0.005),
                at(0.005)
            ));
            assert!(super::along_one_edge(&open, band, at(1.0), at(1.05)));
            let rim = [super::InPlaneEdge::new(arc(0.0, TAU), 1e-7)];
            assert!(super::along_one_edge(&rim, band, at(-0.02), at(0.02)));
        }

        /// Without partial curved edges the trim polygon holds
        /// `wire_polygon`'s points, but each closed rim starts from its own
        /// vertex. `make_cylinder`'s rims start their circles at (0, 1.5)
        /// while their vertex is at (1.5, 0), so `wire_polygon` cuts across
        /// from the last sample to the seam vertex. On the lateral face, the
        /// plane x = 0.9 then crossed that chord, inside the cylinder, as
        /// well as the rims: every crossing must now lie on a rim.
        #[test]
        fn trim_polygon_starts_closed_rims_at_their_vertex() {
            let mut topo = Topology::new();
            let solid = crate::primitives::make_cylinder(&mut topo, 1.5, 2.0).unwrap();
            let sorted = |mut points: Vec<Point3>| {
                points.sort_by(|a, b| {
                    a.x()
                        .total_cmp(&b.x())
                        .then(a.y().total_cmp(&b.y()))
                        .then(a.z().total_cmp(&b.z()))
                });
                points
            };
            let side = 2.0 * 1.5 * (PI / 32.0).sin() * (1.0 + 1e-9);
            let mut lateral = None;
            for id in solid_faces(&topo, solid).unwrap() {
                let face = topo.face(id).unwrap();
                if matches!(face.surface(), FaceSurface::Cylinder(_)) {
                    lateral = Some(id);
                }
                for wire in
                    std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
                {
                    let polygon = trim_polygon(&topo, wire, None, Tolerance::new()).unwrap();
                    assert_eq!(
                        sorted(polygon.clone()),
                        sorted(crate::boolean::wire_polygon(&topo, wire).unwrap())
                    );
                    // No chord across a rim: consecutive points at one height
                    // are at most a 32-gon side apart. And the seam between
                    // the rims runs along the axis, from one rim's vertex to
                    // the other's: a rim traversed backwards starts at its
                    // vertex too, not one sample round from it.
                    for (k, &p) in polygon.iter().enumerate() {
                        let q = polygon[(k + 1) % polygon.len()];
                        if (p.z() - q.z()).abs() < 1e-12 {
                            assert!((q - p).length() <= side, "chord {p:?} → {q:?}");
                        } else {
                            assert!(
                                (q.x() - p.x()).hypot(q.y() - p.y()) < 1e-12,
                                "slanted seam {p:?} → {q:?}"
                            );
                        }
                    }
                }
            }
            let crossings = super::boundary_crossings(
                &topo,
                lateral.expect("a lateral face"),
                Vec3::new(1.0, 0.0, 0.0),
                0.9,
                Tolerance::new(),
            )
            .unwrap();
            assert_eq!(crossings.len(), 4, "{crossings:?}");
            for x in crossings {
                assert!(
                    (x.x().hypot(x.y()) - 1.5).abs() < 1e-9,
                    "crossing off the rims: {x:?}"
                );
            }
        }

        /// Two concentric carrier loops 1 apart, sampled at 128 per turn,
        /// and a crossing on the inner one midway between its samples. At
        /// R = 3 the chords' sagitta (≈ 1e-3) tells the loops apart and the
        /// crossing cuts the inner loop; at R = 1e4 it is ≈ 3, the crossing
        /// is nearer the outer loop's chord than its own, and is refused.
        #[test]
        fn crossing_between_close_components_is_refused_not_misfiled() {
            let loops = |major: f64| -> Vec<Vec<Point3>> {
                [major + 0.5, major - 0.5]
                    .map(|rho| {
                        (0..=128)
                            .map(|k| {
                                let u = TAU * f64::from(k) / 128.0;
                                Point3::new(rho * u.cos(), rho * u.sin(), 0.0)
                            })
                            .collect()
                    })
                    .to_vec()
            };
            let crossing = |major: f64| {
                let (u, rho) = (PI / 128.0, major - 0.5);
                Point3::new(rho * u.cos(), rho * u.sin(), 0.0)
            };
            let tol = Tolerance::new();
            let (_, cuts, _) = assign_crossings(&loops(3.0), &[crossing(3.0)], tol).unwrap();
            // Chord 128 + 0 is the inner loop's first chord.
            assert_eq!(cuts[128].len(), 1, "the inner loop is cut");
            assert!(matches!(
                assign_crossings(&loops(1e4), &[crossing(1e4)], tol),
                Err(crate::OperationsError::Unsupported { .. })
            ));
        }

        /// At R = 100 the far loop is well inside a quarter of a 32-segment
        /// rim chord (≈ 4.9), so a chord-scaled band kept it as the rim.
        /// Only the rim may survive.
        #[test]
        fn far_carrier_loop_beside_an_in_plane_rim_is_dropped() {
            let major = 100.0;
            let segments = clip_flush_with_slender_rim(major).unwrap();
            assert!(!segments.is_empty(), "the rim is part of the section");
            for (p, q) in segments {
                for x in [p, q] {
                    let rho = x.x().hypot(x.y());
                    assert!(
                        (rho - (major + 0.5)).abs() < 1e-6,
                        "section point at ρ = {rho}"
                    );
                }
            }
        }

        /// A degree-1 NURBS trim zigzagging out of `z = 0`: its control
        /// points alternate between z = 0 and z = 1e-3 at parameters k/64,
        /// so the 32 coarse samples all lie in the plane and the chord
        /// midpoints do not. It is no in-plane edge; only the line closing
        /// it is.
        #[test]
        fn a_trim_leaving_the_plane_between_its_samples_is_not_in_it() {
            let zigzag = NurbsCurve::new(
                1,
                [0.0, 0.0]
                    .into_iter()
                    .chain((1..64).map(|k| f64::from(k) / 64.0))
                    .chain([1.0, 1.0])
                    .collect(),
                (0..=64)
                    .map(|k| {
                        let z = if k % 2 == 0 { 0.0 } else { 1e-3 };
                        Point3::new(2.0 * f64::from(k) / 64.0, 0.0, z)
                    })
                    .collect(),
                vec![1.0; 65],
            )
            .unwrap();
            let mut topo = Topology::new();
            let [a, b] = [Point3::new(0.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0)]
                .map(|p| topo.add_vertex(Vertex::new(p, 1e-7)));
            let mut out = Edge::new(a, b, EdgeCurve::NurbsCurve(zigzag));
            out.set_trim(Some((0.0, 1.0)));
            let out = topo.add_edge(out);
            let back = topo.add_edge(Edge::new(b, a, EdgeCurve::Line));
            let edges = [out, back].map(|e| OrientedEdge::new(e, true));
            let wire = topo.add_wire(Wire::new(edges.to_vec(), true).unwrap());
            let face = topo.add_face(Face::new(
                wire,
                vec![],
                FaceSurface::Plane {
                    normal: Vec3::new(0.0, 1.0, 0.0),
                    d: 0.0,
                },
            ));
            let (in_plane, _) =
                super::in_plane_edges(&topo, face, Vec3::new(0.0, 0.0, 1.0), 0.0, Tolerance::new())
                    .unwrap();
            assert_eq!(in_plane.len(), 1, "only the closing line is in the plane");
            assert!(in_plane[0].chain.iter().all(|p| p.z().abs() < 1e-7));
        }

        /// A cone face (half-angle π/4) bounded by one closed degree-1 NURBS
        /// trim at generator distance 1.5, except for a spike to distance 100
        /// at parameter 1/64. The 8 samples per edge that locate the face all
        /// sit at 1.5, so a reach taken from them stopped every branch at
        /// 4 × 1.5 = 6. The plane at generator distance 50 crosses only the
        /// spike; its ring must reach it.
        #[test]
        fn cone_branch_reaches_a_trim_lobe_between_samples() {
            let apex = Point3::new(0.0, 0.0, 0.0);
            let axis = Vec3::new(0.0, 0.0, 1.0);
            let cone = remus_math::surfaces::ConicalSurface::new(apex, axis, PI / 4.0).unwrap();
            let points: Vec<Point3> = (0..=64)
                .map(|k| {
                    let v = if k == 1 { 100.0 } else { 1.5 };
                    cone.evaluate(TAU * f64::from(k % 64) / 64.0, v)
                })
                .collect();
            let trim = NurbsCurve::new(
                1,
                [0.0, 0.0]
                    .into_iter()
                    .chain((1..64).map(|k| f64::from(k) / 64.0))
                    .chain([1.0, 1.0])
                    .collect(),
                points.clone(),
                vec![1.0; 65],
            )
            .unwrap();
            let mut topo = Topology::new();
            let v = topo.add_vertex(Vertex::new(points[0], 1e-7));
            let mut edge = Edge::new(v, v, EdgeCurve::NurbsCurve(trim));
            edge.set_trim(Some((0.0, 1.0)));
            let edge = topo.add_edge(edge);
            let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
            let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Cone(cone.clone())));
            let height = cone.evaluate(0.0, 50.0).z();
            let branches = super::cone_section(&topo, face, &cone, axis, height).unwrap();
            let farthest = branches
                .iter()
                .flatten()
                .map(|p| (*p - apex).length())
                .fold(0.0_f64, f64::max);
            assert!(
                (farthest - 50.0).abs() < 1e-9,
                "the section ring at generator distance 50 reaches {farthest}"
            );
        }

        /// A degree-1 NURBS trim whose control points alternate between
        /// z = 0 and z = 1e-3 at parameters k/128: every sample and chord
        /// midpoint the refinement evaluates (multiples of 1/64) lands on
        /// z = 0, so the chain shows no deviation, yet the curve leaves the
        /// plane between them. Its control points certify it out of plane.
        #[test]
        fn a_trim_off_the_plane_between_every_evaluated_point_is_not_in_it() {
            let zigzag = NurbsCurve::new(
                1,
                [0.0, 0.0]
                    .into_iter()
                    .chain((1..128).map(|k| f64::from(k) / 128.0))
                    .chain([1.0, 1.0])
                    .collect(),
                (0..=128)
                    .map(|k| {
                        let z = if k % 2 == 0 { 0.0 } else { 1e-3 };
                        Point3::new(2.0 * f64::from(k) / 128.0, 0.0, z)
                    })
                    .collect(),
                vec![1.0; 129],
            )
            .unwrap();
            let mut topo = Topology::new();
            let [a, b] = [Point3::new(0.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0)]
                .map(|p| topo.add_vertex(Vertex::new(p, 1e-7)));
            let mut out = Edge::new(a, b, EdgeCurve::NurbsCurve(zigzag));
            out.set_trim(Some((0.0, 1.0)));
            let out = topo.add_edge(out);
            let back = topo.add_edge(Edge::new(b, a, EdgeCurve::Line));
            let edges = [out, back].map(|e| OrientedEdge::new(e, true));
            let wire = topo.add_wire(Wire::new(edges.to_vec(), true).unwrap());
            let face = topo.add_face(Face::new(
                wire,
                vec![],
                FaceSurface::Plane {
                    normal: Vec3::new(0.0, 1.0, 0.0),
                    d: 0.0,
                },
            ));
            let (in_plane, _) =
                super::in_plane_edges(&topo, face, Vec3::new(0.0, 0.0, 1.0), 0.0, Tolerance::new())
                    .unwrap();
            assert_eq!(in_plane.len(), 1, "only the closing line is in the plane");
        }

        /// An edge holding the first half of a longer degree-1 NURBS curve:
        /// the half from (0, 0, 0) to (2, 0, 0) lies in z = 0, and the other
        /// half climbs to z = 1. The control points that shape only the
        /// unused half must not keep the edge out of the plane.
        #[test]
        fn an_in_plane_subrange_of_a_longer_nurbs_is_in_the_plane() {
            let curve = NurbsCurve::new(
                1,
                vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0],
                vec![
                    Point3::new(0.0, 0.0, 0.0),
                    Point3::new(1.0, 0.0, 0.0),
                    Point3::new(2.0, 0.0, 0.0),
                    Point3::new(2.0, 1.0, 0.5),
                    Point3::new(2.0, 2.0, 1.0),
                ],
                vec![1.0; 5],
            )
            .unwrap();
            let mut topo = Topology::new();
            let [a, b] = [Point3::new(0.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0)]
                .map(|p| topo.add_vertex(Vertex::new(p, 1e-7)));
            let mut out = Edge::new(a, b, EdgeCurve::NurbsCurve(curve));
            out.set_trim(Some((0.0, 0.5)));
            let out = topo.add_edge(out);
            let back = topo.add_edge(Edge::new(b, a, EdgeCurve::Line));
            let edges = [out, back].map(|e| OrientedEdge::new(e, true));
            let wire = topo.add_wire(Wire::new(edges.to_vec(), true).unwrap());
            let face = topo.add_face(Face::new(
                wire,
                vec![],
                FaceSurface::Plane {
                    normal: Vec3::new(0.0, 1.0, 0.0),
                    d: 0.0,
                },
            ));
            let (in_plane, _) =
                super::in_plane_edges(&topo, face, Vec3::new(0.0, 0.0, 1.0), 0.0, Tolerance::new())
                    .unwrap();
            assert_eq!(
                in_plane.len(),
                2,
                "both the NURBS half and the line are in the plane"
            );
        }

        /// A closed NURBS edge holding one loop of a two-loop curve: the
        /// degree-1 curve runs the unit square from the origin for
        /// t ∈ [0, 4/7], then a triangle out to x = 3 and back for
        /// t ∈ [4/7, 1], and the edge's stored range is [0, 4/7]. Its trim
        /// polygon must hold only the square, and the plane x = 2.5, which
        /// crosses only the other loop, must not cross it.
        #[test]
        fn a_closed_nurbs_edge_keeps_to_its_stored_range() {
            let p = |x: f64, y: f64| Point3::new(x, y, 0.0);
            let loops = NurbsCurve::new(
                1,
                [0.0, 0.0]
                    .into_iter()
                    .chain((1..7).map(|k| f64::from(k) / 7.0))
                    .chain([1.0, 1.0])
                    .collect(),
                vec![
                    p(0.0, 0.0),
                    p(1.0, 0.0),
                    p(1.0, 1.0),
                    p(0.0, 1.0),
                    p(0.0, 0.0),
                    p(3.0, -1.0),
                    p(0.0, -2.0),
                    p(0.0, 0.0),
                ],
                vec![1.0; 8],
            )
            .unwrap();
            let mut topo = Topology::new();
            let v = topo.add_vertex(Vertex::new(p(0.0, 0.0), 1e-7));
            let mut edge = Edge::new(v, v, EdgeCurve::NurbsCurve(loops));
            edge.set_trim(Some((0.0, 4.0 / 7.0)));
            let edge = topo.add_edge(edge);
            let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
            let x = Vec3::new(1.0, 0.0, 0.0);
            let polygon = trim_polygon(&topo, wire, Some((x, 2.5)), Tolerance::new()).unwrap();
            assert!(polygon.len() > 4, "{polygon:?}");
            for q in &polygon {
                assert!(
                    (-1e-9..=1.0 + 1e-9).contains(&q.x()) && (-1e-9..=1.0 + 1e-9).contains(&q.y()),
                    "point off the square: {q:?}"
                );
            }
        }

        /// A cone face (half-angle π/4) bounded by one closed degree-1 NURBS
        /// trim at generator distance 1.5, except for one control point at
        /// parameter 1/64 on the opposite nappe (generator distance −0.5).
        /// The 8 samples per edge all sit at 1.5 above the apex, so the face
        /// looked like one nappe; its trim crosses the apex, and the section
        /// must refuse rather than return one nappe's branch.
        #[test]
        fn a_cone_trim_crossing_the_apex_between_samples_is_refused() {
            let apex = Point3::new(0.0, 0.0, 0.0);
            let axis = Vec3::new(0.0, 0.0, 1.0);
            let cone = remus_math::surfaces::ConicalSurface::new(apex, axis, PI / 4.0).unwrap();
            let points: Vec<Point3> = (0..=64)
                .map(|k| {
                    let v = if k == 1 { -0.5 } else { 1.5 };
                    cone.evaluate(TAU * f64::from(k % 64) / 64.0, v)
                })
                .collect();
            let trim = NurbsCurve::new(
                1,
                [0.0, 0.0]
                    .into_iter()
                    .chain((1..64).map(|k| f64::from(k) / 64.0))
                    .chain([1.0, 1.0])
                    .collect(),
                points.clone(),
                vec![1.0; 65],
            )
            .unwrap();
            let mut topo = Topology::new();
            let v = topo.add_vertex(Vertex::new(points[0], 1e-7));
            let mut edge = Edge::new(v, v, EdgeCurve::NurbsCurve(trim));
            edge.set_trim(Some((0.0, 1.0)));
            let edge = topo.add_edge(edge);
            let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
            let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Cone(cone.clone())));
            let height = cone.evaluate(0.0, 1.0).z();
            assert!(matches!(
                super::cone_section(&topo, face, &cone, axis, height),
                Err(crate::OperationsError::Unsupported { .. })
            ));
        }

        /// An edge holding the first two segments of a 20 000-segment
        /// degree-1 NURBS curve: those stay at z = 1, while the unused rest
        /// zigzags across z = 0 at every segment. Isolating crossings over the
        /// whole curve exhausted the span budget and refused the section; the
        /// edge's own range has none.
        #[test]
        fn crossings_outside_a_nurbs_edge_range_do_not_refuse_it() {
            let n = 20_001_u32;
            let step = 1.0 / f64::from(n - 1);
            let curve = NurbsCurve::new(
                1,
                [0.0, 0.0]
                    .into_iter()
                    .chain((1..n - 1).map(|k| f64::from(k) * step))
                    .chain([1.0, 1.0])
                    .collect(),
                (0..n)
                    .map(|k| {
                        let z = if k < 3 || k % 2 == 0 { 1.0 } else { -1.0 };
                        Point3::new(f64::from(k) * 1e-3, 0.0, z)
                    })
                    .collect(),
                vec![1.0; n as usize],
            )
            .unwrap();
            let mut topo = Topology::new();
            let [a, b] = [Point3::new(0.0, 0.0, 1.0), Point3::new(2e-3, 0.0, 1.0)]
                .map(|p| topo.add_vertex(Vertex::new(p, 1e-7)));
            let mut out = Edge::new(a, b, EdgeCurve::NurbsCurve(curve));
            out.set_trim(Some((0.0, 2.0 * step)));
            let out = topo.add_edge(out);
            let back = topo.add_edge(Edge::new(b, a, EdgeCurve::Line));
            let edges = [out, back].map(|e| OrientedEdge::new(e, true));
            let wire = topo.add_wire(Wire::new(edges.to_vec(), true).unwrap());
            let polygon = trim_polygon(
                &topo,
                wire,
                Some((Vec3::new(0.0, 0.0, 1.0), 0.0)),
                Tolerance::new(),
            )
            .expect("the edge's own range crosses nothing");
            assert!(polygon.iter().all(|p| (p.z() - 1.0).abs() < 1e-12));
        }

        /// At R = 1e6 a band of `1e-6` of the rim's length (≈ 4.7) swallowed
        /// the far loop too. No band set by the rim's size may decide which
        /// loop survives: 2¹⁶ segments cannot hold this rim to the absolute
        /// bound, so the clip is refused rather than guessed.
        #[test]
        fn rim_too_long_to_resolve_is_refused() {
            assert!(matches!(
                clip_flush_with_slender_rim(1e6),
                Err(crate::OperationsError::Unsupported { .. })
            ));
        }
    }
}
