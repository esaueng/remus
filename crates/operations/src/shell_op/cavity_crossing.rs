//! The cavity skin of a closed hollow must not pass through itself (B369).
//!
//! Each inner face is the offset of one source face, placed from the miter
//! positions of its own vertices; nothing in that construction knows about
//! the other inner faces. Two pockets that face each other across a web
//! thinner than twice the thickness (a pocket from the top whose floor sits
//! 0.5 above the roof of a pocket from the bottom, shelled at 0.4) give two
//! widened pocket skins that pass through each other: the top pocket's floor
//! cuts the bottom pocket's wall, and the bottom pocket's roof the top
//! pocket's wall. Every face is well formed, every edge pairs up and the
//! cavity component is closed, so strict validation (per face and per
//! component) accepts the body, which then counts the overlap of the two
//! widened pockets twice.
//!
//! Only pairs of inner faces that share no vertex are compared (neighbours
//! meet along their common edges by construction, and a fold between
//! neighbours is the strict validator's to report). Exact certificates clear
//! most pairs first: face boxes apart, parallel planes, one face's box wholly
//! on one side of the other's plane or wholly inside or outside its cylinder
//! or sphere, cylinders on parallel axes with disjoint or nested sections.
//!
//! The pairs left are decided from the carriers and the faces' exact
//! boundaries, with no meshing: a plane with a plane (their common line), a
//! plane square to a cylindrical band's axis (a circle), a plane along the
//! axis (two rulings), and two bands on parallel axes (their sections'
//! crossing). A band is a cylinder face bounded by two rims, whole (closed by
//! a seam) or partial (between two axial side lines, as a fillet corner is).
//! The intersection curve is cut wherever it enters or leaves the
//! neighbourhood of a boundary edge (lines and coplanar arcs on a plane, the
//! rims and side lines of a band), and each piece is classified once, so the
//! answer does not depend on any sampling, mesh or seam.
//!
//! A plane oblique to a band (an ellipse) and two bands on skew axes (a
//! quartic space curve) are traced by one band's angle and searched exactly
//! ([`curve`], #2284), as are a sphere face with a plane, a band or another
//! sphere face (a circle, or the quartic where a band meets a sphere). A
//! sphere face is a [`Cap`]: the sphere cut by the planes of its boundary
//! arcs, each plane's side read from the face's winding and confirmed by its
//! tessellation. A sphere centred on a band's axis (to a quarter of the
//! margin, measured however the band is parameterised along it) meets it in
//! circles. The parameter range is cut at every root of every clearance
//! condition (a condition that cannot vary, such as a constant sine along a
//! circle, has none), each piece is tested once, and any point clear of both
//! faces' boundaries by twice the reach its meeting angle needs is found,
//! wherever on the curve it lies. A circle of constant angle (plane or
//! sphere against a sphere, a sphere about a band's axis) is searched at
//! the exact reach within which each face passes `m` beyond the other on
//! both sides, with no linearisation. Each condition has its own share of
//! the budget: one that hugs zero leaves the trims' conditions to cut, and
//! the pieces they cut are still tested. A pair the search passes, or which runs out of its
//! bounded budget, is also visited at [`WITNESSES`] evenly spread points
//! (the old sampler for an oblique or skew pair, its own curve for a sphere
//! pair), so a crossing those witnesses prove is refused as before. Only a
//! proven crossing is refused: a pair neither cleared nor proven to cross
//! passes, so the check never refuses a hollow whose skin does not cross.
//!
//! What is not checked, so a crossing only through it still passes:
//!
//! - cone, torus and NURBS faces (the last reach the check only under an
//!   approximating policy; exact shells refuse them earlier);
//! - a cylinder face bounded otherwise than by two rims and optional side
//!   lines, a planar face with an ellipse or NURBS edge, and a sphere face
//!   with a non-circular edge, whose winding and mesh disagree, or which
//!   fails to mesh;
//! - a crossing whose deepest point is clear of the boundaries by less than
//!   twice the reach its meeting angle needs and lies between witnesses
//!   (the search's levels halve the sine, so the guarantee holds within
//!   that factor of two);
//! - on a curve of varying angle with a curved carrier (an oblique or skew
//!   band, a band against an off-axis sphere), a crossing so near tangency
//!   that no point of it meets at a sine of `sqrt(6 m / r)` (see
//!   [`proven`]): one deeper than `m` but within about `3 m`. Circles of
//!   constant angle are exact down to `m`.
//!
//! In the bodies probed for #2284, cone and torus pockets, elliptic-rim
//! cylinders and spherical dimples are refused before this check (by the
//! shell's miter construction or its assembler), so these limits are
//! reached only by bodies the earlier stages accept.
//!
//! A crossing must be deeper than the contact margin `m`, a fixed fraction
//! ([`CONTACT`]) of the skin's extent: each face must reach more than `m`
//! past the other's carrier, measured along that carrier's normal. Skins that
//! only touch (a pocket floor and roof coplanar at exactly half the web, two
//! widened pocket walls tangent) or overlap by no more than `m` pass. The
//! extent, the certificates and the decisions are all unchanged by a rigid
//! placement of the body, so the verdict is too, up to the placement's own
//! rounding of the skin's vertices.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_check::classify::BodyShells;
use remus_math::aabb::Aabb3;
use remus_math::compact_sort::CompactSort;
use remus_math::det_hash::{DetHashMap, DetHashSet};
use remus_math::surfaces::CylindricalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::wire::WireId;

mod curve;

/// Penetration up to this fraction of the cavity skin's extent is a
/// contact, not a crossing, at every scale.
const CONTACT: f64 = 1e-8;

/// Rims of one band are told apart, and checked on its axis, to this
/// fraction of the skin's extent.
const CLUSTER: f64 = 1e-5;

/// Points visited on an oblique or skew intersection curve when its exact
/// search ([`curve`]) runs out of budget, looking for a proven crossing.
const WITNESSES: usize = 256;

/// Directions closer than this are parallel for the carrier certificates.
const PARALLEL: f64 = 1e-12;

const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);

type P2 = [f64; 2];

/// A boundary edge of a planar face, in the face's own 2D frame.
enum Edge2 {
    Seg {
        a: P2,
        b: P2,
    },
    /// The arc from angle `start` counter-clockwise through `sweep`, from `a`
    /// to `b` (the edge's vertices).
    Arc {
        c: P2,
        r: f64,
        start: f64,
        sweep: f64,
        a: P2,
        b: P2,
    },
}

/// A planar face: its plane `n · p = d`, a 2D frame on it, its boundary.
struct Planar {
    n: Vec3,
    d: f64,
    origin: Point3,
    e1: Vec3,
    e2: Vec3,
    edges: Vec<Edge2>,
    /// How far the face's vertices and arc centres stray from its plane.
    err: f64,
}

/// A cylindrical band: the surface between two rims at axial heights
/// `v0 < v1` measured from `origin` along `axis`, over the angles from
/// `theta0` counter-clockwise through `span` about the axis in the frame
/// `x`, `y` (a whole turn for a band closed by a seam, less for one bounded
/// by two axial side lines).
#[derive(Clone)]
struct Band {
    origin: Point3,
    axis: Vec3,
    x: Vec3,
    y: Vec3,
    r: f64,
    v0: f64,
    v1: f64,
    theta0: f64,
    span: f64,
    /// How far the rims stray from one height each, from the axis, and from
    /// the band's radius, and the side lines from the cylinder.
    err: f64,
}

impl Band {
    fn theta(&self, p: Point3) -> f64 {
        let w = p - self.origin;
        w.dot(self.y).atan2(w.dot(self.x))
    }

    fn point(&self, theta: f64, v: f64) -> Point3 {
        self.origin
            + self.axis * v
            + self.x * (self.r * theta.cos())
            + self.y * (self.r * theta.sin())
    }

    /// The angles at which the band is visited when looking for a proven
    /// crossing: [`WITNESSES`] of them, evenly spread over its span.
    fn witness_angles(&self) -> impl Iterator<Item = f64> + '_ {
        (0..WITNESSES).map(move |k| {
            #[allow(clippy::cast_precision_loss)] // k < WITNESSES
            let at = (k as f64 + 0.5) / WITNESSES as f64;
            self.theta0 + self.span * at
        })
    }

    /// Whether the point at angle `theta` and height `v` lies inside the
    /// band farther than `reach` from its rims and side lines.
    fn clear_at(&self, theta: f64, v: f64, reach: f64) -> bool {
        v - self.v0 > reach && self.v1 - v > reach && self.side_clearance(theta) > reach
    }

    fn whole(&self) -> bool {
        self.span >= TAU
    }

    /// The distance from a point of the cylinder at angle `theta` to the
    /// nearer side line, the chord to it (infinite on a whole band), or a
    /// negative value outside the band's angles.
    fn side_clearance(&self, theta: f64) -> f64 {
        if self.whole() {
            return f64::INFINITY;
        }
        let rel = (theta - self.theta0).rem_euclid(TAU);
        if rel > self.span {
            return -1.0;
        }
        2.0 * self.r * (0.5 * rel.min(self.span - rel)).sin()
    }
}

/// A sphere face bounded by circle arcs, each the sphere's section by a
/// plane, that lies on the inner side of every one of those planes (a ball
/// end's cap, or a lune of it between two meridians): the face is the part
/// of the sphere on that side of all of them.
#[derive(Clone)]
struct Cap {
    c: Point3,
    r: f64,
    /// Each boundary arc's plane `n · x = k`, `n` pointing into the face.
    rims: Vec<(Vec3, f64)>,
    /// How far the arcs stray from the sphere.
    err: f64,
}

impl Cap {
    /// Whether `x` (on the sphere) lies inside the face farther than
    /// `reach` from every rim's plane, so from every rim.
    fn clear(&self, x: Point3, reach: f64) -> bool {
        self.rims
            .iter()
            .all(|&(n, k)| n.dot(x - ORIGIN) - k > reach)
    }
}

enum Shape {
    Planar(Planar),
    Band(Band),
    Cap(Cap),
    /// A face the exact decision does not model; a pair with one passes
    /// unless a certificate clears it first.
    Other,
}

/// `Apart` covers both a pair proven clear and one whose crossing could not
/// be proven: only a proven crossing is refused.
enum Verdict {
    Apart,
    Cross(Point3),
}

/// Refuse a cavity skin two of whose faces cross each other.
///
/// `cavity` is the generated inner skin.
pub(super) fn refuse_crossing_cavity_faces(
    topo: &Topology,
    cavity: &[FaceId],
) -> Result<(), crate::OperationsError> {
    if cavity.len() < 2 {
        return Ok(());
    }
    // The skin arrives in hash order; walk it by index so the first crossing
    // found, and the point the refusal names, are the same on every run.
    let mut cavity = cavity.to_vec();
    cavity.compact_sort_unstable_by_key(|f| f.index());
    let cavity = cavity.as_slice();

    let mut boxes: Vec<Aabb3> = Vec::with_capacity(cavity.len());
    let mut vertices: Vec<DetHashSet<usize>> = Vec::with_capacity(cavity.len());
    // Every skin vertex once, in the order first met.
    let mut seen: DetHashSet<usize> = DetHashSet::default();
    let mut points: Vec<Point3> = Vec::new();
    for &fid in cavity {
        boxes.push(match boundary_box(topo, fid)? {
            Some(b) => b,
            None => crate::measure::face_bounding_box(topo, fid)?,
        });
        let mut set = DetHashSet::default();
        for wid in wires(topo, fid)? {
            for oe in topo.wire(wid)?.edges() {
                let edge = topo.edge(oe.edge())?;
                for v in [edge.start(), edge.end()] {
                    set.insert(v.index());
                    if seen.insert(v.index()) {
                        points.push(topo.vertex(v)?.point());
                    }
                }
            }
        }
        vertices.push(set);
    }

    let diag = extent(&points);
    let m = (CONTACT * diag).max(f64::MIN_POSITIVE);

    let body = BodyShells::of_faces(cavity);
    let mut shapes: DetHashMap<usize, Shape> = DetHashMap::default();
    for i in 0..cavity.len() {
        for j in (i + 1)..cavity.len() {
            let (a, b) = (cavity[i], cavity[j]);
            if !boxes_touch(&boxes[i], &boxes[j], m)
                || !vertices[i].is_disjoint(&vertices[j])
                || carriers_apart(topo, a, b, m)?
                || box_clear_of_carrier(topo, a, &boxes[j], m)?
                || box_clear_of_carrier(topo, b, &boxes[i], m)?
            {
                continue;
            }
            for k in [i, j] {
                if let std::collections::hash_map::Entry::Vacant(slot) = shapes.entry(k) {
                    slot.insert(shape(topo, &body, cavity[k], CLUSTER * diag)?);
                }
            }
            let (Some(sa), Some(sb)) = (shapes.get(&i), shapes.get(&j)) else {
                continue;
            };
            match decide(sa, sb, &boxes[i], &boxes[j], m, diag) {
                Verdict::Apart => {}
                Verdict::Cross(p) => {
                    return Err(super::unsupported(format!(
                        "the shelled body's cavity skin crosses itself: two inner faces that \
                         share no edge pass through each other near ({:.6}, {:.6}, {:.6}), so \
                         the cavity would count the region between them twice; two walls of \
                         the source closer than twice the thickness meet inside the cavity",
                        p.x(),
                        p.y(),
                        p.z()
                    )));
                }
            }
        }
    }
    Ok(())
}

/// The box of a planar or cylindrical face's boundary, each arc by its
/// exact extremes, when that box holds the face: every point of a planar face, and of
/// a cylindrical face bounded by axial lines and rims, lies on a segment
/// between two of its boundary points. `None` for any other face.
fn boundary_box(topo: &Topology, face: FaceId) -> Result<Option<Aabb3>, crate::OperationsError> {
    let surface = topo.face(face)?.surface();
    let axis = match surface {
        FaceSurface::Plane { .. } => None,
        FaceSurface::Cylinder(c) => Some(c.axis()),
        FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_)
        | FaceSurface::Nurbs(_) => return Ok(None),
    };
    let mut points: Vec<Point3> = Vec::new();
    for wid in wires(topo, face)? {
        for oe in topo.wire(wid)?.edges() {
            let edge = topo.edge(oe.edge())?;
            match edge.curve() {
                EdgeCurve::Line => {
                    points.push(topo.vertex(edge.start())?.point());
                    points.push(topo.vertex(edge.end())?.point());
                }
                EdgeCurve::Circle(circle) => {
                    if axis.is_some_and(|a| circle.normal().cross(a).length() > 1e-9) {
                        return Ok(None);
                    }
                    // The arc's ends and each axis extreme it passes.
                    let Ok((t0, t1)) = edge.strict_domain() else {
                        return Ok(None);
                    };
                    let (lo, hi) = (t0.min(t1), t0.max(t1));
                    let (u, v) = (circle.u_axis(), circle.v_axis());
                    points.push(circle.evaluate(lo));
                    points.push(circle.evaluate(hi));
                    for (ui, vi) in [(u.x(), v.x()), (u.y(), v.y()), (u.z(), v.z())] {
                        let peak = vi.atan2(ui);
                        for t in [peak, peak + PI] {
                            let t = lo + (t - lo).rem_euclid(TAU);
                            if t <= hi {
                                points.push(circle.evaluate(t));
                            }
                        }
                    }
                }
                EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_)
                | EdgeCurve::NurbsCurve(_) => return Ok(None),
            }
        }
    }
    Ok(Aabb3::try_from_points(points))
}

fn wires(topo: &Topology, face: FaceId) -> Result<Vec<WireId>, crate::OperationsError> {
    let face = topo.face(face)?;
    Ok(std::iter::once(face.outer_wire())
        .chain(face.inner_wires().iter().copied())
        .collect())
}

/// Twice the farthest distance of a skin vertex from the vertices' centroid:
/// the skin's extent, between its diameter and twice that, and unchanged by
/// any rigid placement of the body.
fn extent(points: &[Point3]) -> f64 {
    let Some(&first) = points.first() else {
        return 0.0;
    };
    let mut sum = Vec3::new(0.0, 0.0, 0.0);
    for p in points {
        sum += *p - first;
    }
    #[allow(clippy::cast_precision_loss)] // vertex counts are far below 2^52
    let centre = first + sum * (1.0 / points.len() as f64);
    2.0 * points
        .iter()
        .map(|p| (*p - centre).length())
        .fold(0.0, f64::max)
}

/// Whether the two faces' carriers alone keep them from crossing: parallel
/// planes (apart, or coplanar and so at most in contact), cylinders on
/// parallel axes whose sections are disjoint or nested, a plane parallel to
/// a cylinder's axis and clear of it, or a planar face across a cylinder's
/// axis lying wholly inside it (a pocket's floor inside the hollow's wall).
fn carriers_apart(
    topo: &Topology,
    a: FaceId,
    b: FaceId,
    m: f64,
) -> Result<bool, crate::OperationsError> {
    let (sa, sb) = (topo.face(a)?.surface(), topo.face(b)?.surface());
    if let (Some((n1, _)), Some((n2, _))) = (plane(sa), plane(sb)) {
        return Ok(n1.cross(n2).length() <= PARALLEL);
    }
    if let (Some(c1), Some(c2)) = (cylinder(sa), cylinder(sb)) {
        let d = axis_distance(c1, c2.origin());
        let (small, large) = (c1.radius().min(c2.radius()), c1.radius().max(c2.radius()));
        return Ok(c1.axis().cross(c2.axis()).length() <= PARALLEL
            && (d > c1.radius() + c2.radius() + m || d + small < large - m));
    }
    if let (Some((normal, d)), Some(c)) = (plane(sa), cylinder(sb)) {
        return plane_face_clear_of_cylinder(topo, a, normal, d, c, m);
    }
    if let (Some(c), Some((normal, d))) = (cylinder(sa), plane(sb)) {
        return plane_face_clear_of_cylinder(topo, b, normal, d, c, m);
    }
    Ok(false)
}

/// Whether the box of another face lies wholly on one side of `face`'s
/// carrier, farther than `m`: off its plane, or inside or outside its
/// cylinder or sphere. A face in such a box cannot pass through `face`.
fn box_clear_of_carrier(
    topo: &Topology,
    face: FaceId,
    other: &Aabb3,
    m: f64,
) -> Result<bool, crate::OperationsError> {
    let corners = (0..8).map(|k| {
        Point3::new(
            if k & 1 == 0 {
                other.min.x()
            } else {
                other.max.x()
            },
            if k & 2 == 0 {
                other.min.y()
            } else {
                other.max.y()
            },
            if k & 4 == 0 {
                other.min.z()
            } else {
                other.max.z()
            },
        )
    });
    let centre = Point3::new(
        0.5 * (other.min.x() + other.max.x()),
        0.5 * (other.min.y() + other.max.y()),
        0.5 * (other.min.z() + other.max.z()),
    );
    let half = 0.5 * (other.max - other.min).length();
    Ok(match topo.face(face)?.surface() {
        FaceSurface::Plane { normal, d } => {
            let side: Vec<f64> = corners.map(|p| normal.dot(p - ORIGIN) - d).collect();
            side.iter().all(|&s| s > m) || side.iter().all(|&s| s < -m)
        }
        FaceSurface::Cylinder(c) => {
            corners
                .into_iter()
                .all(|p| axis_distance(c, p) < c.radius() - m)
                || axis_distance(c, centre) - half > c.radius() + m
        }
        FaceSurface::Sphere(s) => {
            corners
                .into_iter()
                .all(|p| (p - s.center()).length() < s.radius() - m)
                || (centre - s.center()).length() - half > s.radius() + m
        }
        FaceSurface::Cone(_) | FaceSurface::Torus(_) | FaceSurface::Nurbs(_) => false,
    })
}

/// The plane `normal · p = d` a planar carrier lies in.
fn plane(surface: &FaceSurface) -> Option<(Vec3, f64)> {
    match surface {
        FaceSurface::Plane { normal, d } => Some((*normal, *d)),
        FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_)
        | FaceSurface::Nurbs(_) => None,
    }
}

fn cylinder(surface: &FaceSurface) -> Option<&CylindricalSurface> {
    match surface {
        FaceSurface::Cylinder(c) => Some(c),
        FaceSurface::Plane { .. }
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_)
        | FaceSurface::Nurbs(_) => None,
    }
}

/// Distance from `p` to the axis of `c`.
fn axis_distance(c: &CylindricalSurface, p: Point3) -> f64 {
    let w = p - c.origin();
    (w - c.axis() * w.dot(c.axis())).length()
}

fn plane_face_clear_of_cylinder(
    topo: &Topology,
    face: FaceId,
    normal: Vec3,
    d: f64,
    c: &CylindricalSurface,
    m: f64,
) -> Result<bool, crate::OperationsError> {
    if normal.dot(c.axis()).abs() <= PARALLEL {
        return Ok((normal.dot(c.origin() - ORIGIN) - d).abs() > c.radius() + m);
    }
    if normal.cross(c.axis()).length() > PARALLEL {
        return Ok(false);
    }
    // Across the axis: the face is inside the cylinder when its outer
    // boundary is, the farthest point of a planar region from a line
    // perpendicular to it lying on that boundary. Bound each edge from
    // above: a line by its ends, an arc by its whole circle.
    let mut reach: f64 = 0.0;
    for oe in topo.wire(topo.face(face)?.outer_wire())?.edges() {
        let edge = topo.edge(oe.edge())?;
        let far = match edge.curve() {
            EdgeCurve::Line => axis_distance(c, topo.vertex(edge.start())?.point())
                .max(axis_distance(c, topo.vertex(edge.end())?.point())),
            EdgeCurve::Circle(circle) if circle.normal().cross(c.axis()).length() <= PARALLEL => {
                axis_distance(c, circle.center()) + circle.radius()
            }
            EdgeCurve::Circle(_)
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return Ok(false),
        };
        reach = reach.max(far);
    }
    Ok(reach < c.radius() - m)
}

fn boxes_touch(a: &Aabb3, b: &Aabb3, m: f64) -> bool {
    a.min.x() <= b.max.x() + m
        && b.min.x() <= a.max.x() + m
        && a.min.y() <= b.max.y() + m
        && b.min.y() <= a.max.y() + m
        && a.min.z() <= b.max.z() + m
        && b.min.z() <= a.max.z() + m
}

/// The exact model of a face of `body`, or what kind of face it is if it has none.
fn shape(
    topo: &Topology,
    body: &BodyShells,
    fid: FaceId,
    cluster: f64,
) -> Result<Shape, crate::OperationsError> {
    let wires = wires(topo, fid)?;
    Ok(match topo.face(fid)?.surface() {
        FaceSurface::Plane { normal, d } => planar(topo, &wires, *normal, *d)?,
        FaceSurface::Cylinder(c) => band(topo, &wires, c, cluster)?,
        FaceSurface::Cone(_) => Shape::Other,
        FaceSurface::Sphere(sphere) => cap(
            topo,
            (body, fid),
            &wires,
            sphere.center(),
            sphere.radius(),
            cluster,
        )?,
        FaceSurface::Torus(_) => Shape::Other,
        FaceSurface::Nurbs(_) => Shape::Other,
    })
}

fn planar(
    topo: &Topology,
    wires: &[WireId],
    normal: Vec3,
    d: f64,
) -> Result<Shape, crate::OperationsError> {
    let len = normal.length();
    let Ok(n) = normal.normalize() else {
        return Ok(Shape::Other);
    };
    let d = d / len;
    let (e1, e2) = super::plane_basis(n);
    let mut face = Planar {
        n,
        d,
        origin: ORIGIN + n * d,
        e1,
        e2,
        edges: Vec::new(),
        err: 0.0,
    };
    for &wid in wires {
        for oe in topo.wire(wid)?.edges() {
            let edge = topo.edge(oe.edge())?;
            let start_point = topo.vertex(edge.start())?.point();
            face.err = face.err.max((n.dot(start_point - ORIGIN) - d).abs());
            let ps = face.to2(start_point);
            let pe = face.to2(topo.vertex(edge.end())?.point());
            let e = match edge.curve() {
                EdgeCurve::Line => Edge2::Seg { a: ps, b: pe },
                EdgeCurve::Circle(circle) => {
                    let Ok((t0, t1)) = edge.strict_domain() else {
                        return Ok(Shape::Other);
                    };
                    if circle.normal().cross(n).length() > 1e-9 {
                        return Ok(Shape::Other);
                    }
                    face.err = face.err.max((n.dot(circle.center() - ORIGIN) - d).abs());
                    let c = face.to2(circle.center());
                    let r = circle.radius();
                    let angle = |t: f64| {
                        let p = face.to2(circle.evaluate(t));
                        (p[1] - c[1]).atan2(p[0] - c[0])
                    };
                    let (lo, hi) = (t0.min(t1), t0.max(t1));
                    // The circle's parameter turns counter-clockwise in the
                    // face's frame when the normals agree.
                    let start = if circle.normal().dot(n) > 0.0 {
                        angle(lo)
                    } else {
                        angle(hi)
                    };
                    let at = [c[0] + r * start.cos(), c[1] + r * start.sin()];
                    let (a, b) = if dist(ps, at) <= dist(pe, at) {
                        (ps, pe)
                    } else {
                        (pe, ps)
                    };
                    Edge2::Arc {
                        c,
                        r,
                        start,
                        sweep: (hi - lo).min(TAU),
                        a,
                        b,
                    }
                }
                EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_)
                | EdgeCurve::NurbsCurve(_) => {
                    return Ok(Shape::Other);
                }
            };
            face.edges.push(e);
        }
    }
    Ok(Shape::Planar(face))
}

fn band(
    topo: &Topology,
    wires: &[WireId],
    c: &CylindricalSurface,
    cluster: f64,
) -> Result<Shape, crate::OperationsError> {
    const PARTIAL: Shape = Shape::Other;
    let (Ok(axis), Ok(x), Ok(y)) = (
        c.axis().normalize(),
        c.x_axis().normalize(),
        c.y_axis().normalize(),
    ) else {
        return Ok(Shape::Other);
    };
    let mut band = Band {
        origin: c.origin(),
        axis,
        x,
        y,
        r: c.radius(),
        v0: 0.0,
        v1: 0.0,
        theta0: 0.0,
        span: TAU,
        err: 0.0,
    };
    // Each line's uses and one of its points; each rim arc's height, sweep
    // and middle.
    let mut lines: DetHashMap<usize, (usize, Point3)> = DetHashMap::default();
    let mut rims: Vec<(f64, f64, Point3)> = Vec::new();
    for &wid in wires {
        for oe in topo.wire(wid)?.edges() {
            let edge = topo.edge(oe.edge())?;
            match edge.curve() {
                EdgeCurve::Line => {
                    let p = topo.vertex(edge.start())?.point();
                    lines.entry(oe.edge().index()).or_insert((0, p)).0 += 1;
                }
                EdgeCurve::Circle(circle) => {
                    let Ok((t0, t1)) = edge.strict_domain() else {
                        return Ok(PARTIAL);
                    };
                    let off =
                        axis_distance(c, circle.center()).max((circle.radius() - c.radius()).abs());
                    if circle.normal().cross(axis).length() > 1e-9 || off > cluster {
                        return Ok(PARTIAL);
                    }
                    band.err = band.err.max(off);
                    rims.push((
                        (circle.center() - c.origin()).dot(axis),
                        (t1 - t0).abs(),
                        circle.evaluate(0.5 * (t0 + t1)),
                    ));
                }
                EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_)
                | EdgeCurve::NurbsCurve(_) => return Ok(PARTIAL),
            }
        }
    }
    // A seam, used twice, bounds nothing; a line used once is a side line.
    let mut sides: Vec<Point3> = Vec::new();
    for &(uses, p) in lines.values() {
        match uses {
            1 => sides.push(p),
            2 => {}
            _ => return Ok(PARTIAL),
        }
    }
    let Some(&(_, _, inside)) = rims.first() else {
        return Ok(PARTIAL);
    };
    match sides.as_slice() {
        [] => {}
        [a, b] => {
            for p in [a, b] {
                band.err = band.err.max((axis_distance(c, *p) - c.radius()).abs());
            }
            // Of the two arcs between the side lines, the one a rim runs on.
            let (ta, tb) = (band.theta(*a), band.theta(*b));
            let probe = band.theta(inside);
            let (start, span) = if (probe - ta).rem_euclid(TAU) <= (tb - ta).rem_euclid(TAU) {
                (ta, (tb - ta).rem_euclid(TAU))
            } else {
                (tb, (ta - tb).rem_euclid(TAU))
            };
            band.theta0 = start;
            band.span = span;
        }
        _ => return Ok(PARTIAL),
    }
    rims.compact_sort_by(|p, q| p.0.total_cmp(&q.0));
    // (lowest height, highest height, summed sweep) of each rim.
    let mut heights: Vec<(f64, f64, f64)> = Vec::new();
    for (v, sweep, _) in rims {
        match heights.last_mut() {
            Some(last) if v - last.1 <= cluster => {
                last.1 = v;
                last.2 += sweep;
            }
            _ => heights.push((v, v, sweep)),
        }
    }
    let span = if sides.is_empty() { TAU } else { band.span };
    if heights.len() != 2 || heights.iter().any(|h| (h.2 - span).abs() > 1e-6) {
        return Ok(PARTIAL);
    }
    // Each rim is placed at the middle of its arcs' heights, within half
    // their spread of every one of them.
    for h in &heights {
        band.err = band.err.max(0.5 * (h.1 - h.0));
    }
    band.v0 = 0.5 * (heights[0].0 + heights[0].1);
    band.v1 = 0.5 * (heights[1].0 + heights[1].1);
    Ok(Shape::Band(band))
}

/// The model of a sphere face bounded by circle arcs (see [`Cap`]), or
/// `Other`. Each arc bounds the face by its circle's plane, and two
/// independent witnesses must agree on which side of it the face lies:
///
/// - the winding: the face's wires run counter-clockwise about the sphere's
///   own outward normal, whatever the face's `reversed` flag, so at an arc's
///   middle the face lies along that normal crossed with the direction of
///   travel;
/// - the face's tessellation, the authority its area and volume come from:
///   every mesh vertex lies on that side, within the clustering tolerance,
///   and some vertex well clear of the plane.
///
/// Any disagreement, an arc tangent to its own plane's side, a failed mesh
/// or an edge other than a circle arc makes the face `Other`, so a cap is
/// never modelled as the rest of its sphere. A seam (an arc the face uses
/// twice) bounds nothing; a degenerate edge (a pole) is skipped.
fn cap(
    topo: &Topology,
    (body, fid): (&BodyShells, FaceId),
    wires: &[WireId],
    c: Point3,
    r: f64,
    cluster: f64,
) -> Result<Shape, crate::OperationsError> {
    let mut uses: DetHashMap<usize, usize> = DetHashMap::default();
    for &wid in wires {
        for oe in topo.wire(wid)?.edges() {
            *uses.entry(oe.edge().index()).or_insert(0) += 1;
        }
    }
    let mut rims: Vec<(Vec3, f64)> = Vec::new();
    let mut err: f64 = 0.0;
    for &wid in wires {
        for oe in topo.wire(wid)?.edges() {
            let edge = topo.edge(oe.edge())?;
            let (ps, pe) = (
                topo.vertex(edge.start())?.point(),
                topo.vertex(edge.end())?.point(),
            );
            match edge.curve() {
                EdgeCurve::Circle(circle) => {
                    if uses.get(&oe.edge().index()).copied().unwrap_or(0) > 1 {
                        continue;
                    }
                    let Ok((t0, t1)) = edge.strict_domain() else {
                        return Ok(Shape::Other);
                    };
                    // On the sphere: centre on the normal through `c`, and
                    // the circle's points at the sphere's radius.
                    let w = circle.center() - c;
                    let normal = circle.normal();
                    let off = (w - normal * w.dot(normal))
                        .length()
                        .max(((w.dot(w) + circle.radius().powi(2)).sqrt() - r).abs());
                    if off > cluster {
                        return Ok(Shape::Other);
                    }
                    err = err.max(off);
                    let mid = 0.5 * (t0 + t1);
                    let at = circle.evaluate(mid);
                    let forward = if oe.is_forward() == (t1 >= t0) {
                        1.0
                    } else {
                        -1.0
                    };
                    let inward = (at - c).cross(circle.tangent(mid) * forward);
                    let side = normal.dot(inward);
                    if side.abs() <= 1e-9 * inward.length().max(f64::MIN_POSITIVE) {
                        return Ok(Shape::Other);
                    }
                    let n = normal * side.signum();
                    let k = n.dot(circle.center() - ORIGIN);
                    match rims.iter().find(|&&(m, j)| {
                        (m.dot(n).abs() - 1.0).abs() <= 1e-12
                            && (j - m.dot(n).signum() * k).abs() <= cluster
                    }) {
                        // Arcs of one circle must agree on its side.
                        Some(&(m, _)) if m.dot(n) < 0.0 => return Ok(Shape::Other),
                        Some(_) => {}
                        None => rims.push((n, k)),
                    }
                }
                EdgeCurve::Line if edge.start() == edge.end() || (pe - ps).length() <= cluster => {}
                EdgeCurve::Line
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_)
                | EdgeCurve::NurbsCurve(_) => return Ok(Shape::Other),
            }
        }
    }
    if rims.is_empty() {
        return Ok(Shape::Other);
    }
    let Ok(mesh) = crate::tessellate::tessellate_face_of(topo, body, fid, 0.02 * r) else {
        return Ok(Shape::Other);
    };
    if !sides_hold(&mesh.positions, &rims, r, cluster) {
        return Ok(Shape::Other);
    }
    Ok(Shape::Cap(Cap { c, r, rims, err }))
}

/// Whether every point lies on the inner side of every rim, within
/// `cluster`, and some point is well clear of each: the mesh witness of
/// [`cap`].
fn sides_hold(points: &[Point3], rims: &[(Vec3, f64)], r: f64, cluster: f64) -> bool {
    let clear = (16.0 * cluster).max(1e-6 * r);
    rims.iter().all(|&(n, k)| {
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for x in points {
            let s = n.dot(*x - ORIGIN) - k;
            lo = lo.min(s);
            hi = hi.max(s);
        }
        hi > clear && lo >= -cluster
    })
}

/// Decide a pair at the contact margin `m`, widened to twice the two faces'
/// own placement error where that is larger: no crossing shallower than the
/// faces are placed can be told from a contact.
fn decide(a: &Shape, b: &Shape, box_a: &Aabb3, box_b: &Aabb3, m: f64, diag: f64) -> Verdict {
    let err = |s: &Shape| match s {
        Shape::Planar(p) => p.err,
        Shape::Band(c) => c.err,
        Shape::Cap(s) => s.err,
        Shape::Other => 0.0,
    };
    let m = m.max(2.0 * (err(a) + err(b)));
    match (a, b) {
        (Shape::Planar(p), Shape::Planar(q)) => plane_plane(p, q, box_a, box_b, m, diag),
        (Shape::Planar(p), Shape::Band(c)) | (Shape::Band(c), Shape::Planar(p)) => {
            plane_band(p, c, m, diag)
        }
        (Shape::Band(c), Shape::Band(e)) => band_band(c, e, m, diag),
        // Sphere pairs fall back to witnesses along their own curve.
        (Shape::Planar(p), Shape::Cap(s)) | (Shape::Cap(s), Shape::Planar(p)) => {
            curve::plane_cap(p, s, m)
        }
        (Shape::Band(c), Shape::Cap(s)) | (Shape::Cap(s), Shape::Band(c)) => {
            curve::band_cap(c, s, m)
        }
        (Shape::Cap(s), Shape::Cap(t)) => curve::cap_cap(s, t, m),
        (Shape::Other, _) | (_, Shape::Other) => Verdict::Apart,
    }
}

/// Two planes meet along a line; they cross where some point of it lies
/// inside both faces, farther from both boundaries than `m / sin(angle)`, so
/// that each face reaches more than `m` past the other's plane.
fn plane_plane(p: &Planar, q: &Planar, box_a: &Aabb3, box_b: &Aabb3, m: f64, diag: f64) -> Verdict {
    let dir = p.n.cross(q.n);
    let s = dir.length();
    if s * diag <= m {
        // Parallel within the margin over the whole skin: at most a contact.
        return Verdict::Apart;
    }
    let u = dir * (1.0 / s);
    let x0 = ORIGIN + (q.n.cross(u) * p.d + u.cross(p.n) * q.d) * (1.0 / p.n.dot(q.n.cross(u)));
    let reach = m / s;
    let Some((t0, t1)) = clip(x0, u, &box_a.expanded(reach), &box_b.expanded(reach)) else {
        return Verdict::Apart;
    };
    let mut ts = vec![t0, t1];
    p.line_breaks(x0, u, reach, &mut ts);
    q.line_breaks(x0, u, reach, &mut ts);
    first_clear_piece(ts, t0, t1, |t| {
        let x = x0 + u * t;
        (p.clear_inside(p.to2(x), reach) && q.clear_inside(q.to2(x), reach)).then_some(x)
    })
}

/// A plane and a band: square to the axis they meet in a circle, along it
/// in two rulings, obliquely in an ellipse, each decided from the exact
/// curve (the ellipse by [`curve::plane_band`]). A point of the
/// intersection counts only inside the band's angles, farther from its side
/// lines than the reach the planar face needs.
fn plane_band(p: &Planar, c: &Band, m: f64, diag: f64) -> Verdict {
    let along = p.n.dot(c.axis);
    let o = c.origin - ORIGIN;
    if p.n.cross(c.axis).length() * diag <= m {
        // Square to the axis: the circle at the plane's height, which must
        // be more than `m` inside the band and inside the planar face.
        let vp = (p.d - p.n.dot(o)) / along;
        if vp - c.v0 <= m || c.v1 - vp <= m {
            return Verdict::Apart;
        }
        let centre = p.to2(c.origin + c.axis * vp);
        let mut angles = Vec::new();
        p.circle_breaks(centre, c.r, m, &mut angles);
        if !c.whole() {
            // Where the circle comes `m` (a chord) from a side line.
            let turn = 2.0 * (0.5 * m / c.r).min(1.0).asin();
            for theta in [c.theta0 + turn, c.theta0 + c.span - turn] {
                let q = p.to2(c.point(theta, vp));
                angles.push((q[1] - centre[1]).atan2(q[0] - centre[0]));
            }
        }
        for a in pieces(angles) {
            let x = [centre[0] + c.r * a.cos(), centre[1] + c.r * a.sin()];
            let x3 = p.to3(x);
            if p.clear_inside(x, m) && c.side_clearance(c.theta(x3)) > m {
                return Verdict::Cross(x3);
            }
        }
        return Verdict::Apart;
    }
    if along.abs() * diag > m {
        // The witnesses still run when the search passes: its levels test
        // reaches up to twice a point's need, the witnesses the need itself.
        return match curve::plane_band(p, c, m) {
            Some(found @ Verdict::Cross(_)) => found,
            Some(Verdict::Apart) | None => plane_band_oblique(p, c, m),
        };
    }
    // Along the axis: the plane cuts the cylinder in two rulings when it is
    // more than `m` inside it. Plane and cylinder meet there at angle
    // asin(w / r), so each must reach `m r / w` past the ruling, inside its
    // own boundary, to stand `m` past the other.
    let h = p.n.dot(o) - p.d;
    if c.r - h.abs() <= m || c.v1 - c.v0 <= 2.0 * m {
        return Verdict::Apart;
    }
    let w = (c.r * c.r - h * h).sqrt();
    let reach = m * c.r / w;
    let side = c.axis.cross(p.n);
    let (t0, t1) = (c.v0 + m, c.v1 - m);
    for sign in [1.0, -1.0] {
        let x0 = c.origin - p.n * h + side * (sign * w);
        if c.side_clearance(c.theta(x0)) <= reach {
            continue;
        }
        let mut ts = vec![t0, t1];
        p.line_breaks(x0, c.axis, reach, &mut ts);
        let found = first_clear_piece(ts, t0, t1, |t| {
            let x = x0 + c.axis * t;
            p.clear_inside(p.to2(x), reach).then_some(x)
        });
        if let Verdict::Cross(_) = found {
            return found;
        }
    }
    Verdict::Apart
}

/// Two bands on parallel axes cross where their sections' circles overlap by
/// more than `m`, their axial spans share more than `2 m`, and a crossing
/// line of the sections lies inside both bands' angles, farther from their
/// side lines than `m / sin(angle)` at which the two cylinders meet there.
/// Bands on skew axes are searched along their common curve
/// ([`curve::band_band`]).
fn band_band(a: &Band, b: &Band, m: f64, diag: f64) -> Verdict {
    if a.axis.cross(b.axis).length() * diag > m {
        return match curve::band_band(a, b, m) {
            Some(found @ Verdict::Cross(_)) => found,
            Some(Verdict::Apart) | None => band_band_skew(a, b, m),
        };
    }
    let w = b.origin - a.origin;
    let off = w.dot(a.axis);
    let across = w - a.axis * off;
    let d = across.length();
    let depth = (a.r + b.r - d).min(d - (a.r - b.r).abs());
    if depth <= m {
        return Verdict::Apart;
    }
    let sign = a.axis.dot(b.axis).signum();
    let (c0, c1) = (off + sign * b.v0, off + sign * b.v1);
    let (lo, hi) = (a.v0.max(c0.min(c1)), a.v1.min(c0.max(c1)));
    if hi - lo <= 2.0 * m {
        return Verdict::Apart;
    }
    let e = across * (1.0 / d);
    let x = (d * d + a.r * a.r - b.r * b.r) / (2.0 * d);
    let y = (a.r * a.r - x * x).max(0.0).sqrt();
    let mid = a.origin + a.axis * (0.5 * (lo + hi));
    for sign in [1.0, -1.0] {
        let p = mid + e * x + a.axis.cross(e) * (sign * y);
        // The two cylinders' normals at the crossing line.
        let na = (e * x + a.axis.cross(e) * (sign * y)) * (1.0 / a.r);
        let to_b = p - b.origin;
        let nb = (to_b - b.axis * to_b.dot(b.axis)) * (1.0 / b.r);
        let sin = na.cross(nb).length();
        if sin > 0.0 {
            let need = m / sin;
            if a.side_clearance(a.theta(p)) > need && b.side_clearance(b.theta(p)) > need {
                return Verdict::Cross(p);
            }
        }
    }
    Verdict::Apart
}

/// The fallback for a plane oblique to a band whose exact search ran out of
/// budget: the ellipse is visited at [`WITNESSES`] angles spread over the
/// band, and the pair is refused only where one of those points is a proven
/// crossing (see [`proven`]); a crossing the visits miss passes.
fn plane_band_oblique(p: &Planar, c: &Band, m: f64) -> Verdict {
    let along = p.n.dot(c.axis);
    let (nx, ny) = (p.n.dot(c.x), p.n.dot(c.y));
    let base = (p.d - p.n.dot(c.origin - ORIGIN)) / along;
    for theta in c.witness_angles() {
        let (cos, sin) = (theta.cos(), theta.sin());
        let v = base - c.r * (nx * cos + ny * sin) / along;
        let x = c.point(theta, v);
        let radial = c.x * cos + c.y * sin;
        if let Some(need) = proven(p.n.cross(radial).length(), m, c.r)
            && c.clear_at(theta, v, need)
            && p.clear_inside(p.to2(x), need)
        {
            return Verdict::Cross(x);
        }
    }
    Verdict::Apart
}

/// The fallback for two bands on skew axes whose exact search ran out of
/// budget: the curve is visited where each of [`WITNESSES`] rulings of the
/// first band (a line along its axis) meets the second cylinder, a quadratic
/// in the height along the ruling. The pair is refused only where one of
/// those points is a proven crossing.
fn band_band_skew(a: &Band, b: &Band, m: f64) -> Verdict {
    let up = a.axis - b.axis * a.axis.dot(b.axis);
    let qa = up.dot(up);
    if qa <= 0.0 {
        return Verdict::Apart;
    }
    for theta in a.witness_angles() {
        let radial = a.x * theta.cos() + a.y * theta.sin();
        let q = a.origin + radial * a.r;
        let w = q - b.origin;
        let wp = w - b.axis * w.dot(b.axis);
        let (qb, qc) = (2.0 * wp.dot(up), wp.dot(wp) - b.r * b.r);
        let disc = qb * qb - 4.0 * qa * qc;
        if disc < 0.0 {
            continue;
        }
        for v in [
            (-qb - disc.sqrt()) / (2.0 * qa),
            (-qb + disc.sqrt()) / (2.0 * qa),
        ] {
            let x = q + a.axis * v;
            let to_b = x - b.origin;
            let vb = to_b.dot(b.axis);
            let nb = (to_b - b.axis * vb) * (1.0 / b.r);
            if let Some(need) = proven(radial.cross(nb).length(), m, a.r.min(b.r))
                && a.clear_at(theta, v, need)
                && b.clear_at(b.theta(x), vb, need)
            {
                return Verdict::Cross(x);
            }
        }
    }
    Verdict::Apart
}

/// How far each face must reach past a point of the two carriers'
/// intersection, where they meet at an angle of sine `sin`, for that point
/// to prove a crossing deeper than `m`: `need = 2 m / sin`, provided the
/// curvature of the carriers (no radius below `r`) cannot take the overshoot
/// back over that reach. `None` otherwise: no proof is attempted.
///
/// Walk `need` from the point inside one face, square to the curve. The
/// walk's signed distance `g` from the other carrier starts at zero with
/// slope `sin`, and bends by at most `K = 1/r + 4/(3r) = 7/(3r)`: the face's
/// own normal curvature, plus the other carrier's distance Hessian within
/// `need < r/4` of it. So `g(need) ≥ 2m - K need² / 2 = 2m - (14/3) m² /
/// (r sin²)`, which is more than `m` (by a fifth) when `r sin² ≥ 6 m`. Near
/// tangency the carriers part again before either goes `m` deep (a sphere
/// dipping 2e-9 through a plane meets it at a sine of 5e-5), and the reach
/// alone proves nothing there.
fn proven(sin: f64, m: f64, r: f64) -> Option<f64> {
    let need = 2.0 * m / sin;
    (sin >= min_sine(m, r) && need < 0.25 * r).then_some(need)
}

/// The smallest sine at which [`proven`] can prove a crossing.
fn min_sine(m: f64, r: f64) -> f64 {
    (8.0 * m / r).max((6.0 * m / r).sqrt())
}

/// The first open piece of `[t0, t1]`, cut at the breaks `ts`, whose middle
/// `test` accepts.
fn first_clear_piece(
    mut ts: Vec<f64>,
    t0: f64,
    t1: f64,
    test: impl Fn(f64) -> Option<Point3>,
) -> Verdict {
    ts.retain(|t| (t0..=t1).contains(t));
    ts.compact_sort_by(f64::total_cmp);
    ts.windows(2)
        .filter(|w| w[1] > w[0])
        .find_map(|w| test(0.5 * (w[0] + w[1])))
        .map_or(Verdict::Apart, Verdict::Cross)
}

/// The parameter range of the line `x0 + t u` inside both boxes.
fn clip(x0: Point3, u: Vec3, a: &Aabb3, b: &Aabb3) -> Option<(f64, f64)> {
    let (mut t0, mut t1) = (f64::NEG_INFINITY, f64::INFINITY);
    for bx in [a, b] {
        for (o, du, lo, hi) in [
            (x0.x(), u.x(), bx.min.x(), bx.max.x()),
            (x0.y(), u.y(), bx.min.y(), bx.max.y()),
            (x0.z(), u.z(), bx.min.z(), bx.max.z()),
        ] {
            if du == 0.0 {
                if o < lo || o > hi {
                    return None;
                }
            } else {
                let (s0, s1) = ((lo - o) / du, (hi - o) / du);
                t0 = t0.max(s0.min(s1));
                t1 = t1.min(s0.max(s1));
            }
        }
    }
    (t0 < t1).then_some((t0, t1))
}

/// The middles of the open pieces of a full turn cut at `angles`.
fn pieces(mut angles: Vec<f64>) -> Vec<f64> {
    for a in &mut angles {
        *a = a.rem_euclid(TAU);
    }
    angles.compact_sort_by(f64::total_cmp);
    angles.dedup();
    match angles.len() {
        0 => vec![0.0],
        n => (0..n)
            .map(|k| {
                let next = if k + 1 < n {
                    angles[k + 1]
                } else {
                    angles[0] + TAU
                };
                0.5 * (angles[k] + next)
            })
            .collect(),
    }
}

impl Planar {
    fn to2(&self, p: Point3) -> P2 {
        let w = p - self.origin;
        [w.dot(self.e1), w.dot(self.e2)]
    }

    fn to3(&self, p: P2) -> Point3 {
        self.origin + self.e1 * p[0] + self.e2 * p[1]
    }

    /// Where the line `x0 + t u` (in this plane) enters or leaves the
    /// `reach` neighbourhood of a boundary edge: a segment's neighbourhood is
    /// bounded by two offset lines and two end circles, an arc's by two
    /// concentric circles and two end circles.
    fn line_breaks(&self, x0: Point3, u: Vec3, reach: f64, out: &mut Vec<f64>) {
        let p0 = self.to2(x0);
        let du = [u.dot(self.e1), u.dot(self.e2)];
        let mut lines = Vec::new();
        let mut circle = |c: P2, rho: f64| {
            let w = sub(p0, c);
            let half_b = dot(du, w);
            let disc = half_b * half_b - (dot(w, w) - rho * rho);
            if disc >= 0.0 {
                out.extend([-half_b - disc.sqrt(), -half_b + disc.sqrt()]);
            }
        };
        for e in &self.edges {
            match *e {
                Edge2::Seg { a, b } => {
                    if let Some(nn) = unit_normal(a, b) {
                        let along = dot(nn, du);
                        if along != 0.0 {
                            for k in [reach, -reach] {
                                lines.push((k - dot(nn, sub(p0, a))) / along);
                            }
                        }
                    }
                    circle(a, reach);
                    circle(b, reach);
                }
                Edge2::Arc { c, r, a, b, .. } => {
                    circle(c, r + reach);
                    if r > reach {
                        circle(c, r - reach);
                    }
                    circle(a, reach);
                    circle(b, reach);
                }
            }
        }
        out.extend(lines);
    }

    /// Angles where the circle `centre`, `rho` (in this plane) enters or
    /// leaves the `reach` neighbourhood of a boundary edge.
    fn circle_breaks(&self, centre: P2, rho: f64, reach: f64, out: &mut Vec<f64>) {
        let mut lines = Vec::new();
        let mut circle = |c: P2, radius: f64| {
            let w = sub(c, centre);
            let dd = dot(w, w).sqrt();
            if dd > 0.0 {
                let cos = (rho * rho + dd * dd - radius * radius) / (2.0 * rho * dd);
                if cos.abs() <= 1.0 {
                    let g = w[1].atan2(w[0]);
                    out.extend([g - cos.acos(), g + cos.acos()]);
                }
            }
        };
        for e in &self.edges {
            match *e {
                Edge2::Seg { a, b } => {
                    if let Some(nn) = unit_normal(a, b) {
                        let g = nn[1].atan2(nn[0]);
                        for k in [reach, -reach] {
                            let cos = (k + dot(nn, sub(a, centre))) / rho;
                            if cos.abs() <= 1.0 {
                                lines.extend([g - cos.acos(), g + cos.acos()]);
                            }
                        }
                    }
                    circle(a, reach);
                    circle(b, reach);
                }
                Edge2::Arc { c, r, a, b, .. } => {
                    circle(c, r + reach);
                    if r > reach {
                        circle(c, r - reach);
                    }
                    circle(a, reach);
                    circle(b, reach);
                }
            }
        }
        out.extend(lines);
    }

    /// Whether `p` is inside the face and farther than `reach` from every
    /// boundary edge.
    fn clear_inside(&self, p: P2, reach: f64) -> bool {
        self.edges.iter().all(|e| edge_distance(p, e) > reach) && self.contains(p)
    }

    /// Even-odd crossing count along +x, each arc cut into pieces monotone
    /// in y. Called only on points clear of the boundary.
    fn contains(&self, p: P2) -> bool {
        let mut inside = false;
        let mut cross = |a: P2, b: P2, x: &dyn Fn() -> f64| {
            if (a[1] > p[1]) != (b[1] > p[1]) && x() > p[0] {
                inside = !inside;
            }
        };
        for e in &self.edges {
            match *e {
                Edge2::Seg { a, b } => {
                    cross(a, b, &|| {
                        a[0] + (p[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1])
                    });
                }
                Edge2::Arc {
                    c,
                    r,
                    start,
                    sweep,
                    a,
                    b,
                } => {
                    let end = start + sweep;
                    let mut cuts = vec![(start, a)];
                    // A sweep of at most a full turn passes at most three
                    // of the y-extremes at π/2 + kπ.
                    let first = ((start - FRAC_PI_2) / PI).floor() + 1.0;
                    for k in 0..3 {
                        let t = FRAC_PI_2 + (first + f64::from(k)) * PI;
                        if t >= end {
                            break;
                        }
                        cuts.push((t, [c[0] + r * t.cos(), c[1] + r * t.sin()]));
                    }
                    cuts.push((end, b));
                    for w in cuts.windows(2) {
                        let ((t0, p0), (t1, p1)) = (w[0], w[1]);
                        let right = (0.5 * (t0 + t1)).cos() >= 0.0;
                        cross(p0, p1, &|| {
                            let h = (r * r - (p[1] - c[1]).powi(2)).max(0.0).sqrt();
                            if right { c[0] + h } else { c[0] - h }
                        });
                    }
                }
            }
        }
        inside
    }
}

fn sub(a: P2, b: P2) -> P2 {
    [a[0] - b[0], a[1] - b[1]]
}

fn dot(a: P2, b: P2) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

fn dist(a: P2, b: P2) -> f64 {
    let w = sub(a, b);
    dot(w, w).sqrt()
}

/// The unit normal of the segment `a b`, if it has a length.
fn unit_normal(a: P2, b: P2) -> Option<P2> {
    let len = dist(a, b);
    (len > 0.0).then(|| [(a[1] - b[1]) / len, (b[0] - a[0]) / len])
}

fn edge_distance(p: P2, e: &Edge2) -> f64 {
    match *e {
        Edge2::Seg { a, b } => {
            let ab = sub(b, a);
            let len2 = dot(ab, ab);
            let s = if len2 > 0.0 {
                (dot(sub(p, a), ab) / len2).clamp(0.0, 1.0)
            } else {
                0.0
            };
            dist(p, [a[0] + ab[0] * s, a[1] + ab[1] * s])
        }
        Edge2::Arc {
            c,
            r,
            start,
            sweep,
            a,
            b,
        } => {
            let w = sub(p, c);
            let rel = (w[1].atan2(w[0]) - start).rem_euclid(TAU);
            if rel <= sweep {
                (dot(w, w).sqrt() - r).abs()
            } else {
                dist(p, a).min(dist(p, b))
            }
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::expect_used, clippy::unwrap_used)]

    use super::{Band, Edge2, ORIGIN, Planar, Verdict, band_band, plane_band};
    use remus_math::vec::{Point3, Vec3};
    use std::f64::consts::TAU;

    const M: f64 = 1e-7;
    const DIAG: f64 = 20.0;

    /// The square `|u|, |v| <= half` about the foot of the origin on the
    /// plane `n · p = d`.
    fn square(n: Vec3, d: f64, half: f64) -> Planar {
        let n = n.normalize().unwrap_or(Vec3::new(0.0, 0.0, 1.0));
        let (e1, e2) = super::super::plane_basis(n);
        let corners = [[-half, -half], [half, -half], [half, half], [-half, half]];
        let edges = (0..4)
            .map(|k| Edge2::Seg {
                a: corners[k],
                b: corners[(k + 1) % 4],
            })
            .collect();
        Planar {
            n,
            d,
            origin: ORIGIN + n * d,
            e1,
            e2,
            edges,
            err: 0.0,
        }
    }

    /// The whole band of radius `r` about `axis` through `origin`, from
    /// height `v0` to `v1`.
    fn band(origin: Point3, axis: Vec3, r: f64, v0: f64, v1: f64) -> Band {
        let axis = axis.normalize().unwrap_or(Vec3::new(0.0, 0.0, 1.0));
        let (x, y) = super::super::plane_basis(axis);
        Band {
            origin,
            axis,
            x,
            y,
            r,
            v0,
            v1,
            theta0: 0.0,
            span: TAU,
            err: 0.0,
        }
    }

    fn crosses(v: &Verdict) -> bool {
        matches!(v, Verdict::Cross(_))
    }

    #[test]
    fn a_plane_oblique_to_a_band_crosses_only_when_it_cuts_it() {
        let pipe = band(
            Point3::new(0.0, 0.0, -3.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            0.0,
            6.0,
        );
        let tilted = Vec3::new(0.3, 0.2, 1.0);
        assert!(crosses(&plane_band(
            &square(tilted, 0.0, 5.0),
            &pipe,
            M,
            DIAG
        )));
        // Above the band's top rim everywhere around it.
        assert!(!crosses(&plane_band(
            &square(tilted, 4.0, 5.0),
            &pipe,
            M,
            DIAG
        )));
        // A face wholly inside the cylinder never reaches its wall.
        assert!(!crosses(&plane_band(
            &square(tilted, 0.0, 0.5),
            &pipe,
            M,
            DIAG
        )));
    }

    #[test]
    fn bands_on_skew_axes_cross_only_when_their_walls_meet() {
        let upright = band(
            Point3::new(0.0, 0.0, -3.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            0.0,
            6.0,
        );
        let along_x = |y: f64, x0: f64, length: f64| {
            band(
                Point3::new(x0, y, 0.0),
                Vec3::new(1.0, 0.0, 0.3),
                1.0,
                0.0,
                length,
            )
        };
        assert!(crosses(&band_band(
            &upright,
            &along_x(1.5, -4.0, 8.0),
            M,
            DIAG
        )));
        // Axes 2.5 apart, radii 1: the walls never meet.
        assert!(!crosses(&band_band(
            &upright,
            &along_x(2.5, -4.0, 8.0),
            M,
            DIAG
        )));
        // A bore that ends before it reaches the upright wall.
        assert!(!crosses(&band_band(
            &upright,
            &along_x(1.5, 2.0, 1.0),
            M,
            DIAG
        )));
        // Tangent walls (axes 2 apart, radii 1) touch without crossing.
        let touching = band(
            Point3::new(-4.0, 2.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            1.0,
            0.0,
            8.0,
        );
        assert!(!crosses(&band_band(&upright, &touching, M, DIAG)));
    }

    /// Every sphere face modelled as a [`super::Cap`] lies on the inner side
    /// of each of its rims' planes: checked on every mesh vertex of the faces
    /// of a ball, a ball-ended pocket and the same pocket's hollow (whose
    /// cavity faces are reversed), whose complement fails the mesh witness.
    /// Independently of any mesh, the pocket's
    /// bottom pole lies in one of its caps and the pole above the rim, on
    /// the part of the sphere the cut removed, lies in none: a cap is never
    /// modelled as the rest of its sphere.
    #[test]
    fn sphere_faces_are_modelled_on_their_own_side() {
        use crate::boolean::{BooleanOp, boolean};
        use crate::primitives::{make_box, make_cylinder, make_sphere};
        use crate::transform::transform_solid;
        use remus_math::mat::Mat4;
        use remus_topology::Topology;
        use remus_topology::face::FaceSurface;

        let mut topo = Topology::new();
        let ball = make_sphere(&mut topo, 1.5, 16).unwrap();
        let body = make_box(&mut topo, 10.0, 10.0, 6.0).unwrap();
        let cyl = make_cylinder(&mut topo, 1.5, 3.0).unwrap();
        transform_solid(&mut topo, cyl, &Mat4::translation(4.75, 5.0, 4.0)).unwrap();
        let end = make_sphere(&mut topo, 1.5, 16).unwrap();
        transform_solid(&mut topo, end, &Mat4::translation(4.75, 5.0, 4.0)).unwrap();
        let tool = boolean(&mut topo, BooleanOp::Fuse, cyl, end).unwrap();
        let pocketed = boolean(&mut topo, BooleanOp::Cut, body, tool).unwrap();
        let hollow = crate::shell_op::shell(&mut topo, pocketed, 0.2, &[]).unwrap();

        let mut caps = 0;
        let mut poles = [0; 3];
        for (i, solid) in [ball, pocketed, hollow].into_iter().enumerate() {
            let shells = super::BodyShells::of_solid(solid);
            for fid in remus_topology::explorer::solid_faces(&topo, solid).unwrap() {
                let FaceSurface::Sphere(sphere) = topo.face(fid).unwrap().surface() else {
                    continue;
                };
                let (c, r) = (sphere.center(), sphere.radius());
                let wires = super::wires(&topo, fid).unwrap();
                let super::Shape::Cap(cap) =
                    super::cap(&topo, (&shells, fid), &wires, c, r, 1e-6).unwrap()
                else {
                    continue;
                };
                caps += 1;
                if (c - Point3::new(4.75, 5.0, 4.0)).length() < 1e-9 {
                    let reach = |z: f64| cap.clear(Point3::new(4.75, 5.0, 4.0 + z * r), 0.0);
                    assert!(!reach(1.0), "face {fid:?} holds the removed pole");
                    poles[i] += usize::from(reach(-1.0));
                }
                let mesh = crate::tessellate::tessellate(&topo, fid, 0.01).unwrap();
                // The complement, the rest of the sphere, fails the mesh
                // witness rim by rim.
                for (i, &(n, k)) in cap.rims.iter().enumerate() {
                    let mut flipped = cap.rims.clone();
                    flipped[i] = (-n, -k);
                    assert!(
                        !super::sides_hold(&mesh.positions, &flipped, r, 1e-6),
                        "face {fid:?}"
                    );
                }
                for x in &mesh.positions {
                    for &(n, k) in &cap.rims {
                        assert!(
                            n.dot(*x - ORIGIN) - k > -1e-9,
                            "face {fid:?} at {x:?}: {} rims {:?}",
                            n.dot(*x - ORIGIN) - k,
                            cap.rims
                        );
                    }
                }
                // A point well inside the face is clear of every rim.
                let tri = &mesh.indices[..3];
                let mid = mesh.positions[tri[0] as usize]
                    + ((mesh.positions[tri[1] as usize] - mesh.positions[tri[0] as usize])
                        + (mesh.positions[tri[2] as usize] - mesh.positions[tri[0] as usize]))
                        * (1.0 / 3.0);
                let on = c + (mid - c) * (r / (mid - c).length());
                assert!(cap.clear(on, 0.0), "face {fid:?}");
            }
        }
        // Two hemispheres of the ball, the pocket's end, and in the hollow
        // that end (reversed) and its offset.
        assert_eq!(caps, 5, "sphere faces modelled");
        assert_eq!(poles, [0, 1, 2], "bottom poles held by caps");
    }
}
