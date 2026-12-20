//! A full revolution of a cylinder ending in a spherical cap keeps its
//! sphere wherever the sketch is placed, or refuses: it never sweeps the
//! cap's chord.
//!
//! The cap's meridian is a circular arc centred on the axis. Placing the
//! sketch in a rotated frame rounds that centre a few units in the last
//! place off the axis, which exact incidence read as an offset: the exact
//! path declined and the segmented fallback swept the arc's chord into a
//! cone, so the solid's mass changed with its orientation (313.765 against
//! 321.447 in the reported frame). The rounding is read as such only
//! within the band tolerance (`1e-9`), so a centre offset past `16 ε` of
//! its coordinates (sixteen units in their last place at most), or past
//! that tolerance, is still no cap. An axis origin far along the axis is
//! read from the cap's own foot on the axis. Where the coordinates are too
//! large to tell the two apart, or the exact path declines for another
//! reason, the revolve refuses rather than sweep the chord.
#![allow(clippy::unwrap_used, clippy::expect_used, missing_docs)]

use remus_math::compact_sort::CompactSort;
use remus_math::curves::Circle3D;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::classify::{PointClassification, classify_point};
use remus_operations::measure::mass_properties;
use remus_operations::revolve::{revolve, supports_analytic_full_revolution};
use remus_operations::tessellate::{edge_census, tessellate_solid};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};
use std::f64::consts::{PI, TAU};

/// A sketch plane: `(u, v)` maps to `origin + u·x + v·y`, revolved about
/// the line through `origin` along `y`.
#[derive(Clone, Copy)]
struct Frame {
    origin: Point3,
    x: Vec3,
    y: Vec3,
}

impl Frame {
    fn at(&self, p: [f64; 2]) -> Point3 {
        self.origin + self.x * p[0] + self.y * p[1]
    }
}

/// A cylinder of radius `r` from `v0` up to where it meets a sphere of
/// radius `big` centred at `c` on the axis, capped by that sphere. With
/// `flip` the profile is mirrored (the cap at the lower pole, wound the
/// other way).
#[derive(Clone, Copy)]
struct Capped {
    r: f64,
    v0: f64,
    c: f64,
    big: f64,
}

impl Capped {
    fn wall_top(self) -> f64 {
        self.c + self.big.mul_add(self.big, -(self.r * self.r)).sqrt()
    }

    fn volume(self) -> f64 {
        let h = self.c + self.big - self.wall_top();
        PI * self.r * self.r * (self.wall_top() - self.v0)
            + PI * h * h * 3.0f64.mul_add(self.big, -h) / 3.0
    }

    /// Axial centroid in sketch coordinates.
    fn centroid(self) -> f64 {
        let top = self.wall_top();
        let wall = PI * self.r * self.r * (top - self.v0);
        let h = self.c + self.big - top;
        let cap = PI * h * h * 3.0f64.mul_add(self.big, -h) / 3.0;
        let above =
            3.0 * (2.0f64.mul_add(self.big, -h)).powi(2) / (4.0 * 3.0f64.mul_add(self.big, -h));
        (wall * 0.5 * (self.v0 + top) + cap * (self.c + above)) / (wall + cap)
    }
}

/// The adapter's sketch: lines and an arc of the circle in the frame's
/// plane, the arc's trim rising with its stored parameter.
fn profile_face(t: &mut Topology, f: Frame, p: Capped, flip: bool) -> FaceId {
    let s = if flip { -1.0 } else { 1.0 };
    let top = p.wall_top();
    let start = (top - p.c).atan2(p.r);
    let pole = p.c + p.big;
    let at = |u: f64, v: f64| f.at([u, s * v]);
    let center = at(0.0, p.c);
    let normal = f.x.cross(f.y);
    let (nrm, v_axis, a0) = if flip {
        (-normal, -f.y, start)
    } else {
        (normal, f.y, start)
    };
    let circle = Circle3D::with_axes(center, nrm, p.big, f.x, v_axis).unwrap();
    let on = |a: f64| center + f.x * (p.big * a.cos()) + v_axis * (p.big * a.sin());
    let spans = [
        (at(0.0, p.v0), at(p.r, p.v0), EdgeCurve::Line, None),
        (at(p.r, p.v0), at(p.r, top), EdgeCurve::Line, None),
        (
            on(a0),
            on(PI / 2.0),
            EdgeCurve::Circle(circle),
            Some((a0, PI / 2.0)),
        ),
        (at(0.0, pole), at(0.0, p.v0), EdgeCurve::Line, None),
    ];
    let verts: Vec<_> = spans
        .iter()
        .map(|s| t.add_vertex(Vertex::new(s.0, 1e-7)))
        .collect();
    let edges = spans
        .into_iter()
        .enumerate()
        .map(|(i, (_, _, curve, trim))| {
            let mut e = Edge::with_tolerance(
                verts[i],
                verts[(i + 1) % verts.len()],
                curve,
                trim.map(|_| 1e-7),
            );
            e.set_trim(trim);
            OrientedEdge::new(t.add_edge(e), true)
        })
        .collect();
    let wire = t.add_wire(Wire::new(edges, true).unwrap());
    let (normal, d) = remus_topology::builder::wire_plane(t, wire).unwrap();
    t.add_face(Face::new(wire, vec![], FaceSurface::Plane { normal, d }))
}

fn kinds(t: &Topology, solid: SolidId) -> Vec<&'static str> {
    let mut kinds: Vec<_> = solid_faces(t, solid)
        .unwrap()
        .into_iter()
        .map(|f| t.face(f).unwrap().surface().type_tag())
        .collect();
    kinds.compact_sort_unstable();
    kinds
}

/// The largest coordinate magnitude of the placement: the frame origin and
/// the axis origin.
fn placement(f: Frame, axis_origin: Point3) -> f64 {
    f.origin
        .0
        .iter()
        .chain(axis_origin.0.iter())
        .fold(1.0_f64, |m, x| m.max(x.abs()))
}

/// Whether `result` is the typed refusal to sweep a cap's chord.
fn refused_cap(result: &Result<SolidId, OperationsError>) -> bool {
    matches!(
        result,
        Err(OperationsError::Unsupported { operation: "revolve", reason })
            if reason.contains("spherical cap")
    )
}

/// Revolve about the line through `f.origin + remote · f.y`, then hold the
/// result to the closed form: three analytic faces, volume and centroid,
/// and (when `full`) validation, a closed mesh and a point between the
/// sphere and its chord's cone classified inside (the centroid only with
/// the axis origin within `1e3`). Returns `false` if the
/// exact path declined and the revolve refused; any other outcome fails.
///
/// The mass integrals of a body placed far from the origin, or whose
/// cylinder is framed at a remote axis origin, lose a few digits: they
/// are held to `1e-9` scaled by the placement over `1e3`. A chord cone is
/// 2.4% off.
fn check_or_refuse(f: Frame, p: Capped, flip: bool, sense: f64, remote: f64, full: bool) -> bool {
    let mut t = Topology::new();
    let face = profile_face(&mut t, f, p, flip);
    let axis = f.y * sense;
    let origin = f.origin + f.y * remote;
    let exact = supports_analytic_full_revolution(&t, face, origin, axis).unwrap();
    let result = revolve(&mut t, face, origin, axis, TAU);
    if !exact {
        assert!(refused_cap(&result), "{result:?} at {:?}", f.origin);
        return false;
    }
    let solid = result.unwrap();
    assert_eq!(kinds(&t, solid), ["cylinder", "plane", "sphere"]);
    let g = mass_properties(&t, solid).unwrap();
    let want = p.volume();
    let scale = placement(f, origin);
    assert!(
        (g.mass - want).abs() <= 1e-9 * (scale / 1e3).max(1.0) * want,
        "volume {} against {want} at {:?}",
        g.mass,
        f.origin
    );
    let s = if flip { -1.0 } else { 1.0 };
    let centroid = f.at([0.0, s * p.centroid()]);
    // The first moments of a cylinder framed `1e5` along its axis from the
    // body lose units: their terms of `1e5` per unit area cancel. The body
    // is placed right (its mesh's centroid agrees); `mass_properties` reads
    // it with that error, cap or no cap.
    if remote.abs() <= 1e3 {
        assert!(
            (g.center - centroid).length() <= 1e-9 * scale,
            "centroid {:?} against {centroid:?}",
            g.center
        );
    }
    if full {
        let report = validate_solid(&t, solid).unwrap();
        assert!(report.is_valid(), "{:?}", report.issues);
        let census = edge_census(&tessellate_solid(&t, solid, 0.05).unwrap());
        assert_eq!((census.boundary_edges, census.non_manifold_edges), (0, 0));
        // Inside the sphere, outside the cone over the cap's rim.
        let top = p.wall_top();
        let v = 0.5 * (top + p.c + p.big);
        let u = 0.5 * (p.big * p.big - (v - p.c).powi(2)).sqrt()
            + 0.5 * p.r * (p.c + p.big - v) / (p.c + p.big - top);
        let probe = f.at([u, s * v]);
        assert_eq!(
            classify_point(&t, solid, probe, 1e-3, 1e-7).unwrap(),
            PointClassification::Inside
        );
    }
    true
}

/// Revolve about the frame's own axis: the exact sphere is required.
fn check(f: Frame, p: Capped, flip: bool, sense: f64, full: bool) {
    assert!(check_or_refuse(f, p, flip, sense, 0.0, full));
}

/// The two profiles of the reported failure.
const PROFILES: [Capped; 2] = [
    Capped {
        r: 3.0,
        v0: 1.0,
        c: 9.0,
        big: 4.0,
    },
    Capped {
        r: 4.0,
        v0: 0.0,
        c: 9.0,
        big: 5.0,
    },
];

/// The frame of `faces-past-closing-87c3b6d2dd43bbe9`: sketch x along the
/// frame's x, the axis along its z.
fn reported_frame() -> Frame {
    Frame {
        origin: Point3::new(
            -1.958_613_975_709_818_4,
            -3.160_143_112_112_527,
            -3.549_516_776_265_315,
        ),
        x: Vec3::new(
            0.739_287_141_029_460_8,
            -0.608_429_307_455_516_9,
            -0.288_562_473_197_202_2,
        ),
        y: Vec3::new(
            -0.050_920_821_894_407_44,
            0.376_784_043_099_118_6,
            -0.924_900_456_678_165_6,
        ),
    }
}

/// Deterministic rotations (unit quaternions) and translation directions.
struct Lcg(u64);

impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64 * 2.0 - 1.0
    }

    fn unit(&mut self) -> Vec3 {
        Vec3::new(self.next(), self.next(), self.next())
            .normalize()
            .unwrap()
    }

    fn frame(&mut self, offset: f64) -> Frame {
        let (w, i, j, k) = loop {
            let q = [self.next(), self.next(), self.next(), self.next()];
            let n = q.iter().map(|x| x * x).sum::<f64>().sqrt();
            if n > 0.1 {
                break (q[0] / n, q[1] / n, q[2] / n, q[3] / n);
            }
        };
        let x = Vec3::new(
            1.0 - 2.0 * (j * j + k * k),
            2.0 * (i * j + w * k),
            2.0 * (i * k - w * j),
        );
        let y = Vec3::new(
            2.0 * (i * j - w * k),
            1.0 - 2.0 * (i * i + k * k),
            2.0 * (j * k + w * i),
        );
        let origin = Point3::new(0.0, 0.0, 0.0) + self.unit() * offset;
        Frame { origin, x, y }
    }
}

/// The sketch in the `xz` plane, revolved about `z`, translated by `origin`.
fn upright(origin: Point3) -> Frame {
    Frame {
        origin,
        x: Vec3::new(1.0, 0.0, 0.0),
        y: Vec3::new(0.0, 0.0, 1.0),
    }
}

#[test]
fn reported_frame_keeps_the_spherical_cap() {
    let identity = upright(Point3::new(0.0, 0.0, 0.0));
    for p in PROFILES {
        for f in [identity, reported_frame()] {
            for flip in [false, true] {
                for sense in [1.0, -1.0] {
                    check(f, p, flip, sense, true);
                }
            }
        }
    }
    // The reported case: the same mass as the identity frame.
    let mass = |f: Frame| {
        let mut t = Topology::new();
        let face = profile_face(&mut t, f, PROFILES[0], false);
        let solid = revolve(&mut t, face, f.origin, f.y, TAU).unwrap();
        mass_properties(&t, solid).unwrap().mass
    };
    let placed = mass(reported_frame());
    assert!((placed - 321.447_217_495_321_24).abs() < 1e-9, "{placed}");
    assert!((placed - mass(identity)).abs() < 1e-11);
}

#[test]
fn rotated_and_translated_caps_keep_the_sphere() {
    // From 1e5, 64 ε of a coordinate passes the band tolerance, which then
    // caps the allowance; the cap's residuals stay well within it.
    let mut rng = Lcg(0x5eed_cafe);
    for offset in [0.0, 5.0, 100.0, 1e3, 1e4, 1e5, 1e6] {
        for n in 0..12 {
            let f = rng.frame(offset);
            for p in PROFILES {
                for flip in [false, true] {
                    let sense = if n % 2 == 0 { 1.0 } else { -1.0 };
                    check(f, p, flip, sense, n == 0);
                }
            }
        }
    }
}

/// An axis origin far along the axis from the sketch. The exact plan's
/// chart of the profile, measured from an origin `1e5` away, loses more
/// than the linear tolerance in rotated frames; the plan is read again
/// from the cap centre's foot on the axis, so the cap keeps its sphere in
/// every frame.
#[test]
fn remote_axis_origins_keep_the_sphere_or_refuse() {
    let mut rng = Lcg(0x0a71_5ead);
    for offset in [0.0, 1e5] {
        let frames: Vec<_> =
            std::iter::once(upright(Point3::new(0.0, 0.0, 0.0) + rng.unit() * offset))
                .chain((0..6).map(|_| rng.frame(offset)))
                .collect();
        for (n, f) in frames.into_iter().enumerate() {
            for p in PROFILES {
                for flip in [false, true] {
                    for remote in [1e3, -1e3, 1e5, -1e5] {
                        let sense = if n % 2 == 0 { 1.0 } else { -1.0 };
                        let built = check_or_refuse(f, p, flip, sense, remote, n == 1);
                        assert!(built, "{offset} {remote} frame {n}");
                    }
                }
            }
        }
    }
}

/// Past about 1e7 a coordinate's rounding passes the band tolerance: the
/// cap's centre may read off the axis by more than it allows. Each case
/// keeps the exact sphere or refuses, never sweeps the chord.
#[test]
fn far_placements_keep_the_sphere_or_refuse() {
    let mut rng = Lcg(0xfa4_0ff5);
    for offset in [1e7, 1e8] {
        for n in 0..6 {
            let f = rng.frame(offset);
            for p in PROFILES {
                for flip in [false, true] {
                    let sense = if n % 2 == 0 { 1.0 } else { -1.0 };
                    check_or_refuse(f, p, flip, sense, 0.0, false);
                }
            }
        }
    }
}

/// Axes the centre lies off by more than its placement rounding allows (a
/// parallel axis beside it, in the sketch plane or along its normal, or one
/// tilted about the sketch origin) do not sweep a sphere: the exact path
/// declines them, as before, and they read as no cap rather than an
/// unresolved one. The allowance is `16 ε` of the coordinates (at most the
/// band tolerance), so the offsets tested grow with the placement: each is
/// at least fifty units in the last place of its coordinates.
#[test]
fn nearby_distinct_axes_are_not_caps() {
    let mut rng = Lcg(0xd157_1ac7);
    let mut cases = vec![(reported_frame(), 0.0, vec![1e-12, 1e-11, 1e-10])];
    for _ in 0..3 {
        cases.push((rng.frame(1e4), 0.0, vec![1e-10, 1e-9]));
        cases.push((rng.frame(1e5), 0.0, vec![1e-9, 1e-8]));
    }
    // A remote axis origin, on an upright frame the plan charts exactly.
    for offset in [0.0, 1e5] {
        let origin = Point3::new(0.0, 0.0, 0.0) + rng.unit() * offset;
        cases.push((upright(origin), 1e5, vec![1e-9, 1e-8]));
    }
    for (f, remote, deltas) in cases {
        let normal = f.x.cross(f.y);
        let axis_origin = f.origin + f.y * remote;
        for p in PROFILES {
            let mut t = Topology::new();
            let face = profile_face(&mut t, f, p, false);
            assert!(supports_analytic_full_revolution(&t, face, axis_origin, f.y).unwrap());
            for &delta in &deltas {
                let mut axes: Vec<_> = [f.x, normal]
                    .into_iter()
                    .map(|side| (axis_origin + side * delta, f.y))
                    .collect();
                // A tilt about the sketch origin moves the centre by about
                // ten times `delta`.
                axes.push((f.origin, f.y + f.x * delta));
                for (origin, axis) in axes {
                    assert!(
                        !supports_analytic_full_revolution(&t, face, origin, axis).unwrap(),
                        "offset {delta} at {:?}",
                        f.origin
                    );
                    let mut copy = t.clone();
                    let result = revolve(&mut copy, face, origin, axis, TAU);
                    assert!(!refused_cap(&result), "offset {delta} at {:?}", f.origin);
                }
            }
        }
    }
}

/// Far from the origin an axis offset within the rounding of the
/// coordinates but past the band tolerance cannot be told from a rounded
/// cap: the revolve keeps a sphere or refuses, never sweeps the chord. An
/// offset past that rounding is no cap.
#[test]
fn unresolved_axis_offsets_refuse() {
    let mut rng = Lcg(0x0bad_a715);
    for _ in 0..3 {
        let f = rng.frame(1e7);
        let normal = f.x.cross(f.y);
        for p in PROFILES {
            for (delta, unresolved) in [(1e-8, true), (1e-6, false)] {
                let mut t = Topology::new();
                let face = profile_face(&mut t, f, p, false);
                let origin = f.origin + normal * delta;
                assert!(!supports_analytic_full_revolution(&t, face, origin, f.y).unwrap());
                let result = revolve(&mut t, face, origin, f.y, TAU);
                if unresolved {
                    assert!(
                        refused_cap(&result)
                            || result
                                .as_ref()
                                .is_ok_and(|&solid| kinds(&t, solid).contains(&"sphere")),
                        "{delta}: {result:?}"
                    );
                } else {
                    assert!(!refused_cap(&result), "{delta}: {result:?}");
                }
            }
        }
    }
}

/// The lower boundary of a variant profile, or the curve of its wall.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Variant {
    /// The plain profile: lines and the cap's arc.
    Lines,
    /// The bottom a quarter ellipse from the axis `b` below `v0` up to
    /// the wall's foot: the volume gains a half spheroid.
    Ellipse { b: f64 },
    /// The wall a degree-one spline.
    SplineWall,
}

/// A hole of a variant profile, in sketch coordinates.
#[derive(Clone, Copy, Debug)]
enum Hole {
    /// `[u0, u1] × [w0, w1]`, wound counterclockwise or not.
    Square {
        u: (f64, f64),
        w: (f64, f64),
        ccw: bool,
    },
    /// One whole circle.
    Circle { u: f64, w: f64, radius: f64 },
}

impl Hole {
    /// The volume of its full turn.
    fn volume(self) -> f64 {
        match self {
            Self::Square { u, w, .. } => PI * (u.1 * u.1 - u.0 * u.0) * (w.1 - w.0),
            Self::Circle { u, radius, .. } => 2.0 * PI * PI * u * radius * radius,
        }
    }

    /// A point inside it, in sketch coordinates.
    fn inside(self) -> [f64; 2] {
        match self {
            Self::Square { u, w, .. } => [0.5 * (u.0 + u.1), 0.5 * (w.0 + w.1)],
            Self::Circle { u, w, .. } => [u, w],
        }
    }
}

/// A wire's span: its start point, its curve and its trim.
type Span = (Point3, EdgeCurve, Option<(f64, f64)>);

/// Add a closed wire through `spans`.
fn closed_wire(t: &mut Topology, spans: Vec<Span>) -> remus_topology::wire::WireId {
    let verts: Vec<_> = spans
        .iter()
        .map(|s| t.add_vertex(Vertex::new(s.0, 1e-7)))
        .collect();
    let edges = spans
        .into_iter()
        .enumerate()
        .map(|(i, (_, curve, trim))| {
            let mut e = Edge::with_tolerance(
                verts[i],
                verts[(i + 1) % verts.len()],
                curve,
                trim.map(|_| 1e-7),
            );
            e.set_trim(trim);
            OrientedEdge::new(t.add_edge(e), true)
        })
        .collect();
    t.add_wire(Wire::new(edges, true).unwrap())
}

/// [`profile_face`] with its bottom or wall replaced by `variant` and
/// `holes` cut from it.
fn variant_face(
    t: &mut Topology,
    f: Frame,
    p: Capped,
    flip: bool,
    variant: Variant,
    holes: &[Hole],
) -> FaceId {
    let s = if flip { -1.0 } else { 1.0 };
    let top = p.wall_top();
    let start = (top - p.c).atan2(p.r);
    let pole = p.c + p.big;
    let at = |u: f64, v: f64| f.at([u, s * v]);
    let normal = f.x.cross(f.y);
    let (nrm, v_axis) = if flip { (-normal, -f.y) } else { (normal, f.y) };
    let center = at(0.0, p.c);
    let circle = Circle3D::with_axes(center, nrm, p.big, f.x, v_axis).unwrap();
    let mut spans = Vec::new();
    match variant {
        Variant::Ellipse { b } => {
            let ellipse =
                remus_math::curves::Ellipse3D::with_axes(at(0.0, p.v0), nrm, p.r, b, f.x, v_axis)
                    .unwrap();
            spans.push((
                ellipse.evaluate(-PI / 2.0),
                EdgeCurve::Ellipse(ellipse),
                Some((-PI / 2.0, 0.0)),
            ));
        }
        Variant::Lines | Variant::SplineWall => {
            spans.push((at(0.0, p.v0), EdgeCurve::Line, None));
        }
    }
    if variant == Variant::SplineWall {
        let wall = remus_math::nurbs::curve::NurbsCurve::new(
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![at(p.r, p.v0), at(p.r, top)],
            vec![1.0, 1.0],
        )
        .unwrap();
        spans.push((at(p.r, p.v0), EdgeCurve::NurbsCurve(wall), Some((0.0, 1.0))));
    } else {
        spans.push((at(p.r, p.v0), EdgeCurve::Line, None));
    }
    spans.push((
        circle.evaluate(start),
        EdgeCurve::Circle(circle),
        Some((start, PI / 2.0)),
    ));
    spans.push((at(0.0, pole), EdgeCurve::Line, None));
    let outer = closed_wire(t, spans);
    let inner = holes
        .iter()
        .map(|&hole| match hole {
            Hole::Square { u, w, ccw } => {
                let mut corners = vec![at(u.0, w.0), at(u.1, w.0), at(u.1, w.1), at(u.0, w.1)];
                if !ccw {
                    corners.reverse();
                }
                closed_wire(
                    t,
                    corners
                        .into_iter()
                        .map(|c| (c, EdgeCurve::Line, None))
                        .collect(),
                )
            }
            Hole::Circle { u, w, radius } => {
                let c = Circle3D::with_axes(at(u, w), nrm, radius, f.x, v_axis).unwrap();
                let v = t.add_vertex(Vertex::new(c.evaluate(0.0), 1e-7));
                let mut e = Edge::with_tolerance(v, v, EdgeCurve::Circle(c), Some(1e-7));
                e.set_trim(Some((0.0, TAU)));
                let e = t.add_edge(e);
                t.add_wire(Wire::new(vec![OrientedEdge::new(e, true)], true).unwrap())
            }
        })
        .collect();
    let (normal, d) = remus_topology::builder::wire_plane(t, outer).unwrap();
    t.add_face(Face::new(outer, inner, FaceSurface::Plane { normal, d }))
}

/// `p` rotated by `angle` about the line through `origin` along unit `axis`.
fn rotated(p: Point3, origin: Point3, axis: Vec3, angle: f64) -> Point3 {
    let v = p - origin;
    let (s, c) = angle.sin_cos();
    origin + v * c + axis.cross(v) * s + axis * (axis.dot(v) * (1.0 - c))
}

/// A sketch point inside the dome, between the sphere and the cone over
/// the cap's rim.
fn dome_probe(p: Capped) -> [f64; 2] {
    let top = p.wall_top();
    let v = 0.5 * (top + p.c + p.big);
    let u = 0.5 * (p.big * p.big - (v - p.c).powi(2)).sqrt()
        + 0.5 * p.r * (p.c + p.big - v) / (p.c + p.big - top);
    [u, v]
}

/// Revolve a variant profile by `angle` about the frame's axis (its sense
/// `sense`) and hold the result to the closed form: the volume, a closed and valid mesh, material in the dome and
/// none in the holes. `refusable` lets the revolve refuse to sweep the
/// cap's chord instead; returns whether it built.
#[allow(clippy::too_many_arguments)]
fn check_variant(
    f: Frame,
    p: Capped,
    flip: bool,
    sense: f64,
    angle: f64,
    variant: Variant,
    holes: &[Hole],
    refusable: bool,
) -> bool {
    let mut t = Topology::new();
    let face = variant_face(&mut t, f, p, flip, variant, holes);
    let axis = f.y * sense;
    let result = revolve(&mut t, face, f.origin, axis, angle);
    if result.is_err() {
        assert!(
            refusable && refused_cap(&result),
            "{variant:?} {holes:?} {angle} at {:?}: {result:?}",
            f.origin
        );
        return false;
    }
    let solid = result.unwrap();
    let kinds = kinds(&t, solid);
    assert!(kinds.contains(&"sphere"), "{kinds:?}");
    let mut want = p.volume() - holes.iter().map(|h| h.volume()).sum::<f64>();
    if let Variant::Ellipse { b } = variant {
        want += 2.0 / 3.0 * PI * p.r * p.r * b;
    }
    want *= angle / TAU;
    let g = mass_properties(&t, solid).unwrap();
    let scale = placement(f, f.origin);
    let tight = 1e-9 * (scale / 1e3).max(1.0);
    // The volume integral reads a sphere face trimmed by meridians on its
    // exact `(u, v)` polygon only while the coordinates' rounding passes its
    // certificate; placed farther out it samples the trim and reads up to
    // `2e-8` low. Its area and sphere are held exactly below. Past `1e6`
    // the sampled reading strays further (`7.8e-6` in volume and `1.1e-5`
    // in area at `1e7`, where the mesh agrees with the body built at the
    // origin to `1e-9`); a chord cone is 2.4% off, and the dome probe and
    // the sphere's centre and radius still hold the body exactly.
    let sampled = angle < TAU && scale > 1e6;
    let allowance = if sampled {
        5e-5
    } else if angle < TAU && scale > 1e2 {
        5e-8
    } else {
        tight
    };
    assert!(
        (g.mass - want).abs() <= allowance * want,
        "{variant:?} {holes:?} {angle}: volume {} against {want} at {:?}",
        g.mass,
        f.origin
    );
    // Every sphere face lies on the cap's sphere, and together they cover
    // the swept part of the cap: `angle · R · h`.
    let s = if flip { -1.0 } else { 1.0 };
    let centre = f.at([0.0, s * p.c]);
    let mut area = 0.0;
    for fc in solid_faces(&t, solid).unwrap() {
        if let FaceSurface::Sphere(sphere) = t.face(fc).unwrap().surface() {
            assert!(
                (sphere.center() - centre).length() <= 1e-12 * scale
                    && (sphere.radius() - p.big).abs() <= 1e-12 * p.big,
                "{variant:?} {angle}: sphere {sphere:?} at {:?}",
                f.origin
            );
            area += remus_operations::measure::face_area(&t, fc, 0.01).unwrap();
        }
    }
    let cap = angle * p.big * (p.c + p.big - p.wall_top());
    assert!(
        (area - cap).abs() <= if sampled { allowance } else { tight } * cap,
        "{variant:?} {angle}: cap area {area} against {cap} at {:?}",
        f.origin
    );
    let report = validate_solid(&t, solid).unwrap();
    assert!(report.is_valid(), "{:?}", report.issues);
    let census = edge_census(&tessellate_solid(&t, solid, 0.05).unwrap());
    assert_eq!(
        (census.boundary_edges, census.non_manifold_edges),
        (0, 0),
        "{variant:?} {holes:?} {angle} {flip} {sense} at {:?}",
        f.origin
    );
    let unit = axis.normalize().unwrap();
    let at = |q: [f64; 2]| rotated(f.at([q[0], s * q[1]]), f.origin, unit, 0.5 * angle);
    assert_eq!(
        classify_point(&t, solid, at(dome_probe(p)), 1e-3, 1e-7).unwrap(),
        PointClassification::Inside
    );
    for hole in holes {
        assert_eq!(
            classify_point(&t, solid, at(hole.inside()), 1e-3, 1e-7).unwrap(),
            PointClassification::Outside,
            "{hole:?}"
        );
    }
    true
}

/// Frames for the variant checks: upright, the reported one, rotated and
/// translated.
fn variant_frames(seed: u64) -> Vec<Frame> {
    let mut rng = Lcg(seed);
    let mut frames = vec![upright(Point3::new(0.0, 0.0, 0.0)), reported_frame()];
    for offset in [5.0, 1e3, 1e5] {
        frames.push(rng.frame(offset));
    }
    frames
}

/// Holes in the cylinder below the cap, both windings, and a whole circle.
const HOLES: [Hole; 3] = [
    Hole::Square {
        u: (1.0, 2.0),
        w: (3.0, 5.0),
        ccw: true,
    },
    Hole::Square {
        u: (0.5, 2.5),
        w: (2.0, 3.0),
        ccw: false,
    },
    Hole::Circle {
        u: 1.5,
        w: 7.0,
        radius: 0.5,
    },
];

/// A capped cylinder with holes, revolved a full turn: the cap keeps its
/// sphere, each hole becomes a cavity.
#[test]
fn holed_caps_keep_the_sphere() {
    for (n, f) in variant_frames(0x401e_d0c5).into_iter().enumerate() {
        for p in PROFILES {
            for flip in [false, true] {
                let sense = if n % 2 == 0 { 1.0 } else { -1.0 };
                for hole in HOLES {
                    assert!(check_variant(
                        f,
                        p,
                        flip,
                        sense,
                        TAU,
                        Variant::Lines,
                        &[hole],
                        false
                    ));
                }
                assert!(check_variant(
                    f,
                    p,
                    flip,
                    -sense,
                    TAU,
                    Variant::Lines,
                    &[HOLES[0], HOLES[2]],
                    false
                ));
            }
        }
    }
}

/// A capped cylinder revolved part of a turn, either way about its axis:
/// every ring keeps the cap's meridian and the band between two rings its
/// sphere.
#[test]
fn partial_turns_keep_the_sphere() {
    for (n, f) in variant_frames(0x9a27_1a15).into_iter().enumerate() {
        for p in PROFILES {
            for flip in [false, true] {
                for sense in [1.0, -1.0] {
                    for angle in [PI, 0.3, PI / 2.0, 1.5 * PI] {
                        assert!(check_variant(
                            f,
                            p,
                            flip,
                            sense,
                            angle,
                            Variant::Lines,
                            &[],
                            false
                        ));
                    }
                }
                let sense = if n % 2 == 0 { 1.0 } else { -1.0 };
                assert!(check_variant(
                    f,
                    p,
                    flip,
                    sense,
                    PI,
                    Variant::Lines,
                    &[HOLES[0]],
                    false
                ));
            }
        }
    }
}

/// A profile mixing the cap with an ellipse or a spline, which no exact
/// path builds: a full or partial turn keeps the sphere or refuses, never
/// sweeps the cap's chord.
#[test]
fn mixed_profiles_keep_the_sphere_or_refuse() {
    for (n, f) in variant_frames(0x00e1_15e5).into_iter().enumerate() {
        for p in PROFILES {
            for flip in [false, true] {
                let sense = if n % 2 == 0 { 1.0 } else { -1.0 };
                for variant in [Variant::Ellipse { b: 1.5 }, Variant::SplineWall] {
                    for angle in [TAU, PI] {
                        check_variant(f, p, flip, sense, angle, variant, &[], true);
                    }
                    check_variant(f, p, flip, sense, TAU, variant, &[HOLES[0]], true);
                }
            }
        }
    }
}

/// Rotated frames `1e7` out, past [`variant_frames`]: a partial turn, a
/// full turn with a circular hole and a partial turn with one keep the
/// verified sphere, or refuse to sweep the cap's chord, never sweep it.
/// There `64 ε` of a coordinate passes the band tolerance, so whether a
/// cap reads certified or unresolved depends on its residuals. These paths
/// read the pole the arc evaluates rather than its vertex, which can land
/// past the band tolerance where the vertex does not (`1.04e-9` against
/// `8.8e-10`), so each may refuse where the plain full turn builds; each
/// must build in some of these frames.
#[test]
fn far_rotated_variants_keep_the_sphere_or_refuse() {
    let mut rng = Lcg(0xfa4_7a71);
    let cases = [(PI, None), (TAU, Some(HOLES[2])), (PI, Some(HOLES[2]))];
    let mut built = [0; 3];
    for n in 0..4 {
        let f = rng.frame(1e7);
        for p in PROFILES {
            for flip in [false, true] {
                let sense = if n % 2 == 0 { 1.0 } else { -1.0 };
                for (count, (angle, hole)) in built.iter_mut().zip(cases) {
                    let holes: Vec<_> = hole.into_iter().collect();
                    *count += usize::from(check_variant(
                        f,
                        p,
                        flip,
                        sense,
                        angle,
                        Variant::Lines,
                        &holes,
                        true,
                    ));
                }
            }
        }
    }
    assert!(built.iter().all(|&n| n > 0), "built {built:?} of 16 each");
}

/// A spherical meridian that is no cap: a band between two latitudes on
/// one side of the axis, or a half turn from pole to pole.
#[derive(Clone, Copy, Debug)]
enum Meridian {
    /// The zone between sketch heights `lo` and `hi`.
    Band { lo: f64, hi: f64 },
    /// The whole half disk.
    HalfTurn,
}

/// The sphere of the [`Meridian`] profiles: centre height and radius.
const BALL: (f64, f64) = (9.0, 4.0);

impl Meridian {
    /// Its sketch heights from bottom to top.
    fn heights(self) -> (f64, f64) {
        match self {
            Self::Band { lo, hi } => (lo, hi),
            Self::HalfTurn => (BALL.0 - BALL.1, BALL.0 + BALL.1),
        }
    }

    /// The volume of its full turn: the zone of the ball between its heights.
    fn volume(self) -> f64 {
        let (c, r) = BALL;
        let (lo, hi) = self.heights();
        let g = |z: f64| PI * (r * r * (z - c) - (z - c).powi(3) / 3.0);
        g(hi) - g(lo)
    }

    /// The angles of its arc on the circle.
    fn angles(self) -> (f64, f64) {
        let (c, r) = BALL;
        let (lo, hi) = self.heights();
        (((lo - c) / r).asin(), ((hi - c) / r).asin())
    }
}

/// The profile of `m`: the arc and, for a band, its two latitudes' radii
/// and the axis between them.
fn meridian_face(t: &mut Topology, f: Frame, m: Meridian) -> FaceId {
    let (c, r) = BALL;
    let at = |u: f64, v: f64| f.at([u, v]);
    let circle = Circle3D::with_axes(at(0.0, c), f.x.cross(f.y), r, f.x, f.y).unwrap();
    let (a0, a1) = m.angles();
    let (s0, s1) = (circle.evaluate(a0), circle.evaluate(a1));
    let arc = (s0, EdgeCurve::Circle(circle), Some((a0, a1)));
    let spans = match m {
        Meridian::HalfTurn => vec![arc, (at(0.0, c + r), EdgeCurve::Line, None)],
        Meridian::Band { lo, hi } => vec![
            (at(0.0, lo), EdgeCurve::Line, None),
            arc,
            (s1, EdgeCurve::Line, None),
            (at(0.0, hi), EdgeCurve::Line, None),
        ],
    };
    let wire = closed_wire(t, spans);
    let (normal, d) = remus_topology::builder::wire_plane(t, wire).unwrap();
    t.add_face(Face::new(wire, vec![], FaceSurface::Plane { normal, d }))
}

/// Revolve `m` by `angle` about the frame's axis. A built solid is held to
/// the closed form: its volume, sphere faces on the ball, validation, a
/// closed mesh and material between the arc and its chord (half way round
/// the sweep). Returns whether it built; a refusal must be the typed
/// refusal to sweep the chord.
fn check_meridian(f: Frame, m: Meridian, sense: f64, angle: f64) -> bool {
    let mut t = Topology::new();
    let face = meridian_face(&mut t, f, m);
    let axis = f.y * sense;
    let result = revolve(&mut t, face, f.origin, axis, angle);
    if result.is_err() {
        assert!(
            refused_cap(&result),
            "{m:?} {angle} at {:?}: {result:?}",
            f.origin
        );
        return false;
    }
    let solid = result.unwrap();
    let (c, r) = BALL;
    let scale = placement(f, f.origin);
    let want = m.volume() * angle / TAU;
    let g = mass_properties(&t, solid).unwrap();
    // A sphere face between two latitudes and two meridians, placed far
    // from the origin, is read on its sampled trim: its area and volume
    // read about `2.7e-5` and `1.7e-5` high (the mesh agrees with the body
    // at the origin). A chord sweeps 30% (band) or all (half turn) less.
    let allowance = if angle < TAU && scale > 1e2 {
        5e-5
    } else {
        1e-9 * (scale / 1e3).max(1.0)
    };
    assert!(
        (g.mass - want).abs() <= allowance * want,
        "{m:?} {angle}: volume {} against {want} at {:?}",
        g.mass,
        f.origin
    );
    let centre = f.at([0.0, c]);
    let mut spheres = 0;
    for fc in solid_faces(&t, solid).unwrap() {
        if let FaceSurface::Sphere(sphere) = t.face(fc).unwrap().surface() {
            spheres += 1;
            assert!(
                (sphere.center() - centre).length() <= 1e-12 * scale
                    && (sphere.radius() - r).abs() <= 1e-12 * r,
                "{m:?} {angle}: sphere {sphere:?} at {:?}",
                f.origin
            );
        }
    }
    // Only the full half turn may be swept as the exact rational segment.
    assert!(
        spheres > 0 || (angle >= TAU && matches!(m, Meridian::HalfTurn)),
        "{m:?} {angle}: {:?}",
        kinds(&t, solid)
    );
    let report = validate_solid(&t, solid).unwrap();
    assert!(report.is_valid(), "{:?}", report.issues);
    let census = edge_census(&tessellate_solid(&t, solid, 0.05).unwrap());
    assert_eq!((census.boundary_edges, census.non_manifold_edges), (0, 0));
    let (a0, a1) = m.angles();
    let mid = 0.5 * (a0 + a1);
    let probe = f.at([0.99 * r * mid.cos(), c + 0.99 * r * mid.sin()]);
    let unit = axis.normalize().unwrap();
    assert_eq!(
        classify_point(
            &t,
            solid,
            rotated(probe, f.origin, unit, 0.5 * angle),
            1e-3,
            1e-7
        )
        .unwrap(),
        PointClassification::Inside,
        "{m:?} {angle} at {:?}",
        f.origin
    );
    true
}

/// Bands and half turns demand exact centre incidence. Upright frames,
/// near and `1e7` out, keep the sphere; in a rotated frame the centre is
/// rounded off the axis, where the exact paths decline, and the revolve
/// refuses rather than sweep the arc's chord (a ruled band 30% short, or a
/// half disk swept to nothing).
#[test]
fn rotated_bands_and_half_turns_keep_the_sphere_or_refuse() {
    let meridians = [Meridian::Band { lo: 7.0, hi: 12.0 }, Meridian::HalfTurn];
    let mut rng = Lcg(0xba4d_1a75);
    for offset in [0.0, 1e7] {
        let f = upright(Point3::new(0.0, 0.0, 0.0) + rng.unit() * offset);
        for m in meridians {
            for sense in [1.0, -1.0] {
                for angle in [PI, 0.3, TAU] {
                    assert!(
                        check_meridian(f, m, sense, angle),
                        "{m:?} {angle} at {offset}"
                    );
                }
            }
        }
    }
    for offset in [0.0, 1e5, 1e7] {
        for n in 0..3 {
            let f = rng.frame(offset);
            let sense = if n % 2 == 0 { 1.0 } else { -1.0 };
            for m in meridians {
                for angle in [PI, TAU] {
                    check_meridian(f, m, sense, angle);
                }
            }
        }
    }
}

/// A profile of a large sphere, in sketch coordinates: the arc of the
/// circle centred `(0, c)` of radius `r` from angle `a0` to `a1`, closed
/// from the arc's end through `corners` back to its start, less square
/// `holes` (`[u0, w0, u1, w1]`).
#[derive(Clone, Debug)]
struct Large {
    name: &'static str,
    c: f64,
    r: f64,
    a0: f64,
    a1: f64,
    corners: Vec<[f64; 2]>,
    holes: Vec<[f64; 4]>,
    /// The volume of its full turn.
    volume: f64,
}

impl Large {
    /// [`Capped`]'s first profile scaled by `s`: a sphere of radius `4 s`.
    fn cap(s: f64) -> Self {
        let p = Capped {
            r: 3.0 * s,
            v0: s,
            c: 9.0 * s,
            big: 4.0 * s,
        };
        Self {
            name: "cap",
            c: p.c,
            r: p.big,
            a0: (p.wall_top() - p.c).atan2(p.r),
            a1: PI / 2.0,
            corners: vec![[0.0, p.v0], [p.r, p.v0]],
            holes: Vec::new(),
            volume: p.volume(),
        }
    }

    /// The [`Meridian`] band scaled by `s`, with `holes` square holes.
    fn band(s: f64, holed: bool) -> Self {
        let m = Meridian::Band { lo: 7.0, hi: 12.0 };
        let (a0, a1) = m.angles();
        let mut band = Self {
            name: "band",
            c: BALL.0 * s,
            r: BALL.1 * s,
            a0,
            a1,
            corners: vec![[0.0, 12.0 * s], [0.0, 7.0 * s]],
            holes: Vec::new(),
            volume: m.volume() * s.powi(3),
        };
        if holed {
            band.name = "holed band";
            band.holes.push([0.5 * s, 8.0 * s, 1.5 * s, 10.0 * s]);
            band.volume -= PI * (1.5f64.powi(2) - 0.5f64.powi(2)) * 2.0 * s.powi(3);
        }
        band
    }

    /// The [`Meridian`] half turn scaled by `s`.
    fn half(s: f64) -> Self {
        let (a0, a1) = Meridian::HalfTurn.angles();
        Self {
            name: "half turn",
            c: BALL.0 * s,
            r: BALL.1 * s,
            a0,
            a1,
            corners: Vec::new(),
            holes: Vec::new(),
            volume: Meridian::HalfTurn.volume() * s.powi(3),
        }
    }
}

/// The circle frame of a [`Large`] profile: the sketch's axes, with `v`
/// tilted out of the sketch plane by `tilt` (the arc's plane then misses
/// the axis by `tilt` radians) and `u` stretched by `stretch`.
#[derive(Clone, Copy, Debug)]
struct Skew {
    tilt: f64,
    stretch: f64,
}

const SQUARE: Skew = Skew {
    tilt: 0.0,
    stretch: 0.0,
};

fn large_face(t: &mut Topology, f: Frame, l: &Large, skew: Skew) -> FaceId {
    let u = f.x * (1.0 + skew.stretch);
    let v = f.y + f.x.cross(f.y) * skew.tilt;
    let circle = Circle3D::with_axes(f.at([0.0, l.c]), u.cross(v), l.r, u, v).unwrap();
    let (start, end) = (circle.evaluate(l.a0), circle.evaluate(l.a1));
    let mut spans = vec![
        (start, EdgeCurve::Circle(circle), Some((l.a0, l.a1))),
        (end, EdgeCurve::Line, None),
    ];
    spans.extend(l.corners.iter().map(|&q| (f.at(q), EdgeCurve::Line, None)));
    let outer = closed_wire(t, spans);
    let holes = l
        .holes
        .iter()
        .map(|h| {
            let corners = [[h[0], h[1]], [h[2], h[1]], [h[2], h[3]], [h[0], h[3]]];
            closed_wire(
                t,
                corners
                    .into_iter()
                    .map(|q| (f.at(q), EdgeCurve::Line, None))
                    .collect(),
            )
        })
        .collect();
    let (normal, d) = remus_topology::builder::wire_plane(t, outer).unwrap();
    t.add_face(Face::new(outer, holes, FaceSurface::Plane { normal, d }))
}

/// Revolve `l` by `angle` about the frame's axis (sense `sense`). A
/// refusal must be the typed refusal to sweep the chord; returns `false`.
/// A built solid holds the exact sphere: its centre within `64 ε` of the
/// largest coordinate of the sketch's, its radius within `4 ε`; its
/// volume; validation; a closed mesh; material between the arc and its
/// chord (where a chord's sweep has none) and none in the holes, half way
/// round the sweep. Mesh and classification run at a thousandth of the
/// radius, the scale of the part.
fn check_large(f: Frame, l: &Large, skew: Skew, sense: f64, angle: f64) -> bool {
    let mut t = Topology::new();
    let face = large_face(&mut t, f, l, skew);
    let axis = f.y * sense;
    let result = revolve(&mut t, face, f.origin, axis, angle);
    let Ok(solid) = result else {
        assert!(
            refused_cap(&result),
            "{} {angle} {skew:?} at {:?}: {result:?}",
            l.name,
            f.origin
        );
        return false;
    };
    let centre = f.at([0.0, l.c]);
    let reach = largest_coordinate(&[centre, f.origin]).max(l.r);
    let mut spheres = 0;
    for fc in solid_faces(&t, solid).unwrap() {
        if let FaceSurface::Sphere(sphere) = t.face(fc).unwrap().surface() {
            spheres += 1;
            assert!(
                (sphere.center() - centre).length() <= 64.0 * f64::EPSILON * reach
                    && (sphere.radius() - l.r).abs() <= 4.0 * f64::EPSILON * l.r,
                "{} {angle}: sphere {sphere:?} against {centre:?} at {:?}",
                l.name,
                f.origin
            );
        }
    }
    // Only the full half turn may be swept as the exact rational segment.
    assert!(
        spheres > 0 || (angle >= TAU && l.name == "half turn"),
        "{} {angle} {skew:?} swept the chord: {:?} at {:?}",
        l.name,
        kinds(&t, solid),
        f.origin
    );
    // A chord cone is 2.4% short, a ruled band 30%.
    let want = l.volume * angle / TAU;
    let g = mass_properties(&t, solid).unwrap();
    assert!(
        (g.mass - want).abs() <= 1e-12 * want,
        "{} {angle}: volume {} against {want} at {:?}",
        l.name,
        g.mass,
        f.origin
    );
    let report = validate_solid(&t, solid).unwrap();
    assert!(report.is_valid(), "{} {angle}: {:?}", l.name, report.issues);
    let deflection = 1e-3 * l.r;
    let census = edge_census(&tessellate_solid(&t, solid, deflection).unwrap());
    assert_eq!(
        (census.boundary_edges, census.non_manifold_edges),
        (0, 0),
        "{} {angle}",
        l.name
    );
    let unit = axis.normalize().unwrap();
    let at = |q: [f64; 2]| rotated(f.at(q), f.origin, unit, 0.5 * angle);
    let mid = 0.5 * (l.a0 + l.a1);
    let dome = at([
        0.99 * l.r * mid.cos(),
        0.99f64.mul_add(l.r * mid.sin(), l.c),
    ]);
    let tol = 1e-7 * reach;
    assert_eq!(
        classify_point(&t, solid, dome, deflection, tol).unwrap(),
        PointClassification::Inside,
        "{} {angle} at {:?}",
        l.name,
        f.origin
    );
    for h in &l.holes {
        let inside = at([0.5 * (h[0] + h[2]), 0.5 * (h[1] + h[3])]);
        assert_eq!(
            classify_point(&t, solid, inside, deflection, tol).unwrap(),
            PointClassification::Outside,
            "{} {angle} hole at {:?}",
            l.name,
            f.origin
        );
    }
    true
}

/// The largest coordinate magnitude of `points`.
fn largest_coordinate(points: &[Point3]) -> f64 {
    points
        .iter()
        .flat_map(|p| p.0)
        .fold(0.0_f64, |m, x| m.max(x.abs()))
}

/// Sketch scales giving spheres of radius `1e6`, `4e6` and `1e7`.
const LARGE_SCALES: [f64; 3] = [2.5e5, 1e6, 2.5e6];

/// The large profiles at scale `s`: a cap, a band, a half turn and a band
/// with a square hole.
fn large_profiles(s: f64) -> [Large; 4] {
    [
        Large::cap(s),
        Large::band(s, false),
        Large::half(s),
        Large::band(s, true),
    ]
}

/// A sphere of radius `1e6` to `1e7` in a rotated frame. The frame's own
/// rounding (a few units in the last place of its unit axes) moves the arc
/// by a few `ε` of the radius: past the band tolerance (`1e-9`) but within
/// `64 ε` of the radius, so the arc cannot be told from a meridian. Caps,
/// bands, half turns and a holed band, full and short partial turns, keep
/// the verified sphere or refuse, and never sweep the chord (a cone 2.4%
/// short, a ruled band 30% short, a half disk swept to nothing), as bands,
/// half turns and some caps did. Some cases of each outcome occur.
#[test]
fn large_rotated_spheres_keep_the_sphere_or_refuse() {
    let mut rng = Lcg(0x1a26_e5ad);
    let (mut built, mut refused) = (0, 0);
    for s in LARGE_SCALES {
        let profiles = large_profiles(s);
        for n in 0..3 {
            let f = rng.frame(0.0);
            let sense = if n % 2 == 0 { 1.0 } else { -1.0 };
            for l in &profiles {
                for angle in [TAU, 0.3] {
                    if check_large(f, l, SQUARE, sense, angle) {
                        built += 1;
                    } else {
                        refused += 1;
                    }
                }
            }
        }
    }
    assert!(built > 0 && refused > 0, "built {built}, refused {refused}");
}

/// The same spheres in the sketch's own upright frame, at the origin and
/// `1e7` out, where the frame is exact: every profile, full and partial,
/// keeps its sphere at its centre and radius.
#[test]
fn large_upright_spheres_keep_the_sphere() {
    let mut rng = Lcg(0x0b19_5fe7);
    for s in LARGE_SCALES {
        for offset in [0.0, 1e7] {
            let f = upright(Point3::new(0.0, 0.0, 0.0) + rng.unit() * offset);
            for l in &large_profiles(s) {
                for sense in [1.0, -1.0] {
                    for angle in [TAU, 0.3] {
                        assert!(
                            check_large(f, l, SQUARE, sense, angle),
                            "{} {angle} at {:?}",
                            l.name,
                            f.origin
                        );
                    }
                }
            }
        }
    }
}

/// A sphere of radius `1e6`, upright at the origin, whose arc's frame
/// departs from the sketch's by a set amount. Its plane tilted off the
/// axis by `2 ε` (within the band tolerance) keeps the sphere; by `8 ε`
/// (past it, within `64 ε`) it is unresolved and every profile refuses,
/// where the chord was swept before; by `3e-14` (past `64 ε`) it holds no
/// meridian and is swept as before. A band's or a partial half turn's
/// `u` axis stretched by `8 ε` refuses likewise, where the chord was swept
/// before, and by `3e-14` is swept as before.
#[test]
fn large_sphere_frame_residuals_are_read_against_their_rounding() {
    let f = upright(Point3::new(0.0, 0.0, 0.0));
    let eps = f64::EPSILON;
    let tilt = |tilt| Skew { tilt, stretch: 0.0 };
    let stretch = |stretch| Skew { tilt: 0.0, stretch };
    let refuses = |l: &Large, skew: Skew, angle: f64| {
        let mut t = Topology::new();
        let face = large_face(&mut t, f, l, skew);
        refused_cap(&revolve(&mut t, face, f.origin, f.y, angle))
    };
    for l in &large_profiles(LARGE_SCALES[0]) {
        for angle in [TAU, 0.3] {
            let what = format!("{} {angle}", l.name);
            assert!(check_large(f, l, tilt(2.0 * eps), 1.0, angle), "{what}");
            assert!(refuses(l, tilt(8.0 * eps), angle), "{what}");
            assert!(!refuses(l, tilt(3e-14), angle), "{what}");
            // Caps have a dedicated stretch test below. A full half turn
            // sweeps the exact rational segment of the arc as stored.
            if l.name != "cap" && (l.name != "half turn" || angle < TAU) {
                assert!(refuses(l, stretch(8.0 * eps), angle), "{what}");
                assert!(!refuses(l, stretch(3e-14), angle), "{what}");
            }
        }
    }
}

/// At each radius the in-plane stretch moves a cap's equator beyond
/// the band tolerance, even though its pole and tilt are unchanged.
#[test]
fn large_cap_frame_stretch_refuses_full_and_partial_sweeps() {
    let f = upright(Point3::new(0.0, 0.0, 0.0));
    for s in LARGE_SCALES {
        for angle in [TAU, 0.3] {
            let mut t = Topology::new();
            let skew = Skew {
                tilt: 0.0,
                stretch: 8.0 * f64::EPSILON,
            };
            let face = large_face(&mut t, f, &Large::cap(s), skew);
            let result = revolve(&mut t, face, f.origin, f.y, angle);
            assert!(refused_cap(&result), "scale {s}, angle {angle}: {result:?}");
        }
    }
}
