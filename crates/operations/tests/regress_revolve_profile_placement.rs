//! Where a revolved profile lies, and how its curved edge is stored: planes
//! that miss the axis, splines with kinks and unclamped knots, and an axis
//! given by a point far along it.
//!
//! A profile in the plane `y = 2` turned about `z` was swept as if its plane
//! held the axis, so one on both sides of `x = 0` swept each half through the
//! other and validated with next to no volume. A spline with a corner at a
//! repeated knot swept one patch whose mesh opened along its seams, an
//! unclamped one was refused, and a remote axis point turned a partial solid
//! inside out.
//!
//! Oracle: a plane profile sweeps `θ ∬ |(a × p) · n| dA`, its normal speed
//! over its area, by Green's theorem on the drawn curves. In a plane holding
//! the axis that is Pappus.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_math::curves::{Circle3D, Ellipse3D};
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::classify::{PointClassification, classify_point};
use remus_operations::measure::{mass_properties, solid_volume};
use remus_operations::revolve::revolve;
use remus_operations::tessellate::{edge_census, tessellate_solid_grouped_with_tolerance};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

/// The plane a profile is drawn in: its origin and the ways `x` and `z` run.
#[derive(Clone, Copy)]
struct Plane {
    o: Point3,
    x: Vec3,
    z: Vec3,
}

impl Plane {
    fn at(&self, [x, z]: [f64; 2]) -> Point3 {
        self.o + self.x * x + self.z * z
    }

    fn normal(&self) -> Vec3 {
        self.x.cross(self.z)
    }
}

/// The plane `y = offset`, leaning by `lean` about `x`.
fn plane(offset: f64, lean: f64) -> Plane {
    Plane {
        o: Point3::new(0.0, offset, 0.0),
        x: Vec3::new(1.0, 0.0, 0.0),
        z: Vec3::new(0.0, lean.sin(), lean.cos()),
    }
}

/// A drawn curved edge, run from its first parameter to its second.
#[derive(Clone)]
enum Drawn {
    /// Centre, semi-axes and angles.
    Arc([f64; 2], [f64; 2], [f64; 2]),
    /// Degree, knots, poles, weights and trim.
    Spline(usize, Vec<f64>, Vec<[f64; 2]>, Vec<f64>, [f64; 2]),
    Straight([f64; 2], [f64; 2]),
}

impl Drawn {
    fn curve(&self, on: &Plane) -> (EdgeCurve, Option<(f64, f64)>) {
        match self {
            Self::Arc(c, [a, b], t) => {
                let (c, n) = (on.at(*c), on.normal());
                let curve = if a.to_bits() == b.to_bits() {
                    EdgeCurve::Circle(Circle3D::new_with_ref(c, n, *a, on.x).unwrap())
                } else {
                    EdgeCurve::Ellipse(Ellipse3D::new_with_ref(c, n, *a, *b, on.x).unwrap())
                };
                (curve, Some((t[0], t[1])))
            }
            Self::Spline(p, knots, poles, weights, t) => {
                let poles = poles.iter().map(|&q| on.at(q)).collect();
                let curve = NurbsCurve::new(*p, knots.clone(), poles, weights.clone()).unwrap();
                (EdgeCurve::NurbsCurve(curve), Some((t[0], t[1])))
            }
            Self::Straight(..) => (EdgeCurve::Line, None),
        }
    }

    /// The points `0/n` to `n/n` of the way along each stretch between knots,
    /// in the plane; the two ends for `n = 1`.
    fn points(&self, n: u32) -> Vec<[f64; 2]> {
        let flat = plane(0.0, 0.0);
        let ends = match self {
            Self::Straight(a, b) => [flat.at(*a), flat.at(*b)],
            Self::Arc(..) | Self::Spline(..) => [flat.o; 2],
        };
        let (curve, trim) = self.curve(&flat);
        let (a, b) = trim.unwrap_or((0.0, 1.0));
        let mut stops = vec![a, b];
        if let (Self::Spline(_, knots, ..), true) = (self, n > 1) {
            let inside = |k: &&f64| a.min(b) < **k && **k < a.max(b);
            stops.splice(1..1, knots.iter().filter(inside).copied());
            if b < a {
                stops.sort_by(|x, y| y.total_cmp(x));
            }
        }
        stops
            .windows(2)
            .flat_map(|s| (0..=n).map(|i| (s[1] - s[0]).mul_add(f64::from(i) / f64::from(n), s[0])))
            .map(|t| {
                let p = curve.evaluate_with_endpoints(t, ends[0], ends[1]);
                [p.x(), p.z()]
            })
            .collect()
    }

    fn ends(&self) -> [[f64; 2]; 2] {
        let ends = self.points(1);
        [ends[0], ends[1]]
    }
}

/// `drawn` closed by straight edges through `via`, turned by `sweep`: the
/// body, or the refusal, and the volume it should hold.
fn turned(
    topo: &mut Topology,
    on: &Plane,
    drawn: &Drawn,
    via: &[[f64; 2]],
    (origin, along): (Point3, Vec3),
    sweep: f64,
) -> (Result<SolidId, OperationsError>, f64) {
    let mut corners = drawn.points(1);
    if (on.at(corners[0]) - on.at(corners[1])).length() < 1e-9 {
        corners.pop();
    }
    corners.extend_from_slice(via);
    let vertices: Vec<_> = corners
        .iter()
        .map(|&q| topo.add_vertex(Vertex::new(on.at(q), 1e-7)))
        .collect();
    let n = vertices.len();
    let uses = (0..n)
        .map(|i| {
            let (curve, trim) = if i == 0 {
                drawn.curve(on)
            } else {
                (EdgeCurve::Line, None)
            };
            let mut edge = Edge::new(vertices[i], vertices[(i + 1) % n], curve);
            edge.set_trim(trim);
            OrientedEdge::new(topo.add_edge(edge), true)
        })
        .collect();
    let wire = topo.add_wire(Wire::new(uses, true).unwrap());
    let normal = on.normal();
    let d = normal.dot(on.o - Point3::new(0.0, 0.0, 0.0));
    let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Plane { normal, d }));

    let axis = along.normalize().unwrap();
    let foot = origin + axis * (on.o - origin).dot(axis);
    let speed = |q: [f64; 2]| axis.cross(on.at(q) - foot).dot(normal);
    let mut outline = drawn.points(20_000);
    outline.extend_from_slice(via);
    let swept: f64 = (0..outline.len())
        .map(|i| {
            let (p, q) = (outline[i], outline[(i + 1) % outline.len()]);
            p[0].mul_add(q[1], -(p[1] * q[0])) / 6.0 * (speed(p) + speed(q) + speed([0.0, 0.0]))
        })
        .sum();
    (
        revolve(topo, face, origin, along, sweep),
        swept.abs() * sweep,
    )
}

fn about_z() -> (Point3, Vec3) {
    (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0))
}

/// Builds the body and holds it to its volume, wound outward, with a closed
/// mesh at every deflection.
fn check(
    label: &str,
    on: &Plane,
    drawn: &Drawn,
    via: &[[f64; 2]],
    axis: (Point3, Vec3),
    sweep: f64,
) -> (Topology, SolidId) {
    let label = format!("{label}, turned {sweep}");
    let mut topo = Topology::new();
    let (body, volume) = turned(&mut topo, on, drawn, via, axis, sweep);
    let body = body.unwrap_or_else(|e| panic!("{label}: {e}"));
    hold(&label, &topo, body, volume);
    (topo, body)
}

/// Holds a body to a volume, wound outward, with closed meshes.
fn hold(label: &str, topo: &Topology, body: SolidId, volume: f64) {
    let report = validate_solid(topo, body).unwrap();
    assert!(report.is_valid(), "{label}: {:?}", report.issues);
    let mass = mass_properties(topo, body).unwrap().mass;
    assert!(
        (mass / volume - 1.0).abs() < 1e-7,
        "{label}: mass {mass}, drawn {volume}"
    );
    let read = solid_volume(topo, body, 0.01).unwrap();
    assert!(
        (read / volume - 1.0).abs() < 1e-3,
        "{label}: volume {read}, drawn {volume}"
    );
    for deflection in [0.1, 0.01, 0.002] {
        let (mesh, _) =
            tessellate_solid_grouped_with_tolerance(topo, body, deflection, 0.5).unwrap();
        let census = edge_census(&mesh);
        assert_eq!(
            (census.boundary_edges, census.non_manifold_edges),
            (0, 0),
            "{label}: mesh at {deflection}"
        );
    }
}

fn refused(
    label: &str,
    on: &Plane,
    drawn: &Drawn,
    via: &[[f64; 2]],
    sweep: f64,
) -> OperationsError {
    let mut topo = Topology::new();
    let (body, _) = turned(&mut topo, on, drawn, via, about_z(), sweep);
    assert_eq!(topo.solids().iter().count(), 0, "{label}");
    body.expect_err(label)
}

/// An ellipse in the plane `y = 2`, across `x = 0`: both its halves sweep the
/// shell between `x² + y² = 4` and `4 + 2.25 (1 − z²)`, once each way.
#[test]
fn a_profile_across_the_line_nearest_the_axis_is_refused() {
    let whole = |c: f64, axes: [f64; 2]| Drawn::Arc([c, 0.0], axes, [0.0, TAU]);
    for sweep in [FRAC_PI_2, TAU] {
        for (label, on, drawn) in [
            ("ellipse", plane(2.0, 0.0), whole(0.0, [1.5, 1.0])),
            (
                "ellipse off its middle",
                plane(2.0, 0.0),
                whole(1.4, [1.5, 1.0]),
            ),
            ("circle", plane(2.0, 0.0), whole(0.3, [1.0, 1.0])),
            ("leaning ellipse", plane(1.0, 0.4), whole(1.0, [1.5, 1.0])),
            (
                "ellipse across the axis",
                plane(0.0, 0.0),
                whole(1.0, [1.5, 1.0]),
            ),
            (
                "ellipse square to the axis",
                plane(0.0, FRAC_PI_2),
                whole(2.5, [1.5, 1.0]),
            ),
        ] {
            refused(label, &on, &drawn, &[], sweep);
        }
        let arc = Drawn::Arc([2.0, 0.0], [1.0, 1.0], [-1.0, 1.0]);
        let [from, to] = arc.ends();
        let via = [[-0.5, to[1]], [-0.5, from[1]]];
        refused("arc", &plane(2.0, 0.0), &arc, &via, sweep);
        // Straight sides fold the same way.
        let side = Drawn::Straight([3.0, 0.0], [3.0, 1.0]);
        let via = [[-1.5, 1.0], [-1.5, 0.0]];
        refused("bar", &plane(2.0, 0.0), &side, &via, sweep);
        refused("bar across the axis", &plane(0.0, 0.0), &side, &via, sweep);
    }
}

/// On one side of that line, up to it, the same planes sweep true bodies.
#[test]
fn a_profile_beside_the_axis_plane_holds_its_volume() {
    let whole = |c: f64, axes: [f64; 2]| Drawn::Arc([c, 0.0], axes, [0.0, TAU]);
    for sweep in [FRAC_PI_2, 4.0, TAU] {
        for (label, on, drawn) in [
            (
                "half ellipse",
                plane(2.0, 0.0),
                Drawn::Arc([0.0, 0.0], [1.5, 1.0], [-FRAC_PI_2, FRAC_PI_2]),
            ),
            ("ellipse", plane(2.0, 0.0), whole(2.0, [1.5, 1.0])),
            ("ellipse behind", plane(2.0, 0.0), whole(-2.0, [1.5, 1.0])),
            ("circle", plane(2.0, 0.0), whole(2.0, [1.0, 1.0])),
            ("leaning ellipse", plane(0.0, 0.4), whole(2.5, [1.5, 1.0])),
            ("leaning circle", plane(0.5, 0.4), whole(2.5, [1.0, 1.0])),
        ] {
            check(label, &on, &drawn, &[], about_z(), sweep);
        }
    }
    // `π ∫ 2.25 (1 − z²) dz`, and a point of it the folded body left out.
    let half = Drawn::Arc([0.0, 0.0], [1.5, 1.0], [-FRAC_PI_2, FRAC_PI_2]);
    let (topo, body) = check("half", &plane(2.0, 0.0), &half, &[], about_z(), TAU);
    let mass = mass_properties(&topo, body).unwrap().mass;
    assert!((mass / (3.0 * PI) - 1.0).abs() < 1e-7, "{mass}");
    let p = Point3::new(2.05 * 0.5_f64.cos(), 2.05 * 0.5_f64.sin(), 0.0);
    assert_eq!(
        classify_point(&topo, body, p, 0.01, 1e-7).unwrap(),
        PointClassification::Inside
    );
}

/// The outer side of a band closed at `r = 2`.
fn band(p: usize, knots: &[f64], poles: &[[f64; 2]], weights: &[f64], trim: [f64; 2]) {
    let side = Drawn::Spline(p, knots.to_vec(), poles.to_vec(), weights.to_vec(), trim);
    let [from, to] = side.ends();
    let via = [[2.0, to[1]], [2.0, from[1]]];
    for sweep in [FRAC_PI_2, TAU] {
        let label = format!("degree {p} over {trim:?} of {knots:?}");
        check(&label, &plane(0.0, 0.0), &side, &via, about_z(), sweep);
    }
}

/// A corner at a repeated knot, with the trim ending beside it too.
#[test]
fn a_spline_with_a_corner_keeps_its_mesh_closed() {
    let poles = [[3.0, 0.0], [4.0, 0.5], [3.0, 1.0], [4.0, 1.5], [3.0, 2.0]];
    let knots = [0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0];
    for trim in [
        [0.1, 0.9],
        [0.9, 0.1],
        [0.0, 1.0],
        [0.1, 0.5],
        [0.5 - 1e-13, 0.9],
        [0.5 - 1e-9, 1.0],
        [0.5 - 1e-5, 1.0],
    ] {
        band(2, &knots, &poles, &[1.0, 0.8, 1.0, 0.8, 1.0], trim);
    }
    let polyline = [[3.0, 0.0], [4.0, 0.5], [3.5, 1.5], [3.0, 2.0]];
    let knots = [0.0, 0.0, 1.0, 2.0, 3.0, 3.0];
    band(1, &knots, &polyline, &[1.0; 4], [0.0, 3.0]);
}

/// Unclamped knots, the domain inside them, as a closed periodic spline has.
#[test]
fn an_unclamped_spline_sweeps_its_own_domain() {
    let knots: Vec<f64> = (0..7).map(f64::from).collect();
    let straight = [[3.0, 0.0], [3.0, 1.0], [3.0, 2.0], [3.0, 3.0]];
    for trim in [[2.0, 4.0], [4.0, 2.0], [2.3, 3.6], [3.0, 4.0]] {
        band(2, &knots, &straight, &[1.0; 4], trim);
    }
    let side = Drawn::Spline(2, knots, straight.to_vec(), vec![1.0; 4], [2.0, 4.0]);
    for (sweep, volume) in [(FRAC_PI_2, 2.5 * PI), (TAU, 10.0 * PI)] {
        let [from, to] = side.ends();
        let via = [[2.0, to[1]], [2.0, from[1]]];
        let (topo, body) = check("straight", &plane(0.0, 0.0), &side, &via, about_z(), sweep);
        let mass = mass_properties(&topo, body).unwrap().mass;
        assert!((mass / volume - 1.0).abs() < 1e-12, "{mass} for {volume}");
    }

    let wavy = [
        [3.0, 0.0],
        [3.5, 0.3],
        [4.0, 1.0],
        [3.0, 1.5],
        [2.7, 2.2],
        [3.3, 2.6],
        [3.0, 3.0],
    ];
    let knots: Vec<f64> = (0..11).map(f64::from).collect();
    for trim in [[3.0, 7.0], [6.5, 3.5]] {
        band(3, &knots, &wavy, &[0.7, 1.0, 1.3, 1.0, 0.9, 1.0, 1.1], trim);
    }
    let ring: Vec<_> = (0..9)
        .map(|i| {
            let (s, c) = (TAU * f64::from(i % 6) / 6.0).sin_cos();
            [1.2_f64.mul_add(c, 4.0), s]
        })
        .collect();
    let knots: Vec<f64> = (0..13).map(f64::from).collect();
    for trim in [[3.0, 9.0], [9.0, 3.0]] {
        let ring = Drawn::Spline(3, knots.clone(), ring.clone(), vec![1.0; 9], trim);
        for sweep in [FRAC_PI_2, TAU] {
            check("ring", &plane(0.0, 0.0), &ring, &[], about_z(), sweep);
        }
    }
}

/// The same axis given by points farther and farther along it.
#[test]
fn a_remote_axis_point_turns_the_same_body() {
    let third = 1.0 / 3.0;
    let leaning = Plane {
        o: Point3::new(5.0, -3.0, 7.0),
        x: Vec3::new(2.0, 1.0, -2.0) * third,
        z: Vec3::new(1.0, 2.0, 2.0) * third,
    };
    let half = [-FRAC_PI_2, FRAC_PI_2];
    let profiles: [(&str, Drawn, &[[f64; 2]]); 7] = [
        ("half ellipse", Drawn::Arc([0.0; 2], [3.0, 2.0], half), &[]),
        ("ball", Drawn::Arc([0.0; 2], [2.0, 2.0], half), &[]),
        (
            "ellipse ring",
            Drawn::Arc([4.0, 0.0], [1.5, 1.0], [0.0, TAU]),
            &[],
        ),
        ("ring", Drawn::Arc([4.0, 0.0], [1.0, 1.0], [0.0, TAU]), &[]),
        (
            "rounded ring",
            Drawn::Arc([4.0, 0.0], [1.0, 1.0], half),
            &[[2.0, 1.0], [2.0, -1.0]],
        ),
        (
            "rounded post",
            Drawn::Arc([0.6, 0.0], [1.8, 1.8], [0.0, FRAC_PI_2]),
            &[[0.0, 1.8], [0.0, 0.0]],
        ),
        (
            "bar",
            Drawn::Straight([3.0, 0.0], [3.0, 1.0]),
            &[[2.0, 1.0], [2.0, 0.0]],
        ),
    ];
    for (on, along) in [
        (plane(0.0, 0.0), about_z().1),
        (leaning, Vec3::new(1.0, 2.0, 2.0)),
    ] {
        for far in [1e4, 1e6, -1e6] {
            let origin = on.o + along * (far / along.length());
            for (name, drawn, via) in &profiles {
                for sweep in [FRAC_PI_2, TAU] {
                    let label = format!("{name}, {far} along");
                    check(&label, &on, drawn, via, (origin, along), sweep);
                }
            }
        }
    }
}

/// The same trimmed spline, its knots and trim moved far along their own line
/// or stretched: `11.94`, the volume the parameters have no say in.
#[test]
fn a_moved_parameter_leaves_the_swept_curve_alone() {
    let poles = [[3.0, 0.0], [5.0, 1.0], [3.0, 2.0]];
    // `θ ∫ (r² − 4)/2 dz` with `r = 3 + 4 s (1 − s)`, `z = 2 s`, from `s = 0`.
    let primitive = |s: f64| {
        let square = 12.0 * s * s - 8.0 * s.powi(3);
        let fourth = 16.0 * (s.powi(3) / 3.0 - s.powi(4) / 2.0 + s.powi(5) / 5.0);
        5.0 * s + square + fourth
    };
    for (shift, unit) in [
        (0.0, 1.0),
        (1e14, 1.0),
        (-1e14, 1.0),
        (1e15, 1.0),
        (0.0, 1e-17),
        (0.0, 1e200),
        (1.0, 2_f64.powi(-50)),
    ] {
        let at = |t: f64| t.mul_add(unit, shift);
        let knots = [0.0, 0.0, 0.0, 4.0, 4.0, 4.0].map(at);
        for trim in [[1.0, 4.0], [4.0, 1.0], [0.0, 3.0], [1.0, 3.0]] {
            let volume = FRAC_PI_2 * (primitive(trim[1] / 4.0) - primitive(trim[0] / 4.0)).abs();
            let label = format!("moved by {shift}, stretched by {unit}, over {trim:?}");
            let trim = trim.map(at);
            let side = Drawn::Spline(2, knots.to_vec(), poles.to_vec(), vec![1.0; 3], trim);
            let [from, to] = side.ends();
            let via = [[2.0, to[1]], [2.0, from[1]]];
            let mut topo = Topology::new();
            let on = plane(0.0, 0.0);
            let (body, _) = turned(&mut topo, &on, &side, &via, about_z(), FRAC_PI_2);
            let body = body.unwrap_or_else(|e| panic!("{label}: {e}"));
            hold(&label, &topo, body, volume);
            let mass = mass_properties(&topo, body).unwrap().mass;
            assert!((mass / volume - 1.0).abs() < 1e-11, "{label}: {mass}");
        }
    }
}

/// Knots packed into next to none of the parameter still span their curve.
#[test]
fn a_long_curve_over_a_short_stretch_of_its_parameter_is_kept() {
    let poles = [[3.0, 0.0], [4.0, 0.5], [3.0, 1.0], [4.0, 1.5], [3.0, 2.0]];
    for gap in [1e-5, 1e-9, 1e-15] {
        for knots in [
            [0.0, 0.0, 0.0, gap, 2.0 * gap, 1.0, 1.0, 1.0],
            [-1.0, -1.0, -1.0, -2.0 * gap, -gap, 0.0, 0.0, 0.0],
        ] {
            band(2, &knots, &poles, &[1.0; 5], [knots[0], knots[7]]);
        }
    }
}

/// Two knots a rounding apart turn the same corner as one repeated knot.
#[test]
fn a_corner_between_two_close_knots_keeps_its_mesh_closed() {
    let poles = [[3.0, 0.0], [4.0, 0.5], [3.0, 1.0], [4.0, 1.5], [3.0, 2.0]];
    for gap in [f64::EPSILON, 1e-13, 1e-10] {
        let knots = [0.0, 0.0, 0.0, 0.5, 0.5 + gap, 1.0, 1.0, 1.0];
        for trim in [[0.0, 1.0], [0.9, 0.1]] {
            band(2, &knots, &poles, &[1.0, 0.8, 1.0, 0.8, 1.0], trim);
        }
    }
}

/// A face on a flat spline carrier, or on a plane, bounded by curved edges
/// given in order: the wire kept, or run backwards.
fn outlined(
    topo: &mut Topology,
    drawn: &[Drawn],
    stored_backwards: bool,
    run_backwards: bool,
    spline_carrier: bool,
) -> remus_topology::face::FaceId {
    let on = plane(0.0, 0.0);
    let vertices: Vec<_> = drawn
        .iter()
        .map(|d| topo.add_vertex(Vertex::new(on.at(d.ends()[0]), 1e-7)))
        .collect();
    let mut uses: Vec<_> = drawn
        .iter()
        .enumerate()
        .map(|(i, d)| {
            let (mut from, mut to) = (vertices[i], vertices[(i + 1) % drawn.len()]);
            let (curve, mut trim) = d.curve(&on);
            if stored_backwards {
                (from, to) = (to, from);
                trim = trim.map(|(a, b)| (b, a));
            }
            let mut edge = Edge::new(from, to, curve);
            edge.set_trim(trim);
            OrientedEdge::new(topo.add_edge(edge), !stored_backwards)
        })
        .collect();
    if run_backwards {
        uses.reverse();
        uses = uses
            .iter()
            .map(|u| OrientedEdge::new(u.edge(), !u.is_forward()))
            .collect();
    }
    let wire = topo.add_wire(Wire::new(uses, true).unwrap());
    let surface = if spline_carrier {
        let corner = |x: f64, z: f64| Point3::new(x, 0.0, z);
        FaceSurface::Nurbs(
            NurbsSurface::new(
                1,
                1,
                vec![0.0, 0.0, 1.0, 1.0],
                vec![0.0, 0.0, 1.0, 1.0],
                vec![
                    vec![corner(0.0, -200.0), corner(0.0, 200.0)],
                    vec![corner(400.0, -200.0), corner(400.0, 200.0)],
                ],
                vec![vec![1.0; 2]; 2],
            )
            .unwrap(),
        )
    } else {
        FaceSurface::Plane {
            normal: on.normal(),
            d: 0.0,
        }
    };
    topo.add_face(Face::new(wire, vec![], surface))
}

/// The side the material is on is read from the curved boundary: here the
/// polygon of its corners, or of a few points along it, runs the other way.
#[test]
fn a_boundary_that_winds_against_its_corners_is_not_turned_inside_out() {
    let bow = Drawn::Spline(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![[3.0, -1.0], [5.0, 0.0], [3.0, 1.0]],
        vec![1.0; 3],
        [0.0, 1.0],
    );
    let hollow = vec![
        bow,
        Drawn::Straight([3.0, 1.0], [3.5, 0.0]),
        Drawn::Straight([3.5, 0.0], [3.0, -1.0]),
    ];
    // Between an arc of radius 100 and three of one a little flatter: thinner
    // than the outer one's chords fall short of it.
    let half = 0.5_f64;
    let (big, thick) = (100.0, 0.05);
    let tip = [100.0 * half.cos(), 100.0 * half.sin()];
    let reach = big - thick - tip[0];
    let flat = reach.mul_add(reach, tip[1] * tip[1]) / (2.0 * reach);
    let (centre, angle) = (
        big - thick - flat,
        tip[1].atan2(tip[0] - (big - thick - flat)),
    );
    let mut crescent = vec![Drawn::Arc([5.0, 0.0], [big; 2], [-half, half])];
    for i in [3.0, 1.0, -1.0] {
        let span = [angle * i / 3.0, angle * (i - 2.0) / 3.0];
        crescent.push(Drawn::Arc([5.0 + centre, 0.0], [flat; 2], span));
    }

    for (label, drawn) in [("bow", hollow), ("crescent", crescent)] {
        let points: Vec<_> = drawn.iter().flat_map(|d| d.points(20_000)).collect();
        let moment: f64 = (0..points.len())
            .map(|i| {
                let (p, q) = (points[i], points[(i + 1) % points.len()]);
                p[0].mul_add(q[1], -(p[1] * q[0])) * (p[0] + q[0]) / 6.0
            })
            .sum();
        for carrier in [true, false] {
            for (stored, run, down) in (0..8).map(|k| (k & 1 != 0, k & 2 != 0, k & 4 != 0)) {
                for sweep in [FRAC_PI_2, TAU] {
                    let label = format!("{label} {carrier} {stored} {run} {down} {sweep}");
                    let mut topo = Topology::new();
                    let face = outlined(&mut topo, &drawn, stored, run, carrier);
                    let along = Vec3::new(0.0, 0.0, if down { -1.0 } else { 1.0 });
                    let body = revolve(&mut topo, face, about_z().0, along, sweep)
                        .unwrap_or_else(|e| panic!("{label}: {e}"));
                    let report = validate_solid(&topo, body).unwrap();
                    assert!(report.is_valid(), "{label}: {:?}", report.issues);
                    let mass = mass_properties(&topo, body).unwrap().mass;
                    let volume = moment.abs() * sweep;
                    assert!(
                        (mass / volume - 1.0).abs() < 1e-6,
                        "{label}: {mass} {volume}"
                    );
                    let (mesh, _) =
                        tessellate_solid_grouped_with_tolerance(&topo, body, 0.01, 0.5).unwrap();
                    let census = edge_census(&mesh);
                    let open = (census.boundary_edges, census.non_manifold_edges);
                    assert_eq!(open, (0, 0), "{label}");
                }
            }
        }
    }
}

/// A plane a hair off square to the axis sweeps a slab as tall as the profile
/// rises, whatever the angle; one that rises by nothing sweeps none.
#[test]
fn a_nearly_square_plane_is_read_by_how_far_its_profile_rises() {
    // Rises `slope · y`, with `x` its distance from the line nearest the axis.
    let slab = |slope: f64, size: f64, sweep: f64| {
        let on = Plane {
            o: Point3::new(0.0, 0.0, 0.0),
            x: Vec3::new(1.0, 0.0, 0.0),
            z: Vec3::new(0.0, 1.0, slope) * (1.0 / slope.hypot(1.0)),
        };
        let side = Drawn::Straight([3.0 * size, 0.0], [3.0 * size, size]);
        let via = [[2.0 * size, size], [2.0 * size, 0.0]];
        let mut topo = Topology::new();
        let (body, volume) = turned(&mut topo, &on, &side, &via, about_z(), sweep);
        body.map(|body| {
            let report = validate_solid(&topo, body).unwrap();
            assert!(report.is_valid(), "{slope} {size}: {:?}", report.issues);
            let mass = mass_properties(&topo, body).unwrap().mass;
            assert!(
                (mass / volume - 1.0).abs() < 1e-6,
                "{slope} {size}: {mass} {volume}"
            );
            let (mesh, _) =
                tessellate_solid_grouped_with_tolerance(&topo, body, 0.001 * size, 0.5).unwrap();
            let census = edge_census(&mesh);
            assert_eq!((census.boundary_edges, census.non_manifold_edges), (0, 0));
            mass
        })
    };
    let mass = slab(5e-10, 1e5, FRAC_PI_2).unwrap();
    assert!((mass / 1_963_495.81 - 1.0).abs() < 1e-6, "{mass}");
    for slope in [1e-8, -5e-10, 1e-3] {
        slab(slope, 1e5, FRAC_PI_2).unwrap();
    }
    for (slope, size) in [(0.0, 1.0), (0.0, 1e5), (5e-10, 1.0)] {
        assert!(slab(slope, size, FRAC_PI_2).is_err(), "{slope} {size}");
    }
}
