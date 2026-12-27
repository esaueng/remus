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

use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::curves::{Circle3D, Ellipse3D};
use remus_math::mat::Mat4;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, boolean_with_context};
use remus_operations::classify::{PointClassification, classify_point};
use remus_operations::measure::{mass_properties, solid_volume};
use remus_operations::primitives::make_cylinder;
use remus_operations::revolve::{AxisCorners, RevolveOptions, revolve, revolve_with_options};
use remus_operations::tessellate::tessellate_solid_grouped_with_tolerance;
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::{solid_edges, solid_faces, solid_vertices};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

mod revolve_support;
use revolve_support::mesh_faults;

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
                let last = stops.len() - 1;
                stops[1..last].reverse();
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
    axis: (Point3, Vec3),
    sweep: f64,
) -> (Result<SolidId, OperationsError>, f64) {
    turned_with(topo, on, drawn, via, axis, (sweep, RevolveOptions::new()))
}

/// The same with options.
fn turned_with(
    topo: &mut Topology,
    on: &Plane,
    drawn: &Drawn,
    via: &[[f64; 2]],
    (origin, along): (Point3, Vec3),
    (sweep, options): (f64, RevolveOptions),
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
        revolve_with_options(topo, face, origin, along, sweep, options),
        swept.abs() * sweep,
    )
}

/// The options to turn a profile by. One of straight sides alone, swept as
/// saved references read it, keeps a wall that starts on the axis inside out
/// unless its corners there are asked to be shared.
fn layout(straight: bool) -> RevolveOptions {
    if straight {
        RevolveOptions::new().with_axis_corners(AxisCorners::Shared)
    } else {
        RevolveOptions::new()
    }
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
    let options = layout(matches!(drawn, Drawn::Straight(..)));
    let (body, volume) = turned_with(&mut topo, on, drawn, via, axis, (sweep, options));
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
        assert_eq!(
            mesh_faults(topo, body, &mesh),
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
                    assert_eq!(mesh_faults(&topo, body, &mesh), (0, 0), "{label}");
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
            assert_eq!(mesh_faults(&topo, body, &mesh), (0, 0), "{slope} {size}");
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

/// Saved references find a face by the mean of its corners, so a partial turn
/// that stands on its axis keeps one corner there on each ring, straight or
/// curved: half a turn is three rings of four corners. A patch that ends on
/// the axis needs one point there.
#[test]
fn a_partial_turn_keeps_a_corner_on_the_axis_on_each_ring() {
    let vase = Drawn::Spline(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![[2.0, 0.0], [3.0, 1.0], [2.0, 2.0]],
        vec![1.0; 3],
        [0.0, 1.0],
    );
    for (label, side) in [
        ("square", Drawn::Straight([2.0, 0.0], [2.0, 2.0])),
        ("vase", vase),
    ] {
        let via = [[0.0, 2.0], [0.0, 0.0]];
        let on = plane(0.0, 0.0);
        let mut topo = Topology::new();
        let (body, volume) = turned(&mut topo, &on, &side, &via, about_z(), PI);
        let body = body.unwrap_or_else(|e| panic!("{label}: {e}"));
        hold(label, &topo, body, volume);
        let corners = solid_vertices(&topo, body).unwrap();
        let faces = solid_faces(&topo, body).unwrap();
        let edges = solid_edges(&topo, body).unwrap().len();
        assert_eq!((corners.len(), edges, faces.len()), (12, 20, 10), "{label}");
        let on_axis = corners.iter().filter(|&&v| {
            let p = topo.vertex(v).unwrap().point();
            p.x().hypot(p.y()) < 1e-9
        });
        assert_eq!(on_axis.count(), 6, "{label}");
        for face in faces {
            let wire = topo.face(face).unwrap().outer_wire();
            assert_eq!(topo.wire(wire).unwrap().edges().len(), 4, "{label}");
        }
    }
}

/// A wall that starts on the axis faces out of the material whichever way it
/// leans, on an upright and on a leaning axis: a drum with a cone sunk into
/// its top, a triangle that touches the axis, a cone and a vase with a sunk top.
/// The straight ones share their corners there ([`layout`]).
#[test]
fn a_wall_that_starts_on_the_axis_faces_out() {
    let vase = Drawn::Spline(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![[4.0, 0.0], [6.0, 3.0], [4.0, 6.0]],
        vec![1.0; 3],
        [0.0, 1.0],
    );
    let sunk = vec![[3.0, 6.0], [0.0, 3.0], [0.0, 0.0]];
    let cases = [
        (
            "drum",
            Drawn::Straight([5.0, 0.0], [5.0, 6.0]),
            sunk.clone(),
        ),
        (
            "touching",
            Drawn::Straight([4.0, -2.0], [4.0, 3.0]),
            vec![[0.0, 0.0]],
        ),
        (
            "cone",
            Drawn::Straight([6.0, 0.0], [0.0, 8.0]),
            vec![[0.0, 0.0]],
        ),
        ("vase", vase, sunk),
    ];
    let along = Vec3::new(1.0, 1.0, 1.0).normalize().unwrap();
    let leaning = Plane {
        o: Point3::new(3.0, -2.0, 5.0),
        x: Vec3::new(1.0, -1.0, 0.0).normalize().unwrap(),
        z: along,
    };
    for (label, side, via) in &cases {
        check(label, &plane(0.0, 0.0), side, via, about_z(), 4.5);
        for sweep in [FRAC_PI_2, PI] {
            check(label, &leaning, side, via, (leaning.o, along), sweep);
        }
    }
    // The drum's half turn, and a quarter of a cone about an axis along
    // `(1, 2, 2)`, against their closed forms.
    let tilted = Plane {
        o: Point3::new(5.0, -3.0, 7.0),
        x: Vec3::new(2.0, 1.0, -2.0).normalize().unwrap(),
        z: Vec3::new(1.0, 2.0, 2.0).normalize().unwrap(),
    };
    let low_cone = Drawn::Straight([3.0, 0.0], [0.0, 1.0]);
    let (_, drum, sunk) = &cases[0];
    for (label, on, side, via, sweep, volume) in [
        (
            "drum",
            plane(0.0, 0.0),
            drum,
            sunk.as_slice(),
            PI,
            PI / 2.0 * (25.0 * 6.0 - 9.0),
        ),
        (
            "tilted quarter cone",
            tilted,
            &low_cone,
            &[[0.0, 0.0]],
            FRAC_PI_2,
            0.75 * PI,
        ),
    ] {
        let mut topo = Topology::new();
        let by = (sweep, layout(true));
        let (body, _) = turned_with(&mut topo, &on, side, via, (on.o, on.z), by);
        let mass = mass_properties(&topo, body.unwrap()).unwrap().mass;
        assert!(
            (mass / volume - 1.0).abs() < 1e-9,
            "{label}: {mass} for {volume}"
        );
    }
}

/// The surface a drawn edge sweeps, with no side to it: a plane or an axis
/// turned over is the same one.
enum Carrier {
    /// Normal and a point.
    Plane(Vec3, Point3),
    Cylinder(f64),
    /// Apex, and the angle of the wall from the plane across the axis.
    Cone(Point3, f64),
    Sphere(Point3, f64),
    /// Centre, major and minor radius.
    Torus(Point3, f64, f64),
    /// An edge on the axis, which sweeps no area.
    Nothing,
}

impl Carrier {
    /// Of an edge between two points of a profile whose plane holds its axis.
    fn swept(on: &Plane, drawn: &Drawn) -> Self {
        let [[r0, z0], [r1, z1]] = drawn.ends();
        let same = |a: f64, b: f64| (a - b).abs() < 1e-12;
        if let Drawn::Arc([r, z], [radius, _], _) = drawn {
            let centre = on.at([0.0, *z]);
            return if same(*r, 0.0) {
                Self::Sphere(centre, *radius)
            } else {
                Self::Torus(centre, *r, *radius)
            };
        }
        if same(r0.max(r1), 0.0) {
            Self::Nothing
        } else if same(r0, r1) {
            Self::Cylinder(r0)
        } else if same(z0, z1) {
            Self::Plane(on.z, on.at([0.0, z0]))
        } else {
            let slope = (z1 - z0) / (r1 - r0);
            let apex = on.at([0.0, r0.mul_add(-slope, z0)]);
            Self::Cone(apex, slope.abs().atan())
        }
    }

    fn carries(&self, on: &Plane, surface: &FaceSurface) -> bool {
        let near = |a: f64, b: f64| (a - b).abs() < 1e-9;
        let met = |p: Point3, q: Point3| (p - q).length() < 1e-9;
        let along = |a: Vec3, b: Vec3| a.cross(b).length() < 1e-9;
        match self {
            Self::Plane(n, p) => matches!(surface, FaceSurface::Plane { normal, d }
                if along(*normal, *n) && near(normal.dot(*p - Point3::new(0.0, 0.0, 0.0)), *d)),
            Self::Cylinder(r) => matches!(surface, FaceSurface::Cylinder(c)
                if along(c.axis(), on.z) && along(c.origin() - on.o, on.z) && near(c.radius(), *r)),
            Self::Cone(apex, angle) => matches!(surface, FaceSurface::Cone(c)
                if along(c.axis(), on.z) && met(c.apex(), *apex) && near(c.half_angle(), *angle)),
            Self::Sphere(centre, r) => matches!(surface, FaceSurface::Sphere(s)
                if met(s.center(), *centre) && near(s.radius(), *r)),
            Self::Torus(centre, major, minor) => matches!(surface, FaceSurface::Torus(t)
                if along(t.z_axis(), on.z) && met(t.center(), *centre)
                    && near(t.major_radius(), *major) && near(t.minor_radius(), *minor)),
            Self::Nothing => matches!(surface, FaceSurface::Nurbs(_)),
        }
    }
}

/// A saved reference finds a face by its surface, whichever way that points,
/// and by the mean of its corners, so neither may move: every face of a
/// partial turn is listed from the drawing, one for each edge and ring with the
/// edge's ends on both rings, and two caps. An outline that meets the axis
/// along a sphere's meridian has one corner there instead, and no face along
/// the axis.
#[test]
fn a_partial_turn_keeps_its_corners_and_carriers() {
    let line = Drawn::Straight;
    let arc = |c, r, t| Drawn::Arc(c, [r, r], t);
    let cases = [
        (
            "square",
            line([2.0, 0.0], [2.0, 2.0]),
            vec![[0.0, 2.0], [0.0, 0.0]],
        ),
        ("cone", line([6.0, 0.0], [0.0, 8.0]), vec![[0.0, 0.0]]),
        ("low cone", line([3.0, 0.0], [0.0, 1.0]), vec![[0.0, 0.0]]),
        ("funnel", line([6.0, 8.0], [0.0, 8.0]), vec![[0.0, 0.0]]),
        ("two cones", line([4.0, 3.0], [0.0, 7.0]), vec![[0.0, 0.0]]),
        ("touching", line([4.0, -2.0], [4.0, 3.0]), vec![[0.0, 0.0]]),
        (
            "ring",
            line([3.0, 0.0], [3.0, 2.0]),
            vec![[1.0, 2.5], [1.0, 0.0]],
        ),
        (
            "drum",
            line([5.0, 0.0], [5.0, 6.0]),
            vec![[3.0, 6.0], [0.0, 3.0], [0.0, 0.0]],
        ),
        (
            "rounded rim",
            arc([5.0, 3.0], 1.0, [0.0, FRAC_PI_2]),
            vec![[0.0, 4.0], [0.0, 0.0], [6.0, 0.0]],
        ),
        (
            "dome",
            arc([0.0, 0.0], 3.0, [0.0, FRAC_PI_2]),
            vec![[0.0, 0.0]],
        ),
    ];
    let leaning = Plane {
        o: Point3::new(5.0, -3.0, 7.0),
        x: Vec3::new(2.0, 1.0, -2.0).normalize().unwrap(),
        z: Vec3::new(1.0, 2.0, 2.0).normalize().unwrap(),
    };
    for (label, side, via) in &cases {
        for on in [plane(0.0, 0.0), leaning] {
            for (sweep, segments) in [(FRAC_PI_2, 1), (PI, 2), (4.5, 3)] {
                let label = format!("{label}, turned {sweep}");
                let mut topo = Topology::new();
                let (body, _) = turned(&mut topo, &on, side, via, (on.o, on.z), sweep);
                let body = body.unwrap_or_else(|e| panic!("{label}: {e}"));
                held_layout(&label, &topo, body, &on, side, via, (sweep, segments));
            }
        }
    }
}

fn held_layout(
    label: &str,
    topo: &Topology,
    body: SolidId,
    on: &Plane,
    side: &Drawn,
    via: &[[f64; 2]],
    (sweep, segments): (f64, u32),
) {
    let at = |[r, z]: [f64; 2], ring: u32| {
        let (sin, cos) = (sweep * f64::from(ring) / f64::from(segments)).sin_cos();
        on.o + (on.x * cos + on.z.cross(on.x) * sin) * r + on.z * z
    };
    let mut outline = vec![side.clone()];
    let mut from = side.ends()[1];
    for &to in via.iter().chain([&side.ends()[0]]) {
        outline.push(Drawn::Straight(from, to));
        from = to;
    }
    let joined = matches!(Carrier::swept(on, side), Carrier::Sphere(..));
    let mut expected = Vec::new();
    for drawn in &outline {
        let [a, b] = drawn.ends();
        for ring in 0..segments {
            let carrier = Carrier::swept(on, drawn);
            let mut corners = vec![at(a, ring), at(b, ring), at(b, ring + 1), at(a, ring + 1)];
            if joined {
                if matches!(carrier, Carrier::Nothing) {
                    continue;
                }
                corners.dedup_by(|p, q| (*p - *q).length() < 1e-9);
                if (corners[0] - corners[corners.len() - 1]).length() < 1e-9 {
                    corners.pop();
                }
            }
            expected.push((carrier, corners));
        }
    }
    for ring in [0, segments] {
        let corners: Vec<_> = outline.iter().map(|d| at(d.ends()[0], ring)).collect();
        let across = (at([1.0, 0.0], ring) - on.o).cross(on.z);
        expected.push((Carrier::Plane(across, on.o), corners));
    }

    for face in solid_faces(topo, body).unwrap() {
        let face = topo.face(face).unwrap();
        assert!(face.inner_wires().is_empty(), "{label}");
        let corners: Vec<_> = topo
            .wire(face.outer_wire())
            .unwrap()
            .edges()
            .iter()
            .map(|u| {
                let edge = topo.edge(u.edge()).unwrap();
                topo.vertex(u.oriented_start(edge)).unwrap().point()
            })
            .collect();
        let found = expected.iter().position(|(carrier, wanted)| {
            let mut left = wanted.clone();
            carrier.carries(on, face.surface())
                && corners.iter().all(|p| {
                    let met = left.iter().position(|q| (*p - *q).length() < 1e-9);
                    met.map(|i| left.swap_remove(i)).is_some()
                })
                && left.is_empty()
        });
        let found = found.unwrap_or_else(|| {
            panic!(
                "{label}: a {} face at {corners:?}",
                face.surface().type_tag()
            )
        });
        expected.swap_remove(found);
    }
    assert!(expected.is_empty(), "{label}: {} missing", expected.len());
}

/// A face on a plane whose outline `corners` give in order, from the corner
/// `first` on and run either way, its edges lines but for `drawn[i]` between
/// corner `i` and the next.
fn sided(
    topo: &mut Topology,
    on: &Plane,
    corners: &[[f64; 2]],
    drawn: &[Option<Drawn>],
    (first, backwards): (usize, bool),
) -> remus_topology::face::FaceId {
    let vertices: Vec<_> = corners
        .iter()
        .map(|&q| topo.add_vertex(Vertex::new(on.at(q), 1e-7)))
        .collect();
    let n = corners.len();
    let mut uses: Vec<_> = (0..n)
        .map(|k| {
            let i = (k + first) % n;
            let (curve, trim) = drawn[i]
                .as_ref()
                .map_or((EdgeCurve::Line, None), |d| d.curve(on));
            let mut edge = Edge::new(vertices[i], vertices[(i + 1) % n], curve);
            edge.set_trim(trim);
            OrientedEdge::new(topo.add_edge(edge), true)
        })
        .collect();
    if backwards {
        uses.reverse();
        uses = uses
            .iter()
            .map(|u| OrientedEdge::new(u.edge(), !u.is_forward()))
            .collect();
    }
    let wire = topo.add_wire(Wire::new(uses, true).unwrap());
    let normal = on.normal();
    let d = normal.dot(on.o - Point3::new(0.0, 0.0, 0.0));
    topo.add_face(Face::new(wire, vec![], FaceSurface::Plane { normal, d }))
}

/// `θ ∬ r dA` of a polygon in a plane holding the axis.
fn pappus(corners: &[[f64; 2]], sweep: f64) -> f64 {
    let n = corners.len();
    let turned: f64 = (0..n)
        .map(|i| {
            let ([r, z], [s, w]) = (corners[i], corners[(i + 1) % n]);
            r.mul_add(w, -(s * z)) * (r + s) / 6.0
        })
        .sum();
    turned.abs() * sweep
}

/// The straight segment between two points, stored as a spline.
fn segment(a: [f64; 2], b: [f64; 2], poles: &[f64], weights: &[f64]) -> Drawn {
    let p = poles.len() - 1;
    let mut knots = vec![0.0; p + 1];
    knots.extend(vec![1.0; p + 1]);
    let at = |t: &f64| {
        [
            (b[0] - a[0]).mul_add(*t, a[0]),
            (b[1] - a[1]).mul_add(*t, a[1]),
        ]
    };
    Drawn::Spline(
        p,
        knots,
        poles.iter().map(at).collect(),
        weights.to_vec(),
        [0.0, 1.0],
    )
}

/// A straight side stored as a spline whose weights crowd all of it against
/// one end of its parameter. An area integrated along it missed what lies
/// there, and turned the body inside out from some corners of its wire.
#[test]
fn a_weighted_straight_side_turns_the_same_way_from_every_corner() {
    let corners = [[3.0, 2.0], [2.0, 0.0], [4.0, 0.0], [2.8, 0.5]];
    let on = plane(0.0, 0.0);
    // The wall between the first two corners faces the axis and up.
    let q = PI / 4.0;
    let on_wall = Point3::new(2.5 * q.cos(), 2.5 * q.sin(), 1.0);
    let out = Vec3::new(-0.4_f64.sqrt(), -0.4_f64.sqrt(), 0.2_f64.sqrt());
    for side in 0..4 {
        for weights in [[1e-8, 1.0], [1.0, 1e-100]] {
            let mut drawn = vec![None; 4];
            drawn[side] = Some(segment(
                corners[side],
                corners[(side + 1) % 4],
                &[0.0, 1.0],
                &weights,
            ));
            for first in 0..4 {
                for backwards in [false, true] {
                    // The whole turn takes longest to measure.
                    let sweeps: &[f64] = if weights[0] < 1.0 {
                        &[FRAC_PI_2, TAU]
                    } else {
                        &[FRAC_PI_2]
                    };
                    for &sweep in sweeps {
                        let label = format!(
                            "side {side} weighted {weights:?} from {first}, \
                             backwards {backwards}, turned {sweep}"
                        );
                        let mut topo = Topology::new();
                        let start = (first, backwards);
                        let face = sided(&mut topo, &on, &corners, &drawn, start);
                        let (origin, along) = about_z();
                        let body = revolve(&mut topo, face, origin, along, sweep).unwrap();
                        let report = validate_solid(&topo, body).unwrap();
                        assert!(report.is_valid(), "{label}: {:?}", report.issues);
                        let mass = mass_properties(&topo, body).unwrap().mass;
                        let volume = pappus(&corners, sweep);
                        assert!((mass / volume - 1.0).abs() < 1e-9, "{label}: {mass}");
                        if side == 0 {
                            continue;
                        }
                        let walls = solid_faces(&topo, body).unwrap().into_iter().filter(|&f| {
                            let face = topo.face(f).unwrap();
                            let FaceSurface::Cone(cone) = face.surface() else {
                                return false;
                            };
                            let (u, v) = cone.project_point(on_wall);
                            if (cone.evaluate(u, v) - on_wall).length() > 1e-9 {
                                return false;
                            }
                            let normal = cone.normal(u, v);
                            let faced = if face.is_reversed() { -normal } else { normal };
                            assert!((faced - out).length() < 1e-9, "{label}: {faced:?}");
                            true
                        });
                        assert!(walls.count() > 0, "{label}");
                    }
                }
            }
        }
    }
    assert!((pappus(&corners, FRAC_PI_2) - 4.550_073_36).abs() < 1e-8);
}

/// Every face of a body: its carrier, and its corners' number and mean.
fn faces_met(topo: &Topology, body: SolidId) -> Vec<(&'static str, usize, Vec3)> {
    let zero = Point3::new(0.0, 0.0, 0.0);
    solid_faces(topo, body)
        .unwrap()
        .into_iter()
        .map(|f| {
            let face = topo.face(f).unwrap();
            let uses = topo.wire(face.outer_wire()).unwrap().edges();
            let sum = uses.iter().fold(Vec3::new(0.0, 0.0, 0.0), |sum, u| {
                let corner = u.oriented_start(topo.edge(u.edge()).unwrap());
                sum + (topo.vertex(corner).unwrap().point() - zero)
            });
            #[allow(clippy::cast_precision_loss)]
            let mean = sum * (1.0 / uses.len() as f64);
            (face.surface().type_tag(), uses.len(), mean)
        })
        .collect()
}

/// A spline that runs a straight segment sweeps its wall with the corners the
/// line has, so a saved reference to a face beside it still finds it. One that
/// ended on the axis closed there in a single corner instead.
#[test]
fn a_straight_spline_keeps_a_lines_corners() {
    let outlines: [&[[f64; 2]]; 4] = [
        &[[4.0, 0.0], [0.0, 6.0], [0.0, 0.0]],
        &[[0.0, 0.0], [6.0, 8.0], [0.0, 8.0]],
        &[[5.0, 0.0], [5.0, 6.0], [3.0, 6.0], [0.0, 3.0], [0.0, 0.0]],
        &[[2.0, 0.0], [4.0, 0.0], [3.0, 2.0]],
    ];
    let stored: [(&[f64], &[f64]); 4] = [
        (&[0.0, 1.0], &[1.0, 1.0]),
        (&[0.0, 1.0], &[1e-8, 1.0]),
        (&[0.0, 0.75, 1.0], &[1.0, 1.0, 1.0]),
        (&[0.0, 0.2, 0.9, 1.0], &[1.0, 3.0, 0.5, 1.0]),
    ];
    let leaning = Plane {
        o: Point3::new(5.0, -3.0, 7.0),
        x: Vec3::new(2.0, 1.0, -2.0).normalize().unwrap(),
        z: Vec3::new(1.0, 2.0, 2.0).normalize().unwrap(),
    };
    for corners in outlines {
        let n = corners.len();
        for side in 0..n {
            for (poles, weights) in stored {
                for (on, sweep) in [(plane(0.0, 0.0), FRAC_PI_2), (leaning, 4.5)] {
                    let label = format!(
                        "{corners:?}, side {side} by {poles:?} {weights:?}, turned {sweep}"
                    );
                    let mut drawn = vec![None; n];
                    let next = corners[(side + 1) % n];
                    drawn[side] = Some(segment(corners[side], next, poles, weights));
                    let mut topo = Topology::new();
                    let mut turn = |drawn: &[Option<Drawn>]| {
                        let face = sided(&mut topo, &on, corners, drawn, (0, false));
                        revolve(&mut topo, face, on.o, on.z, sweep)
                            .unwrap_or_else(|e| panic!("{label}: {e}"))
                    };
                    let (line, body) = (turn(&vec![None; n]), turn(&drawn));
                    let report = validate_solid(&topo, body).unwrap();
                    assert!(report.is_valid(), "{label}: {:?}", report.issues);
                    let mass = mass_properties(&topo, body).unwrap().mass;
                    let volume = pappus(corners, sweep);
                    assert!((mass / volume - 1.0).abs() < 1e-9, "{label}: {mass}");
                    let count = |s| {
                        (
                            solid_vertices(&topo, s).unwrap().len(),
                            solid_edges(&topo, s).unwrap().len(),
                        )
                    };
                    assert_eq!(count(body), count(line), "{label}");
                    // Its own wall has the ruled carrier `main` gave it.
                    let (mut kept, faces) = (faces_met(&topo, line), faces_met(&topo, body));
                    assert_eq!(kept.len(), faces.len(), "{label}");
                    for (tag, sides, mean) in faces {
                        let met = kept.iter().position(|(other, m, at)| {
                            *m == sides
                                && (*at - mean).length() < 1e-9
                                && (*other == tag || tag == "nurbs")
                        });
                        let met = met.unwrap_or_else(|| panic!("{label}: {tag} at {mean:?}"));
                        kept.swap_remove(met);
                    }
                }
            }
        }
    }

    let mut topo = Topology::new();
    let cone = outlines[0];
    let side = segment(cone[0], cone[1], &[0.0, 1.0], &[1.0, 1.0]);
    let drawn = [Some(side), None, None];
    let face = sided(&mut topo, &plane(0.0, 0.0), cone, &drawn, (0, false));
    let (origin, along) = about_z();
    let body = revolve(&mut topo, face, origin, along, FRAC_PI_2).unwrap();
    assert_eq!(solid_vertices(&topo, body).unwrap().len(), 6);
    assert_eq!(solid_edges(&topo, body).unwrap().len(), 9);
    let faces = faces_met(&topo, body);
    assert_eq!(faces.len(), 5);
    let wall = Vec3::new(1.0, 1.0, 3.0);
    assert!(
        faces
            .iter()
            .any(|(_, n, at)| *n == 4 && (*at - wall).length() < 1e-12)
    );
}

/// A profile a few millionths thin keeps its side wherever it lies: the
/// rounding of coordinates that do not vary over it says nothing about which
/// way it winds.
#[test]
fn a_thin_profile_keeps_its_side_wherever_it_lies() {
    let h = 3e-6;
    let corners = [[2.0, 0.0], [12.0, 0.0], [12.0, h], [2.0, h]];
    // The top bows up to `3h/2`, evenly about `r = 7`.
    let top = Drawn::Spline(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![[12.0, h], [7.0, 2.0 * h], [2.0, h]],
        vec![1.0; 3],
        [0.0, 1.0],
    );
    let volume = FRAC_PI_2 * 7.0 * 10.0 * (4.0 / 3.0 * h);
    assert!((volume - 4.398_230e-4).abs() < 1e-10);
    let drawn = [None, None, Some(top), None];
    let upright = plane(0.0, 0.0);
    let tipped = Plane {
        o: upright.o,
        x: Vec3::new(0.6, 0.8, 0.0),
        z: upright.z,
    };
    for on in [upright, tipped] {
        for (x, y, z) in [
            (0.0, 0.0, 0.0),
            (0.0, 1e4, 0.0),
            (0.0, 1e8, 0.0),
            (0.0, -1e8, 0.0),
            (1e8, 0.0, 0.0),
            (1e6, 1e6, 0.0),
            (-1e8, 1e8, 0.0),
            (3e5, -2e5, 1e3),
        ] {
            let on = Plane {
                o: Point3::new(x, y, z),
                ..on
            };
            for backwards in [false, true] {
                for first in 0..4 {
                    let label = format!("{:?} along {:?}, from {first}", on.o, on.x);
                    let mut topo = Topology::new();
                    let face = sided(&mut topo, &on, &corners, &drawn, (first, backwards));
                    let body = revolve(&mut topo, face, on.o, on.z, FRAC_PI_2)
                        .unwrap_or_else(|e| panic!("{label}: {e}"));
                    let report = validate_solid(&topo, body).unwrap();
                    assert!(report.is_valid(), "{label}: {:?}", report.issues);
                    let mass = mass_properties(&topo, body).unwrap().mass;
                    assert!((mass / volume - 1.0).abs() < 1e-3, "{label}: {mass}");
                }
            }
        }
    }
}

/// Puts `face` on a flat bilinear spline over the plane it is drawn in.
fn on_flat_spline(topo: &mut Topology, face: remus_topology::face::FaceId, on: &Plane) {
    let corner = |x: f64, z: f64| on.at([x, z]);
    let carrier = NurbsSurface::new(
        1,
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        vec![
            vec![corner(-200.0, -200.0), corner(-200.0, 200.0)],
            vec![corner(200.0, -200.0), corner(200.0, 200.0)],
        ],
        vec![vec![1.0; 2]; 2],
    );
    let data = topo.face_mut(face).unwrap();
    data.set_surface(FaceSurface::Nurbs(carrier.unwrap()));
}

/// A rectangle in the plane `y = 2`, from `x = -1` to `1`: its halves sweep
/// through each other, whatever carries the face and its straight sides. The
/// half of it on one side of `x = 0` does not.
#[test]
fn straight_sides_across_the_axis_are_refused_on_any_carrier() {
    let on = plane(2.0, 0.0);
    for (low, whole) in [(-1.0, true), (0.0, false)] {
        let corners = [[low, 0.0], [1.0, 0.0], [1.0, 1.0], [low, 1.0]];
        for stored in [false, true] {
            for spline_carrier in [false, true] {
                for backwards in [false, true] {
                    let label = format!(
                        "from {low}, stored {stored}, carried {spline_carrier}, \
                         backwards {backwards}"
                    );
                    let bottom = segment(corners[0], corners[1], &[0.0, 1.0], &[1.0; 2]);
                    let drawn = [stored.then_some(bottom), None, None, None];
                    let mut topo = Topology::new();
                    let face = sided(&mut topo, &on, &corners, &drawn, (0, backwards));
                    if spline_carrier {
                        on_flat_spline(&mut topo, face, &on);
                    }
                    let (origin, along) = about_z();
                    let body = revolve(&mut topo, face, origin, along, FRAC_PI_2);
                    if whole {
                        assert!(body.is_err(), "{label}");
                        assert_eq!(topo.solids().iter().count(), 0, "{label}");
                        continue;
                    }
                    let body = body.unwrap_or_else(|e| panic!("{label}: {e}"));
                    // A point at `x` turns on a circle of radius `hypot(x, 2)`,
                    // so the band swept lies between radii 2 and `sqrt 5`.
                    hold(&label, &topo, body, FRAC_PI_2 / 2.0);
                }
            }
        }
    }
}

/// The same with a rounded corner, in a plane holding the axis: lines and an
/// arc that sweeps an exact torus, from `r = -1` across the axis or from 1.
#[test]
fn a_rounded_outline_across_the_axis_is_refused_on_any_carrier() {
    let on = plane(0.0, 0.0);
    let round = Drawn::Arc([2.6, 0.6], [0.4, 0.4], [0.0, FRAC_PI_2]);
    let drawn = [None, None, Some(round), None, None];
    // The corner taken off a rectangle over radii 1 to 3.
    let moment = 4.0 - 0.16 * 2.8 + (PI * 0.04).mul_add(2.6, 0.064 / 3.0);
    for low in [-1.0, 1.0] {
        let corners = [[low, 0.0], [3.0, 0.0], [3.0, 0.6], [2.6, 1.0], [low, 1.0]];
        for spline_carrier in [false, true] {
            for backwards in [false, true] {
                for sweep in [FRAC_PI_2, TAU] {
                    let label = format!(
                        "from {low}, carried {spline_carrier}, backwards {backwards}, \
                         turned {sweep}"
                    );
                    let mut topo = Topology::new();
                    let face = sided(&mut topo, &on, &corners, &drawn, (0, backwards));
                    if spline_carrier {
                        on_flat_spline(&mut topo, face, &on);
                    }
                    let (origin, along) = about_z();
                    let body = revolve(&mut topo, face, origin, along, sweep);
                    if low < 0.0 {
                        assert!(body.is_err(), "{label}");
                        assert_eq!(topo.solids().iter().count(), 0, "{label}");
                    } else {
                        let body = body.unwrap_or_else(|e| panic!("{label}: {e}"));
                        hold(&label, &topo, body, sweep * moment);
                    }
                }
            }
        }
    }
}

/// A ribbon a ten-thousandth wide along a spline that swings eighty across
/// sixteen times: the area between its two long sides is all that says which
/// way it winds, and is known exactly, or as near as it takes for weights
/// that vary.
#[test]
fn a_long_thin_ribbon_keeps_its_winding() {
    let width = 1e-4;
    let on = plane(0.0, 0.0);
    for uneven in [false, true] {
        let side = |shift: f64| {
            let (mut knots, mut poles, mut weights) = (vec![0.0; 3], Vec::new(), Vec::new());
            for i in 0..16 {
                let z = 10.0 * f64::from(i);
                if i == 0 {
                    poles.push([30.0 + shift, z]);
                    weights.push(1.0);
                }
                poles.push([110.0 + shift, z + 5.0]);
                poles.push([30.0 + shift, z + 10.0]);
                weights.extend([if uneven { 0.6 } else { 1.0 }, 1.0]);
                let knot = f64::from(i + 1);
                knots.extend(vec![knot; if i == 15 { 3 } else { 2 }]);
            }
            Drawn::Spline(2, knots, poles, weights, [0.0, 16.0])
        };
        let Drawn::Spline(p, knots, poles, weights, _) = side(width) else {
            unreachable!()
        };
        let back = Drawn::Spline(p, knots, poles, weights, [16.0, 0.0]);
        let corners = [
            [30.0, 0.0],
            [30.0, 160.0],
            [30.0 + width, 160.0],
            [30.0 + width, 0.0],
        ];
        let drawn = [Some(side(0.0)), None, Some(back), None];
        for sweep in [FRAC_PI_2, TAU] {
            for start in [(0, false), (2, false), (1, true)] {
                let label = format!("uneven {uneven}, from {start:?}, turned {sweep}");
                let mut topo = Topology::new();
                let face = sided(&mut topo, &on, &corners, &drawn, start);
                let (origin, along) = about_z();
                let body = revolve(&mut topo, face, origin, along, sweep)
                    .unwrap_or_else(|e| panic!("{label}: {e}"));
                let report = validate_solid(&topo, body).unwrap();
                assert!(report.is_valid(), "{label}: {:?}", report.issues);
                let mass = mass_properties(&topo, body).unwrap().mass;
                if uneven {
                    // Positive, and no farther out than its widest point.
                    let most = sweep * 160.0 * width * 110.0;
                    assert!(mass > 0.0 && mass < most, "{label}: {mass}");
                } else {
                    // Its mean radius is `30 + 80 / 3`, and half its width.
                    let mean = 30.0 + 80.0 / 3.0 + width / 2.0;
                    let volume = sweep * 160.0 * width * mean;
                    assert!((mass / volume - 1.0).abs() < 1e-6, "{label}: {mass}");
                }
            }
        }
    }
}

/// A straight side whose inner knots lie a rounding of its domain from one
/// end: its spans are told apart in the knots as stored.
#[test]
fn a_straight_side_keeps_spans_next_to_an_end_of_its_domain() {
    let on = plane(0.0, 0.0);
    let corners = [[2.0, 0.0], [3.0, 0.0], [3.0, 2.0], [2.0, 2.0]];
    let side = Drawn::Spline(
        2,
        vec![-1.0, -1.0, -1.0, -2e-17, -1e-17, 0.0, 0.0, 0.0],
        [0.0, 0.5, 1.0, 1.5, 2.0].map(|z| [3.0, z]).to_vec(),
        vec![1.0; 5],
        [-1.0, 0.0],
    );
    let drawn = [None, Some(side), None, None];
    for sweep in [FRAC_PI_2, TAU] {
        for backwards in [false, true] {
            let label = format!("backwards {backwards}, turned {sweep}");
            let mut topo = Topology::new();
            let face = sided(&mut topo, &on, &corners, &drawn, (0, backwards));
            let (origin, along) = about_z();
            let body = revolve(&mut topo, face, origin, along, sweep)
                .unwrap_or_else(|e| panic!("{label}: {e}"));
            hold(&label, &topo, body, 5.0 * sweep);
        }
    }
}

/// A side along its chord all the way that turns back on it, to the axis and
/// out again: it is no line, and a profile that touches the axis between the
/// ends of an edge is refused.
#[test]
fn a_side_that_turns_back_to_the_axis_is_no_line() {
    let on = plane(0.0, 0.0);
    let corners = [[0.0, 0.0], [4.0, 0.0], [4.0, 1.0], [0.0, 1.0]];
    let bottom = |poles: [f64; 4]| {
        Drawn::Spline(
            1,
            vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0],
            poles.map(|r| [r, 0.0]).to_vec(),
            vec![1.0; 4],
            [0.0, 3.0],
        )
    };
    for sweep in [FRAC_PI_2, TAU] {
        for backwards in [false, true] {
            for poles in [[0.0, 3.5, 0.0, 4.0], [0.0, 1.0, 3.0, 4.0]] {
                let label = format!("{poles:?}, backwards {backwards}, turned {sweep}");
                let mut topo = Topology::new();
                let drawn = [Some(bottom(poles)), None, None, None];
                let face = sided(&mut topo, &on, &corners, &drawn, (0, backwards));
                let (origin, along) = about_z();
                let body = revolve(&mut topo, face, origin, along, sweep);
                if poles[2] < poles[1] {
                    assert!(body.is_err(), "{label}");
                } else {
                    let body = body.unwrap_or_else(|e| panic!("{label}: {e}"));
                    let mass = mass_properties(&topo, body).unwrap().mass;
                    assert!((mass / (8.0 * sweep) - 1.0).abs() < 1e-9, "{label}: {mass}");
                }
            }
        }
    }
}

/// What is asked of a turned profile, given its label and sweep.
type Held<'a> = dyn Fn(&str, Topology, Result<SolidId, OperationsError>, f64) + 'a;

/// Turns the profile `corners` and `drawn` give, on each carrier, from two
/// corners and both ways round, about `z` by a quarter and all the way.
fn on_every_carrier(corners: &[[f64; 2]], drawn: &[Option<Drawn>], each: &Held) {
    on_carriers_with((corners, drawn), &|_, _| (), each);
}

/// The same, with each face changed by `change` before it is turned.
fn on_carriers_with(
    (corners, drawn): (&[[f64; 2]], &[Option<Drawn>]),
    change: &dyn Fn(&mut Topology, remus_topology::face::FaceId),
    each: &Held,
) {
    let on = plane(0.0, 0.0);
    for sweep in [FRAC_PI_2, TAU] {
        for spline_carrier in [false, true] {
            for way in [(0, false), (0, true), (2, false), (2, true)] {
                let mut topo = Topology::new();
                let face = sided(&mut topo, &on, corners, drawn, way);
                change(&mut topo, face);
                if spline_carrier {
                    on_flat_spline(&mut topo, face, &on);
                }
                let (origin, along) = about_z();
                let options = layout(drawn.iter().all(Option::is_none));
                let body = revolve_with_options(&mut topo, face, origin, along, sweep, options);
                let label = format!("carried {spline_carrier}, {way:?}, turned {sweep}");
                each(&label, topo, body, sweep);
            }
        }
    }
}

/// Outlines that cross themselves bound no body, whatever carries the face
/// and whatever kind of side does it. A carrier that was no plane once let
/// two crossing lines through, and the body came out with less than no volume.
#[test]
fn an_outline_that_crosses_itself_is_refused_on_any_carrier() {
    let arc = Drawn::Arc([40.0, 40.0], [20.0, 20.0], [0.0, PI]);
    let far = 91.415_926_535_894_94;
    let bent = [[20.0, 0.0], [60.0, 40.0], [20.0, 40.0], [far, 0.0]];
    let bow = |z: f64| {
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let poles = vec![[2.0, 0.0], [4.0, z], [6.0, 0.0]];
        Drawn::Spline(2, knots, poles, vec![1.0, 0.7, 1.0], [0.0, 1.0])
    };
    let knots = [[0.0; 4], [1.0; 4]].concat();
    let poles = vec![[2.0, 0.0], [7.0, 3.0], [0.0, 3.0], [5.0, 0.0]];
    let looped = Drawn::Spline(3, knots, poles, vec![1.0; 4], [0.0, 1.0]);
    let bow_tie = [[2.0, 0.0], [6.0, 3.0], [6.0, 0.0], [2.0, 3.0]];
    let straight = segment(bow_tie[0], bow_tie[1], &[0.0, 0.875, 0.125, 1.0], &[1.0; 4]);
    for (name, corners, drawn) in [
        // Its lines cross, and its arc touches neither.
        ("arc", bent.to_vec(), vec![None, Some(arc), None, None]),
        // As much area one way round as the other.
        ("bow tie", bow_tie.to_vec(), vec![None; 4]),
        (
            "bow tie of a spline",
            bow_tie.to_vec(),
            vec![Some(straight), None, None, None],
        ),
        // Through the side above it and back.
        (
            "bow",
            vec![[2.0, 0.0], [6.0, 0.0], [6.0, 1.0], [2.0, 1.0]],
            vec![Some(bow(4.0)), None, None, None],
        ),
        // A cubic with a loop of its own.
        (
            "loop",
            vec![[2.0, 0.0], [5.0, 0.0], [5.0, -1.0], [2.0, -1.0]],
            vec![Some(looped), None, None, None],
        ),
    ] {
        on_every_carrier(&corners, &drawn, &|label, topo, body, _| {
            assert!(body.is_err(), "{name}, {label}");
            assert_eq!(topo.solids().iter().count(), 0, "{name}, {label}");
        });
    }
    // The same bow, short of that side.
    let corners = [[2.0, 0.0], [6.0, 0.0], [6.0, 1.0], [2.0, 1.0]];
    let drawn = [Some(bow(1.5)), None, None, None];
    let mut outline = bow(1.5).points(20_000);
    outline.extend_from_slice(&corners[2..]);
    on_every_carrier(&corners, &drawn, &|label, topo, body, sweep| {
        let body = body.unwrap_or_else(|e| panic!("short bow, {label}: {e}"));
        hold(label, &topo, body, pappus(&outline, sweep));
    });
}

/// A cylinder with a notch round it from inside, which opens at a point of the
/// axis at each end: all the way round it is a void of its own that touches
/// the skin twice. Lines on a plane share one corner there, and the two shells
/// they sweep were handed out as one, in two parts.
#[test]
fn a_void_may_touch_the_skin_on_the_axis() {
    let corners = [[0.0, 0.0], [4.0, 0.0], [4.0, 1.0], [0.0, 1.0], [1.0, 0.5]];
    for stored in [false, true] {
        let mut drawn = vec![None; 5];
        if stored {
            drawn[4] = Some(segment(corners[4], corners[0], &[0.0, 0.4, 1.0], &[1.0; 3]));
        }
        on_every_carrier(&corners, &drawn, &|label, topo, body, sweep| {
            let label = format!("stored {stored}, {label}");
            let body = body.unwrap_or_else(|e| panic!("{label}: {e}"));
            hold(&label, &topo, body, pappus(&corners, sweep));
            if !stored && label.contains("carried false") && sweep > PI {
                assert_eq!(topo.solid(body).unwrap().inner_shells().len(), 1, "{label}");
            }
        });
    }
}

/// A side on the axis stored as a cubic whose poles run past each other,
/// though the curve does not turn back: a disc, by `π r² h`.
#[test]
fn a_side_on_the_axis_may_have_its_poles_out_of_order() {
    let corners = [[0.0, 1.0], [0.0, 0.0], [4.0, 0.0], [4.0, 1.0]];
    let side = segment(corners[0], corners[1], &[0.0, 0.875, 0.125, 1.0], &[1.0; 4]);
    let drawn = [Some(side), None, None, None];
    on_every_carrier(&corners, &drawn, &|label, topo, body, sweep| {
        let body = body.unwrap_or_else(|e| panic!("{label}: {e}"));
        hold(label, &topo, body, 8.0 * sweep);
    });
}

/// A boundary in no plane, turned all the way round `y`: it needs no caps,
/// and its first side sweeps the same stored as a line or as a spline.
///
/// `36 π` is `π ∮ ρ² dy`, up the side at `x = 4` and down the one at `x = 2`:
/// their `z`² terms take each other out.
#[test]
fn a_boundary_in_no_plane_turns_alike_with_a_line_stored_as_a_spline() {
    let corners = [
        Point3::new(2.0, 0.0, 0.0),
        Point3::new(4.0, 0.0, 0.6),
        Point3::new(4.0, 3.0, 0.0),
        Point3::new(2.0, 3.0, 0.6),
    ];
    let knots = |p: usize| [vec![0.0; p + 1], vec![1.0; p + 1]].concat();
    for shares in [
        &[][..],
        &[0.0, 1.0],
        &[0.0, 0.3, 1.0],
        &[0.0, 0.875, 0.125, 1.0],
    ] {
        for stored in 0..4 {
            let mut topo = Topology::new();
            let vertices = corners.map(|p| topo.add_vertex(Vertex::new(p, 1e-7)));
            let uses = (0..4).map(|i| {
                let (a, b) = (corners[i], corners[(i + 1) % 4]);
                let mut edge = Edge::new(vertices[i], vertices[(i + 1) % 4], EdgeCurve::Line);
                if i == stored && !shares.is_empty() {
                    let p = shares.len() - 1;
                    let poles = shares.iter().map(|&s| a + (b - a) * s).collect();
                    let curve = NurbsCurve::new(p, knots(p), poles, vec![1.0; p + 1]);
                    edge.set_curve(EdgeCurve::NurbsCurve(curve.unwrap()));
                    edge.set_trim(Some((0.0, 1.0)));
                }
                OrientedEdge::new(topo.add_edge(edge), true)
            });
            let wire = Wire::new(uses.collect(), true).unwrap();
            let wire = topo.add_wire(wire);
            let [a, b, c, d] = corners;
            let poles = vec![vec![a, d], vec![b, c]];
            let carrier =
                NurbsSurface::new(1, 1, knots(1), knots(1), poles, vec![vec![1.0; 2]; 2]).unwrap();
            let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Nurbs(carrier)));
            let along = Vec3::new(0.0, 1.0, 0.0);
            let body = revolve(&mut topo, face, Point3::new(0.0, 0.0, 0.0), along, TAU);
            let label = format!("side {stored} by {shares:?}");
            let body = body.unwrap_or_else(|e| panic!("{label}: {e}"));
            hold(&label, &topo, body, 36.0 * PI);
        }
    }
}

/// A square hole in a square, its wire run either way, on either carrier, its
/// sides lines or splines, the outline clear of the axis or on it: `θ ∬ r dA`
/// of the one less the other.
#[test]
fn a_hole_is_a_hole_whichever_way_its_wire_runs() {
    let on = plane(0.0, 0.0);
    let hole = [[2.0, 1.0], [4.0, 1.0], [4.0, 3.0], [2.0, 3.0]];
    let poles = [0.0, 0.875, 0.125, 1.0];
    let side = segment(hole[0], hole[1], &poles, &[1.0; 4]);
    for (low, sweep) in [(1.0, FRAC_PI_2), (0.0, FRAC_PI_2), (1.0, TAU), (0.0, TAU)] {
        let outline = [[low, 0.0], [6.0, 0.0], [6.0, 5.0], [low, 5.0]];
        for spline_carrier in [false, true] {
            for backwards in [false, true] {
                for stored in [false, true] {
                    let label = format!(
                        "from {low}, carried {spline_carrier}, backwards {backwards}, stored {stored}, \
                         turned {sweep}"
                    );
                    let mut topo = Topology::new();
                    let drawn = [stored.then(|| side.clone()), None, None, None];
                    let inner = sided(&mut topo, &on, &hole, &drawn, (0, backwards));
                    let outer = sided(&mut topo, &on, &outline, &[NONE; 4], (0, false));
                    let holes = vec![topo.face(inner).unwrap().outer_wire()];
                    let data = topo.face(outer).unwrap();
                    let (wire, surface) = (data.outer_wire(), data.surface().clone());
                    let face = topo.add_face(Face::new(wire, holes, surface));
                    if spline_carrier {
                        on_flat_spline(&mut topo, face, &on);
                    }
                    let (origin, along) = about_z();
                    let body = revolve(&mut topo, face, origin, along, sweep);
                    let body = body.unwrap_or_else(|e| panic!("{label}: {e}"));
                    let volume = pappus(&outline, sweep) - pappus(&hole, sweep);
                    hold(&label, &topo, body, volume);
                }
            }
        }
    }
}

/// A side whose stored curve ends beside its corner, within the tolerance that
/// corner states, is swept from the corner itself. Where it ended a little past
/// the side it meets there, the two were once read as crossing: a spline, an
/// ellipse and an arc, steep and shallow, at either end.
///
/// The volume is that of the outline with the side drawn from the corner. The
/// first two have it in closed form: `x = 6 + t (1 − t) / 2` over
/// `z = 4t + 2t²` adds `½ ∫ (x² − 36) dz = 3.025` to the rectangle's
/// `∬ r dA = 96`.
#[test]
fn a_side_that_ends_beside_its_corner_meets_it_there() {
    let bezier = |poles: Vec<[f64; 2]>| {
        let p = poles.len() - 1;
        let knots = [vec![0.0; p + 1], vec![1.0; p + 1]].concat();
        Drawn::Spline(p, knots, poles, vec![1.0; p + 1], [0.0, 1.0])
    };
    let square = [[2.0, 0.0], [6.0, 0.0], [6.0, 6.0], [2.0, 6.0]];
    let right = |from: [f64; 2], to: [f64; 2]| bezier(vec![from, [6.25, 2.0], to]);
    let low = |from: [f64; 2]| bezier(vec![from, [5.0, 0.08], [3.0, 1.0], [2.0, 3.0]]);
    let wedge = [[2.0, 0.0], [6.0, 0.0], [2.0, 3.0]];
    // An arc and half an ellipse about (6, 3), their ends a hair past the
    // corners, by the angle `past`.
    let round = |a: f64, past: f64| {
        let turn = [-FRAC_PI_2 - past, FRAC_PI_2 + past];
        Drawn::Arc([6.0, 3.0], [a, 3.0], turn)
    };
    // The top as a cubic, for what crosses the arc to be a spline.
    let top = bezier(vec![[6.0, 6.0], [5.0, 6.5], [3.0, 6.5], [2.0, 6.0]]);
    let off = [5.999_996, -8e-6];
    let whole = [[0.0, 0.0], [6.0, 0.0], [6.0, 5.0], [0.0, 6.0]];
    let dome = |to: [f64; 2]| bezier(vec![whole[2], [4.0, 7.0], [2.0, 7.0], to]);
    let slope = |to: [f64; 2]| bezier(vec![whole[2], to]);
    for (name, corners, stored, meant) in [
        (
            "steep",
            square.to_vec(),
            vec![None, Some(right(off, square[2])), None, None],
            right(square[1], square[2]),
        ),
        (
            "far end",
            square.to_vec(),
            vec![
                None,
                Some(right(square[1], [5.999_996, 6.000_008])),
                None,
                None,
            ],
            right(square[1], square[2]),
        ),
        (
            "shallow",
            wedge.to_vec(),
            vec![None, Some(low([6.0, -8e-6])), None],
            low([6.0, 0.0]),
        ),
        (
            "ellipse",
            square.to_vec(),
            vec![None, Some(round(5.0, 3e-6)), Some(top.clone()), None],
            round(5.0, 0.0),
        ),
        // Past the axis its corner lies on, bowed and straight.
        (
            "dome",
            whole.to_vec(),
            vec![None, None, Some(dome([-8e-6, 6.000_002])), None],
            dome(whole[3]),
        ),
        (
            "cone",
            whole.to_vec(),
            vec![None, None, Some(slope([-8e-6, 6.000_002])), None],
            slope(whole[3]),
        ),
        (
            "arc",
            square.to_vec(),
            vec![None, Some(round(3.0, 3e-6)), Some(top.clone()), None],
            round(3.0, 0.0),
        ),
    ] {
        // Every side in turn, the one it is about as it is meant.
        let mut outline = Vec::new();
        let mut meant = Some(meant);
        for (i, side) in stored.iter().enumerate() {
            match side {
                None => outline.push(corners[i]),
                Some(side) => {
                    let drawn = meant.take_if(|_| side.ends() != top.ends());
                    outline.extend(drawn.as_ref().unwrap_or(side).points(20_000));
                }
            }
        }
        if ["steep", "far end"].contains(&name) {
            assert!((pappus(&outline, 1.0) - 99.025).abs() < 1e-7, "{name}");
        }
        on_carriers_with(
            (&corners, &stored),
            &|topo, face| loosen(topo, face, 3e-5),
            &|label, topo, body, sweep| {
                let label = format!("{name}, {label}");
                let body = body.unwrap_or_else(|e| panic!("{label}: {e}"));
                holds_mass(&label, &topo, body, pappus(&outline, sweep), 1e-5);
            },
        );
    }
    // A side that goes on to cross the one it meets is refused all the same.
    let through = bezier(vec![off, [6.25, 2.0], [4.0, -8.0], [6.0, 6.0]]);
    let drawn = [None, Some(through), None, None];
    on_carriers_with(
        (&square, &drawn),
        &|topo, face| loosen(topo, face, 3e-5),
        &|label, topo, body, _| {
            assert!(body.is_err(), "{label}");
            assert_eq!(topo.solids().iter().count(), 0, "{label}");
        },
    );
}

/// Has every corner of a face state `tolerance`.
fn loosen(topo: &mut Topology, face: remus_topology::face::FaceId, tolerance: f64) {
    let wire = topo.face(face).unwrap().outer_wire();
    let uses = topo.wire(wire).unwrap().edges().to_vec();
    for use_ in uses {
        let start = topo.edge(use_.edge()).unwrap().start();
        topo.vertex_mut(start)
            .unwrap()
            .set_tolerance(tolerance)
            .unwrap();
    }
}

/// Holds a body to a volume to `within` of it, wound outward.
fn holds_mass(label: &str, topo: &Topology, body: SolidId, volume: f64, within: f64) {
    let report = validate_solid(topo, body).unwrap();
    assert!(report.is_valid(), "{label}: {:?}", report.issues);
    let mass = mass_properties(topo, body).unwrap().mass;
    assert!(
        (mass / volume - 1.0).abs() < within,
        "{label}: {mass}, drawn {volume}"
    );
}

/// The Bézier curve on `poles` cut at each of `cuts`, by de Casteljau: the
/// same curve on more knots.
fn cut_at(poles: &[Point3], cuts: &[f64]) -> NurbsCurve {
    let p = poles.len() - 1;
    let (mut knots, mut points) = (vec![0.0; p + 1], Vec::new());
    let (mut rest, mut from) = (poles.to_vec(), 0.0);
    for &cut in cuts {
        let share = (cut - from) / (1.0 - from);
        let (mut left, mut right) = (vec![rest[0]], vec![rest[p]]);
        while rest.len() > 1 {
            rest = rest
                .windows(2)
                .map(|w| w[0] + (w[1] - w[0]) * share)
                .collect();
            left.push(rest[0]);
            right.push(rest[rest.len() - 1]);
        }
        points.extend_from_slice(&left[..p]);
        knots.extend(vec![cut; p]);
        right.reverse();
        (rest, from) = (right, cut);
    }
    points.extend(rest);
    knots.extend(vec![1.0; p + 1]);
    let weights = vec![1.0; points.len()];
    NurbsCurve::new(p, knots, points, weights).unwrap()
}

/// A curve is the same curve on more knots, and so is what is said of it: a
/// side whose poles stray from the plane, or from the axis it runs along, by
/// more than the tolerance while the curve itself does not, and one that does
/// stray. Only a curve cut fine enough was once let through.
///
/// `θ ∬ r dA`: with `z = −3t (1 − t)` over `x = 2 + 3t + 3t² − 2t³` the bow
/// adds `3 ∫ t (1 − t) x x′ dt = 8.4` to the rectangle's `∬ r dA = 96`.
#[test]
fn more_knots_change_nothing_about_a_side() {
    let cuts: [&[f64]; 4] = [&[], &[0.5], &[0.25, 0.5, 0.75], &[0.1, 0.11, 0.9]];
    let bow = |y: f64| {
        [
            [2.0, 0.0, 0.0],
            [3.0, y, -1.0],
            [5.0, -y, -1.0],
            [6.0, 0.0, 0.0],
        ]
        .map(|[x, y, z]| Point3::new(x, y, z))
    };
    let square = [[2.0, 0.0], [6.0, 0.0], [6.0, 6.0], [2.0, 6.0]];
    let up = |y: f64| {
        [[0.0, 0.0, 1.0], [y, y, 0.7], [-y, -y, 0.3], [0.0, 0.0, 0.0]]
            .map(|[x, y, z]| Point3::new(x, y, z))
    };
    let disc = [[0.0, 1.0], [0.0, 0.0], [4.0, 0.0], [4.0, 1.0]];
    for cuts in cuts {
        let store = |poles: [Point3; 4]| {
            move |topo: &mut Topology, face| {
                let wire = topo.face(face).unwrap().outer_wire();
                let ends = |topo: &Topology, id| {
                    let edge = topo.edge(id).unwrap();
                    [edge.start(), edge.end()].map(|v| topo.vertex(v).unwrap().point())
                };
                let uses = topo.wire(wire).unwrap().edges().to_vec();
                let found = uses
                    .iter()
                    .find(|u| ends(topo, u.edge()) == [poles[0], poles[3]]);
                let edge = topo.edge_mut(found.unwrap().edge()).unwrap();
                edge.set_curve(EdgeCurve::NurbsCurve(cut_at(&poles, cuts)));
                edge.set_trim(Some((0.0, 1.0)));
            }
        };
        let none = [NONE; 4];
        on_carriers_with(
            (&square, &none),
            &store(bow(2.5e-7)),
            &|label, topo, body, sweep| {
                let label = format!("bow cut at {cuts:?}, {label}");
                let body = body.unwrap_or_else(|e| panic!("{label}: {e}"));
                hold(&label, &topo, body, sweep * 104.4);
            },
        );
        on_carriers_with(
            (&disc, &none),
            &store(up(1.5e-7)),
            &|label, topo, body, sweep| {
                let label = format!("axis cut at {cuts:?}, {label}");
                let body = body.unwrap_or_else(|e| panic!("{label}: {e}"));
                hold(&label, &topo, body, sweep * 8.0);
            },
        );
        on_carriers_with((&square, &none), &store(bow(4e-7)), &|label, _, body, _| {
            if label.contains("carried true") {
                assert!(body.is_err(), "stray bow cut at {cuts:?}, {label}");
            }
        });
    }
}

const NONE: Option<Drawn> = None;

/// A quarter of a cone, square corners on its axis, drilled blind into its
/// round side: the cut is refused, on `main` too, with one edge left free.
#[test]
#[ignore = "ready repro: the exact cut leaves one free edge on the quarter cone's axis corners"]
fn a_quarter_cone_takes_a_blind_hole() {
    let mut topo = Topology::new();
    let on = plane(0.0, 0.0);
    let cone = [[6.0, 0.0], [0.0, 8.0], [0.0, 0.0]];
    let face = sided(&mut topo, &on, &cone, &[None, None, None], (0, false));
    let (origin, along) = about_z();
    let blank = revolve(&mut topo, face, origin, along, FRAC_PI_2).unwrap();
    let drill = make_cylinder(&mut topo, 0.6, 6.0).unwrap();
    // The drill's own axis laid along the bisector, from `r = 2.5` out.
    let half = FRAC_PI_2 / 2.0;
    let laid = Mat4::translation(2.5 * half.cos(), 2.5 * half.sin(), 2.4)
        * Mat4::rotation_z(half)
        * Mat4::rotation_y(FRAC_PI_2);
    transform_solid(&mut topo, drill, &laid).unwrap();
    let mut context = OperationContext::new();
    context.fallback = FallbackPolicy::ExactOnly;
    let bored = boolean_with_context(&mut topo, BooleanOp::Cut, blank, drill, &context)
        .unwrap()
        .solid;
    assert!(validate_solid(&topo, bored).unwrap().is_valid());
    let mass = mass_properties(&topo, bored).unwrap().mass;
    assert!((mass - 73.487_741_221_374).abs() < 1e-7, "{mass}");
}
