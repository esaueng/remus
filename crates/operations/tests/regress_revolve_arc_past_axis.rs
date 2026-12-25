//! Profiles with curved edges no ring torus or sphere carries: an arc whose
//! radius is larger than its centre's distance from the axis, an arc on the
//! far side of its centre, ellipses and splines.
//!
//! Such an edge was swept as the straight chord between its ends. The solid
//! validated and its mesh was closed, but its volume was the chord's: a disc
//! with rims rounded at 1.8 about centres 0.6 from the axis read 82.787 and
//! holds 101.974. In a full turn, a void on the axis was also filed in the
//! outer shell.
//!
//! Oracles: Pappus on the drawn curves, `θ · ½ ∮ r² dz` for the volume and
//! `θ ∫ r ds` with two copies of the profile for the area, by Gauss
//! quadrature; and points classified against the drawn profile.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_math::curves::{Circle3D, Ellipse3D};
use remus_math::mat::Mat4;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::quadrature::gauss_legendre_points;
use remus_math::vec::Point3;
use remus_operations::OperationsError;
use remus_operations::classify::{PointClassification, classify_point};
use remus_operations::measure::{mass_properties, solid_surface_area, solid_volume};
use remus_operations::revolve::{AxisCorners, RevolveOptions, revolve_with_options};
use remus_operations::tessellate::tessellate_solid_grouped_with_tolerance;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

mod revolve_support;
use revolve_support::mesh_faults;

/// One edge of a profile in `(r, z)`, over `t` in `[0, 1]`.
#[derive(Clone, Copy)]
enum Seg {
    Line([f64; 2], [f64; 2]),
    /// Centre, semi-axes along `r` and `z` (equal for a circle), first angle
    /// and sweep.
    Arc([f64; 2], [f64; 2], f64, f64),
    Cubic([[f64; 2]; 4]),
}

impl Seg {
    fn at(self, t: f64) -> [f64; 2] {
        match self {
            Self::Line(a, b) => [0, 1].map(|k| (b[k] - a[k]).mul_add(t, a[k])),
            Self::Arc(c, [a, b], from, sweep) => {
                let (s, k) = sweep.mul_add(t, from).sin_cos();
                [a.mul_add(k, c[0]), b.mul_add(s, c[1])]
            }
            Self::Cubic(p) => {
                let u = 1.0 - t;
                let w = [u * u * u, 3.0 * u * u * t, 3.0 * u * t * t, t * t * t];
                [0, 1].map(|k| (0..4).map(|i| w[i] * p[i][k]).sum())
            }
        }
    }

    fn slope(self, t: f64) -> [f64; 2] {
        match self {
            Self::Line(a, b) => [b[0] - a[0], b[1] - a[1]],
            Self::Arc(_, [a, b], from, sweep) => {
                let (s, k) = sweep.mul_add(t, from).sin_cos();
                [-a * s * sweep, b * k * sweep]
            }
            Self::Cubic(p) => {
                let u = 1.0 - t;
                let w = [3.0 * u * u, 6.0 * u * t, 3.0 * t * t];
                [0, 1].map(|k| (0..3).map(|i| w[i] * (p[i + 1][k] - p[i][k])).sum())
            }
        }
    }

    fn reversed(self) -> Self {
        match self {
            Self::Line(a, b) => Self::Line(b, a),
            Self::Arc(c, r, from, sweep) => Self::Arc(c, r, from + sweep, -sweep),
            Self::Cubic([a, b, c, d]) => Self::Cubic([d, c, b, a]),
        }
    }
}

fn circle(c: [f64; 2], r: f64, from: f64, to: f64) -> Seg {
    Seg::Arc(c, [r, r], from, to - from)
}

/// `first` closed by straight edges through `via`.
fn closed(first: &[Seg], via: &[[f64; 2]]) -> Vec<Seg> {
    let mut out = first.to_vec();
    let mut from = first[first.len() - 1].at(1.0);
    for &to in via {
        out.push(Seg::Line(from, to));
        from = to;
    }
    let start = first[0].at(0.0);
    if (from[0] - start[0]).hypot(from[1] - start[1]) > 1e-9 {
        out.push(Seg::Line(from, start));
    }
    out
}

/// Volume and surface area of the profile turned by `sweep`.
fn pappus(profile: &[Seg], sweep: f64) -> (f64, f64) {
    let (mut moment, mut area, mut wall) = (0.0, 0.0, 0.0);
    for seg in profile {
        for k in 0..32 {
            for g in gauss_legendre_points(16) {
                let t = 0.5_f64.mul_add(g.x + 1.0, f64::from(k)) / 32.0;
                let ([r, _], [dr, dz], w) = (seg.at(t), seg.slope(t), g.w / 64.0);
                moment += w * 0.5 * r * r * dz;
                area += w * r * dz;
                wall += w * r * dr.hypot(dz);
            }
        }
    }
    let caps = if sweep < TAU { 2.0 * area.abs() } else { 0.0 };
    (sweep * moment.abs(), sweep.mul_add(wall, caps))
}

/// Whether `q` is inside the profile, unless it is too near to tell.
fn inside(profile: &[Seg], q: [f64; 2]) -> Option<bool> {
    let mut turns = 0.0;
    let mut last: Option<f64> = None;
    let points = profile
        .iter()
        .flat_map(|seg| (0..=300).map(|k| seg.at(f64::from(k) / 300.0)));
    for p in points {
        let d = [p[0] - q[0], p[1] - q[1]];
        if d[0].hypot(d[1]) < 0.03 {
            return None;
        }
        let a = d[1].atan2(d[0]);
        if let Some(last) = last {
            turns += (a - last + PI).rem_euclid(TAU) - PI;
        }
        last = Some(a);
    }
    Some(turns.abs() > PI)
}

/// How a profile is stored and placed.
#[derive(Clone)]
struct Setup {
    scale: f64,
    place: Mat4,
    /// Edges stored against the wire.
    against: bool,
    /// The face's normal turned over, and the axis with it.
    over: bool,
}

fn plain() -> Setup {
    Setup {
        scale: 1.0,
        place: Mat4::identity(),
        against: false,
        over: false,
    }
}

fn setups() -> [Setup; 4] {
    let turned = Mat4::translation(40.0, -70.0, 25.0)
        * Mat4::rotation_x(0.7)
        * Mat4::rotation_z(1.1)
        * Mat4::rotation_y(-0.4);
    let at = |scale, against, over| Setup {
        scale,
        place: turned,
        against,
        over,
    };
    [
        plain(),
        at(1.0, false, true),
        at(0.01, true, false),
        at(100.0, true, true),
    ]
}

/// `profile` revolved by `sweep` about the placed `z` axis.
fn revolved(
    topo: &mut Topology,
    profile: &[Seg],
    setup: &Setup,
    sweep: f64,
) -> Result<SolidId, OperationsError> {
    let s = setup.scale;
    let m = &setup.place;
    let point = |q: [f64; 2]| m.mul_point(Point3::new(q[0] * s, 0.0, q[1] * s));
    let origin = point([0.0, 0.0]);
    let ex = m.mul_point(Point3::new(1.0, 0.0, 0.0)) - origin;
    let ez = m.mul_point(Point3::new(0.0, 0.0, 1.0)) - origin;
    // Right-handed about the way from `r` to `z`.
    let up = ex.cross(ez);
    let vertices: Vec<_> = profile
        .iter()
        .map(|seg| topo.add_vertex(Vertex::new(point(seg.at(0.0)), 1e-7)))
        .collect();
    let n = profile.len();
    let mut uses = Vec::new();
    for (i, &seg) in profile.iter().enumerate() {
        let (mut from, mut to) = (vertices[i], vertices[(i + 1) % n]);
        let seg = if setup.against {
            std::mem::swap(&mut from, &mut to);
            seg.reversed()
        } else {
            seg
        };
        let mut trim = None;
        let curve = match seg {
            Seg::Line(..) => EdgeCurve::Line,
            Seg::Arc(c, [a, b], start, turn) => {
                let (normal, start) = if turn > 0.0 {
                    (up, start)
                } else {
                    (-up, -start)
                };
                let start = start.rem_euclid(TAU);
                trim = Some((start, start + turn.abs()));
                if a.to_bits() == b.to_bits() {
                    EdgeCurve::Circle(Circle3D::new_with_ref(point(c), normal, a * s, ex).unwrap())
                } else {
                    let (c, a, b) = (point(c), a * s, b * s);
                    EdgeCurve::Ellipse(Ellipse3D::new_with_ref(c, normal, a, b, ex).unwrap())
                }
            }
            Seg::Cubic(p) => {
                trim = Some((0.0, 1.0));
                let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
                let poles = p.map(point).to_vec();
                EdgeCurve::NurbsCurve(NurbsCurve::new(3, knots, poles, vec![1.0; 4]).unwrap())
            }
        };
        let mut edge = Edge::new(from, to, curve);
        edge.set_trim(trim);
        uses.push(OrientedEdge::new(topo.add_edge(edge), !setup.against));
    }
    let wire = topo.add_wire(Wire::new(uses, true).unwrap());
    let (normal, axis) = if setup.over { (-up, -ez) } else { (up, ez) };
    let d = normal.dot(origin - Point3::new(0.0, 0.0, 0.0));
    let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Plane { normal, d }));
    // A straight profile's walls all face out only where its corners on the
    // axis are shared; saved references hold the default to the old walls.
    let straight = profile.iter().all(|side| matches!(side, Seg::Line(..)));
    let corners = if straight {
        AxisCorners::Shared
    } else {
        AxisCorners::PerRing
    };
    let options = RevolveOptions::new().with_axis_corners(corners);
    revolve_with_options(topo, face, origin, axis, sweep, options)
}

/// Builds the body and holds it to the drawn profile.
fn check(name: &str, profile: &[Seg], setup: &Setup, degrees: f64) {
    let label = format!("{name}, {degrees} degrees, scale {}", setup.scale);
    let sweep = if degrees < 360.0 {
        degrees.to_radians()
    } else {
        TAU
    };
    let s = setup.scale;
    let (volume, area) = pappus(profile, sweep);
    let (volume, area) = (volume * s * s * s, area * s * s);
    let mut topo = Topology::new();
    let body =
        revolved(&mut topo, profile, setup, sweep).unwrap_or_else(|e| panic!("{label}: {e}"));
    let report = validate_solid(&topo, body).unwrap();
    assert!(report.is_valid(), "{label}: {:?}", report.issues);

    // Off the origin, rounding keeps some patches from being read as whole
    // rectangles, and their trims are sampled: up to 2e-9 of the volume at
    // full size, 1.1e-6 on a part 1e-2 across eighty units out.
    let near = if s < 1.0 { 2e-6 } else { 1e-8 };
    let mass = mass_properties(&topo, body).unwrap().mass;
    assert!(
        (mass / volume - 1.0).abs() < near,
        "{label}: mass {mass}, drawn {volume}"
    );
    let read = solid_volume(&topo, body, 0.01 * s).unwrap();
    assert!(
        (read / volume - 1.0).abs() < 1e-3,
        "{label}: volume {read}, drawn {volume}"
    );
    let analytic = solid_faces(&topo, body)
        .unwrap()
        .iter()
        .all(|&f| !matches!(topo.face(f).unwrap().surface(), FaceSurface::Nurbs(_)));
    let skin = solid_surface_area(&topo, body, 0.01 * s).unwrap();
    // A NURBS wall's area is read on its mesh.
    let near = if analytic { 1e-8 } else { 1.5e-2 };
    assert!(
        (skin / area - 1.0).abs() < near,
        "{label}: area {skin}, drawn {area}"
    );

    let (mesh, _) = tessellate_solid_grouped_with_tolerance(&topo, body, 0.01 * s, 0.5).unwrap();
    assert_eq!(mesh_faults(&topo, body, &mesh), (0, 0), "{label}: mesh");
    let from = mesh.positions[0];
    let six: f64 = mesh
        .indices
        .chunks_exact(3)
        .map(|t| {
            let [a, b, c] = [0, 1, 2].map(|k| mesh.positions[t[k] as usize] - from);
            a.dot(b.cross(c))
        })
        .sum();
    assert!(
        (six / 6.0 - volume).abs() < 0.011 * s * area,
        "{label}: the mesh encloses {}, drawn {volume}",
        six / 6.0
    );
}

/// Points about the axis, against the profile they fall on.
fn probe(name: &str, profile: &[Seg], degrees: f64) {
    let sweep = degrees.to_radians().min(TAU);
    let mut topo = Topology::new();
    let body = revolved(&mut topo, profile, &plain(), sweep).unwrap();
    let ends: Vec<_> = profile
        .iter()
        .flat_map(|seg| (0..=8).map(|k| seg.at(f64::from(k) / 8.0)))
        .collect();
    let most = |k: usize, sign: f64| ends.iter().fold(f64::MIN, |m, p| m.max(sign * p[k]));
    let (wide, low, high) = (most(0, 1.0), -most(1, -1.0), most(1, 1.0));
    let mut counts = [0; 2];
    for (i, k) in (0..7).flat_map(|i| (0..11).map(move |k| (i, k))) {
        // Past the profile by a tenth of it on each side.
        let q = [
            wide * f64::from(i).mul_add(0.17, 0.07),
            (high - low).mul_add(f64::from(k).mul_add(0.12, -0.1), low),
        ];
        let Some(held) = inside(profile, q) else {
            continue;
        };
        for angle in [0.3_f64, 2.2, -0.5] {
            let held = held && (degrees >= 360.0 || (angle > 0.0 && angle < sweep));
            let p = Point3::new(q[0] * angle.cos(), q[0] * angle.sin(), q[1]);
            let want = if held {
                PointClassification::Inside
            } else {
                PointClassification::Outside
            };
            let got = classify_point(&topo, body, p, 0.01, 1e-7).unwrap();
            assert_eq!(got, want, "{name}, {degrees} degrees: {q:?} at {angle}");
            counts[usize::from(held)] += 1;
        }
    }
    assert!(counts[0] > 30 && counts[1] > 10, "{name}: {counts:?}");
}

/// An arc of radius 1 about `(c, 0)`, `c < 1`, meets the axis at this angle.
fn reach(c: f64) -> f64 {
    (-c).acos()
}

/// Arcs of radius 1 about centres before, on and past the axis, bulging out
/// of the body and into it, clear of the axis and ending on it.
fn arc_profiles(c: f64) -> Vec<(String, Vec<Seg>)> {
    let top = reach(c);
    let clear = circle([c, 0.0], 1.0, -0.55 * top, 0.8 * top);
    let ([r0, z0], [r1, z1]) = (clear.at(0.0), clear.at(1.0));
    let bore = 0.5 * r0.min(r1);
    let cap = circle([c, 0.0], 1.0, 0.0, top);
    let lens = circle([c, 0.0], 1.0, -top, top);
    let drum = [[0.0, -2.0], [4.0, -2.0], [4.0, 2.0], [0.0, 2.0]];
    let mut out = vec![
        ("bored", closed(&[clear], &[[bore, z1], [bore, z0]])),
        ("solid", closed(&[clear], &[[0.0, z1], [0.0, z0]])),
        (
            "groove",
            closed(
                &[clear.reversed()],
                &[[r0, -3.0], [4.0, -3.0], [4.0, 3.0], [r1, 3.0]],
            ),
        ),
        ("dome", closed(&[cap], &[[0.0, -1.0], [1.0 + c, -1.0]])),
        (
            "dimple",
            closed(&[cap.reversed()], &[[4.0, 0.0], [4.0, 2.0], [0.0, 2.0]]),
        ),
    ];
    // A whole ball's meridian is one the sphere path answers for.
    if c != 0.0 {
        out.push(("lens", closed(&[lens], &[])));
        out.push(("void", closed(&[lens.reversed()], &drum)));
    }
    out.into_iter()
        .map(|(name, p)| (format!("{name} about {c}"), p))
        .collect()
}

fn other_profiles() -> Vec<(String, Vec<Seg>)> {
    let ellipse = |c, from, to: f64| Seg::Arc([c, 0.0], [1.5, 1.0], from, to - from);
    let egg = (-0.2_f64).acos();
    let spline = |end| Seg::Cubic([[2.0, 0.0], [3.5, 0.5], [1.0, 1.5], [end, 2.0]]);
    let drum = [[0.0, -2.0], [4.0, -2.0], [4.0, 2.0], [0.0, 2.0]];
    let diamond = [
        Seg::Line([0.0, 1.0], [1.0, 0.0]),
        Seg::Line([1.0, 0.0], [0.0, -1.0]),
    ];
    let bored = ellipse(2.0, -1.0, 1.0);
    let ([_, z0], [_, z1]) = (bored.at(0.0), bored.at(1.0));
    [
        ("ellipse ring", closed(&[bored], &[[0.5, z1], [0.5, z0]])),
        (
            "ellipse dome",
            closed(&[ellipse(0.0, 0.0, FRAC_PI_2)], &[[0.0, -1.0], [1.5, -1.0]]),
        ),
        ("ellipse egg", closed(&[ellipse(0.3, -egg, egg)], &[])),
        (
            "spline ring",
            closed(&[spline(2.0)], &[[0.5, 2.0], [0.5, 0.0]]),
        ),
        (
            "spline post",
            closed(&[spline(2.0)], &[[0.0, 2.0], [0.0, 0.0]]),
        ),
        ("spline dome", closed(&[spline(0.0)], &[[0.0, 0.0]])),
        ("diamond void", closed(&diamond, &drum)),
    ]
    .map(|(name, p)| (name.to_string(), p))
    .into()
}

/// A disc of radius 2.4 and height 6.6, both rims rounded at 1.8.
fn rounded_disc() -> Vec<Seg> {
    closed(
        &[
            circle([0.6, -1.5], 1.8, -FRAC_PI_2, 0.0),
            Seg::Line([2.4, -1.5], [2.4, 1.5]),
            circle([0.6, 1.5], 1.8, 0.0, FRAC_PI_2),
        ],
        &[[0.0, 3.3], [0.0, -3.3]],
    )
}

#[test]
fn a_rim_rounded_past_the_axis_holds_its_volume() {
    let disc = rounded_disc();
    let mut topo = Topology::new();
    let body = revolved(&mut topo, &disc, &plain(), TAU).unwrap();
    // The straight middle, and twice the section `(0.6 + √(1.8² − z²))²`.
    let round = 0.6_f64.powi(2).mul_add(
        1.8,
        2.0_f64.mul_add(0.6 * PI / 4.0 * 1.8 * 1.8, 2.0 / 3.0 * 1.8_f64.powi(3)),
    );
    let volume = PI * 2.4_f64.powi(2).mul_add(3.0, 2.0 * round);
    assert!((volume - 101.974).abs() < 1e-3);
    let mass = mass_properties(&topo, body).unwrap().mass;
    assert!((mass / volume - 1.0).abs() < 1e-12, "{mass} for {volume}");
    // The band is the exact torus, though its tube reaches past the axis.
    let tori = solid_faces(&topo, body)
        .unwrap()
        .iter()
        .filter(|&&f| {
            matches!(topo.face(f).unwrap().surface(), FaceSurface::Torus(t)
                if (t.major_radius() - 0.6).abs() < 1e-12 && (t.minor_radius() - 1.8).abs() < 1e-12)
        })
        .count();
    assert_eq!(tori, 2);
    for setup in &setups() {
        for degrees in [360.0, 90.0, 200.0] {
            check("rounded disc", &disc, setup, degrees);
        }
    }
    probe("rounded disc", &disc, 360.0);
    probe("rounded disc", &disc, 200.0);
}

fn check_all(profiles: &[(String, Vec<Seg>)]) {
    for (name, profile) in profiles {
        for (setup, turns) in setups().iter().zip([
            [360.0, 140.0],
            [360.0, 270.0],
            [180.0, 360.0],
            [50.0, 360.0],
        ]) {
            for degrees in turns {
                check(name, profile, setup, degrees);
            }
        }
    }
}

#[test]
fn arcs_about_centres_before_the_axis_sweep_their_own_curve() {
    check_all(&arc_profiles(0.6));
}

#[test]
fn arcs_about_centres_past_the_axis_sweep_their_own_curve() {
    check_all(&arc_profiles(-0.6));
}

#[test]
fn arcs_about_centres_on_and_beside_the_axis_sweep_their_own_curve() {
    for c in [0.0, 1e-3, -1e-3] {
        for (name, profile) in arc_profiles(c) {
            check(&name, &profile, &plain(), 360.0);
            check(&name, &profile, &setups()[1], 140.0);
        }
    }
}

#[test]
fn ellipses_splines_and_voids_on_the_axis_sweep_their_own_curve() {
    check_all(&other_profiles());
}

#[test]
fn points_about_the_axis_fall_on_the_side_the_profile_draws() {
    let mut profiles = arc_profiles(0.6);
    profiles.extend(arc_profiles(-0.4));
    profiles.extend(other_profiles());
    for (i, (name, profile)) in profiles.iter().enumerate() {
        probe(name, profile, if i % 2 == 0 { 360.0 } else { 140.0 });
    }
}

/// An arc flatter than a rim's own rounding: its circle is a thousand to ten
/// thousand times the part.
#[test]
fn a_nearly_flat_dome_reaches_the_axis() {
    for radius in [1e2_f64, 1e3, 1e4] {
        let drop = radius.mul_add(radius, -1.0).sqrt();
        let round = 1.5_f64.hypot(drop);
        let cap = circle([-0.5, -drop], round, drop.atan2(1.5), (0.5 / round).acos());
        let dome = closed(&[cap], &[[0.0, -1.0], [1.0, -1.0]]);
        for degrees in [360.0, 90.0, 140.0] {
            check("flat dome", &dome, &plain(), degrees);
        }
    }
}

/// The curve itself touching or crossing the axis has no such solid, and is
/// refused with no solid left behind.
#[test]
fn an_arc_through_the_axis_is_refused() {
    let crossing = closed(
        &[circle([0.6, 0.0], 1.0, -0.5, 2.8)],
        &[[2.0, 0.4], [2.0, -0.4]],
    );
    let touching = closed(
        &[circle([1.0, 0.0], 1.0, 2.0, 4.0)],
        &[[2.0, -1.0], [2.0, 1.0]],
    );
    for (name, profile) in [("crossing", crossing), ("touching", touching)] {
        for sweep in [TAU, 2.0] {
            let mut topo = Topology::new();
            assert!(
                revolved(&mut topo, &profile, &plain(), sweep).is_err(),
                "{name}"
            );
            assert_eq!(topo.solids().iter().count(), 0, "{name}");
        }
    }
}
