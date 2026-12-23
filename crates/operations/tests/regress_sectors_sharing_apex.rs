//! Two sectors of one ball sharing their apex.
//!
//! Each sector is the turn of an axis, a generator and an arc of the radius-5
//! ball about its own axis: a pointed cone and a spherical cap. Two such
//! sectors with their apexes at the ball's centre and axes `s` apart share
//! the sector over the solid angle `Ω` both cones hold. Their cones meet only
//! along rulings through the common apex, which the surface marcher cannot
//! start from: it returned no section, so the boolean classified every face
//! whole and accepted `a ∩ b = b` (45.727 for 34.961) and a 154.18
//! intersection of two sectors sharing 8.104.
//!
//! No section through a shared apex can be built yet: the face splitter
//! cannot close a loop through a pointed cone's apex, and pairs meeting only
//! at the apex are still classified wrongly about it. So phase FF refuses
//! every pair of pointed cone faces ending at one apex (unless both lie on
//! one nappe), and every boolean of every pair here, in both orders, must be
//! exact and agree with the oracle, or be refused by that refusal and no
//! other: never a wrong solid, never a refusal for another reason. The
//! oracle is independent of the kernel: `Ω` integrated over the polar angle
//! about one axis of the azimuth the other cone holds (checked against the
//! Gauss–Bonnet closed form), `V = r³Ω/3`, and the skins from the arcs `ψ` of
//! each rim inside the other cone.

#![allow(
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::many_single_char_names,
    clippy::unreadable_literal
)]

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_algo::error::AlgoError;
use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::curves::Circle3D;
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, BooleanQuality, boolean_with_context};
use remus_operations::measure::{mass_properties, solid_area_with_ruled_walls};
use remus_operations::primitives::make_cone;
use remus_operations::transform::transform_solid;
use remus_operations::validate::{Severity, validate_solid};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

const R: f64 = 5.0;
const TOL: f64 = 1e-7;

/// A right-handed frame: origin, `x` and `z` (the sector's axis).
#[derive(Clone, Copy)]
struct Frame {
    origin: [f64; 3],
    x: [f64; 3],
    z: [f64; 3],
}

fn v(a: [f64; 3]) -> Vec3 {
    Vec3::new(a[0], a[1], a[2])
}

/// The sector of the ball of radius 5 about the frame's origin within the
/// half-angle `h` of its `z`, sketched in the plane of `x` and `z` and turned
/// whole about `z`.
fn sector(topo: &mut Topology, f: Frame, h: f64) -> SolidId {
    let radius = R;
    let (o, x, y) = (
        Point3::new(f.origin[0], f.origin[1], f.origin[2]),
        v(f.x),
        v(f.z),
    );
    let at = |p: [f64; 2]| o + x * p[0] + y * p[1];
    let rim = if h >= FRAC_PI_2 {
        [radius, 0.0]
    } else {
        [radius * h.sin(), radius * h.cos()]
    };
    let start = FRAC_PI_2 - h;
    let vs: Vec<_> = [at([0.0, 0.0]), at(rim), at([0.0, radius])]
        .into_iter()
        .map(|p| topo.add_vertex(Vertex::new(p, TOL)))
        .collect();
    let circle = Circle3D::with_axes(at([0.0, 0.0]), x.cross(y), radius, x, y).unwrap();
    let mut arc = Edge::with_tolerance(vs[1], vs[2], EdgeCurve::Circle(circle), Some(TOL));
    arc.set_trim(Some((start, start + h)));
    let edges = [
        Edge::with_tolerance(vs[0], vs[1], EdgeCurve::Line, None),
        arc,
        Edge::with_tolerance(vs[2], vs[0], EdgeCurve::Line, None),
    ]
    .into_iter()
    .map(|e| OrientedEdge::new(topo.add_edge(e), true))
    .collect();
    let wire = topo.add_wire(Wire::new(edges, true).unwrap());
    let (normal, d) = remus_topology::builder::wire_plane(topo, wire).unwrap();
    let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Plane { normal, d }));
    remus_operations::revolve::revolve(topo, face, o, y, TAU).unwrap()
}

/// Half the azimuth about one axis, at polar angle `theta` from it, that
/// lies within `h` of the other axis `s` away.
fn half_azimuth(theta: f64, h: f64, s: f64) -> f64 {
    ((h.cos() - theta.cos() * s.cos()) / (theta.sin() * s.sin()))
        .clamp(-1.0, 1.0)
        .acos()
}

/// The solid angle within both `h1` of one axis and `h2` of another `s`
/// away: `∫₀^{h1} sin θ · 2ψ(θ) dθ`, Simpson's rule between the polar angles
/// where the azimuth has its square-root ends, each piece stretched by
/// `θ = a + (b − a)(1 − cos φ)/2` so the integrand is smooth.
fn shared_solid_angle(h1: f64, h2: f64, s: f64) -> f64 {
    let mut cuts = vec![0.0, h1];
    for c in [(s - h2).abs(), s + h2] {
        if c > 0.0 && c < h1 {
            cuts.push(c);
        }
    }
    cuts.sort_by(f64::total_cmp);
    let mut omega = 0.0;
    for w in cuts.windows(2) {
        let (a, b) = (w[0], w[1]);
        let n = 4000;
        let f = |phi: f64| {
            if phi.sin() == 0.0 {
                return 0.0;
            }
            let theta = a + (b - a) * (1.0 - phi.cos()) / 2.0;
            theta.sin() * 2.0 * half_azimuth(theta, h2, s) * (b - a) * phi.sin() / 2.0
        };
        let hstep = PI / f64::from(n);
        let mut sum = f(0.0) + f(PI);
        for i in 1..n {
            sum += f(f64::from(i) * hstep) * if i % 2 == 1 { 4.0 } else { 2.0 };
        }
        omega += sum * hstep / 3.0;
    }
    omega
}

/// The closed form for the same solid angle (Gauss–Bonnet), while the rims
/// cross.
fn gauss_bonnet(h1: f64, h2: f64, s: f64) -> f64 {
    let (s1, c1) = h1.sin_cos();
    let (s2, c2) = h2.sin_cos();
    let (ss, cs) = s.sin_cos();
    let psi1 = ((c2 - c1 * cs) / (s1 * ss)).clamp(-1.0, 1.0).acos();
    let psi2 = ((c1 - c2 * cs) / (s2 * ss)).clamp(-1.0, 1.0).acos();
    let gamma = ((cs - c1 * c2) / (s1 * s2)).clamp(-1.0, 1.0).acos();
    TAU - 2.0 * psi1 * c1 - 2.0 * psi2 * c2 - 2.0 * gamma
}

/// Volume and skin of `a ∪ b`, `a ∩ b`, `a ∖ b` and `b ∖ a` for sectors of
/// half-angles `h1` (a) and `h2` (b) with axes `s` apart.
struct Oracle {
    union: (f64, f64),
    common: (f64, f64),
    a_less_b: (f64, f64),
    b_less_a: (f64, f64),
}

fn oracle(h1: f64, h2: f64, s: f64) -> Oracle {
    let r2 = R * R;
    let omega = shared_solid_angle(h1, h2, s);
    let (oa, ob) = (TAU * (1.0 - h1.cos()), TAU * (1.0 - h2.cos()));
    // Each cone's skin is `r² sin h / 2` per radian of azimuth; `ψ` of it
    // either side of the plane of the axes lies inside the other cone.
    let (psi1, psi2) = (half_azimuth(h1, h2, s), half_azimuth(h2, h1, s));
    let (in_a, in_b) = (r2 * psi1 * h1.sin(), r2 * psi2 * h2.sin());
    let (out_a, out_b) = (r2 * PI * h1.sin() - in_a, r2 * PI * h2.sin() - in_b);
    let vol = |o: f64| R.powi(3) * o / 3.0;
    Oracle {
        union: (vol(oa + ob - omega), out_a + out_b + r2 * (oa + ob - omega)),
        common: (vol(omega), in_a + in_b + r2 * omega),
        a_less_b: (vol(oa - omega), out_a + in_b + r2 * (oa - omega)),
        b_less_a: (vol(ob - omega), out_b + in_a + r2 * (ob - omega)),
    }
}

/// The frame of the sector whose axis is turned `s` from `f`'s in `f`'s
/// `x z` plane, as the generator draws it.
fn turned(f: Frame, s: f64) -> Frame {
    let (ss, cs) = s.sin_cos();
    let (x, z) = (v(f.x), v(f.z));
    let gx = x * cs - z * ss;
    let gz = x * ss + z * cs;
    Frame {
        origin: f.origin,
        x: [gx.x(), gx.y(), gx.z()],
        z: [gz.x(), gz.y(), gz.z()],
    }
}

/// How one boolean ended.
#[derive(Debug, PartialEq, Eq)]
enum Outcome {
    /// Exact, valid, and within `1e-6` (relative) of the oracle's volume and
    /// skin.
    Exact,
    /// Refused under `ExactOnly`, the engine's error phase FF's refusal of
    /// cone faces sharing an apex.
    SharedApexRefusal,
    /// Refused under `ExactOnly` by the operations layer's acceptance of the
    /// solid the engine built (the engine itself returned a solid).
    AcceptanceRefusal,
    /// Refused under `ExactOnly`, the engine finding no outer shell among the
    /// faces it kept.
    NoOuterShellRefusal,
    /// Anything else, described.
    Wrong(String),
}

const ALGO_OPS: [(BooleanOp, remus_algo::bop::BooleanOp); 3] = [
    (BooleanOp::Fuse, remus_algo::bop::BooleanOp::Fuse),
    (BooleanOp::Intersect, remus_algo::bop::BooleanOp::Intersect),
    (BooleanOp::Cut, remus_algo::bop::BooleanOp::Cut),
];

/// Run one boolean under `ExactOnly` and judge it against the oracle's
/// volume and skin. A refusal counts only as `ExactOnlyUnattainable` whose
/// engine error, read again from the engine itself, is phase FF's
/// `IntersectionFailed` for cone faces sharing an apex.
fn run(topo: &mut Topology, op: BooleanOp, p: SolidId, q: SolidId, want: (f64, f64)) -> Outcome {
    let mut ctx = OperationContext::new();
    ctx.fallback = FallbackPolicy::ExactOnly;
    let (vol, area) = want;
    match boolean_with_context(topo, op, p, q, &ctx) {
        Ok(out) => {
            let got = mass_properties(topo, out.solid).unwrap().mass;
            let skin = solid_area_with_ruled_walls(topo, out.solid, 1e-3).unwrap();
            let report = validate_solid(topo, out.solid).unwrap();
            let errors = report
                .issues
                .iter()
                .filter(|i| i.severity == Severity::Error)
                .count();
            if matches!(out.quality, BooleanQuality::Exact)
                && (got - vol).abs() <= 1e-6 * vol.max(1.0)
                && (skin - area).abs() <= 1e-6 * area.max(1.0)
                && errors == 0
            {
                Outcome::Exact
            } else {
                Outcome::Wrong(format!(
                    "{:?}: volume {got} against {vol}, area {skin} against {area}, \
                     {errors} validation errors",
                    out.quality
                ))
            }
        }
        Err(OperationsError::ExactOnlyUnattainable { .. }) => {
            let algo_op = ALGO_OPS.iter().find(|(o, _)| *o == op).unwrap().1;
            match remus_algo::gfa::boolean_with_context(topo, algo_op, p, q, &ctx) {
                Err(AlgoError::IntersectionFailed(m))
                    if m.starts_with("cone faces sharing an apex") =>
                {
                    Outcome::SharedApexRefusal
                }
                Err(AlgoError::AssemblyFailed(m)) if m.starts_with("no outer shell found") => {
                    Outcome::NoOuterShellRefusal
                }
                Ok(_) => Outcome::AcceptanceRefusal,
                Err(e) => Outcome::Wrong(format!("refused, the engine giving {e:?}")),
            }
        }
        Err(e) => Outcome::Wrong(format!("refused with {e:?}")),
    }
}

/// Every boolean of the pair in both orders, with its name.
fn check_pair(fa: Frame, h1: f64, fb: Frame, h2: f64, s: f64) -> Vec<(&'static str, Outcome)> {
    let o = oracle(h1, h2, s);
    let mut topo = Topology::new();
    let a = sector(&mut topo, fa, h1);
    let b = sector(&mut topo, fb, h2);
    [
        ("a ∪ b", BooleanOp::Fuse, a, b, o.union),
        ("b ∪ a", BooleanOp::Fuse, b, a, o.union),
        ("a ∩ b", BooleanOp::Intersect, a, b, o.common),
        ("b ∩ a", BooleanOp::Intersect, b, a, o.common),
        ("a ∖ b", BooleanOp::Cut, a, b, o.a_less_b),
        ("b ∖ a", BooleanOp::Cut, b, a, o.b_less_a),
    ]
    .into_iter()
    .map(|(name, op, p, q, want)| (name, run(&mut topo, op, p, q, want)))
    .collect()
}

/// The two wrong successes found, frame for frame: half-angles 1.0 and 0.6,
/// axes 0.7 and 1.3 apart. Every boolean of both is now refused, in both
/// orders, by the shared-apex refusal.
#[test]
fn captured_pairs_are_refused_as_sharing_an_apex() {
    let cases = [
        (
            0.7,
            34.960_670_551,
            Frame {
                origin: [-4.569276533163339, 4.118440070381949, -2.786782500346068],
                x: [0.5472871787217313, 0.10775767300739253, 0.8299789322114386],
                z: [
                    0.5426419462758159,
                    -0.8006828987836132,
                    -0.25386337612476706,
                ],
            },
            Frame {
                origin: [-4.569276533163339, 4.118440070381949, -2.786782500346068],
                x: [0.06900878321832016, 0.5982316995848104, 0.7983461789540903],
                z: [0.7676075336328614, -0.5429766607400055, 0.3405216882985698],
            },
        ),
        (
            1.3,
            8.103_889_576,
            Frame {
                origin: [3.370071432186675, -0.39325548947028466, 1.0218598007819368],
                x: [-0.4889955599031788, 0.2950156274957938, 0.8208831353659541],
                z: [-0.4749953471235765, 0.6992507112649413, -0.5342544927339652],
            },
            Frame {
                origin: [3.370071432186675, -0.39325548947028466, 1.0218598007819368],
                x: [0.3268799152792786, -0.594852411717056, 0.7343705667177935],
                z: [-0.5982363733350572, 0.47131346887784287, 0.6480562133590362],
            },
        ),
    ];
    for (s, expected, fa, fb) in cases {
        // The frames hold the separation they were drawn with.
        let cos = v(fa.z).dot(v(fb.z));
        assert!((cos - f64::cos(s)).abs() < 1e-12, "s {s}: {cos}");
        // The oracle reproduces the intersection volume they share.
        let common = oracle(1.0, 0.6, s).common.0;
        assert!((common - expected).abs() < 1e-8, "s {s}: {common}");
        for (name, outcome) in check_pair(fa, 1.0, fb, 0.6, s) {
            assert_eq!(outcome, Outcome::SharedApexRefusal, "s {s} {name}");
        }
        // Under the default policy no boolean claims an exact result: each
        // is refused or comes back disclosed as approximate.
        let mut topo = Topology::new();
        let a = sector(&mut topo, fa, 1.0);
        let b = sector(&mut topo, fb, 0.6);
        let ctx = OperationContext::new();
        for (op, p, q) in [
            (BooleanOp::Fuse, a, b),
            (BooleanOp::Intersect, b, a),
            (BooleanOp::Cut, a, b),
            (BooleanOp::Cut, b, a),
        ] {
            if let Ok(out) = boolean_with_context(&mut topo, op, p, q, &ctx) {
                assert!(
                    !matches!(out.quality, BooleanQuality::Exact),
                    "s {s} {op:?}: {:?}",
                    out.quality
                );
            }
        }
    }
}

/// A frame turned 0.3 about x, then 1.1 about z, off the origin.
fn tilted() -> Frame {
    let (ca, sa) = (0.3_f64.cos(), 0.3_f64.sin());
    let (cb, sb) = (1.1_f64.cos(), 1.1_f64.sin());
    Frame {
        origin: [1.25, -3.5, 2.0],
        x: [cb, sb, 0.0],
        z: [sb * sa, -cb * sa, ca],
    }
}

/// The separations of a pair: the family's three, and where the cones touch
/// along a ruling, share only the apex or one nests in the other.
fn separations(h1: f64, h2: f64) -> Vec<f64> {
    let (lo, hi) = ((h1 - h2).abs(), h1 + h2);
    let mut seps: Vec<f64> = [0.25, 0.5, 0.75]
        .iter()
        .map(|k| lo + k * (hi - lo))
        .collect();
    seps.extend([hi, hi + 0.2]);
    if lo > 0.0 {
        seps.extend([lo, lo / 2.0]);
    }
    seps
}

/// Every boolean at every separation of every pair, in a tilted frame off
/// the origin, with the outcomes it saw.
fn check_all(pairs: &[(f64, f64)]) -> Vec<(String, Outcome)> {
    let base = tilted();
    let mut seen = Vec::new();
    for &(h1, h2) in pairs {
        let (lo, hi) = ((h1 - h2).abs(), h1 + h2);
        for s in separations(h1, h2) {
            // Gauss–Bonnet holds only while the rims cross.
            if s > lo && s < hi {
                let (q, g) = (shared_solid_angle(h1, h2, s), gauss_bonnet(h1, h2, s));
                assert!((q - g).abs() < 1e-9, "Ω {h1} {h2} {s}: {q} against {g}");
            }
            for (name, outcome) in check_pair(base, h1, turned(base, s), h2, s) {
                seen.push((format!("h {h1} {h2} s {s} {name}"), outcome));
            }
        }
    }
    seen
}

/// Every pair of pointed sectors at its three crossing separations and where
/// the cones touch along a ruling, share only the apex, nest, or stand tip
/// to tip, in a tilted frame off the origin. Before the refusal about forty
/// of these were wrong successes, and some were right only in one operand
/// order; now each is refused by the shared-apex refusal, never another.
#[test]
fn every_pointed_pair_is_refused_as_sharing_an_apex() {
    let mut seen = check_all(&[(0.5, 0.5), (0.4, 0.7), (1.0, 0.6), (1.2, 1.0)]);
    // Tip to tip about one axis, and axes `5e-4` apart (equal half-angles:
    // two rulings close together).
    let base = tilted();
    for (h1, h2, s) in [
        (0.4, 0.7, PI),
        (1.0, 0.6, PI),
        (0.5, 0.5, 5e-4),
        (0.5, 0.5, 1e-5),
        (0.5, 0.5, 1e-6),
    ] {
        for (name, outcome) in check_pair(base, h1, turned(base, s), h2, s) {
            seen.push((format!("h {h1} {h2} s {s} {name}"), outcome));
        }
    }
    let other: Vec<_> = seen
        .iter()
        .filter(|(_, o)| *o != Outcome::SharedApexRefusal)
        .collect();
    assert!(other.is_empty(), "{other:#?}");
}

/// A hemisphere has no cone: a disc and a sphere. Against a pointed sector
/// whose rim crosses its disc, the pair is a plane and a cone, which the
/// shared-apex refusal leaves alone. The disc cuts the cone along two
/// rulings, but the two spherical faces, of one ball and only partly
/// overlapping, are not split against each other, so no result closes: the
/// operations layer's `ExactOnly` acceptance refuses the solid the engine
/// builds, or the engine finds no outer shell. No boolean is wrong, and none
/// is the shared-apex refusal.
#[test]
fn hemisphere_crossings_keep_their_own_path() {
    let (h1, h2) = (FRAC_PI_2, 0.8);
    let (lo, hi) = (h1 - h2, h1 + h2);
    let base = tilted();
    for k in [0.25, 0.5, 0.75] {
        let s = lo + k * (hi - lo);
        let (q, g) = (shared_solid_angle(h1, h2, s), gauss_bonnet(h1, h2, s));
        assert!((q - g).abs() < 1e-9, "Ω {s}: {q} against {g}");
        for (name, outcome) in check_pair(base, h1, turned(base, s), h2, s) {
            assert!(
                matches!(
                    outcome,
                    Outcome::Exact | Outcome::AcceptanceRefusal | Outcome::NoOuterShellRefusal
                ),
                "s {s} {name}: {outcome:?}"
            );
        }
    }
}

/// Pointed cones whose apexes lie apart keep the exact path: a cone with its
/// base at `z = 0` and its apex up at `z = 10`, and one with its apex down
/// at `z = 1` and its base at `z = 11`, both of radius 5 and height 10 about
/// `z`, meet in the circle of radius 2.25 at `z = 5.5`; each apex lies inside
/// the other cone. Every boolean is exact against the closed form, in both
/// orders.
#[test]
fn pointed_cones_with_apexes_apart_stay_exact() {
    let cone = |r: f64, h: f64| PI * r * r * h / 3.0;
    let slant = |r: f64, h: f64| PI * r * r.hypot(h);
    let whole = cone(5.0, 10.0);
    let common = 2.0 * cone(2.25, 4.5);
    // Each cone's side splits at the circle into a lower frustum and an
    // a cone of radius 2.25 and height 4.5; each base is a disc of radius 5.
    let (side, base_disc) = (slant(5.0, 10.0), PI * 25.0);
    let tip = slant(2.25, 4.5);
    let union_area = 2.0 * (side - tip + base_disc);
    let common_area = 2.0 * tip;
    let less_area = side + base_disc;
    let mut topo = Topology::new();
    let a = make_cone(&mut topo, 5.0, 0.0, 10.0).unwrap();
    let b = make_cone(&mut topo, 0.0, 5.0, 10.0).unwrap();
    transform_solid(&mut topo, b, &Mat4::translation(0.0, 0.0, 1.0)).unwrap();
    for (name, op, p, q, want) in [
        (
            "a ∪ b",
            BooleanOp::Fuse,
            a,
            b,
            (2.0 * whole - common, union_area),
        ),
        (
            "b ∪ a",
            BooleanOp::Fuse,
            b,
            a,
            (2.0 * whole - common, union_area),
        ),
        ("a ∩ b", BooleanOp::Intersect, a, b, (common, common_area)),
        ("b ∩ a", BooleanOp::Intersect, b, a, (common, common_area)),
        ("a ∖ b", BooleanOp::Cut, a, b, (whole - common, less_area)),
        ("b ∖ a", BooleanOp::Cut, b, a, (whole - common, less_area)),
    ] {
        assert_eq!(run(&mut topo, op, p, q, want), Outcome::Exact, "{name}");
    }
}

#[test]
fn identical_pointed_cones_keep_their_common_material() {
    // Two different solids with coincident carriers, in either axial orientation.
    for (bottom, top) in [(5.0, 0.0), (0.0, 5.0)] {
        let mut topo = Topology::new();
        let a = make_cone(&mut topo, bottom, top, 10.0).unwrap();
        let b = make_cone(&mut topo, bottom, top, 10.0).unwrap();
        let expected = (PI * 250.0 / 3.0, PI * 5.0 * (5.0 + 5.0_f64.hypot(10.0)));
        for op in [BooleanOp::Intersect, BooleanOp::Fuse] {
            assert_eq!(run(&mut topo, op, a, b, expected), Outcome::Exact);
        }
    }
}
