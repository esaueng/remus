//! Bit pins for the face integrator's trim setup.
//!
//! Every curved face the integrator measures is outlined in UV (its outer
//! wire sampled and projected, its holes likewise), indexed for the
//! per-abscissa crossing and winding queries, and cut into v-spans at every
//! Gauss abscissa. Making that setup cheaper — sampling and projecting the
//! outer wire once, storing the trim index flat, reusing the span scratch —
//! may not move a single bit of any integral. These tests pin, per face, the
//! fixed rule at orders 1, 5 and 8 (every [`FaceContribution`] field, through
//! a digest of their bits), the area-only rule, and the option API at its
//! default and at a refining tolerance (the sliced adaptive path), plus the
//! solid-level volume and area, on booleans whose curved faces exercise each
//! surface arm: cylinder, cone, sphere, torus and NURBS walls, holes that
//! close and holes that wrap.
//!
//! The goldens were generated from the code before those changes and must
//! not be regenerated to make a performance change pass. On x86-64 Linux,
//! where they were generated and where CI runs, every number must match bit
//! for bit and every digest exactly. Elsewhere the platform `libm` may round
//! a transcendental differently in the last place, so numbers compare to
//! 1e-12 relative and digests are skipped.
//!
//! Regenerate a golden only for an intentional semantic change, with
//! `UPDATE_GOLDEN=1`.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{PI, TAU};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

use remus_check::properties::PropertiesOptions;
use remus_check::properties::face_integrator::{
    FaceContribution, integrate_face_area, integrate_face_fixed_about, integrate_face_with_options,
};
use remus_math::curves::Circle3D;
use remus_math::mat::Mat4;
use remus_math::surfaces::ToroidalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::heal::convert_to_bspline;
use remus_operations::primitives::{make_box, make_cone, make_cylinder, make_sphere, make_torus};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire};

/// Whether this target is the one the goldens were generated on, so numbers
/// and digests must match bit for bit.
const EXACT: bool = cfg!(all(target_os = "linux", target_arch = "x86_64"));

fn golden_path(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/golden/data/face_trim_setup")
        .join(name)
}

/// Whether two golden tokens agree: keys exactly, numbers bit for bit (or to
/// 1e-12 relative off the generating platform), digests exactly (or not at
/// all off it), anything else exactly.
fn tokens_agree(expected: &str, actual: &str) -> bool {
    match (expected.split_once('='), actual.split_once('=')) {
        (Some((ek, ev)), Some((ak, av))) => {
            if ek != ak {
                return false;
            }
            if ek == "digest" {
                return !EXACT || ev == av;
            }
            match (ev.parse::<f64>(), av.parse::<f64>()) {
                (Ok(e), Ok(a)) if EXACT => e.to_bits() == a.to_bits(),
                (Ok(e), Ok(a)) => {
                    let scale = 1.0_f64.max(e.abs()).max(a.abs());
                    (e - a).abs() <= 1e-12 * scale
                }
                _ => ev == av,
            }
        }
        (None, None) => expected == actual,
        _ => false,
    }
}

fn assert_golden(name: &str, actual: &str) {
    let path = golden_path(name);
    if std::env::var_os("UPDATE_GOLDEN").is_some() {
        std::fs::create_dir_all(path.parent().unwrap()).unwrap();
        std::fs::write(&path, actual).unwrap();
        return;
    }
    let expected = std::fs::read_to_string(&path).unwrap_or_else(|_| {
        panic!(
            "golden file not found: {}\nRun with UPDATE_GOLDEN=1 to create it.",
            path.display()
        )
    });
    let expected = expected.replace("\r\n", "\n");
    let expected_lines: Vec<&str> = expected.trim().lines().collect();
    let actual_lines: Vec<&str> = actual.trim().lines().collect();
    assert_eq!(
        expected_lines.len(),
        actual_lines.len(),
        "{name}: line count differs\n--- actual ---\n{actual}"
    );
    for (index, (e, a)) in expected_lines.iter().zip(&actual_lines).enumerate() {
        let et: Vec<&str> = e.split_whitespace().collect();
        let at: Vec<&str> = a.split_whitespace().collect();
        assert!(
            et.len() == at.len() && et.iter().zip(&at).all(|(x, y)| tokens_agree(x, y)),
            "{name}: line {} differs\n  expected: {e}\n  actual:   {a}",
            index + 1
        );
    }
}

fn contribution_fields(c: &FaceContribution) -> [f64; 14] {
    [
        c.area,
        c.volume,
        c.volume_moment_x,
        c.volume_moment_y,
        c.volume_moment_z,
        c.volume_second_x,
        c.volume_second_y,
        c.volume_second_z,
        c.volume_product_xy,
        c.volume_product_xz,
        c.volume_product_yz,
        c.centroid_x,
        c.centroid_y,
        c.centroid_z,
    ]
}

/// FNV-1a over the bits of every field, in declaration order.
fn digest(c: &FaceContribution) -> String {
    let mut hash = 0xcbf2_9ce4_8422_2325_u64;
    for field in contribution_fields(c) {
        for byte in field.to_bits().to_le_bytes() {
            hash ^= u64::from(byte);
            hash = hash.wrapping_mul(0x0100_0000_01b3);
        }
    }
    format!("{hash:016x}")
}

fn contribution(result: Result<FaceContribution, remus_check::CheckError>) -> String {
    match result {
        Ok(c) => format!(
            "area={:?} volume={:?} digest={}",
            c.area,
            c.volume,
            digest(&c)
        ),
        Err(e) => format!("err={}", format!("{e}").replace(char::is_whitespace, "_")),
    }
}

/// One face through each fixed order, the area-only rule and the option
/// API.
fn render_face(topo: &Topology, face: FaceId) -> String {
    let defaults = PropertiesOptions::default();
    let refined = PropertiesOptions {
        adaptive_eps: 1e-8,
        ..PropertiesOptions::default()
    };
    let mut out = String::new();
    let kind = topo.face(face).unwrap().surface().type_tag();
    for order in [1, 5, 8] {
        let fixed = integrate_face_fixed_about(topo, face, order, Point3::new(0.0, 0.0, 0.0));
        let area = match integrate_face_area(topo, face, order) {
            Ok(a) => format!("{a:?}"),
            Err(e) => format!("err:{}", format!("{e}").replace(char::is_whitespace, "_")),
        };
        writeln!(
            out,
            "face={} kind={kind} order={order} area_only={area} {}",
            face.index(),
            contribution(fixed)
        )
        .unwrap();
    }
    for (label, options) in [("default", &defaults), ("refined", &refined)] {
        writeln!(
            out,
            "face={} kind={kind} options={label} {}",
            face.index(),
            contribution(integrate_face_with_options(topo, face, options))
        )
        .unwrap();
    }
    out
}

/// Every face of `solid`, in shell order, through [`render_face`]; then the
/// solid's totals.
fn render(topo: &Topology, solid: SolidId) -> String {
    let defaults = PropertiesOptions::default();
    let mut out = String::new();
    let faces = solid_faces(topo, solid).unwrap();
    writeln!(out, "faces={}", faces.len()).unwrap();
    for &face in &faces {
        out.push_str(&render_face(topo, face));
    }
    let volume = remus_check::properties::solid_volume(topo, solid, &defaults).unwrap();
    let area = remus_check::properties::solid_area(topo, solid, &defaults).unwrap();
    let measured = remus_operations::measure::solid_volume(topo, solid, 0.01).unwrap();
    writeln!(
        out,
        "solid volume={volume:?} area={area:?} measured_volume={measured:?}"
    )
    .unwrap();
    out
}

fn translated(topo: &mut Topology, solid: SolidId, x: f64, y: f64, z: f64) -> SolidId {
    transform_solid(topo, solid, &Mat4::translation(x, y, z)).unwrap();
    solid
}

fn box_minus_through_cylinder(topo: &mut Topology) -> SolidId {
    let block = make_box(topo, 10.0, 10.0, 10.0).unwrap();
    let tool = make_cylinder(topo, 2.0, 20.0).unwrap();
    let tool = translated(topo, tool, 5.0, 5.0, -5.0);
    boolean(topo, BooleanOp::Cut, block, tool).unwrap()
}

#[test]
fn box_minus_through_cylinder_integrals_are_pinned() {
    let mut topo = Topology::new();
    let solid = box_minus_through_cylinder(&mut topo);
    assert_golden("box_minus_through_cylinder.golden", &render(&topo, solid));
}

/// The bore's two rims wrap the shaft wall, so it trims by bands.
#[test]
fn cross_drilled_shaft_integrals_are_pinned() {
    let mut topo = Topology::new();
    let shaft = make_cylinder(&mut topo, 3.0, 12.0).unwrap();
    let tool = make_cylinder(&mut topo, 1.0, 10.0).unwrap();
    transform_solid(
        &mut topo,
        tool,
        &Mat4::rotation_y(std::f64::consts::FRAC_PI_2),
    )
    .unwrap();
    let tool = translated(&mut topo, tool, -5.0, 0.0, 6.0);
    let solid = boolean(&mut topo, BooleanOp::Cut, shaft, tool).unwrap();
    // Both walls carry the fitted bore rims, which sit within 1e-6 of the
    // exact section, so the faces the B-rep stores differ from the ideal
    // drilled shaft only by that fit (the shaft wall reads 9e-8 over its
    // ideal `72π − 2 ∫ 2 cos²φ / √(1 − sin²φ / 9) dφ`, 1.8e-4 under it when
    // the rims were fitted on an even 128-angle grid). Their oracle is the stored
    // trims themselves: each wall's chart `(angle, axial)` has the constant
    // area element `r`, so `A = r |∮ h dθ|` over the trims densely sampled.
    // About the origin `P·n` is 3 on the shaft wall, so its volume term is
    // `A`; on the bore's it is `−(1 + 6 cos φ)`. The area-only rule read
    // both from the sampled trim before (2.3e-4 and 6.1e-6 off).
    let mut walls = 0;
    for id in solid_faces(&topo, solid).unwrap() {
        let FaceSurface::Cylinder(cylinder) = topo.face(id).unwrap().surface() else {
            continue;
        };
        walls += 1;
        if cylinder.radius() > 2.0 {
            let [area, _] = chart_moments(&topo, id, |p| (p.y().atan2(p.x()), p.z()));
            assert_wall_reads(&topo, id, 3.0 * area, 3.0 * area, 1e-9);
        } else {
            let [area, cos] = chart_moments(&topo, id, |p| (p.y().atan2(p.z() - 6.0), p.x()));
            assert_wall_reads(&topo, id, area, -area / 3.0 - 2.0 * cos, 1e-9);
        }
    }
    assert_eq!(walls, 2);
    assert_golden("cross_drilled_shaft.golden", &render(&topo, solid));
}

/// The mean of a smooth `2π`-periodic function: the trapezoid rule, which
/// converges geometrically on such integrands, at 4096 points.
fn periodic_mean(f: impl Fn(f64) -> f64) -> f64 {
    let n = 4096_u32;
    (0..n)
        .map(|k| f(TAU * f64::from(k) / f64::from(n)))
        .sum::<f64>()
        / f64::from(n)
}

/// `[∬ dθ dh, ∬ cos θ dθ dh]` over a cylinder face in the chart `(θ, h)`
/// that `chart` reads off a model point, by Green's theorem
/// (`∬ g(θ) dθ dh = −∮ h g(θ) dθ`) on its stored trims, each edge sampled at
/// 20 000 chords. Signs follow the area's, whichever way the wires run.
fn chart_moments(topo: &Topology, face: FaceId, chart: impl Fn(Point3) -> (f64, f64)) -> [f64; 2] {
    let n = 20_000_u32;
    let face = topo.face(face).unwrap();
    let mut sums = [0.0_f64; 2];
    for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        for oriented in topo.wire(wire).unwrap().edges() {
            let edge = topo.edge(oriented.edge()).unwrap();
            let (t0, t1) = edge.strict_domain().unwrap();
            let (start, end) = (
                topo.vertex(edge.start()).unwrap().point(),
                topo.vertex(edge.end()).unwrap().point(),
            );
            let mut points: Vec<(f64, f64)> = (0..=n)
                .map(|k| {
                    let t = (t1 - t0).mul_add(f64::from(k) / f64::from(n), t0);
                    chart(edge.curve().evaluate_with_endpoints(t, start, end))
                })
                .collect();
            if !oriented.is_forward() {
                points.reverse();
            }
            for pair in points.windows(2) {
                let ((a, ha), (b, hb)) = (pair[0], pair[1]);
                let step = (b - a + PI).rem_euclid(TAU) - PI;
                let h = 0.5 * (ha + hb);
                sums[0] -= h * step;
                sums[1] -= h * 0.5f64.mul_add(step, a).cos() * step;
            }
        }
    }
    let sign = sums[0].signum();
    [sums[0] * sign, sums[1] * sign]
}

/// The fixed rule and the area-only rule both read the wall `face` at its
/// independent `area`, and the fixed rule its `volume` term about the
/// origin, at orders 1, 5 and 8, to `relative` of the area.
fn assert_wall_reads(topo: &Topology, face: FaceId, area: f64, volume: f64, relative: f64) {
    for order in [1, 5, 8] {
        let wall =
            integrate_face_fixed_about(topo, face, order, Point3::new(0.0, 0.0, 0.0)).unwrap();
        let area_only = integrate_face_area(topo, face, order).unwrap();
        let tolerance = relative * area;
        assert!(
            (wall.area - area).abs() < tolerance,
            "order {order}: {} vs {area}",
            wall.area
        );
        assert!(
            (area_only - area).abs() < tolerance,
            "order {order}: area-only {area_only} vs {area}"
        );
        assert!(
            (wall.volume - volume).abs() < tolerance,
            "order {order}: {} vs {volume}",
            wall.volume
        );
    }
}

/// A frustum with an off-axis bore through its lateral wall.
///
/// This pin includes the correctness changes from #969, #970 and #971. It
/// was reproduced on their combined source without #972's hot-path changes;
/// the optimized integration must match that reference bit for bit.
///
/// The cone wall's fitted bore rims are now read by Green's theorem on the
/// cone (`cone_green`), which moved its pins. The wall's area is checked
/// against an independent reference: the full lateral area `6π√40` less two
/// bore patches, `2 ∫ r k · 2 asin(√(0.64 − (z − 3)²) / r) dz` with
/// `r = 4 − z/3` and `k = √(10)/3`, integrated by Simpson's rule in `φ`
/// (`z = 3 + 0.8 sin φ`) to 114.937_419_762_766. On this cone `P·n` is the
/// constant `4/k`, so the wall's volume term is `4A/(3k)`. The previous
/// sampled reading was 1.9e-4 high, and the area-only rule kept it until it
/// read fitted cone and cylinder trims with their moments; both walls are now
/// checked against independent integrals through both rules.
#[test]
fn drilled_cone_frustum_integrals_are_pinned() {
    let mut topo = Topology::new();
    let frustum = make_cone(&mut topo, 4.0, 2.0, 6.0).unwrap();
    let tool = make_cylinder(&mut topo, 0.8, 12.0).unwrap();
    transform_solid(
        &mut topo,
        tool,
        &Mat4::rotation_y(std::f64::consts::FRAC_PI_2),
    )
    .unwrap();
    let tool = translated(&mut topo, tool, -6.0, 0.0, 3.0);
    let solid = boolean(&mut topo, BooleanOp::Cut, frustum, tool).unwrap();
    let reference_area = 114.937_419_762_766_f64;
    let k = 10.0_f64.sqrt() / 3.0;
    // The same reference again by the periodic trapezoid rule: with
    // `z = 3 + 0.8 sin φ` the patch integrand is even in `cos φ`, so its half
    // period is half the whole one.
    let patches = periodic_mean(|phi| {
        let r = 4.0 - 0.8f64.mul_add(phi.sin(), 3.0) / 3.0;
        4.0 * k * r * (0.8 * phi.cos() / r).asin() * 0.8 * phi.cos()
    }) * PI;
    let cone_area = 6.0f64.mul_add(PI * 40.0_f64.sqrt(), -patches);
    assert!((cone_area - reference_area).abs() < 1e-9, "{cone_area}");
    // The bore wall `(x, 0.8 sin φ, 3 + 0.8 cos φ)` spans `|x| ≤ √(r² − y²)`
    // inside the cone; its normal points at the bore's axis, so `P·n` about
    // the origin is `−(0.8 + 3 cos φ)`.
    let chord = |phi: f64| {
        let r = 4.0 - 0.8f64.mul_add(phi.cos(), 3.0) / 3.0;
        2.0 * r.mul_add(r, -(0.8 * phi.sin()).powi(2)).sqrt()
    };
    let bore_area = periodic_mean(|phi| 0.8 * chord(phi)) * TAU;
    let bore_volume =
        -periodic_mean(|phi| 0.8 * chord(phi) * 3.0f64.mul_add(phi.cos(), 0.8) / 3.0) * TAU;
    let mut walls = 0;
    for id in solid_faces(&topo, solid).unwrap() {
        match topo.face(id).unwrap().surface() {
            FaceSurface::Cone(_) => {
                walls += 1;
                assert_wall_reads(&topo, id, cone_area, 4.0 * cone_area / (3.0 * k), 1e-10);
            }
            FaceSurface::Cylinder(_) => {
                walls += 1;
                assert_wall_reads(&topo, id, bore_area, bore_volume, 1e-10);
            }
            _ => {}
        }
    }
    assert_eq!(walls, 2);
    assert_golden("drilled_cone_frustum.golden", &render(&topo, solid));
}

/// A tunnel along the axis leaves each hemisphere a band ending at its rim.
#[test]
fn drilled_sphere_band_integrals_are_pinned() {
    let mut topo = Topology::new();
    let ball = make_sphere(&mut topo, 5.0, 16).unwrap();
    let tool = make_cylinder(&mut topo, 1.5, 20.0).unwrap();
    let tool = translated(&mut topo, tool, 0.0, 0.0, -10.0);
    let solid = boolean(&mut topo, BooleanOp::Cut, ball, tool).unwrap();
    // A central cylindrical tunnel leaves a napkin ring. These quantities
    // are independent of trim sampling and justify the intentional exact
    // Circle equator's rounding changes in the lower-hemisphere bit pins.
    let half_height = (25.0_f64 - 2.25).sqrt();
    let expected_volume = 4.0 * PI * half_height.powi(3) / 3.0;
    let expected_area = 4.0 * PI * (5.0 + 1.5) * half_height;
    let options = PropertiesOptions::default();
    let volume = remus_check::properties::solid_volume(&topo, solid, &options).unwrap();
    let area = remus_check::properties::solid_area(&topo, solid, &options).unwrap();
    assert!((volume - expected_volume).abs() < 1e-8);
    assert!((area - expected_area).abs() < 1e-8);
    let mut spherical_halves = 0;
    for id in solid_faces(&topo, solid).unwrap() {
        let face = topo.face(id).unwrap();
        if let FaceSurface::Sphere(sphere) = face.surface() {
            spherical_halves += 1;
            assert_eq!(sphere.radius().to_bits(), 5.0_f64.to_bits());
            assert_eq!(face.inner_wires().len(), 1);
            let hole = topo.wire(face.inner_wires()[0]).unwrap();
            assert_eq!(hole.edges().len(), 1);
            let EdgeCurve::Circle(rim) = topo.edge(hole.edges()[0].edge()).unwrap().curve() else {
                panic!("napkin-ring boundary must retain its exact circle")
            };
            assert!((rim.center().z().abs() - half_height).abs() < 1e-12);
            assert!((rim.radius() - 1.5).abs() < 1e-12);
            let contribution =
                integrate_face_fixed_about(&topo, id, 8, Point3::new(0.0, 0.0, 0.0)).unwrap();
            let half_area = 2.0 * PI * 5.0 * half_height;
            assert!((contribution.area - half_area).abs() < 1e-8);
            assert!((contribution.volume - 5.0 * half_area / 3.0).abs() < 1e-8);
        }
    }
    assert_eq!(spherical_halves, 2);
    assert_golden("drilled_sphere_band.golden", &render(&topo, solid));
}

/// The minor arc of `circle` from `a` to `b`, as an edge walked from `a`.
fn minor_arc(topo: &mut Topology, circle: &Circle3D, a: VertexId, b: VertexId) -> OrientedEdge {
    let (pa, pb) = (
        topo.vertex(a).unwrap().point(),
        topo.vertex(b).unwrap().point(),
    );
    let (ta, tb) = (circle.project(pa), circle.project(pb));
    let sweep = (tb - ta).rem_euclid(TAU);
    let (start, end, t0, t1, forward) = if sweep <= PI {
        (a, b, ta, ta + sweep, true)
    } else {
        (b, a, tb, tb + (TAU - sweep), false)
    };
    let mut edge = Edge::new(start, end, EdgeCurve::Circle(circle.clone()));
    edge.set_trim(Some((t0, t1)));
    OrientedEdge::new(topo.add_edge(edge), forward)
}

/// A torus patch between two latitude arcs and two meridian arcs that
/// straddles both seams. Built by hand: a box cutting a torus leaves the
/// exact path, so no boolean keeps a trimmed torus carrier to measure.
fn torus_patch_face(topo: &mut Topology, torus: &ToroidalSurface) -> FaceId {
    let (big, small) = (torus.major_radius(), torus.minor_radius());
    let (u0, u1, v0, v1) = (TAU - 0.4, TAU + 0.5, -0.5, 0.7);
    let corner = |u: f64, v: f64| {
        let radial = big + small * v.cos();
        Point3::new(radial * u.cos(), radial * u.sin(), small * v.sin())
    };
    let latitude = |v: f64| {
        Circle3D::new(
            Point3::new(0.0, 0.0, small * v.sin()),
            Vec3::new(0.0, 0.0, 1.0),
            big + small * v.cos(),
        )
        .unwrap()
    };
    let meridian = |u: f64| {
        Circle3D::new_with_ref(
            Point3::new(big * u.cos(), big * u.sin(), 0.0),
            Vec3::new(-u.sin(), u.cos(), 0.0),
            small,
            Vec3::new(u.cos(), u.sin(), 0.0),
        )
        .unwrap()
    };
    let vertices: Vec<VertexId> = [(u0, v0), (u1, v0), (u1, v1), (u0, v1)]
        .into_iter()
        .map(|(u, v)| topo.add_vertex(Vertex::new(corner(u, v), 1e-7)))
        .collect();
    let edges = vec![
        minor_arc(topo, &latitude(v0), vertices[0], vertices[1]),
        minor_arc(topo, &meridian(u1), vertices[1], vertices[2]),
        minor_arc(topo, &latitude(v1), vertices[2], vertices[3]),
        minor_arc(topo, &meridian(u0), vertices[3], vertices[0]),
    ];
    let wire = topo.add_wire(Wire::new(edges, true).unwrap());
    topo.add_face(Face::new(wire, vec![], FaceSurface::Torus(torus.clone())))
}

/// A whole torus, and a hand-built patch of one trimmed by latitude and
/// meridian arcs across both seams.
#[test]
fn torus_patch_integrals_are_pinned() {
    let mut topo = Topology::new();
    let ring = make_torus(&mut topo, 10.0, 3.0, 16).unwrap();
    let mut rendered = render(&topo, ring);
    let torus = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 10.0, 3.0).unwrap();
    let patch = torus_patch_face(&mut topo, &torus);
    rendered.push_str(&render_face(&topo, patch));
    assert_golden("torus_patch.golden", &rendered);
}

/// The converted bore is a full circular cylinder with radius 2, height
/// 10, axis through (5, 5), and inward normals. All face terms follow by
/// integrating the trigonometric polynomials against `r dθ dz`.
fn assert_bore_matches_closed_form(topo: &Topology, solid: SolidId) {
    let walls: Vec<_> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            matches!(topo.face(face).unwrap().surface(), FaceSurface::Nurbs(s) if s.is_periodic_u())
        })
        .collect();
    let [wall] = walls.as_slice() else {
        panic!("the converted block has one periodic bore wall");
    };
    let (r, height, center) = (2.0_f64, 10.0_f64, 5.0_f64);
    let area = TAU * r * height;
    let bore_volume = PI * r.powi(2) * height;
    let first = -bore_volume * center;
    let second = -bore_volume * (center.powi(2) + r.powi(2) / 4.0);
    let product = -bore_volume * center.powi(2);
    let exact = FaceContribution {
        area,
        volume: -2.0 * bore_volume / 3.0,
        volume_moment_x: first,
        volume_moment_y: first,
        volume_moment_z: 0.0,
        volume_second_x: second,
        volume_second_y: second,
        volume_second_z: 0.0,
        volume_product_xy: product,
        volume_product_xz: first * height * 0.5,
        volume_product_yz: first * height * 0.5,
        centroid_x: area * center,
        centroid_y: area * center,
        centroid_z: area * height * 0.5,
    };
    let assert_close = |actual: f64, expected: f64, relative: f64, reading: &str| {
        let error = (actual - expected).abs();
        assert!(
            error <= relative * expected.abs().max(1.0),
            "{reading}: {actual} vs {expected}, error {error:e}, relative bound {relative:e}"
        );
    };
    let assert_terms = |actual: FaceContribution, relative, rule: &str| {
        for (i, (actual, expected)) in contribution_fields(&actual)
            .into_iter()
            .zip(contribution_fields(&exact))
            .enumerate()
        {
            assert_close(
                actual,
                expected,
                relative,
                &format!("{rule} bore field {i}"),
            );
        }
    };
    let origin = Point3::new(0.0, 0.0, 0.0);
    for (order, relative) in [(1, 1.2e-4), (5, 1e-10), (8, 1e-10)] {
        assert_terms(
            integrate_face_fixed_about(topo, *wall, order, origin).unwrap(),
            relative,
            &format!("order {order}"),
        );
        assert_close(
            integrate_face_area(topo, *wall, order).unwrap(),
            area,
            relative,
            &format!("order {order} bore area only"),
        );
    }
    let defaults = PropertiesOptions::default();
    let refined = PropertiesOptions {
        adaptive_eps: 1e-8,
        ..PropertiesOptions::default()
    };
    for (label, options) in [("default", &defaults), ("refined", &refined)] {
        assert_terms(
            integrate_face_with_options(topo, *wall, options).unwrap(),
            1e-10,
            label,
        );
    }
    // The two converted planar caps retain the residual of their sampled
    // circular trims. Allow for that residual in the whole-solid readings.
    assert_close(
        remus_check::properties::solid_area(topo, solid, &defaults).unwrap(),
        6.0 * height.powi(2) - 2.0 * PI * r.powi(2) + area,
        5e-7,
        "bored block area",
    );
    assert_close(
        remus_check::properties::solid_volume(topo, solid, &defaults).unwrap(),
        height.powi(3) - bore_volume,
        5e-7,
        "bored block volume",
    );
}

/// The bored block with every surface and curve converted to B-splines:
/// NURBS faces bounded by NURBS rims take the sampled-outline path.
#[test]
fn nurbs_bounded_faces_integrals_are_pinned() {
    let mut topo = Topology::new();
    let solid = box_minus_through_cylinder(&mut topo);
    assert!(convert_to_bspline(&mut topo, solid).unwrap() > 0);
    assert_bore_matches_closed_form(&topo, solid);
    assert_golden("nurbs_bounded_faces.golden", &render(&topo, solid));
}

/// `sequential_cylinder_cuts` at N = 16: a plate bored on a grid.
#[test]
fn sequential_cylinder_cuts_integrals_are_pinned() {
    let mut topo = Topology::new();
    let mut result = make_box(&mut topo, 100.0, 100.0, 10.0).unwrap();
    let (cols, rows) = (4_u32, 4_u32);
    let x_spacing = 100.0 / f64::from(cols + 1);
    let y_spacing = 100.0 / f64::from(rows + 1);
    for i in 0..cols * rows {
        let x = x_spacing * f64::from(i % cols + 1);
        let y = y_spacing * f64::from(i / cols + 1);
        let tool = make_cylinder(&mut topo, 2.0, 20.0).unwrap();
        let tool = translated(&mut topo, tool, x, y, -5.0);
        result = boolean(&mut topo, BooleanOp::Cut, result, tool).unwrap();
    }
    assert_golden("sequential_cylinder_cuts_16.golden", &render(&topo, result));
}

/// One gridfinity baseplate unit with its four blind magnet holes.
#[test]
fn gridfinity_unit_integrals_are_pinned() {
    let mut topo = Topology::new();
    let mut result = make_box(&mut topo, 42.0, 42.0, 4.65).unwrap();
    for (x, y) in [(4.0, 4.0), (38.0, 4.0), (4.0, 38.0), (38.0, 38.0)] {
        let tool = make_cylinder(&mut topo, 3.0, 5.0).unwrap();
        let tool = translated(&mut topo, tool, x, y, -0.5);
        result = boolean(&mut topo, BooleanOp::Cut, result, tool).unwrap();
    }
    assert_golden("gridfinity_unit.golden", &render(&topo, result));
}
