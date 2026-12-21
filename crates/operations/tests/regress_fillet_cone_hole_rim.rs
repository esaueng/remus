//! The rim of a cone hole in a bar whose axis crosses the cone's off its
//! own, rounded all round (conformance case
//! `fillet-analytic-pairs-off-axis`).
//!
//! The closed walk started on the cone at a point off its seam ruling (the
//! seam restart knew cylinders and splines, not cones), so the cone's seam
//! ended on a vertex off the cone; and `ConstRadBlend`'s centres, projected
//! into the plane square to the spine, left the rolling ball where the
//! support normals tilt out of that plane (2e-4 at R0.3). Held to the ball's
//! centre curve in closed form.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, missing_docs)]

use std::collections::BTreeMap;

use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::blend_ops::fillet_cascade_mitered;
use remus_operations::boolean::{BooleanOp, boolean_with_context};
use remus_operations::distance::point_to_edge;
use remus_operations::measure::{mass_properties, solid_volume};
use remus_operations::primitives::{make_cone, make_cylinder};
use remus_operations::tessellate::tessellate_solid;
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

/// The edge nearest `p`.
fn edge_at(topo: &Topology, solid: SolidId, p: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for edge in solid_edges(topo, solid).unwrap() {
        let distance = point_to_edge(topo, p, edge).unwrap().distance;
        if distance < best.0 {
            best = (distance, Some(edge));
        }
    }
    best.1.unwrap()
}

/// Valid, with a closed and consistently wound display mesh.
fn assert_sound(topo: &Topology, solid: SolidId, label: &str) {
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: {:?}", report.issues);
    let mesh = tessellate_solid(topo, solid, 1e-2).unwrap();
    let mut uses: BTreeMap<(u32, u32), (u32, i32)> = BTreeMap::new();
    for triangle in mesh.indices.chunks(3) {
        for i in 0..3 {
            let (a, b) = (triangle[i], triangle[(i + 1) % 3]);
            let entry = uses.entry((a.min(b), a.max(b))).or_default();
            entry.0 += 1;
            entry.1 += if a < b { 1 } else { -1 };
        }
    }
    let open = uses
        .values()
        .filter(|&&(n, turn)| n != 2 || turn != 0)
        .count();
    assert_eq!(
        open, 0,
        "{label}: mesh edges not shared by two triangles each way"
    );
}

/// Exact booleans that keep touching results, as the suite runs them.
fn cut(topo: &mut Topology, blank: SolidId, tool: SolidId) -> SolidId {
    let mut context = OperationContext::new();
    context.fallback = FallbackPolicy::ExactOnly;
    let context = context.with_touching_results(true);
    boolean_with_context(topo, BooleanOp::Cut, blank, tool, &context)
        .unwrap()
        .solid
}

/// Placement of a primitive's local frame: origin and axes as columns.
fn framed(topo: &mut Topology, solid: SolidId, origin: [f64; 3], axes: [[f64; 3]; 3]) {
    let [x, y, z] = axes;
    let m = Mat4([
        [x[0], y[0], z[0], origin[0]],
        [x[1], y[1], z[1], origin[1]],
        [x[2], y[2], z[2], origin[2]],
        [0.0, 0.0, 0.0, 1.0],
    ]);
    transform_solid(topo, solid, &m).unwrap();
}

/// A radius-8 bar along `x` less a cone about `z` (radius 4 at `z = 6`,
/// 2 at `z = 12`).
fn coned_bar(topo: &mut Topology) -> (SolidId, EdgeId) {
    coned_bar_turned(topo, 0.0)
}

/// [`coned_bar`] with the cone's frame, and so its seam ruling, turned
/// `turn` radians about `z`.
fn coned_bar_turned(topo: &mut Topology, turn: f64) -> (SolidId, EdgeId) {
    let bar = make_cylinder(topo, 8.0, 30.0).unwrap();
    framed(
        topo,
        bar,
        [-15.0, 0.0, 0.0],
        [[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]],
    );
    let cone = make_cone(topo, 4.0, 2.0, 6.0).unwrap();
    let (sin, cos) = turn.sin_cos();
    framed(
        topo,
        cone,
        [0.0, 0.0, 6.0],
        [[cos, sin, 0.0], [-sin, cos, 0.0], [0.0, 0.0, 1.0]],
    );
    let holed = cut(topo, bar, cone);
    let rim = edge_at(
        topo,
        holed,
        Point3::new(
            -0.881_300_509_350_332_6,
            -3.491_127_690_706_908,
            7.198_057_199_493_448,
        ),
    );
    (holed, rim)
}

/// The lowest point of the cone wall's contact edges after a round.
fn lowest_cone_contact(topo: &Topology, solid: SolidId) -> f64 {
    let mut lowest = f64::INFINITY;
    for face in solid_faces(topo, solid).unwrap() {
        let face = topo.face(face).unwrap();
        if !matches!(face.surface(), FaceSurface::Cone(_)) {
            continue;
        }
        for used in topo.wire(face.outer_wire()).unwrap().edges() {
            if let EdgeCurve::NurbsCurve(curve) = topo.edge(used.edge()).unwrap().curve() {
                let (a, b) = curve.domain();
                for i in 0..=4096 {
                    lowest = lowest.min(curve.evaluate(a + (b - a) * f64::from(i) / 4096.0).z());
                }
            }
        }
    }
    lowest
}

/// The coned bar rounded along the hole's rim.
///
/// The ball rolling on the bar's inside (centre `8 − r` off the `x` axis)
/// and outside the cone (centre `r √10 / 3` further out than the cone's
/// radius, its half angle having tangent `1/3`) has, at azimuth `θ` about
/// `z`, its centre at `ρ(z) (cos θ, sin θ, z)` with
/// `ρ(z) = 4 − (z − 6)/3 + r √10 / 3` and `z² + ρ(z)² sin² θ = (8 − r)²`.
#[test]
fn cone_hole_rim_off_the_bar_axis_rounds_on_the_rolling_ball() {
    const STEPS: usize = 2048;
    for radius in [0.2, 0.3] {
        let label = format!("rim at {radius}");
        let mut topo = Topology::new();
        let (holed, rim) = coned_bar(&mut topo);
        let rounded = fillet_cascade_mitered(&mut topo, holed, &[rim], radius)
            .unwrap_or_else(|e| panic!("{label}: {e}"))
            .solid;
        assert_sound(&topo, rounded, &label);
        let exact = solid_volume(&topo, rounded, 1e-3).unwrap();
        let mass = mass_properties(&topo, rounded).unwrap().mass;
        assert!(
            (exact - mass).abs() <= 1e-6,
            "{label}: {exact} against {mass}"
        );

        let rho = |z: f64| 4.0 - (z - 6.0) / 3.0 + radius * 10f64.sqrt() / 3.0;
        let centre = |theta: f64| {
            let s2 = theta.sin().powi(2);
            let mut z = 7.5f64;
            for _ in 0..40 {
                let f = z.mul_add(z, rho(z).powi(2) * s2) - (8.0 - radius).powi(2);
                let df = 2.0 * z - 2.0 / 3.0 * rho(z) * s2;
                z -= f / df;
            }
            Point3::new(rho(z) * theta.cos(), rho(z) * theta.sin(), z)
        };
        let table: Vec<Point3> = (0..STEPS)
            .map(|k| centre(k as f64 * std::f64::consts::TAU / STEPS as f64))
            .collect();
        let distance = |p: Point3| {
            let (mut best, mut at) = (f64::INFINITY, 0);
            for (k, &c) in table.iter().enumerate() {
                let d = (p - c).length();
                if d < best {
                    (best, at) = (d, k);
                }
            }
            let step = std::f64::consts::TAU / STEPS as f64;
            let (mut lo, mut hi) = ((at as f64 - 1.0) * step, (at as f64 + 1.0) * step);
            for _ in 0..60 {
                let (a, b) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
                if (p - centre(a)).length() < (p - centre(b)).length() {
                    hi = b;
                } else {
                    lo = a;
                }
            }
            (p - centre(0.5 * (lo + hi))).length()
        };

        let mut bands = 0;
        for face in solid_faces(&topo, rounded).unwrap() {
            let surface = topo.face(face).unwrap().surface();
            match surface {
                FaceSurface::Nurbs(band) => {
                    bands += 1;
                    let (u0, u1) = band.domain_u();
                    let (v0, v1) = band.domain_v();
                    let mut worst = 0.0f64;
                    for i in 0..=8 {
                        for j in 0..=240 {
                            let p = band.evaluate(
                                u0 + (u1 - u0) * i as f64 / 8.0,
                                v0 + (v1 - v0) * j as f64 / 240.0,
                            );
                            worst = worst.max((distance(p) - radius).abs());
                        }
                    }
                    assert!(
                        worst <= 1e-6,
                        "{label}: band off the rolling ball by {worst:e}"
                    );
                }
                // Every straight edge of the cone wall (its seam) lies on
                // the cone: the walk restarts on the seam ruling.
                FaceSurface::Cone(cone) => {
                    let wire = topo.wire(topo.face(face).unwrap().outer_wire()).unwrap();
                    for used in wire.edges() {
                        let edge = topo.edge(used.edge()).unwrap();
                        if !matches!(edge.curve(), EdgeCurve::Line) {
                            continue;
                        }
                        for vertex in [edge.start(), edge.end()] {
                            let p = topo.vertex(vertex).unwrap().point();
                            let off = p.x().hypot(p.y()) - (4.0 - (p.z() - 6.0) / 3.0);
                            assert!(
                                off.abs() <= 1e-7,
                                "{label}: seam vertex {p:?} {off:e} off the cone (apex {:?})",
                                cone.apex()
                            );
                        }
                    }
                }
                _ => {}
            }
        }
        assert_eq!(bands, 1, "{label}: one walked band");
        // The contact stays on the cone wall, above the hole's floor.
        let lowest = lowest_cone_contact(&topo, rounded);
        assert!(lowest > 6.0, "{label}: cone contact down to z = {lowest}");
    }
}

/// Ready repro (pre-existing, not from this change): at R1 the ball in the
/// rim's narrowest wedge (45° where the rim runs along `y`) touches the cone
/// about 2.4 down its side, below the hole's floor at `z = 6`. The closed
/// walk ships the band anyway, its cone contact down to `z ≈ 3.75`, and
/// validation passes. A round that runs off its support's face must refuse.
#[test]
#[ignore = "ready repro: a closed rim's contact runs off its support face and still ships"]
fn cone_hole_rim_round_too_big_for_the_cone_wall_refuses() {
    let mut topo = Topology::new();
    let (holed, rim) = coned_bar(&mut topo);
    if let Ok(result) = fillet_cascade_mitered(&mut topo, holed, &[rim], 1.0) {
        let lowest = lowest_cone_contact(&topo, result.solid);
        assert!(
            lowest > 6.0,
            "cone contact down to z = {lowest}, below the floor"
        );
    }
}

/// The cone's frame turned 45° about its axis, so its seam ruling stands at
/// another azimuth from the rim's split vertices and the walk's restart
/// bisects onto it; also with the whole part scaled 2.5 times, turned and
/// moved far out. The cone's seam stays on the cone, and the band rounds
/// the rim whole.
#[test]
fn turned_cone_rim_restarts_on_its_seam_ruling() {
    let (sin, cos) = 0.3f64.sin_cos();
    let k = 2.5;
    let placements = [
        ("as built", Mat4::identity(), 1.0),
        (
            "scaled 2.5, turned and moved",
            Mat4([
                [k * cos, -k * sin, 0.0, 1e3],
                [k * sin, k * cos, 0.0, -2e3],
                [0.0, 0.0, k, 5e2],
                [0.0, 0.0, 0.0, 1.0],
            ]),
            k,
        ),
    ];
    for (place, placed, scale) in placements {
        let label = format!("cone turned 45°, {place}");
        let mut topo = Topology::new();
        let (holed, rim) = coned_bar_turned(&mut topo, std::f64::consts::FRAC_PI_4);
        let probe = topo.edge(rim).unwrap().start();
        let probe = topo.vertex(probe).unwrap().point();
        transform_solid(&mut topo, holed, &placed).unwrap();
        let rim = edge_at(&topo, holed, placed.mul_point(probe));
        let radius = 0.3 * scale;
        let rounded = fillet_cascade_mitered(&mut topo, holed, &[rim], radius)
            .unwrap_or_else(|e| panic!("{label}: {e}"))
            .solid;
        assert_sound(&topo, rounded, &label);
        let exact = solid_volume(&topo, rounded, 1e-3 * scale).unwrap();
        let mass = mass_properties(&topo, rounded).unwrap().mass;
        assert!(
            (exact - mass).abs() <= 1e-6 * scale.powi(3),
            "{label}: {exact} against {mass}"
        );
        let mut bands = 0;
        let mut seams = 0;
        for face in solid_faces(&topo, rounded).unwrap() {
            let face = topo.face(face).unwrap();
            let surface = face.surface();
            if matches!(surface, FaceSurface::Nurbs(_)) {
                bands += 1;
            }
            if !matches!(surface, FaceSurface::Cone(_)) {
                continue;
            }
            for used in topo.wire(face.outer_wire()).unwrap().edges() {
                let edge = topo.edge(used.edge()).unwrap();
                if !matches!(edge.curve(), EdgeCurve::Line) {
                    continue;
                }
                seams += 1;
                for vertex in [edge.start(), edge.end()] {
                    let p = topo.vertex(vertex).unwrap().point();
                    let (u, v) = surface.project_point(p).unwrap();
                    let off = (surface.evaluate(u, v).unwrap() - p).length();
                    assert!(
                        off <= 1e-7 * scale,
                        "{label}: seam vertex {p:?} {off:e} off the cone"
                    );
                }
            }
        }
        assert_eq!(bands, 1, "{label}: one walked band");
        assert!(seams > 0, "{label}: the cone keeps its seam");
    }
}
