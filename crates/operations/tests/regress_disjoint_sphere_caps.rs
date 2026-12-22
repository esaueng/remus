//! Regression: booleans between caps of one ball.
//!
//! Two caps cut from the same ball share its sphere as their carrier. Where
//! they are disjoint, each cap's rim circle lies on the other cap's sphere
//! but off its face.
//!
//! The volume oracle uses a closed form: a cap of angular radius `α` on a ball of
//! radius `R` has height `h = R(1 − cos α)` and volume `πh²(3R − h)/3`.
//! Disjoint caps fuse to the sum, intersect to the empty set and cut to the
//! blank; a cap nested in another's region intersects to the smaller and
//! cuts to the difference.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::too_many_lines,
    clippy::similar_names,
    clippy::many_single_char_names,
    clippy::print_stdout,
    clippy::too_many_arguments
)]

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_math::curves::Circle3D;
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::mass_properties;
use remus_operations::primitives::{make_box, make_sphere};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

/// The rotation turning `z` onto `(sin θ cos φ, sin θ sin φ, cos θ)`.
fn tilt(theta: f64, phi: f64) -> Mat4 {
    Mat4::rotation_z(phi) * Mat4::rotation_y(theta)
}

fn direction(m: Mat4) -> Vec3 {
    let o = m.mul_point(Point3::new(0.0, 0.0, 0.0));
    let z = m.mul_point(Point3::new(0.0, 0.0, 1.0));
    z - o
}

/// Where a ball sits and how its sphere's frame is turned: `frame` carries
/// the primitive's pole (`z`) and seam.
#[derive(Clone, Copy)]
struct Placement {
    centre: Point3,
    radius: f64,
    frame: Mat4,
}

impl Placement {
    fn moved(self, topo: &mut Topology, solid: SolidId, local: Mat4) {
        let c = self.centre;
        let m = Mat4::translation(c.x(), c.y(), c.z()) * local;
        transform_solid(topo, solid, &m).unwrap();
    }
}

/// A cap of angular radius `alpha` about `axis` (`tilt` angles), cut from a
/// ball placed by `at`: the ball intersected with a box filling the side of
/// the plane `axis · p = R cos α` away from the centre.
fn box_cap(
    topo: &mut Topology,
    at: Placement,
    axis: (f64, f64),
    alpha: f64,
) -> Result<SolidId, OperationsError> {
    let r = at.radius;
    let ball = make_sphere(topo, r, 8).unwrap();
    at.moved(topo, ball, at.frame);
    let side = 4.0 * r;
    let block = make_box(topo, side, side, side).unwrap();
    let local = tilt(axis.0, axis.1) * Mat4::translation(-side / 2.0, -side / 2.0, r * alpha.cos());
    at.moved(topo, block, local);
    boolean(topo, BooleanOp::Intersect, ball, block)
}

/// Read the actual box plane, independently of the rim circles. At a far
/// placement, rounding a translated box can turn a nominal 1e-13 gap into
/// an overlap. Accumulate d − n · centre with the product and sum residuals.
fn plane_angle(topo: &Topology, cap: SolidId, at: Placement, axis: (f64, f64)) -> f64 {
    let (n, d) = solid_faces(topo, cap)
        .unwrap()
        .into_iter()
        .find_map(|fid| match topo.face(fid).unwrap().surface() {
            FaceSurface::Plane { normal, d } => Some((*normal, *d)),
            _ => None,
        })
        .unwrap();
    let c = at.centre;
    let (mut h, mut error) = (d, 0.0);
    for (x, y) in [(n.x(), c.x()), (n.y(), c.y()), (n.z(), c.z())] {
        let product = -x * y;
        let sum = h + product;
        let part = sum - h;
        error += (-x).mul_add(y, -product) + ((h - (sum - part)) + (product - part));
        h = sum;
    }
    let sign = n.dot(direction(tilt(axis.0, axis.1))).signum();
    ((h + error) * sign / (n.length() * at.radius)).acos()
}

/// A cap of angular radius `alpha` about `axis`, built as a revolved
/// profile: the sphere's own frame has its pole on the cap's axis and its
/// seam where the profile stands (turned by `seam` about the axis).
fn dome(topo: &mut Topology, at: Placement, axis: (f64, f64), alpha: f64, seam: f64) -> SolidId {
    let r = at.radius;
    let frame = tilt(axis.0, axis.1) * Mat4::rotation_z(seam);
    let x =
        frame.mul_point(Point3::new(1.0, 0.0, 0.0)) - frame.mul_point(Point3::new(0.0, 0.0, 0.0));
    let z = direction(frame);
    let o = Point3::new(0.0, 0.0, 0.0);
    let at_xz = |p: [f64; 2]| o + x * p[0] + z * p[1];
    let start = FRAC_PI_2 - alpha;
    let vs: Vec<_> = [
        at_xz([0.0, r * alpha.cos()]),
        at_xz([r * alpha.sin(), r * alpha.cos()]),
        at_xz([0.0, r]),
    ]
    .into_iter()
    .map(|p| topo.add_vertex(Vertex::new(p, 1e-7)))
    .collect();
    let circle = Circle3D::with_axes(o, x.cross(z), r, x, z).unwrap();
    let mut arc = Edge::with_tolerance(vs[1], vs[2], EdgeCurve::Circle(circle), Some(1e-7));
    arc.set_trim(Some((start, start + alpha)));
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
    let solid = remus_operations::revolve::revolve(topo, face, o, z, TAU).unwrap();
    at.moved(topo, solid, Mat4::identity());
    solid
}

fn cap_volume(radius: f64, alpha: f64) -> f64 {
    let h = radius * (1.0 - alpha.cos());
    PI * h * h * (3.0 * radius - h) / 3.0
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Verdict {
    Right,
    Refused,
    Wrong,
}

/// Judge one result against the closed-form volume `want` (0 for empty).
fn judge(
    topo: &mut Topology,
    result: Result<SolidId, OperationsError>,
    want: f64,
    unit: f64,
    chord: Option<(f64, f64)>,
    expected_pieces: usize,
) -> (Verdict, String, Option<f64>) {
    let empty = want == 0.0 && chord.is_none();
    let solid = match result {
        Ok(solid) if !topo.is_empty_solid(solid) => solid,
        Ok(_) | Err(OperationsError::EmptyResult { .. }) => {
            return if empty {
                (Verdict::Right, "empty".into(), Some(0.0))
            } else {
                (Verdict::Wrong, format!("empty, want {want:.9e}"), None)
            };
        }
        Err(e @ OperationsError::ExactOnlyUnattainable { .. }) => {
            return (Verdict::Refused, format!("{e:?}"), None);
        }
        Err(e) => return (Verdict::Wrong, format!("unexpected error {e:?}"), None),
    };
    if !remus_operations::validate::validate_solid(topo, solid)
        .unwrap()
        .is_valid()
    {
        return (Verdict::Wrong, "invalid complete solid".into(), None);
    }
    let faces = solid_faces(topo, solid).unwrap();
    let planes = faces
        .iter()
        .filter(|&&id| matches!(topo.face(id).unwrap().surface(), FaceSurface::Plane { .. }))
        .count();
    let spheres = faces
        .iter()
        .filter(|&&id| matches!(topo.face(id).unwrap().surface(), FaceSurface::Sphere(_)))
        .count();
    let v = match mass_properties(topo, solid) {
        Ok(m) => m.mass,
        Err(e) => return (Verdict::Wrong, format!("volume: {e}"), None),
    };
    let allowed = 1e-6 * unit.powi(3);
    if empty
        || !(v > 0.0 && (v - want).abs() <= allowed)
        || spheres == 0
        || planes + spheres != faces.len()
        || (chord.is_some() && planes < 2)
    {
        return (
            Verdict::Wrong,
            format!("{v:.9e}, want {want:.9e}, {planes} planes {spheres} spheres"),
            None,
        );
    }
    if let Some((expected, angle)) = chord {
        // A straight split across just one of the two bases can have the
        // right length. Require the actual dihedral of the two cap planes.
        let normals: Vec<_> = faces
            .iter()
            .filter_map(|&id| topo.face(id).unwrap().effective_plane_normal())
            .collect();
        if !normals.iter().any(|a| {
            normals
                .iter()
                .any(|b| (a.dot(*b).abs() - angle.cos().abs()).abs() < 1e-12)
        }) {
            return (Verdict::Wrong, "missing second base plane".into(), None);
        }
        // The volume of a thin lens is below the integration error. The
        // base discs must nevertheless meet in the full analytic chord.
        let length: f64 = remus_topology::explorer::solid_edges(topo, solid)
            .unwrap()
            .into_iter()
            .filter_map(|id| {
                let e = topo.edge(id).unwrap();
                matches!(e.curve(), EdgeCurve::Line).then(|| {
                    (topo.vertex(e.start()).unwrap().point()
                        - topo.vertex(e.end()).unwrap().point())
                    .length()
                })
            })
            .sum();
        if length <= 0.0 || (expected - length).abs() > 1e-7 {
            return (
                Verdict::Wrong,
                format!("chord {length}, want {expected}"),
                None,
            );
        }
    }
    // The single-solid API packs disjoint lumps into one outer shell.
    // Check the exact expected component count and validate each connected
    // piece with all strict checks enabled. Reuse every face and edge as is.
    let adj = remus_topology::adjacency::AdjacencyIndex::build(topo, solid).unwrap();
    let mut pending = faces;
    let mut components = vec![];
    while let Some(seed) = pending.pop() {
        let mut connected = vec![seed];
        let mut cursor = 0;
        while cursor < connected.len() {
            for id in adj.neighbors_of_face(connected[cursor]) {
                if let Some(i) = pending.iter().position(|p| p == id) {
                    connected.push(pending.swap_remove(i));
                }
            }
            cursor += 1;
        }
        components.push(connected);
    }
    if components.len() != expected_pieces {
        return (
            Verdict::Wrong,
            format!("{} components, want {expected_pieces}", components.len()),
            None,
        );
    }
    for component in components {
        let shell = topo.add_shell(remus_topology::shell::Shell::new(component).unwrap());
        let piece = topo.add_solid(remus_topology::solid::Solid::new(shell, vec![]));
        let valid = remus_check::validate::validate_solid(
            topo,
            piece,
            &remus_check::validate::ValidateOptions::default(),
        )
        .unwrap();
        if !valid.is_valid() {
            return (Verdict::Wrong, format!("invalid {:?}", valid.issues), None);
        }
    }
    (Verdict::Right, format!("{v:.9e}"), Some(v))
}

/// How two caps lie: disjoint (touching at one point when θ = α + β),
/// slightly overlapping, or the second inside the first.
#[derive(Clone, Copy)]
struct Scene {
    name: &'static str,
    alpha: f64,
    beta: f64,
    /// Angle between the caps' axes.
    theta: f64,
    nested: bool,
}

const fn scene(name: &'static str, alpha: f64, beta: f64, theta: f64) -> Scene {
    Scene {
        name,
        alpha,
        beta,
        theta,
        nested: theta < alpha - beta,
    }
}

const SCENES: [Scene; 19] = [
    scene("equal", 0.6, 0.6, 1.9),
    scene("unequal", 0.4, 1.0, 1.9),
    scene("antipodal", 0.7, 1.1, PI),
    scene("antipodal-wide", 1.5, 1.5, PI),
    scene("over-hemisphere", 2.0, 0.7, 3.0),
    scene("near-1e-4", 0.8, 0.9, 1.7 + 1e-4),
    scene("near-1e-6", 0.8, 0.9, 1.7 + 1e-6),
    scene("near-1e-7", 0.8, 0.9, 1.7 + 1e-7),
    scene("near-1e-8", 0.8, 0.9, 1.7 + 1e-8),
    scene("near-1e-12", 0.8, 0.9, 1.7 + 1e-12),
    scene("near-1e-13", 0.8, 0.9, 1.7 + 1e-13),
    scene("one-point", 0.8, 0.9, 1.7),
    scene("overlap-1e-13", 0.8, 0.9, 1.7 - 1e-13),
    scene("overlap-1e-12", 0.8, 0.9, 1.7 - 1e-12),
    scene("overlap-1e-8", 0.8, 0.9, 1.7 - 1e-8),
    scene("overlap-1e-7", 0.8, 0.9, 1.7 - 1e-7),
    scene("overlap-1e-6", 0.8, 0.9, 1.7 - 1e-6),
    scene("nested", 1.1, 0.4, 0.5),
    scene("nested-near-rim", 1.1, 0.4, 0.69),
];

/// The scene's two cap axes as `tilt` angles: the first tilted off `z`, the
/// second `theta` further along the same meridian.
fn axes(scene: Scene, tilted: bool) -> [(f64, f64); 2] {
    let (t, p) = if tilted { (0.35, 0.8) } else { (0.0, 0.8) };
    [(t, p), (t + scene.theta, p)]
}

/// Ball frames: the pole on the first cap's axis, on the second's, or off
/// both (square to the plane of the two axes), each with the seam turned.
fn frames(axes: [(f64, f64); 2]) -> Vec<(&'static str, Mat4)> {
    let mut out = Vec::new();
    for seam in [0.0, 2.1] {
        let turn = Mat4::rotation_z(seam);
        out.push((
            if seam == 0.0 {
                "pole-in-a"
            } else {
                "pole-in-a/seam"
            },
            tilt(axes[0].0, axes[0].1) * turn,
        ));
        out.push((
            if seam == 0.0 {
                "pole-in-b"
            } else {
                "pole-in-b/seam"
            },
            tilt(axes[1].0, axes[1].1) * turn,
        ));
        out.push((
            if seam == 0.0 {
                "pole-off"
            } else {
                "pole-off/seam"
            },
            tilt(FRAC_PI_2, axes[0].1 + FRAC_PI_2) * turn,
        ));
    }
    out
}

fn placements() -> Vec<(&'static str, Placement)> {
    let at = |name, centre: Point3, radius| {
        (
            name,
            Placement {
                centre,
                radius,
                frame: Mat4::identity(),
            },
        )
    };
    vec![
        at("r1", Point3::new(0.0, 0.0, 0.0), 1.0),
        at("r0.01", Point3::new(0.0, 0.0, 0.0), 0.01),
        at("r100", Point3::new(0.0, 0.0, 0.0), 100.0),
        at("r2-far", Point3::new(1.0e4, -3.0e3, 2.0e3), 2.0),
    ]
}

#[derive(Default)]
struct Tally {
    right: usize,
    refused: usize,
    wrong: Vec<String>,
    required: Vec<String>,
    unbuilt: Vec<String>,
}

impl Tally {
    fn add(&mut self, label: String, (verdict, note): (Verdict, String)) {
        if std::env::var_os("CAP_REPORT").is_some() {
            println!("CASE {label} {verdict:?} {note}");
        }
        match verdict {
            Verdict::Right => self.right += 1,
            Verdict::Refused => {
                self.refused += 1;
                // All operations of the separated control and the
                // nonempty results of the nested control must still answer.
                if label.starts_with("box-cap equal tilted pole-off r1 ")
                    || (label.starts_with("dome nested tilted pole-in-a r1 ")
                        && !label.ends_with("b∖a"))
                {
                    self.required.push(format!("{label}: {note}"));
                }
            }
            Verdict::Wrong => self.wrong.push(format!("{label}: {note}")),
        }
    }
}

/// Run the four booleans of one pair of caps and judge each.
fn pair_ops(
    topo: &mut Topology,
    a: SolidId,
    b: SolidId,
    va: f64,
    vb: f64,
    scene: Scene,
    unit: f64,
    label: &str,
    tally: &mut Tally,
) {
    // In the plane of the two axes take x along axis A. The two
    // base planes meet in the line x = R cos α, y = R (cos β − cos α cos θ)/sin θ.
    // A genuine partial overlap has a nonzero chord, even at 1e-13 radians.
    // Every point of the lens lies in the cap obtained by adding the two
    // half-space inequalities weighted by sin β and sin α. Its volume
    // bounds the error of using the disjoint volumes for thin lenses.
    let chord = if !scene.nested && scene.theta < scene.alpha + scene.beta - f64::EPSILON * 16.0 {
        let (sa, ca) = scene.alpha.sin_cos();
        let (sb, cb) = scene.beta.sin_cos();
        let (st, ct) = scene.theta.sin_cos();
        let y = (cb - ca * ct) / st;
        let h = 1.0 - (sb * ca + sa * cb) / (sb + sa * ct).hypot(sa * st);
        assert!(h > 0.0 && PI * h * h * (3.0 - h) / 3.0 < 1e-10);
        Some((2.0 * unit * (sa * sa - y * y).sqrt(), scene.theta))
    } else {
        None
    };
    let wants = if scene.nested {
        [va, vb, va - vb, 0.0]
    } else {
        [va + vb, 0.0, va, vb]
    };
    let ops = [
        ("a∪b", BooleanOp::Fuse, a, b),
        ("a∩b", BooleanOp::Intersect, a, b),
        ("a∖b", BooleanOp::Cut, a, b),
        ("b∖a", BooleanOp::Cut, b, a),
    ];
    let mut read = [None; 4];
    for (i, ((name, op, p, q), want)) in ops.into_iter().zip(wants).enumerate() {
        let result = boolean(topo, op, p, q);
        let pieces = if i == 0 && !scene.nested && chord.is_none() {
            2
        } else {
            1
        };
        let (verdict, note, measured) = judge(topo, result, want, unit, chord, pieces);
        read[i] = measured;
        tally.add(format!("{label} {name}"), (verdict, note));
    }
    // Inclusion–exclusion uses the measured results, including both cuts.
    for (cut, full) in [(read[2], va), (read[3], vb)] {
        if let (Some(v), Some(n)) = (cut, read[1]) {
            assert!(
                (v + n - full).abs() <= 1e-6 * unit.powi(3),
                "{label}: cut + intersection"
            );
        }
    }
    if let (Some(u), Some(n)) = (read[0], read[1]) {
        assert!(
            (u + n - va - vb).abs() <= 1e-6 * unit.powi(3),
            "{label}: |A∪B| + |A∩B| ≠ |A| + |B|"
        );
    }
}

fn run_pairs(dome_family: bool, tally: &mut Tally) {
    for scene in SCENES {
        for tilted in [true, false] {
            let axes = axes(scene, tilted);
            for (frame_name, frame) in frames(axes) {
                // The dome family's sphere frames follow each cap; only the
                // seam turn is read from the frame.
                if dome_family && !frame_name.starts_with("pole-in-a") {
                    continue;
                }
                for (place_name, place) in placements() {
                    if !tilted && place_name != "r1" {
                        continue;
                    }
                    let at = Placement { frame, ..place };
                    let mut topo = Topology::new();
                    let seam = if frame_name.ends_with("/seam") {
                        2.1
                    } else {
                        0.0
                    };
                    let label = format!(
                        "{} {} {} {frame_name} {place_name}",
                        if dome_family { "dome" } else { "box-cap" },
                        scene.name,
                        if tilted { "tilted" } else { "upright" },
                    );
                    let (a, b) = if dome_family {
                        (
                            dome(&mut topo, at, axes[0], scene.alpha, seam),
                            dome(&mut topo, at, axes[1], scene.beta, -seam),
                        )
                    } else {
                        match (
                            box_cap(&mut topo, at, axes[0], scene.alpha),
                            box_cap(&mut topo, at, axes[1], scene.beta),
                        ) {
                            (Ok(a), Ok(b)) => (a, b),
                            (a, b) => {
                                tally
                                    .unbuilt
                                    .push(format!("{label}: {:?} {:?}", a.err(), b.err()));
                                continue;
                            }
                        }
                    };
                    let r = at.radius;
                    let (va, vb) = (cap_volume(r, scene.alpha), cap_volume(r, scene.beta));
                    for (solid, want, which) in [(a, va, "a"), (b, vb, "b")] {
                        let got = mass_properties(&topo, solid).unwrap().mass;
                        assert!(
                            (got - want).abs() <= 1e-6 * r.powi(3),
                            "{label}: cap {which} built with volume {got}, want {want}"
                        );
                    }
                    let input = if dome_family {
                        scene
                    } else {
                        Scene {
                            alpha: plane_angle(&topo, a, at, axes[0]),
                            beta: plane_angle(&topo, b, at, axes[1]),
                            ..scene
                        }
                    };
                    pair_ops(&mut topo, a, b, va, vb, input, r, &label, tally);
                }
            }
        }
    }
}

fn report(name: &str, tally: &Tally) {
    println!(
        "{name}: right {} refused {} wrong {}",
        tally.right,
        tally.refused,
        tally.wrong.len()
    );
    for u in &tally.unbuilt {
        println!("  UNBUILT {u}");
    }
    for w in &tally.wrong {
        println!("  WRONG {w}");
    }
    assert!(
        tally.required.is_empty(),
        "lost results: {:?}",
        tally.required
    );
}

#[test]
fn caps_cut_from_one_ball() {
    let mut tally = Tally::default();
    run_pairs(false, &mut tally);
    report("box caps", &tally);
    assert!(tally.unbuilt.len() <= 4 && tally.unbuilt.iter().all(|s| s.contains("r2-far")));
    assert!(tally.right >= 1174);
    assert!(tally.wrong.is_empty());
}

#[test]
fn revolved_domes_of_one_ball() {
    let mut tally = Tally::default();
    run_pairs(true, &mut tally);
    report("domes", &tally);
    assert!(tally.right >= 420);
    assert!(tally.wrong.is_empty());
}

/// The minimal two-disc repro. Both directions must answer without making a
/// hole, including a gap below linear tolerance and a single-point touch.
#[test]
fn off_face_rim_is_not_an_internal_loop() {
    use remus_check::classify::{
        ClassifyOptions,
        PointClassification::{Inside, Outside},
        classify_point,
    };
    use remus_operations::tessellate::{is_watertight, tessellate_solid};
    let at = placements()[0].1;
    for theta in [1.9, 1.7 + 1e-8, 1.7] {
        let mut topo = Topology::new();
        let a = dome(&mut topo, at, (0.0, 0.8), 0.8, 2.1);
        let b = dome(&mut topo, at, (theta, 0.8), 0.9, -2.1);
        let pa = at.centre + direction(tilt(0.0, 0.8)) * 0.85;
        let pb = at.centre + direction(tilt(theta, 0.8)) * 0.85;
        for (p, q, alpha, inside, outside) in [(a, b, 0.8, pa, pb), (b, a, 0.9, pb, pa)] {
            let cut = boolean(&mut topo, BooleanOp::Cut, p, q).unwrap();
            assert!(
                (mass_properties(&topo, cut).unwrap().mass - cap_volume(1.0, alpha)).abs() < 1e-9
            );
            assert!(
                remus_operations::validate::validate_solid(&topo, cut)
                    .unwrap()
                    .is_valid()
            );
            for fid in solid_faces(&topo, cut).unwrap() {
                assert!(topo.face(fid).unwrap().inner_wires().is_empty());
            }
            for (point, expected) in [(inside, Inside), (outside, Outside)] {
                assert_eq!(
                    classify_point(&topo, cut, point, &ClassifyOptions::default()).unwrap(),
                    expected
                );
            }
            for deflection in [0.01, 0.002] {
                assert!(is_watertight(
                    &tessellate_solid(&topo, cut, deflection).unwrap()
                ));
            }
        }
    }
}

#[test]
fn three_disjoint_caps_keep_their_components() {
    for (_, at) in placements() {
        let mut topo = Topology::new();
        let [a, b, c] = [0.0, TAU / 3.0, 2.0 * TAU / 3.0]
            .map(|theta| dome(&mut topo, at, (theta, 0.8), 0.6, 2.1));
        let volume = cap_volume(at.radius, 0.6);
        let ab = boolean(&mut topo, BooleanOp::Fuse, a, b).unwrap();
        for (op, p, q, amount, count) in [
            (BooleanOp::Fuse, ab, c, 3.0, 3),
            (BooleanOp::Intersect, ab, c, 0.0, 0),
            (BooleanOp::Cut, ab, c, 2.0, 2),
            (BooleanOp::Cut, c, ab, 1.0, 1),
        ] {
            let got = boolean(&mut topo, op, p, q);
            let (verdict, note, _) = judge(&mut topo, got, amount * volume, at.radius, None, count);
            assert!(
                verdict == Verdict::Right || (count == 0 && verdict == Verdict::Refused),
                "{op:?}: {note}"
            );
        }
    }
}

#[test]
fn complementary_caps_keep_their_shared_rim() {
    let at = placements()[0].1;
    for alpha in [0.7, FRAC_PI_2] {
        let mut topo = Topology::new();
        let a = dome(&mut topo, at, (0.0, 0.0), alpha, 0.0);
        let b = dome(&mut topo, at, (PI, 0.0), PI - alpha, 0.0);
        for (op, p, q, want) in [
            (BooleanOp::Fuse, a, b, 4.0 * PI / 3.0),
            (BooleanOp::Cut, a, b, cap_volume(1.0, alpha)),
            (BooleanOp::Cut, b, a, cap_volume(1.0, PI - alpha)),
        ] {
            let solid = boolean(&mut topo, op, p, q).unwrap();
            assert!((mass_properties(&topo, solid).unwrap().mass - want).abs() < 1e-9);
        }
    }
}

/// Two hemispheres cut out a wedge. The volume is proportional to its
/// longitude span. Keep the exact transverse cuts and intersections.
#[test]
fn crossing_hemispheres() {
    let mut tally = Tally::default();
    for theta in [FRAC_PI_2, 0.7, 2.1, 3.0] {
        for tilted in [false, true] {
            let axes = axes(scene("hemispheres", FRAC_PI_2, FRAC_PI_2, theta), tilted);
            for (frame_name, frame) in frames(axes) {
                let mut topo = Topology::new();
                let at = Placement {
                    frame,
                    ..placements()[0].1
                };
                let [a, b] = axes.map(|axis| box_cap(&mut topo, at, axis, FRAC_PI_2).unwrap());
                for (name, op, p, q, angle) in [
                    ("a∪b", BooleanOp::Fuse, a, b, PI + theta),
                    ("a∩b", BooleanOp::Intersect, a, b, PI - theta),
                    ("a∖b", BooleanOp::Cut, a, b, theta),
                    ("b∖a", BooleanOp::Cut, b, a, theta),
                ] {
                    let got = boolean(&mut topo, op, p, q);
                    let (verdict, note, _) = judge(
                        &mut topo,
                        got,
                        2.0 * angle / 3.0,
                        1.0,
                        Some((2.0, theta)),
                        1,
                    );
                    tally.add(
                        format!("box-cap wedge-{theta} {tilted} {frame_name} r1 {name}"),
                        (verdict, note),
                    );
                }
            }
        }
    }
    report("wedges", &tally);
    assert!(tally.right >= 55);
    assert!(tally.wrong.is_empty());
}

/// The right chord but the opposite spherical patch used to give the
/// complement of the union, excluding even the centre of the ball.
#[test]
fn wide_caps_do_not_fuse_to_their_complement() {
    let mut topo = Topology::new();
    let at = placements()[0].1;
    let [u, v] = axes(scene("wide", 2.0, 2.0, 0.8), true);
    let a = dome(&mut topo, at, u, 2.0, 1.0);
    let b = dome(&mut topo, at, v, 2.0, 2.0);
    let fuse = match boolean(&mut topo, BooleanOp::Fuse, a, b) {
        Err(OperationsError::ExactOnlyUnattainable { .. }) => return,
        other => other.unwrap(),
    };
    assert!(
        remus_operations::validate::validate_solid(&topo, fuse)
            .unwrap()
            .is_valid()
    );
    let volume = mass_properties(&topo, fuse).unwrap().mass;
    assert!(volume >= cap_volume(1.0, 2.0) && volume < 4.0 * PI / 3.0);
    assert_eq!(
        remus_check::classify::classify_point(
            &topo,
            fuse,
            at.centre,
            &remus_check::classify::ClassifyOptions::default()
        )
        .unwrap(),
        remus_check::classify::PointClassification::Inside
    );
}

/// Pins from the independent review. The two primitive spheres have
/// separate longitude seams and poles even when they carry the same ball.
fn framed_caps(
    topo: &mut Topology,
    [alpha, beta, theta]: [f64; 3],
    [tilt_a, azimuth]: [f64; 2],
    frame_a: [f64; 3],
    frame_b: [f64; 3],
) -> (SolidId, SolidId) {
    let place = |[p, q, r]: [f64; 3]| Placement {
        frame: Mat4::rotation_z(p) * Mat4::rotation_y(q) * Mat4::rotation_z(r),
        ..placements()[0].1
    };
    let a = box_cap(topo, place(frame_a), (tilt_a, azimuth), alpha).unwrap();
    let b = box_cap(topo, place(frame_b), (tilt_a + theta, azimuth), beta).unwrap();
    (a, b)
}

#[test]
fn nested_caps_with_a_wide_outer_cap() {
    // 696 and 1005 lost exact unions. 1116 returned more than a ball
    // despite passing validation. 318 has a shared frame. 3 measured
    // 2.672_213 for a 2.422_564 cut. 300 lost the intersection.
    // Case 9 preserves a holed hemisphere. In 12, the very same
    // base disc was returned alongside a spurious extra circular hole.
    for (id, angles, axis, fa, fb) in [
        (
            9,
            [
                1.920_844_257_781_587_4,
                0.605_332_422_788_874_8,
                0.259_524_020_932_095_53,
            ],
            [0.014_504_504_189_150_391, 0.514_235_171_220_466],
            [
                5.290_761_414_142_421_5,
                0.062_506_335_858_293_13,
                5.095_077_377_881_950_5,
            ],
            [
                5.290_761_414_142_421_5,
                0.062_506_335_858_293_13,
                5.095_077_377_881_950_5,
            ],
        ),
        (
            12,
            [
                2.307_951_489_629_804,
                0.585_463_017_036_403_7,
                1.071_910_468_120_946_4,
            ],
            [2.879_788_289_969_140_7, 2.820_493_773_442_596],
            [
                1.100_598_254_221_421_7,
                0.397_087_624_803_525_33,
                2.197_508_228_297_319_3,
            ],
            [
                4.174_229_379_499_593,
                1.303_374_743_934_397_5,
                3.255_771_957_088_328_3,
            ],
        ),
        (
            696,
            [
                2.280_887_338_409_567_4,
                0.918_535_145_614_276_4,
                1.197_119_013_844_158_5,
            ],
            [2.968_050_032_578_128_5, 1.280_474_784_247_889_9],
            [
                3.120_273_724_277_469_6,
                1.590_568_152_704_566_5,
                5.083_607_706_827_841,
            ],
            [
                3.469_822_070_314_525_5,
                2.356_742_068_699_491,
                5.422_222_711_703_634,
            ],
        ),
        (
            1005,
            [
                2.331_019_477_273_589,
                1.405_607_510_851_672_3,
                0.602_510_964_513_299,
            ],
            [0.859_845_645_707_147_9, 3.282_959_876_593_179_3],
            [
                0.424_423_962_877_572_1,
                0.165_731_359_923_879_44,
                4.538_449_621_190_82,
            ],
            [
                3.443_907_886_542_918_5,
                1.667_771_660_641_390_6,
                2.947_989_293_815_459_7,
            ],
        ),
        (
            1116,
            [
                2.105_709_408_725_942_5,
                1.473_725_332_163_832_4,
                0.240_606_775_302_870_22,
            ],
            [2.819_319_897_080_348_4, 2.054_138_312_119_561_3],
            [
                0.485_539_322_943_836_3,
                0.790_596_592_127_902,
                0.316_512_805_188_018_4,
            ],
            [
                0.080_304_164_303_710_35,
                1.295_344_650_728_819_8,
                4.238_171_025_105_492,
            ],
        ),
        (
            318,
            [
                1.905_604_500_752_753_3,
                0.664_654_950_190_845_9,
                0.845_932_002_805_720_2,
            ],
            [1.856_414_147_462_900_6, 0.831_332_992_333_853_9],
            [
                1.410_388_410_410_742_3,
                2.124_787_139_548_311,
                3.922_362_156_313_849_5,
            ],
            [
                1.410_388_410_410_742_3,
                2.124_787_139_548_311,
                3.922_362_156_313_849_5,
            ],
        ),
        (
            3,
            [
                1.698_796_903_561_140_3,
                0.562_358_520_189_502_5,
                0.601_434_792_204_120_2,
            ],
            [0.405_361_971_471_398_85, 0.445_010_639_512_813_06],
            [
                3.664_929_479_646_345_6,
                1.324_674_420_105_971_3,
                0.114_477_381_647_627_66,
            ],
            [
                2.849_858_544_193_127_2,
                1.063_877_876_909_913_3,
                3.331_524_785_327_943,
            ],
        ),
        (
            300,
            [
                1.984_810_508_740_667_8,
                1.187_506_373_858_827_8,
                0.278_125_156_462_745_1,
            ],
            [2.845_865_137_489_238, 3.822_071_805_217_337_5],
            [
                4.902_058_144_298_731,
                2.798_445_761_594_093,
                1.589_176_646_375_327_4,
            ],
            [
                5.045_218_245_646_746,
                2.037_562_453_872_913_3,
                0.047_244_761_620_419_684,
            ],
        ),
    ] {
        let mut topo = Topology::new();
        let (a, b) = framed_caps(&mut topo, angles, axis, fa, fb);
        let [alpha, beta, theta] = angles;
        assert!(alpha > FRAC_PI_2 && theta + beta < alpha);
        let (va, vb) = (cap_volume(1.0, alpha), cap_volume(1.0, beta));
        for (op, want) in [
            (BooleanOp::Fuse, va),
            (BooleanOp::Intersect, vb),
            (BooleanOp::Cut, va - vb),
        ] {
            let result = boolean(&mut topo, op, a, b);
            // The two verified hemisphere differences must survive.
            // Unsupported partial patches and the two unproved unions
            // may return only the kernel's explicit exact refusal.
            let must_answer = match op {
                BooleanOp::Cut => matches!(id, 9 | 300),
                BooleanOp::Fuse => !matches!(id, 12 | 300),
                BooleanOp::Intersect => true,
            };
            if !must_answer && matches!(result, Err(OperationsError::ExactOnlyUnattainable { .. }))
            {
                continue;
            }
            if let Ok(solid) = &result {
                use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
                let da = direction(tilt(axis[0], axis[1]));
                let db = direction(tilt(axis[0] + theta, axis[1]));
                // Probe both poles, the centre and the axis of each cap
                // just inside its curved face. A closed shell can select
                // the complementary spherical trim.
                for v in [da * 0.99, -da * 0.99, db * 0.99, -db * 0.99, da * 0.0] {
                    let in_a = v.dot(da) > alpha.cos();
                    let in_b = v.dot(db) > beta.cos();
                    let inside = match op {
                        BooleanOp::Fuse => in_a || in_b,
                        BooleanOp::Intersect => in_a && in_b,
                        BooleanOp::Cut => in_a && !in_b,
                    };
                    let p = Point3::new(0., 0., 0.) + v;
                    let expected = if inside {
                        PointClassification::Inside
                    } else {
                        PointClassification::Outside
                    };
                    assert_eq!(
                        classify_point(&topo, *solid, p, &ClassifyOptions::default()).unwrap(),
                        expected,
                        "case {id} {op:?} at {p:?}"
                    );
                }
            }
            let (verdict, note, mass) = judge(&mut topo, result, want, 1.0, None, 1);
            assert_eq!(verdict, Verdict::Right, "case {id} {op:?}: {note}");
            assert!(
                (mass.unwrap() - want).abs() < 1e-8,
                "case {id} {op:?}: {note}"
            );
        }
    }
}

#[test]
fn crossing_intersections_survive_same_domain_healing() {
    for (id, angles, axis, fa, fb) in [
        (
            365,
            [
                1.505_059_109_613_038_3,
                0.682_101_668_212_917_2,
                1.085_068_857_336_607_4,
            ],
            [1.677_366_854_186_677_5, 3.235_525_484_912_155_7],
            [
                2.256_770_939_623_181,
                2.466_989_245_188_928_6,
                2.868_659_332_445_284_7,
            ],
            [
                2.256_770_939_623_181,
                2.466_989_245_188_928_6,
                2.868_659_332_445_284_7,
            ],
        ),
        (
            1175,
            [
                1.433_194_968_384_248_2,
                2.169_178_750_539_089,
                1.285_831_655_357_886_8,
            ],
            [2.940_440_177_890_341, 5.853_752_333_112_598],
            [
                2.908_754_334_647_065,
                1.187_144_304_965_305_7,
                4.123_919_497_973_669,
            ],
            [
                2.637_528_991_213_046_4,
                0.879_191_042_687_411_8,
                0.782_636_859_831_802_5,
            ],
        ),
    ] {
        let mut topo = Topology::new();
        let (a, b) = framed_caps(&mut topo, angles, axis, fa, fb);
        let theta = angles[2];
        let (want, chord) = crossing_lens(angles);
        let result = boolean(&mut topo, BooleanOp::Intersect, a, b);
        let (verdict, note, mass) = judge(&mut topo, result, want, 1.0, Some((chord, theta)), 1);
        assert_eq!(verdict, Verdict::Right, "case {id}: {note}");
        assert!((mass.unwrap() - want).abs() < 1e-8, "case {id}: {note}");
    }
}

/// A small cap cut by a much wider, disjoint cap kept the complement
/// of its trim even though both the blank and result validated.
#[test]
fn separated_caps_preserve_the_small_blank() {
    let (_, angles, axis, fa, fb) = (
        265,
        [
            0.763_566_419_566_944_7,
            2.046_695_031_840_535_7,
            2.942_816_327_607_696,
        ],
        [0.326_375_786_066_515_74, 5.747_852_535_502_719_5],
        [
            5.284_655_805_417_049,
            2.596_811_237_231_367_6,
            0.775_852_407_309_336,
        ],
        [
            1.002_229_032_696_753_6,
            1.810_237_473_448_294_9,
            1.176_845_240_821_787_8,
        ],
    );
    let mut topo = Topology::new();
    let (a, b) = framed_caps(&mut topo, angles, axis, fa, fb);
    let [alpha, beta, theta] = angles;
    assert!(theta > alpha + beta);
    let cut = boolean(&mut topo, BooleanOp::Cut, a, b).unwrap();
    let want = cap_volume(1.0, alpha);
    assert!((mass_properties(&topo, cut).unwrap().mass - want).abs() < 1e-9);
    assert!(
        remus_operations::validate::validate_solid(&topo, cut)
            .unwrap()
            .is_valid()
    );
}

fn crossing_lens(angles: [f64; 3]) -> (f64, f64) {
    // The triangle between the two poles and a rim crossing gives
    // the two disc half-angles and the angle between their normals
    // on the sphere. Gauss-Bonnet gives the unit-sphere lens area.
    // Integrate x·n/3 over it and the two circular segments.
    let [alpha, beta, theta] = angles;
    let (sa, ca) = alpha.sin_cos();
    let (sb, cb) = beta.sin_cos();
    let (st, ct) = theta.sin_cos();
    let aa = ((cb - ct * ca) / (st * sa)).acos();
    let ab = ((ca - ct * cb) / (st * sb)).acos();
    let ac = ((ct - ca * cb) / (sa * sb)).acos();
    let patch = 2.0 * (PI - ac - aa * ca - ab * cb);
    let segment = |a: f64| a - a.sin() * a.cos();
    let want = (patch - ca * sa * sa * segment(aa) - cb * sb * sb * segment(ab)) / 3.0;
    let chord = 2.0 * sa * aa.sin();
    (want, chord)
}

/// Turn a translated cap about the ball centre. Subtracting the pivot,
/// turning and adding it back can move one carrier by a few ulps.
#[test]
fn moved_caps_preserve_material_and_healed_unions() {
    use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
    for (id, angles, [x, y, z], [tl, ph, spin], [u, v, w]) in [
        (
            13,
            [
                0.564_984_689_707_808_8,
                1.894_987_833_966_131_2,
                2.900_083_296_362_573,
            ],
            [
                -3.721_743_833_730_816,
                -4.312_584_657_088_436,
                6.068_144_335_633_214,
            ],
            [
                2.590_364_709_238_919_3,
                1.802_375_307_346_803_2,
                2.134_804_502_172_623,
            ],
            [
                5.465_937_300_781_49,
                0.162_728_184_419_713_15,
                1.062_521_066_088_799_6,
            ],
        ),
        (
            126,
            [
                2.127_196_991_989_740_7,
                1.473_801_531_402_099_6,
                0.329_592_068_338_203_2,
            ],
            [
                10.698_249_717_862_45,
                2.142_952_074_814_985_5,
                13.791_049_843_899_984,
            ],
            [
                2.497_441_312_076_044_4,
                5.258_314_188_516_598,
                1.727_742_691_532_481,
            ],
            [
                5.153_312_639_434_826_5,
                2.817_074_556_308_805,
                3.076_799_759_886_631_7,
            ],
        ),
        (
            432,
            [
                2.269_865_875_960_248,
                0.837_413_747_249_697_6,
                0.112_477_993_862_200_31,
            ],
            [
                10.045_870_321_383_727,
                -13.520_097_803_548_845,
                -4.063_771_007_996_388_5,
            ],
            [
                0.705_708_997_721_230_6,
                3.562_172_532_058_787,
                2.387_140_018_774_013,
            ],
            [
                0.998_177_689_792_894_2,
                2.343_475_327_518_230_5,
                0.804_680_608_996_301_9,
            ],
        ),
        (
            95,
            [
                1.305_009_569_913_217_4,
                1.072_103_850_806_032_3,
                2.205_622_216_337_699_3,
            ],
            [
                16.942_696_152_439_19,
                -11.353_985_096_517_532,
                -11.667_712_225_873_398,
            ],
            [
                2.540_432_879_200_155_4,
                1.997_019_073_929_518_4,
                2.739_109_689_766_488,
            ],
            [
                1.531_954_020_149_037_1,
                0.901_155_494_878_360_7,
                5.593_107_937_025_862,
            ],
        ),
        (
            140,
            [
                1.469_835_825_312_964,
                1.448_310_414_149_659_2,
                0.973_176_626_628_126_1,
            ],
            [
                -0.277_370_849_915_826_06,
                1.754_029_736_824_733_7,
                8.129_507_289_171_983,
            ],
            [
                2.657_629_456_526_880_8,
                1.769_829_310_803_121_6,
                2.156_799_390_937_662,
            ],
            [
                3.101_629_658_831_205_6,
                2.064_941_905_629_183_3,
                5.999_257_497_851_571,
            ],
        ),
        (
            200,
            [
                2.463_944_496_036_061_7,
                0.638_114_571_385_879_3,
                2.193_041_463_407_827_2,
            ],
            [
                -9.695_178_792_296_906,
                -14.298_575_819_606_057,
                1.508_335_628_889_842_2,
            ],
            [
                0.524_894_247_014_785_3,
                3.805_790_470_710_980_4,
                1.079_073_859_667_584_2,
            ],
            [
                5.661_601_372_567_572_5,
                1.814_003_733_468_793_7,
                0.775_554_740_021_281,
            ],
        ),
        (
            308,
            [
                2.087_495_646_785_918_3,
                1.440_246_327_348_767_8,
                1.728_527_578_363_433_7,
            ],
            [
                0.113_998_525_238_947_93,
                -18.158_023_960_490_553,
                -0.271_043_284_564_459_7,
            ],
            [
                2.769_841_275_464_556_5,
                0.627_852_953_886_738_3,
                1.172_129_914_145_177,
            ],
            [
                0.854_799_201_815_520_6,
                0.836_162_465_010_954_3,
                4.503_947_787_211_953,
            ],
        ),
        (
            442,
            [
                1.074_293_858_012_336_7,
                0.689_092_488_054_222_9,
                2.321_525_927_425_933_7,
            ],
            [
                5.322_167_182_349_613,
                -4.393_434_614_906_23,
                13.041_744_555_389_5,
            ],
            [
                2.397_506_860_287_869_7,
                0.343_486_390_221_285_46,
                2.851_271_524_073_450_5,
            ],
            [
                1.100_082_069_535_484_3,
                2.041_719_331_525_515,
                2.022_516_035_745_273_4,
            ],
        ),
        (
            574,
            [
                1.352_651_494_601_794_5,
                0.899_258_310_149_790_3,
                2.381_473_273_222_664_7,
            ],
            [
                -7.869_531_000_706_85,
                16.607_890_099_613_122,
                9.001_203_333_047_677,
            ],
            [
                1.969_414_602_991_516_7,
                5.960_124_944_178_018,
                2.188_740_634_055_408_8,
            ],
            [
                0.350_951_400_311_254_6,
                1.359_920_524_320_883_6,
                5.219_854_161_059_459,
            ],
        ),
        (
            226,
            [
                1.291_965_629_225_652_7,
                0.655_224_248_867_205_5,
                2.901_302_830_064_971_2,
            ],
            [
                19.745_547_477_484_138,
                14.364_852_300_224_044,
                -4.775_636_019_645_4,
            ],
            [
                1.507_003_595_971_11,
                5.144_214_824_697_094_5,
                1.240_651_730_458_192_8,
            ],
            [
                4.809_703_089_964_63,
                2.756_230_686_451_518_7,
                5.467_115_309_195_353,
            ],
        ),
    ] {
        let [alpha, beta, theta]: [f64; 3] = angles;
        let at = Placement {
            frame: Mat4::rotation_z(u) * Mat4::rotation_y(v) * Mat4::rotation_z(w),
            ..placements()[0].1
        };
        let shift = Mat4::translation(x, y, z);
        let pivot = |angle| {
            shift * Mat4::rotation_z(ph) * Mat4::rotation_y(angle) * Mat4::translation(-x, -y, -z)
        };
        for (turn, moved) in [(false, false), (true, false), (true, true)] {
            // Pin the placements which reached the bad assembly.
            let exercise = match id {
                95 | 226 | 442 => moved,
                140 => turn,
                200 | 308 => turn && !moved,
                574 => !turn,
                _ => true,
            };
            if !exercise {
                continue;
            }
            let mut topo = Topology::new();
            let mut make = |at: Placement, angle: f64, radius, rotation: Option<f64>| {
                let axis = rotation.map_or((angle, ph), |r| (angle - r, 0.0));
                let id = box_cap(&mut topo, at, axis, radius).unwrap();
                transform_solid(&mut topo, id, &shift).unwrap();
                if let Some(r) = rotation {
                    transform_solid(&mut topo, id, &pivot(r)).unwrap();
                }
                id
            };
            let (a, b) = if id == 226 {
                // Both frames and both rotations are independent.
                let [i, j, k] = [
                    1.915_890_329_704_741,
                    0.046_072_729_359_867_504,
                    5.765_007_175_435_683,
                ];
                let other = Placement {
                    frame: Mat4::rotation_z(i) * Mat4::rotation_y(j) * Mat4::rotation_z(k),
                    ..at
                };
                (
                    make(at, tl, alpha, Some(spin)),
                    make(other, tl + theta, beta, Some(spin * 0.71)),
                )
            } else {
                (
                    make(at, tl, alpha, None),
                    make(at, tl + theta, beta, turn.then_some(spin)),
                )
            };
            let mut place = shift;
            if moved {
                let m = Mat4::translation(3.3, -1.7, 0.9) * Mat4::rotation_x(0.7);
                transform_solid(&mut topo, a, &m).unwrap();
                transform_solid(&mut topo, b, &m).unwrap();
                place = m * place;
            }
            let va = cap_volume(1., alpha);
            let vb = cap_volume(1., beta);
            let (op, want, chord, pieces) = if theta > alpha + beta {
                if id == 13 {
                    (BooleanOp::Cut, va, None, 1)
                } else {
                    (BooleanOp::Fuse, va + vb, None, 2)
                }
            } else if theta + beta < alpha {
                (BooleanOp::Fuse, va, None, 1)
            } else {
                let (lens, length) = crossing_lens(angles);
                let segment = Some((length, theta));
                if matches!(id, 200 | 308) {
                    (BooleanOp::Intersect, lens, segment, 1)
                } else {
                    (BooleanOp::Fuse, va + vb - lens, segment, 1)
                }
            };
            let solid = match boolean(&mut topo, op, a, b) {
                // A shared outer/inner seam or unverified disjoint
                // shell must refuse if it cannot be repaired.
                Err(OperationsError::ExactOnlyUnattainable { .. })
                    if matches!(id, 200 | 308 | 442) =>
                {
                    continue;
                }
                Ok(solid) => solid,
                Err(e) => panic!("case {id} {turn} {moved}: {e}"),
            };
            let (verdict, note, mass) = judge(&mut topo, Ok(solid), want, 1., chord, pieces);
            assert_eq!(verdict, Verdict::Right, "case {id}: {note}");
            assert!((mass.unwrap() - want).abs() < 1e-8, "case {id}: {note}");
            assert!(
                remus_operations::validate::validate_solid(&topo, solid)
                    .unwrap()
                    .is_valid()
            );
            let da = direction(tilt(tl, ph));
            let db = direction(tilt(tl + theta, ph));
            for d in [
                da,
                -da,
                db,
                -db,
                (da + db).normalize().unwrap(),
                (da - db).normalize().unwrap(),
            ] {
                let p = d * 0.98;
                let (left, right) = (p.dot(da) > alpha.cos(), p.dot(db) > beta.cos());
                let inside = match op {
                    BooleanOp::Fuse => left || right,
                    BooleanOp::Intersect => left && right,
                    BooleanOp::Cut => left && !right,
                };
                let world = place.mul_point(Point3::new(0., 0., 0.) + p);
                let expected = if inside {
                    PointClassification::Inside
                } else {
                    PointClassification::Outside
                };
                assert_eq!(
                    classify_point(&topo, solid, world, &ClassifyOptions::default()).unwrap(),
                    expected,
                    "case {id} at {world:?}"
                );
            }
        }
    }
}

/// The modelling tolerance does not establish that two balls are
/// identical. A real displacement along the pole makes B protrude past A.
#[test]
fn centre_rounding_is_distinct_from_modelling_tolerance() {
    use remus_algo::{CapRelation, cap_relation};
    use remus_math::tolerance::Tolerance;
    let tol = Tolerance::default();
    let at = placements()[0].1;
    for delta in [
        0.0,
        f64::EPSILON,
        64.0 * f64::EPSILON,
        tol.linear * 0.99,
        tol.linear,
        tol.linear * 1.01,
    ] {
        let mut topo = Topology::new();
        let a = dome(&mut topo, at, (0., 0.), 1.1, 0.8);
        let b = dome(&mut topo, at, (0., 0.), 0.4, 1.1);
        transform_solid(&mut topo, b, &Mat4::translation(0., 0., delta)).unwrap();
        let pair = cap_relation(&topo, a, b, tol);
        if delta <= f64::EPSILON {
            assert_eq!(pair, Some(CapRelation::BInsideA));
        } else {
            assert_eq!(pair, None, "offset {delta}");
            for op in [BooleanOp::Fuse, BooleanOp::Cut, BooleanOp::Intersect] {
                assert!(
                    matches!(
                        boolean(&mut topo, op, a, b),
                        Err(OperationsError::ExactOnlyUnattainable { .. })
                    ),
                    "distinct spheres at offset {delta} for {op:?}"
                );
            }
        }
        if delta > 0. {
            let tight = Tolerance {
                linear: delta * 0.5,
                ..tol
            };
            assert_eq!(cap_relation(&topo, a, b, tight), None);
        }
    }
}

/// A complete, tilted inner circle approaches the chart pole. Its
/// longitude samples cannot be swept all the way to the equator.
#[test]
fn nested_union_keeps_the_tilted_hemisphere_hole() {
    use remus_operations::tessellate::{is_watertight, tessellate_solid};
    let mut topo = Topology::new();
    let alpha = 2.462_311_124_096_417_3;
    let axis = (1.679_265_156_285_105_5, 2.472_683_607_426_149_3);
    let at = Placement {
        frame: Mat4::rotation_z(2.083_437_158_851_944_5)
            * Mat4::rotation_y(2.198_587_645_687_497)
            * Mat4::rotation_z(5.388_472_631_877_367),
        ..placements()[0].1
    };
    let a = box_cap(&mut topo, at, axis, alpha).unwrap();
    let b = dome(&mut topo, at, axis, 0.6, 0.4);
    let union = boolean(&mut topo, BooleanOp::Fuse, a, b).unwrap();
    let expected = cap_volume(1., alpha);
    for id in [a, union] {
        assert!((mass_properties(&topo, id).unwrap().mass - expected).abs() < 1e-8);
        let mesh = tessellate_solid(&topo, id, 0.003).unwrap();
        assert!(is_watertight(&mesh));
        let volume: f64 = mesh
            .indices
            .chunks_exact(3)
            .map(|c| {
                let p = |i: usize| mesh.positions[c[i] as usize] - at.centre;
                p(0).dot(p(1).cross(p(2))) / 6.
            })
            .sum();
        assert!(
            (volume - expected).abs() < 0.03,
            "mesh {volume}, expected {expected}"
        );
    }
}

/// A tilted box can contribute a complete off-face circle even when
/// none of its material reaches the cap (box sweep 908).
#[test]
fn oblique_box_clear_of_cap_does_not_cut_it() {
    let mut topo = Topology::new();
    let alpha = 0.292_318_505_073_710_54_f64.acos();
    let axis = (2.889_918_417_108_909_4, 4.965_521_789_734_785);
    let a = box_cap(&mut topo, placements()[0].1, axis, alpha).unwrap();
    let h = 0.935_782_785_964_410_9;
    let turn = tilt(1.003_951_935_962_334, 3.943_282_935_674_841_6);
    assert!(direction(turn).dot(direction(tilt(axis.0, axis.1))).acos() > alpha + f64::acos(h));
    let tool = make_box(&mut topo, 4., 4., 4.).unwrap();
    transform_solid(&mut topo, tool, &(turn * Mat4::translation(-2., -2., h))).unwrap();
    let cut = boolean(&mut topo, BooleanOp::Cut, a, tool).unwrap();
    assert!((mass_properties(&topo, cut).unwrap().mass - cap_volume(1., alpha)).abs() < 1e-8);
}

/// Discarding a parallel section can expose a complementary spherical
/// patch on a later oblique cut (box sweep 438). Either step may refuse.
#[test]
fn parallel_cut_then_mirrored_cap_never_gains_material() {
    let mut topo = Topology::new();
    let alpha = 0.435_739_186_055_462_97_f64.acos();
    let axis = (0.509_571_034_722_786_8, 5.355_313_410_213_763);
    let a = box_cap(&mut topo, placements()[0].1, axis, alpha).unwrap();
    let cut = |topo: &mut Topology, s, turn: Mat4, h| {
        let tool = make_box(topo, 4., 4., 4.).unwrap();
        transform_solid(topo, tool, &(turn * Mat4::translation(-2., -2., h))).unwrap();
        match boolean(topo, BooleanOp::Cut, s, tool) {
            Ok(id) => Some(id),
            Err(OperationsError::ExactOnlyUnattainable { .. }) => None,
            Err(e) => panic!("{e}"),
        }
    };
    let Some(blank) = cut(
        &mut topo,
        a,
        tilt(PI - axis.0, axis.1 + PI),
        0.452_698_944_080_271_95,
    ) else {
        return;
    };
    assert!((mass_properties(&topo, blank).unwrap().mass - cap_volume(1., alpha)).abs() < 1e-8);
    let mirrored = remus_operations::mirror::mirror(
        &mut topo,
        blank,
        Point3::new(0., 0., 0.),
        Vec3::new(1., 0., 0.),
    )
    .unwrap();
    let turn = tilt(3.075_424_698_919_566_6, 2.988_424_093_074_766);
    let h = 0.080_503_830_288_281_45;
    if let Some(id) = cut(&mut topo, mirrored, turn, h) {
        let theta = direction(tilt(axis.0, PI - axis.1))
            .dot(direction(turn))
            .acos();
        let (lens, _) = crossing_lens([alpha, h.acos(), theta]);
        let expected = cap_volume(1., alpha) - lens;
        assert!((mass_properties(&topo, id).unwrap().mass - expected).abs() < 1e-8);
    }
}

/// In a wide cap a plane can leave a complete section inside one
/// patch while its neighbour still needs that section (box sweep 635).
#[test]
fn oblique_hole_in_a_wide_cap_is_exact_or_refused() {
    let mut topo = Topology::new();
    let at = Placement {
        frame: Mat4::rotation_z(1.421_835_321_630_418_5)
            * Mat4::rotation_y(1.698_568_229_595_985_6)
            * Mat4::rotation_z(0.851_058_910_439_153_7),
        ..placements()[0].1
    };
    let ball = make_sphere(&mut topo, 1., 8).unwrap();
    at.moved(&mut topo, ball, at.frame);
    let first = tilt(0.404_991_330_933_570_7, 4.424_397_762_296_237);
    let second = tilt(2.052_448_426_359_508_6, 1.188_648_704_099_543_7);
    let cut = |topo: &mut Topology, s, turn: Mat4, h| {
        let tool = make_box(topo, 4., 4., 4.).unwrap();
        at.moved(topo, tool, turn * Mat4::translation(-2., -2., h));
        boolean(topo, BooleanOp::Cut, s, tool)
    };
    let h1 = 0.266_982_992_152_698_44;
    let h2 = 0.429_416_077_328_138_47;
    let blank = cut(&mut topo, ball, first, h1).unwrap();
    let alpha = f64::acos(-h1);
    let beta = f64::acos(h2);
    assert!((-direction(first)).dot(direction(second)).acos() + beta < alpha);
    match cut(&mut topo, blank, second, h2) {
        Err(OperationsError::ExactOnlyUnattainable { .. }) => {}
        Ok(solid) => {
            let want = cap_volume(1., alpha) - cap_volume(1., beta);
            assert!((mass_properties(&topo, solid).unwrap().mass - want).abs() < 1e-8);
        }
        Err(e) => panic!("{e}"),
    }
}

/// Plane angle sums just below the axis separation used to enter the
/// general splitter. A rotated blank could gain a hole or lose a whole
/// component. Exercise both a common centre and a turned, translated cap.
#[test]
fn near_contact_keeps_both_caps() {
    use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
    for (id, [alpha, beta], [x, y, z], [tl, ph, spin], [u, v, w]) in [
        (
            9,
            [1.299_337_281_736_209_7, 0.912_279_003_980_340_3],
            [0.0, 0.0, 0.0],
            [
                1.515_706_147_821_915_8,
                5.815_912_771_218_138,
                2.326_679_368_066_408_4,
            ],
            [
                2.846_710_919_029_663_8,
                2.093_429_129_952_706_4,
                1.794_760_074_139_537_8,
            ],
        ),
        (
            111,
            [1.062_994_010_054_546_5, 0.800_632_951_180_689_8],
            [0.0, 0.0, 0.0],
            [
                1.258_019_301_801_838_6,
                0.623_225_710_188_307_6,
                1.374_965_960_741_982_4,
            ],
            [
                1.056_733_683_929_437_2,
                1.747_312_094_503_129_7,
                1.186_521_183_299_419_8,
            ],
        ),
        (
            0,
            [0.436_140_410_468_585_4, 1.140_352_216_311_482_8],
            [
                4.518_987_301_864_975,
                -17.085_330_529_128_587,
                -11.342_435_648_740_604,
            ],
            [
                1.908_666_947_182_943_4,
                0.810_875_151_486_903_5,
                2.610_667_928_690_014_5,
            ],
            [
                2.946_374_730_368_672_7,
                2.665_588_204_958_148_7,
                4.190_616_872_408_081,
            ],
        ),
        (
            10,
            [0.897_464_812_797_872_4, 0.852_656_781_589_837_8],
            [
                18.336_842_685_062_592,
                -16.373_224_146_704_324,
                -0.687_672_779_959_545,
            ],
            [
                1.674_371_587_220_151_4,
                5.681_210_980_026_084,
                0.757_579_616_342_936_2,
            ],
            [
                0.405_450_996_934_268_8,
                2.646_704_945_019_899,
                3.364_022_882_147_375,
            ],
        ),
    ] {
        for (radius, gap) in [(1.0, 1e-8), (0.01, 1e-6), (100.0, 1e-9)] {
            let mut topo = Topology::new();
            let at = Placement {
                radius,
                frame: Mat4::rotation_z(u) * Mat4::rotation_y(v) * Mat4::rotation_z(w),
                ..placements()[0].1
            };
            let theta = alpha + beta + gap;
            let a = box_cap(&mut topo, at, (tl, ph), alpha).unwrap();
            let b = box_cap(&mut topo, at, (tl + theta - spin, 0.), beta).unwrap();
            let t = Mat4::translation(x, y, z);
            for s in [a, b] {
                transform_solid(&mut topo, s, &t).unwrap();
            }
            transform_solid(
                &mut topo,
                b,
                &(t * Mat4::rotation_z(ph)
                    * Mat4::rotation_y(spin)
                    * Mat4::translation(-x, -y, -z)),
            )
            .unwrap();
            let centre = Point3::new(x, y, z);
            let probe = |angle: f64, axis| {
                centre + direction(tilt(axis, ph)) * (radius * (1. + angle.cos()) * 0.5)
            };
            let pa = probe(alpha, tl);
            let pb = probe(beta, tl + theta);
            let va = cap_volume(radius, alpha);
            let vb = cap_volume(radius, beta);
            // Provenance routes assemble the selected faces themselves.
            // They may refuse incomplete lineage, never return just A.
            if radius > 0.5 && radius < 2.0 {
                use remus_operations::boolean::{boolean_regions, boolean_with_entity_evolution};
                let regions = boolean_regions(&mut topo, BooleanOp::Fuse, a, b);
                if let Ok(regions) = regions {
                    assert_eq!(regions.regions.len(), 2);
                    let total: f64 = regions
                        .regions
                        .iter()
                        .map(|r| mass_properties(&topo, r.solid).unwrap().mass)
                        .sum();
                    assert!((total - va - vb).abs() < 1e-7);
                }
                if let Ok((solid, _)) =
                    boolean_with_entity_evolution(&mut topo, BooleanOp::Fuse, a, b)
                {
                    assert!(
                        remus_operations::validate::validate_solid(&topo, solid)
                            .unwrap()
                            .is_valid()
                    );
                    assert!((mass_properties(&topo, solid).unwrap().mass - va - vb).abs() < 1e-7);
                }
            }
            for (op, p, q, want, inside) in [
                (BooleanOp::Fuse, a, b, va + vb, [true, true]),
                (BooleanOp::Cut, a, b, va, [true, false]),
                (BooleanOp::Cut, b, a, vb, [false, true]),
                (BooleanOp::Intersect, a, b, 0., [false, false]),
            ] {
                let result = match boolean(&mut topo, op, p, q) {
                    // The two pieces in 111 can each be valid while their
                    // combined shell fails the whole-solid overlap check.
                    // Never accept that union based on its correct mass.
                    Err(OperationsError::ExactOnlyUnattainable { .. })
                        if id == 111 && op == BooleanOp::Fuse =>
                    {
                        continue;
                    }
                    Ok(solid) => solid,
                    Err(e) => panic!("case {id} r{radius} {op:?}: {e:?}"),
                };
                if want == 0. {
                    assert!(topo.is_empty_solid(result));
                    continue;
                }
                let mass = mass_properties(&topo, result).unwrap().mass;
                assert!(
                    (mass - want).abs() < 1e-7 * radius.powi(3),
                    "case {id} r{radius} {op:?}: {mass} vs {want}"
                );
                assert!(
                    remus_operations::validate::validate_solid(&topo, result)
                        .unwrap()
                        .is_valid()
                );
                for (point, present) in [pa, pb].into_iter().zip(inside) {
                    assert_eq!(
                        classify_point(&topo, result, point, &ClassifyOptions::default()).unwrap(),
                        if present {
                            PointClassification::Inside
                        } else {
                            PointClassification::Outside
                        },
                        "case {id} r{radius} {op:?}"
                    );
                }
            }
        }
    }
}

/// A true point pinch requires the touching policy. Translating one
/// carrier towards the other makes a lens, even though the original
/// angular gap is positive and the centres are within linear tolerance.
#[test]
fn point_contact_obeys_policy_and_a_shift_can_close_the_gap() {
    use remus_math::context::{FallbackPolicy, OperationContext};
    use remus_operations::boolean::{BooleanQuality, boolean_with_context};
    let at = placements()[0].1;
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    let mut topo = Topology::new();
    let a = dome(&mut topo, at, (0., 0.), 0.8, 2.1);
    let b = dome(&mut topo, at, (1.7, 0.), 0.9, -2.1);
    assert!(matches!(
        boolean(&mut topo, BooleanOp::Fuse, a, b),
        Err(OperationsError::ExactOnlyUnattainable { .. })
    ));
    assert!(matches!(
        boolean_with_context(&mut topo, BooleanOp::Fuse, a, b, &OperationContext::new()),
        Err(OperationsError::NonManifoldResult)
    ));
    let result = boolean_with_context(
        &mut topo,
        BooleanOp::Fuse,
        a,
        b,
        &context.clone().with_touching_results(true),
    )
    .unwrap();
    assert_eq!(result.quality, BooleanQuality::Exact);
    assert!(
        remus_operations::validate::validate_solid(&topo, result.solid)
            .unwrap()
            .is_valid()
    );
    let want = cap_volume(1., 0.8) + cap_volume(1., 0.9);
    assert!((mass_properties(&topo, result.solid).unwrap().mass - want).abs() < 1e-9);

    let b = dome(&mut topo, at, (1.7 + 1e-8, 0.), 0.9, -2.1);
    let shift = 5e-8;
    transform_solid(
        &mut topo,
        b,
        &Mat4::translation(-shift * 0.8_f64.cos(), 0., shift * 0.8_f64.sin()),
    )
    .unwrap();
    for allow in [false, true] {
        for op in [BooleanOp::Fuse, BooleanOp::Cut, BooleanOp::Intersect] {
            assert!(matches!(
                boolean_with_context(
                    &mut topo,
                    op,
                    a,
                    b,
                    &context.clone().with_touching_results(allow)
                ),
                Err(OperationsError::ExactOnlyUnattainable { .. })
            ));
        }
    }
}

/// A and B meet in a narrow lens. Adding a remote third component C
/// must not turn an unresolved cut into just C, even with valid topology.
#[test]
fn a_remote_cap_does_not_hide_a_crossing() {
    use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
    use remus_operations::boolean::{boolean_regions, boolean_with_entity_evolution};
    let alpha = 0.660_823_563_942_16_f64;
    let beta = 0.580_377_897_600_720_8;
    let frame = Mat4::rotation_z(1.755_432_148_715_243_1)
        * Mat4::rotation_y(0.575_743_814_981_671_4)
        * Mat4::rotation_z(0.864_641_690_055_880_9);
    let base = Mat4::rotation_z(4.723_910_589_635_841_5)
        * Mat4::rotation_y(2.874_661_659_670_828)
        * Mat4::rotation_z(2.895_222_291_629_803);
    for gap in [-1e-8, -1e-6, 1e-4] {
        let mut topo = Topology::new();
        let mut make = |m: Mat4, angle: f64| {
            let ball = make_sphere(&mut topo, 1., 8).unwrap();
            transform_solid(&mut topo, ball, &frame).unwrap();
            let block = make_box(&mut topo, 4., 4., 4.).unwrap();
            transform_solid(
                &mut topo,
                block,
                &(m * Mat4::translation(-2., -2., angle.cos())),
            )
            .unwrap();
            boolean(&mut topo, BooleanOp::Intersect, ball, block).unwrap()
        };
        let mb = base * Mat4::rotation_y(alpha + beta + gap);
        let mc = base * Mat4::rotation_y(-(alpha + 0.3 + 0.4));
        let a = make(base, alpha);
        let b = make(mb, beta);
        let c = make(mc, 0.3);
        let ac = boolean(&mut topo, BooleanOp::Fuse, a, c).unwrap();
        let origin = Point3::new(0., 0., 0.);
        let probes = [base, mb, mc].map(|m| origin + direction(m) * 0.98);
        let va = cap_volume(1., alpha) + cap_volume(1., 0.3);
        let vb = cap_volume(1., beta);
        // The disconnected component need not itself be a cap.
        let block = make_box(&mut topo, 1., 1., 1.).unwrap();
        transform_solid(&mut topo, block, &Mat4::translation(4., 4., 4.)).unwrap();
        let mixed = boolean(&mut topo, BooleanOp::Fuse, a, block).unwrap();
        let cut = boolean(&mut topo, BooleanOp::Cut, mixed, b);
        if gap < 0. {
            assert!(matches!(
                cut,
                Err(OperationsError::ExactOnlyUnattainable { .. })
            ));
        } else {
            let cut = cut.unwrap();
            let mass = mass_properties(&topo, cut).unwrap().mass;
            assert!((mass - 1. - cap_volume(1., alpha)).abs() < 1e-9);
            assert!(
                remus_operations::validate::validate_solid(&topo, cut)
                    .unwrap()
                    .is_valid()
            );
        }
        for (p, q, weight, mask) in [
            (ac, b, va, [true, false, true]),
            (b, ac, vb, [false, true, false]),
        ] {
            for (op, volume, inside) in [
                (BooleanOp::Cut, weight, mask),
                (BooleanOp::Fuse, va + vb, [true; 3]),
            ] {
                let result = boolean(&mut topo, op, p, q);
                if gap < 0. {
                    assert!(
                        matches!(result, Err(OperationsError::ExactOnlyUnattainable { .. })),
                        "{gap} {op:?}: {result:?}"
                    );
                    assert!(boolean_with_entity_evolution(&mut topo, op, p, q).is_err());
                    assert!(boolean_regions(&mut topo, op, p, q).is_err());
                    continue;
                }
                let result = result.unwrap();
                assert!(
                    remus_operations::validate::validate_solid(&topo, result)
                        .unwrap()
                        .is_valid()
                );
                assert!((mass_properties(&topo, result).unwrap().mass - volume).abs() < 1e-9);
                for (pt, yes) in probes.into_iter().zip(inside) {
                    let want = if yes {
                        PointClassification::Inside
                    } else {
                        PointClassification::Outside
                    };
                    assert_eq!(
                        classify_point(&topo, result, pt, &ClassifyOptions::default()).unwrap(),
                        want
                    );
                }
            }
        }
    }
}

/// The same-domain builder can match the complete facing wires within
/// the caller's linear tolerance. It must retain their actual history.
#[test]
fn facing_discs_reassemble_only_within_wire_tolerance() {
    use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
    use remus_operations::boolean::boolean_with_entity_evolution;
    for gap in [0., 1e-14, 1e-8, 9e-8] {
        let mut topo = Topology::new();
        let mut make = |m: Mat4, h: f64| {
            let s = make_sphere(&mut topo, 1., 16).unwrap();
            let block = make_box(&mut topo, 4., 4., 4.).unwrap();
            transform_solid(&mut topo, block, &(m * Mat4::translation(-2., -2., h))).unwrap();
            boolean(&mut topo, BooleanOp::Intersect, s, block).unwrap()
        };
        let a = make(Mat4::identity(), 0.3 + gap);
        let b = make(Mat4::rotation_x(PI), -0.3);
        for (p, q) in [(a, b), (b, a)] {
            let out = boolean(&mut topo, BooleanOp::Fuse, p, q).unwrap();
            assert!(
                remus_operations::validate::validate_solid(&topo, out)
                    .unwrap()
                    .is_valid()
            );
            assert!((mass_properties(&topo, out).unwrap().mass - 4. * PI / 3.).abs() < 1e-7);
            assert!(
                solid_faces(&topo, out)
                    .unwrap()
                    .iter()
                    .all(|&id| matches!(topo.face(id).unwrap().surface(), FaceSurface::Sphere(_)))
            );
            // The interface must be a shared circular wire on the ball,
            // within tolerance of both original rims, in either order.
            let mut turn = 0.;
            for edge in remus_topology::explorer::solid_edges(&topo, out).unwrap() {
                let e = topo.edge(edge).unwrap();
                let EdgeCurve::Circle(c) = e.curve() else {
                    panic!("noncircular sphere edge");
                };
                if c.center().z().abs() < 1e-10 {
                    continue;
                } // primitive equator
                for height in [0.3, 0.3 + gap] {
                    let original = Point3::new(0., 0., height);
                    let dr = c.radius() - (1. - height * height).sqrt();
                    assert!((c.center() - original).length().hypot(dr) < 1e-7);
                }
                let (start, end) = e.strict_domain().unwrap();
                turn += (end - start).abs();
            }
            assert!((turn - TAU).abs() < 1e-10);
            for z in [-0.5, 0.6] {
                assert_eq!(
                    classify_point(
                        &topo,
                        out,
                        Point3::new(0., 0., z),
                        &ClassifyOptions::default()
                    )
                    .unwrap(),
                    PointClassification::Inside
                );
            }
            let (s, history) =
                boolean_with_entity_evolution(&mut topo, BooleanOp::Fuse, p, q).unwrap();
            assert!(
                remus_operations::validate::validate_solid(&topo, s)
                    .unwrap()
                    .is_valid()
            );
            let edges = remus_topology::explorer::solid_edges(&topo, s).unwrap();
            assert_eq!(history.edges.len(), edges.len());
            for input in [p, q] {
                let source = solid_faces(&topo, input).unwrap();
                assert!(
                    history
                        .faces
                        .iter()
                        .any(|(_, origin)| source.iter().any(|id| Some(id.index()) == *origin))
                );
            }
        }
    }
}

/// The wires are outside the caller's tight tolerance. Even though the
/// default would admit them to same-domain matching, the slit must remain.
#[test]
fn a_resolved_slit_is_not_an_interface() {
    use remus_math::context::{FallbackPolicy, OperationContext};
    use remus_math::tolerance::Tolerance;
    use remus_operations::boolean::boolean_with_context;
    let mut topo = Topology::new();
    let at = placements()[0].1;
    let a = dome(&mut topo, at, (0., 0.), (0.3_f64 + 1e-8).acos(), 0.);
    let b = dome(&mut topo, at, (PI, 0.), (-0.3_f64).acos(), 0.);
    let context = OperationContext::new()
        .with_tolerance(Tolerance::tight())
        .with_fallback(FallbackPolicy::ExactOnly);
    assert_eq!(
        remus_algo::cap_relation(&topo, a, b, context.tolerance),
        Some(remus_algo::CapRelation::Separate)
    );
    match boolean_with_context(&mut topo, BooleanOp::Fuse, a, b, &context) {
        Ok(out) => {
            let planes = solid_faces(&topo, out.solid)
                .unwrap()
                .into_iter()
                .filter_map(|id| {
                    let face = topo.face(id).unwrap();
                    if let FaceSurface::Plane { normal, d } = face.surface() {
                        Some(d / normal.z())
                    } else {
                        None
                    }
                })
                .collect::<Vec<_>>();
            assert_eq!(planes.len(), 2);
            assert!(((planes[0] - planes[1]).abs() - 1e-8).abs() < 1e-12);
        }
        Err(OperationsError::ExactOnlyUnattainable { .. }) => {}
        Err(e) => panic!("{e:?}"),
    }
}

/// A tilted B lies strictly inside A. The uncut cap C can disappear
/// even when the remaining faces form a valid solid.
#[test]
fn nested_caps_keep_every_remote_component() {
    use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
    use remus_operations::boolean::{
        boolean_compound_regions, boolean_regions, boolean_with_entity_evolution,
        boolean_with_evolution, compound_cut,
    };
    use remus_topology::compound::Compound;
    let zyz = |a, b, c| Mat4::rotation_z(a) * Mat4::rotation_y(b) * Mat4::rotation_z(c);
    for (alpha, frame, base) in [
        (0.604, zyz(1.872, 2.577, 3.191), zyz(0.322, 2.371, 0.795)),
        (0.749, zyz(3.856, 0.825, 1.136), zyz(5.855, 2.977, 1.635)),
        (0.457, zyz(4.844, 0.006, 3.418), zyz(4.533, 0.204, 4.044)),
        // The disc count and volume of A were both right here, but
        // the region builder had put B's rim into the remote cap C.
        (
            0.543_127_332_329_094_2,
            zyz(
                5.645_658_321_504_313,
                1.981_491_830_852_971,
                2.746_721_180_845_085,
            ),
            zyz(
                5.984_034_412_919_655,
                1.382_529_426_086_859_5,
                5.953_861_860_566_147,
            ),
        ),
        (
            0.537_261_888_273_028_2,
            zyz(
                3.143_472_579_529_328_6,
                1.469_815_153_470_922_7,
                5.361_617_843_208_374,
            ),
            zyz(
                4.708_930_994_105_483,
                0.642_465_545_472_427_2,
                1.214_472_033_667_972_6,
            ),
        ),
    ] {
        let mut topo = Topology::new();
        let mut make = |angle: f64, axis: Mat4| {
            let ball = make_sphere(&mut topo, 1., 8).unwrap();
            transform_solid(&mut topo, ball, &frame).unwrap();
            let block = make_box(&mut topo, 4., 4., 4.).unwrap();
            transform_solid(
                &mut topo,
                block,
                &(axis * Mat4::translation(-2., -2., angle.cos())),
            )
            .unwrap();
            boolean(&mut topo, BooleanOp::Intersect, ball, block).unwrap()
        };
        let mb = base * Mat4::rotation_y(0.3 * alpha);
        let mc = base * Mat4::rotation_y(-(alpha + 0.6));
        let a = make(alpha, base);
        let b = make(0.4 * alpha, mb);
        let c = make(0.2, mc);
        let ac = boolean(&mut topo, BooleanOp::Fuse, a, c).unwrap();
        let va = cap_volume(1., alpha) + cap_volume(1., 0.2);
        let vb = cap_volume(1., alpha * 0.4);
        let probes = [base * Mat4::rotation_y(-0.6 * alpha), mb, mc]
            .map(|m| Point3::new(0., 0., 0.) + direction(m) * 0.99);
        for (op, x, y, w, mask) in [
            (BooleanOp::Cut, ac, b, va - vb, [true, false, true]),
            (BooleanOp::Cut, b, ac, 0., [false; 3]),
            (BooleanOp::Fuse, ac, b, va, [true; 3]),
            (BooleanOp::Fuse, b, ac, va, [true; 3]),
            (BooleanOp::Intersect, ac, b, vb, [false, true, false]),
            (BooleanOp::Intersect, b, ac, vb, [false, true, false]),
        ] {
            let check = |t: &Topology, pieces: &[SolidId]| {
                let mut discs = match op {
                    BooleanOp::Fuse => vec![-direction(base), -direction(mc)],
                    BooleanOp::Intersect => vec![-direction(mb)],
                    BooleanOp::Cut if x == ac => {
                        vec![-direction(base), -direction(mc), direction(mb)]
                    }
                    BooleanOp::Cut => vec![],
                };
                let mut mass = 0.;
                let mut seen = [false; 3];
                for &solid in pieces {
                    if t.is_empty_solid(solid) {
                        continue;
                    }
                    assert!(
                        remus_operations::validate::validate_solid(t, solid)
                            .unwrap()
                            .is_valid()
                    );
                    for id in solid_faces(t, solid).unwrap() {
                        let f = t.face(id).unwrap();
                        if let Some(n) = f.effective_plane_normal() {
                            let index = discs
                                .iter()
                                .position(|&want| (n - want).length() < 1e-10)
                                .expect("unexpected disc or reversed material");
                            discs.swap_remove(index);
                        } else {
                            assert!(
                                matches!(f.surface(), FaceSurface::Sphere(_)) && !f.is_reversed()
                            );
                        }
                    }
                    mass += mass_properties(t, solid).unwrap().mass;
                    for (hit, point) in seen.iter_mut().zip(probes) {
                        let state =
                            classify_point(t, solid, point, &ClassifyOptions::default()).unwrap();
                        assert!(matches!(
                            state,
                            PointClassification::Inside | PointClassification::Outside
                        ));
                        *hit |= state == PointClassification::Inside;
                    }
                }
                assert!((mass - w).abs() < 1e-8, "{alpha} {op:?}: {mass} vs {w}");
                assert!(discs.is_empty(), "missing oriented disc");
                assert_eq!(seen, mask);
            };
            let s = boolean(&mut topo, op, x, y).unwrap();
            check(&topo, &[s]);
            if op == BooleanOp::Cut && x == ac {
                use remus_operations::tessellate::{is_watertight, tessellate_solid};
                assert!(is_watertight(&tessellate_solid(&topo, s, 0.01).unwrap()));
            }
            match boolean_with_entity_evolution(&mut topo, op, x, y) {
                Ok((s, _)) => check(&topo, &[s]),
                Err(OperationsError::EmptyResult { .. }) if w == 0. => {}
                Err(e) => panic!("entity {alpha} {op:?}: {e}"),
            }
            let (s, _) = boolean_with_evolution(&mut topo, op, x, y).unwrap();
            check(&topo, &[s]);
            match boolean_regions(&mut topo, op, x, y) {
                Ok(r) => check(&topo, topo.compound(r.compound).unwrap().solids()),
                Err(OperationsError::EmptyResult { .. }) if w == 0. => {}
                Err(e) => panic!("regions {alpha} {op:?}: {e}"),
            }
            if op == BooleanOp::Cut
                && let Ok(s) = compound_cut(
                    &mut topo,
                    x,
                    &[y],
                    remus_operations::boolean::BooleanOptions::default(),
                )
            {
                check(&topo, &[s]);
            }
            for split in [false, true] {
                let members = |solid| {
                    if split && solid == ac {
                        vec![a, c]
                    } else {
                        vec![solid]
                    }
                };
                let p = topo.add_compound(Compound::new(members(x)));
                let q = topo.add_compound(Compound::new(members(y)));
                if let Ok(r) = boolean_compound_regions(&mut topo, op, p, q) {
                    check(&topo, topo.compound(r.compound).unwrap().solids());
                }
            }
        }
    }
}

/// Pack independently built disjoint pieces into the single-solid
/// representation, without invoking the boolean under test for setup.
fn packed(t: &mut Topology, a: SolidId, b: SolidId) -> SolidId {
    use remus_topology::{shell::Shell, solid::Solid};
    let mut faces = solid_faces(t, a).unwrap();
    faces.extend(solid_faces(t, b).unwrap());
    let shell = t.add_shell(Shell::new(faces).unwrap());
    t.add_solid(Solid::new(shell, vec![]))
}

#[test]
fn nested_both_operands_can_have_remote_pieces() {
    use remus_operations::boolean::{boolean_regions, boolean_with_entity_evolution};
    for (_, at) in placements() {
        let mut t = Topology::new();
        let r = at.radius;
        let a = dome(&mut t, at, (0., 0.), 0.7, 0.2);
        let b = dome(&mut t, at, (0.2, 0.), 0.3, 0.7);
        let c = dome(&mut t, at, (-1.4, 0.), 0.2, 0.5);
        let d = dome(&mut t, at, (1.6, 0.), 0.25, 0.1);
        let block = make_box(&mut t, r, r, r).unwrap();
        at.moved(&mut t, block, Mat4::translation(4. * r, 4. * r, 4. * r));
        let bd = packed(&mut t, b, d);
        let av = cap_volume(r, 0.7);
        let bv = cap_volume(r, 0.3);
        let dv = cap_volume(r, 0.25);
        for (extra, cv) in [(c, cap_volume(r, 0.2)), (block, r.powi(3))] {
            let ac = packed(&mut t, a, extra);
            for (q, qv) in [(b, 0.), (bd, dv)] {
                for (op, lhs, rhs, expected) in [
                    (BooleanOp::Fuse, ac, q, av + cv + qv),
                    (BooleanOp::Fuse, q, ac, av + cv + qv),
                    (BooleanOp::Cut, ac, q, av + cv - bv),
                    (BooleanOp::Cut, q, ac, qv),
                    (BooleanOp::Intersect, ac, q, bv),
                    (BooleanOp::Intersect, q, ac, bv),
                ] {
                    let check = |t: &Topology, solids: &[SolidId]| {
                        let got = solids
                            .iter()
                            .filter(|&&s| !t.is_empty_solid(s))
                            .map(|&s| {
                                assert!(
                                    remus_operations::validate::validate_solid(t, s)
                                        .unwrap()
                                        .is_valid()
                                );
                                mass_properties(t, s).unwrap().mass
                            })
                            .sum::<f64>();
                        assert!(
                            (got - expected).abs() < 1e-7 * r.powi(3),
                            "{r} {op:?}: {got} vs {expected}"
                        );
                    };
                    match boolean(&mut t, op, lhs, rhs) {
                        Ok(s) => check(&t, &[s]),
                        Err(OperationsError::ExactOnlyUnattainable { .. }) if q == bd => {}
                        Err(e) => panic!("{r} {op:?}: {e}"),
                    }
                    if let Ok((s, _)) = boolean_with_entity_evolution(&mut t, op, lhs, rhs) {
                        check(&t, &[s]);
                    }
                    if let Ok(out) = boolean_regions(&mut t, op, lhs, rhs) {
                        check(&t, t.compound(out.compound).unwrap().solids());
                    }
                }
            }
        }
    }
}

#[test]
fn curved_extras_need_whole_carrier_bounds() {
    use remus_operations::primitives::{make_cylinder, make_torus};
    let mut t = Topology::new();
    let at = placements()[0].1;
    let a = dome(&mut t, at, (PI, 0.), 0.5, 0.);
    let b = dome(&mut t, at, (0., 0.), 0.6, 0.);
    let (va, vb) = (cap_volume(1., 0.5), cap_volume(1., 0.6));
    for (x, vx) in [
        (make_cylinder(&mut t, 0.5, 1.).unwrap(), PI / 4.),
        (make_sphere(&mut t, 0.5, 8).unwrap(), PI / 6.),
        (
            make_torus(&mut t, 0.6, 0.2, 16).unwrap(),
            2. * PI * PI * 0.6 * 0.04,
        ),
    ] {
        at.moved(
            &mut t,
            x,
            Mat4::translation(4., 4., 4.) * Mat4::rotation_y(0.73),
        );
        let ax = packed(&mut t, a, x);
        for (op, lhs, rhs, w) in [
            (BooleanOp::Fuse, ax, b, va + vb + vx),
            (BooleanOp::Fuse, b, ax, va + vb + vx),
            (BooleanOp::Cut, ax, b, va + vx),
            (BooleanOp::Cut, b, ax, vb),
            (BooleanOp::Intersect, ax, b, 0.),
        ] {
            use remus_operations::boolean::{boolean_regions, boolean_with_entity_evolution};
            let entities = boolean_with_entity_evolution(&mut t, op, lhs, rhs);
            let regions = boolean_regions(&mut t, op, lhs, rhs);
            if w == 0. {
                assert!(matches!(entities, Err(OperationsError::EmptyResult { .. })));
                assert!(matches!(regions, Err(OperationsError::EmptyResult { .. })));
            } else {
                let (entity, _) = entities.unwrap();
                assert!((mass_properties(&t, entity).unwrap().mass - w).abs() < 1e-8);
                let mass = regions
                    .unwrap()
                    .regions
                    .into_iter()
                    .map(|r| mass_properties(&t, r.solid).unwrap().mass)
                    .sum::<f64>();
                assert!((mass - w).abs() < 1e-8);
            }
            let s = boolean(&mut t, op, lhs, rhs).unwrap();
            if w == 0. {
                assert!(t.is_empty_solid(s));
                continue;
            }
            assert!(
                remus_operations::validate::validate_solid(&t, s)
                    .unwrap()
                    .is_valid()
            );
            assert!((mass_properties(&t, s).unwrap().mass - w).abs() < 1e-8);
        }
    }
    // The cylinder reaches into B between the rim vertices. Accepting
    // it as separate would leave an empty intersection.
    let x = make_cylinder(&mut t, 0.5, 0.2).unwrap();
    at.moved(&mut t, x, Mat4::translation(0.8, 0., 0.9));
    let ax = packed(&mut t, a, x);
    assert!(matches!(
        boolean(&mut t, BooleanOp::Intersect, ax, b),
        Err(OperationsError::ExactOnlyUnattainable { .. })
    ));
}

/// The operation returns separate solids on the region route and one
/// solid on the other routes. The seam and pole of each input ball are
/// different. Even an off-pole tool must remove exactly its own cap.
#[test]
fn nested_cut_carries_distant_cap_or_box_on_every_route() {
    use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
    use remus_operations::boolean::{
        EdgeEvent, EntityEvolution, VertexEvent, boolean_regions, boolean_with_entity_evolution,
        boolean_with_evolution,
    };
    use remus_topology::explorer::{face_edges, face_vertices, solid_edges, solid_vertices};
    use std::collections::BTreeSet;

    let at = placements()[0].1;
    let o = at.centre;
    for (cap, angle) in [(true, 0.2), (false, 0.35), (false, 0.2)] {
        let mut t = Topology::new();
        let mut make = |alpha, theta, roll| {
            box_cap(
                &mut t,
                Placement {
                    frame: tilt(roll, roll),
                    ..at
                },
                (theta, 0.),
                alpha,
            )
            .unwrap()
        };
        let a = make(0.7, 0., 0.7);
        let b = make(0.3, angle, 1.2);
        let (x, volume, probe) = if cap {
            (
                make(0.2, 0., 0.4),
                cap_volume(1., 0.2),
                Point3::new(4., 4., 4.99),
            )
        } else {
            (
                make_box(&mut t, 1., 1., 1.).unwrap(),
                1.,
                Point3::new(4.5, 4.5, 4.5),
            )
        };
        at.moved(&mut t, x, Mat4::translation(4., 4., 4.));
        let ax = packed(&mut t, a, x);
        let expected = cap_volume(1., 0.7) - cap_volume(1., 0.3) + volume;
        let check = |t: &Topology, solids: &[SolidId]| {
            let mut mass = 0.;
            for &s in solids {
                assert!(
                    remus_operations::validate::validate_solid(t, s)
                        .unwrap()
                        .is_valid()
                );
                mass += mass_properties(t, s).unwrap().mass;
            }
            assert!((mass - expected).abs() < 1e-8, "{mass} vs {expected}");
            for (point, inside) in [
                (probe, true),
                (o + direction(tilt(-0.5, 0.)) * 0.97, true),
                (o + direction(tilt(angle, 0.)) * 0.99, false),
                (o + direction(tilt(-0.5, 0.)) * 1.02, false),
                (o, false),
            ] {
                let mut hits = 0;
                for &s in solids {
                    match classify_point(t, s, point, &ClassifyOptions::default()).unwrap() {
                        PointClassification::Inside => hits += 1,
                        PointClassification::Outside => {}
                        state @ PointClassification::OnBoundary => {
                            panic!("ambiguous material at {point:?}: {state:?}")
                        }
                    }
                }
                assert_eq!(hits, usize::from(inside), "{point:?}");
            }
        };
        // Every edge and vertex comes directly from a disc or the
        // unchanged piece. Only the annulus has no single parent face.
        let history = |t: &Topology, records: &[(SolidId, &EntityEvolution)]| {
            let mut sources = solid_faces(t, x).unwrap();
            for s in [a, b] {
                sources.extend(
                    solid_faces(t, s)
                        .unwrap()
                        .into_iter()
                        .filter(|&id| t.face(id).unwrap().effective_plane_normal().is_some()),
                );
            }
            let mut faces: BTreeSet<_> = sources.iter().map(|f| f.index()).collect();
            let mut edges: BTreeSet<_> = sources
                .iter()
                .flat_map(|&f| face_edges(t, f).unwrap())
                .map(remus_topology::arena::Id::index)
                .collect();
            let mut vertices: BTreeSet<_> = sources
                .iter()
                .flat_map(|&f| face_vertices(t, f).unwrap())
                .map(remus_topology::arena::Id::index)
                .collect();
            let mut walls = 0;
            for &(s, h) in records {
                let mut out_faces: BTreeSet<_> = solid_faces(t, s)
                    .unwrap()
                    .iter()
                    .map(|f| f.index())
                    .collect();
                let mut out_edges: BTreeSet<_> = solid_edges(t, s)
                    .unwrap()
                    .iter()
                    .map(|e| e.index())
                    .collect();
                let mut out_vertices: BTreeSet<_> = solid_vertices(t, s)
                    .unwrap()
                    .iter()
                    .map(|v| v.index())
                    .collect();
                for &(id, from) in &h.faces {
                    assert!(out_faces.remove(&id));
                    if let Some(source) = from {
                        assert!(faces.remove(&source));
                    } else {
                        walls += 1;
                        let wall = t.face(t.face_id_from_index(id).unwrap()).unwrap();
                        assert!(
                            matches!(wall.surface(), FaceSurface::Sphere(_)) && !wall.is_reversed()
                        );
                        assert_eq!(wall.inner_wires().len(), 1);
                    }
                }
                for (id, event) in &h.edges {
                    assert!(out_edges.remove(id));
                    assert!(matches!(event,EdgeEvent::Preserved(src) if edges.remove(src)));
                }
                for (id, event) in &h.vertices {
                    assert!(out_vertices.remove(id));
                    assert!(matches!(event,VertexEvent::Preserved(src) if vertices.remove(src)));
                }
                assert!(out_faces.is_empty() && out_edges.is_empty() && out_vertices.is_empty());
            }
            assert_eq!(walls, 1);
            assert!(faces.is_empty() && edges.is_empty() && vertices.is_empty());
        };
        let op = BooleanOp::Cut;
        let plain = boolean(&mut t, op, ax, b).unwrap();
        check(&t, &[plain]);
        let (evolved, _) = boolean_with_evolution(&mut t, op, ax, b).unwrap();
        check(&t, &[evolved]);
        let (solid, h) = boolean_with_entity_evolution(&mut t, op, ax, b).unwrap();
        check(&t, &[solid]);
        history(&t, &[(solid, &h)]);
        let result = boolean_regions(&mut t, op, ax, b).unwrap();
        assert_eq!(result.regions.len(), 2);
        check(&t, t.compound(result.compound).unwrap().solids());
        history(
            &t,
            &result
                .regions
                .iter()
                .map(|r| (r.solid, &r.evolution))
                .collect::<Vec<_>>(),
        );
    }
}

/// A box can be inside the carrier ball yet wholly behind the base
/// planes. Its contribution must survive in a separate region.
#[test]
fn nested_cut_preserves_box_behind_both_bases() {
    use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
    let mut t = Topology::new();
    let at = placements()[0].1;
    let a = box_cap(
        &mut t,
        Placement {
            frame: tilt(0.7, 0.7),
            ..at
        },
        (0., 0.),
        0.7,
    )
    .unwrap();
    let b = box_cap(
        &mut t,
        Placement {
            frame: tilt(1.2, 1.2),
            ..at
        },
        (0.2, 0.),
        0.3,
    )
    .unwrap();
    let block = make_box(&mut t, 0.1, 0.1, 0.1).unwrap();
    at.moved(&mut t, block, Mat4::translation(0., 0., -0.8));
    let ax = packed(&mut t, a, block);
    let out = remus_operations::boolean::boolean_regions(&mut t, BooleanOp::Cut, ax, b).unwrap();
    assert_eq!(out.regions.len(), 2);
    let mut found = false;
    for region in out.regions {
        let s = region.solid;
        let contains_box = classify_point(
            &t,
            s,
            Point3::new(0.05, 0.05, -0.75),
            &ClassifyOptions::default(),
        )
        .unwrap()
            == PointClassification::Inside;
        let want = if contains_box {
            assert!(!found);
            found = true;
            0.001
        } else {
            cap_volume(1., 0.7) - cap_volume(1., 0.3)
        };
        assert!((mass_properties(&t, s).unwrap().mass - want).abs() < 1e-8);
    }
    assert!(found);
}

#[test]
fn disconnected_caps_retain_certified_material() {
    use remus_check::classify::{PointClassification as PC, classify_point};
    use remus_operations::boolean::{
        boolean_regions, boolean_with_entity_evolution, boolean_with_evolution,
    };
    use remus_operations::validate::validate_solid;
    let mut failures = Vec::new();
    for (case, alpha, angle) in [
        ("pole", 0.7, 0.3),
        ("wide", 1.68, 0.2),
        ("both", 0.7, 0.2),
        ("rim", 0.7, 0.35),
    ] {
        let mut t = Topology::new();
        let at = Placement {
            centre: Point3::new(0., 0., 0.),
            radius: 1.,
            frame: Mat4::identity(),
        };
        let cap = |t: &mut Topology, a, theta, roll| {
            box_cap(
                t,
                Placement {
                    frame: tilt(roll, roll),
                    ..at
                },
                (theta, 0.),
                a,
            )
            .unwrap()
        };
        let a = if case == "wide" {
            dome(&mut t, at, (0., 0.), alpha, 0.7)
        } else {
            cap(&mut t, alpha, 0., 0.7)
        };
        let b = cap(&mut t, 0.3, angle, 1.2);
        let (x, volume, probe, offset) = match case {
            "both" => (
                make_box(&mut t, 1., 1., 1.).unwrap(),
                1.,
                Point3::new(4.5, 4.5, 4.5),
                Mat4::translation(4., 4., 4.),
            ),
            "rim" => (
                make_box(&mut t, 0.08, 0.08, 0.08).unwrap(),
                0.08_f64.powi(3),
                Point3::new(alpha.sin() + 0.04, 0.04, alpha.cos() - 0.04),
                Mat4::translation(alpha.sin(), 0., alpha.cos() - 0.08),
            ),
            _ => (
                cap(&mut t, 0.2, 0., 0.4),
                cap_volume(1., 0.2),
                Point3::new(4., 4., 4.99),
                Mat4::translation(4., 4., 4.),
            ),
        };
        at.moved(&mut t, x, offset);
        let a = packed(&mut t, a, x);
        let b = if case == "both" {
            let d = box_cap(
                &mut t,
                Placement {
                    frame: tilt(0.4, 0.4),
                    ..at
                },
                (2., 1.),
                0.2,
            )
            .unwrap();
            packed(&mut t, b, d)
        } else {
            b
        };
        for (op, l, r) in [
            (BooleanOp::Cut, a, b),
            (BooleanOp::Fuse, a, b),
            (BooleanOp::Fuse, b, a),
        ] {
            for route in ["plain", "face", "entity", "regions"] {
                if case == "rim" {
                    if route != "regions" {
                        continue;
                    }
                } else if op != BooleanOp::Cut {
                    continue;
                }
                let want = cap_volume(1., alpha) + volume
                    - if op == BooleanOp::Cut {
                        cap_volume(1., 0.3)
                    } else {
                        0.
                    };
                let ans = match route {
                    "plain" => boolean(&mut t, op, l, r).map(|s| vec![s]),
                    "entity" => boolean_with_entity_evolution(&mut t, op, l, r).map(|s| vec![s.0]),
                    "face" => boolean_with_evolution(&mut t, op, l, r).map(|s| vec![s.0]),
                    _ => boolean_regions(&mut t, op, l, r)
                        .map(|res| t.compound(res.compound).unwrap().solids().to_vec()),
                };
                let ss = match ans {
                    Ok(ss) => ss,
                    Err(e) => {
                        failures.push(format!("{case} {op:?} {route} {e:?}"));
                        continue;
                    }
                };
                let v = ss
                    .iter()
                    .map(|&s| {
                        assert!(validate_solid(&t, s).unwrap().is_valid());
                        mass_properties(&t, s).unwrap().mass
                    })
                    .sum::<f64>();
                if (v - want).abs() >= 1e-8 || !v.is_finite() {
                    failures.push(format!("{case} {op:?} {route} {v} vs {want}"));
                    continue;
                }
                for (p, inside) in [
                    (probe, true),
                    (at.centre + direction(tilt(-0.5, 0.)) * 0.98, true),
                    (
                        at.centre + direction(tilt(angle, 0.)) * 0.99,
                        op == BooleanOp::Fuse,
                    ),
                    (at.centre + direction(tilt(2., 1.)) * 0.99, false),
                ] {
                    let mut n = 0;
                    for &s in &ss {
                        match classify_point(
                            &t,
                            s,
                            p,
                            &remus_check::classify::ClassifyOptions::default(),
                        )
                        .unwrap()
                        {
                            PC::Inside => n += 1,
                            PC::Outside => {}
                            PC::OnBoundary => panic!("boundary"),
                        }
                    }
                    assert_eq!(n, usize::from(inside), "{case} {route} {p:?}");
                }
            }
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
}

fn check_packed_routes(t: &mut Topology, op: BooleanOp, a: SolidId, b: SolidId, want: f64) {
    use remus_operations::boolean::{
        boolean_regions, boolean_with_entity_evolution, boolean_with_evolution,
    };
    for result in [
        boolean(t, op, a, b).map(|s| vec![s]),
        boolean_with_evolution(t, op, a, b).map(|r| vec![r.0]),
        boolean_with_entity_evolution(t, op, a, b).map(|r| vec![r.0]),
        boolean_regions(t, op, a, b).map(|r| r.regions.iter().map(|x| x.solid).collect()),
    ] {
        if want == 0. {
            assert!(matches!(result, Err(OperationsError::EmptyResult { .. })));
            continue;
        }
        let solids = result.unwrap();
        let mut volume = 0.;
        for s in solids {
            assert!(
                remus_operations::validate::validate_solid(t, s)
                    .unwrap()
                    .is_valid()
            );
            volume += mass_properties(t, s).unwrap().mass;
        }
        assert!((volume - want).abs() < 1e-10, "{op:?}: {volume} vs {want}");
    }
}

#[test]
fn packed_self_boolean_uses_the_original_material() {
    let mut t = Topology::new();
    let at = placements()[0].1;
    let x = dome(&mut t, at, (0., 0.), 0.7, 2.1);
    let y = dome(&mut t, at, (PI, 0.), 0.22, -2.1);
    let a = packed(&mut t, x, y);
    let want = cap_volume(1., 0.7) + cap_volume(1., 0.22);
    for op in [BooleanOp::Fuse, BooleanOp::Intersect, BooleanOp::Cut] {
        check_packed_routes(
            &mut t,
            op,
            a,
            a,
            if op == BooleanOp::Cut { 0. } else { want },
        );
    }
}

#[test]
fn packed_shared_component_contributes_once() {
    let mut t = Topology::new();
    let at = placements()[0].1;
    let x = dome(&mut t, at, (0., 0.), 0.7, 2.1);
    let y = dome(&mut t, at, (PI, 0.), 0.22, -2.1);
    let c = make_box(&mut t, 1., 1., 1.).unwrap();
    at.moved(&mut t, c, Mat4::translation(4., 4., 4.));
    let a = packed(&mut t, x, c);
    let b = packed(&mut t, y, c);
    let (va, vb) = (cap_volume(1., 0.7), cap_volume(1., 0.22));
    for (l, r, blank) in [(a, b, va), (b, a, vb)] {
        check_packed_routes(&mut t, BooleanOp::Cut, l, r, blank);
        check_packed_routes(&mut t, BooleanOp::Intersect, l, r, 1.);
        check_packed_routes(&mut t, BooleanOp::Fuse, l, r, 1. + va + vb);
    }
}

#[test]
fn packed_contact_respects_the_option_in_either_order() {
    use remus_math::context::{FallbackPolicy, OperationContext};
    use remus_operations::boolean::{BooleanQuality, boolean_with_context};
    let mut t = Topology::new();
    let at = placements()[0].1;
    let x = dome(&mut t, at, (0., 0.), 0.8, 2.1);
    let b = dome(&mut t, at, (1.7, 0.), 0.9, -2.1);
    let c = make_box(&mut t, 1., 1., 1.).unwrap();
    at.moved(&mut t, c, Mat4::translation(4., 4., 4.));
    let a = packed(&mut t, x, c);
    let want = 1. + cap_volume(1., 0.8) + cap_volume(1., 0.9);
    let ctx = OperationContext::new()
        .with_fallback(FallbackPolicy::ExactOnly)
        .with_touching_results(true);
    for (l, r) in [(a, b), (b, a)] {
        assert!(matches!(
            boolean(&mut t, BooleanOp::Fuse, l, r),
            Err(OperationsError::ExactOnlyUnattainable { .. })
        ));
        let result = boolean_with_context(&mut t, BooleanOp::Fuse, l, r, &ctx).unwrap();
        assert_eq!(result.quality, BooleanQuality::Exact);
        assert!((mass_properties(&t, result.solid).unwrap().mass - want).abs() < 1e-10);
    }
}

#[test]
fn packed_box_can_cut_a_hole_in_the_other_base() {
    let mut t = Topology::new();
    let at = placements()[0].1;
    let a = dome(&mut t, at, (0., 0.), 0.7, 2.1);
    let y = dome(&mut t, at, (PI, 0.), 0.3, -2.1);
    let c = make_box(&mut t, 0.2, 0.2, 0.2).unwrap();
    at.moved(
        &mut t,
        c,
        Mat4::translation(-0.1, -0.1, 0.7_f64.cos() - 0.1),
    );
    let b = packed(&mut t, y, c);
    // The entire upper half of the cube lies inside the cap.
    let want = cap_volume(1., 0.7) + cap_volume(1., 0.3) + 0.2_f64.powi(3) / 2.;
    for (l, r) in [(a, b), (b, a)] {
        check_packed_routes(&mut t, BooleanOp::Fuse, l, r, want);
    }
}

/// Every face of the operand has one successor, and every result face one
/// source of its own kind.
#[test]
fn packed_self_boolean_names_each_face_once() {
    use remus_operations::boolean::boolean_with_evolution;
    use remus_operations::evolution::EvolutionOrigin;
    use remus_topology::explorer::solid_faces;
    let mut t = Topology::new();
    let at = placements()[0].1;
    let x = dome(&mut t, at, (0., 0.), 0.7, 2.1);
    let y = dome(&mut t, at, (PI, 0.), 0.22, -2.1);
    let caps = packed(&mut t, x, y);
    let cube = make_box(&mut t, 1., 1., 1.).unwrap();
    for a in [caps, cube] {
        for op in [BooleanOp::Fuse, BooleanOp::Intersect] {
            let (result, evolution) = boolean_with_evolution(&mut t, op, a, a).unwrap();
            assert_eq!(evolution.origin, EvolutionOrigin::Construction);
            assert!(evolution.deleted.is_empty() && evolution.unresolved.is_empty());
            let mut left: Vec<_> = solid_faces(&t, result).unwrap();
            for from in solid_faces(&t, a).unwrap() {
                let to = &evolution.modified[&from.index()];
                assert_eq!(to.len(), 1, "{op:?}: {to:?}");
                let slot = left.iter().position(|f| f.index() == to[0]).unwrap();
                let kept = left.swap_remove(slot);
                let tag = |f| t.face(f).unwrap().surface().type_tag();
                assert_eq!(tag(from), tag(kept));
            }
            assert!(left.is_empty());
        }
    }
}

/// A cavity stays with its cap when the cap is combined with itself. The
/// routes that place cavities leave a hollow solid to the engine, which has no
/// answer for this one and refuses it.
#[test]
fn hollow_cap_combined_with_itself_keeps_its_cavity_or_is_refused() {
    use remus_operations::boolean::{
        boolean_regions, boolean_with_entity_evolution, boolean_with_evolution,
    };
    let mut t = Topology::new();
    let at = placements()[0].1;
    let cap = dome(&mut t, at, (0., 0.), 0.7, 2.1);
    let cube = make_box(&mut t, 0.1, 0.1, 0.1).unwrap();
    at.moved(&mut t, cube, Mat4::translation(-0.05, -0.05, 0.8));
    // The cavity is the cube's own shell, facing inwards. A larger block
    // less the cube states it that way.
    let block = make_box(&mut t, 4., 4., 4.).unwrap();
    at.moved(&mut t, block, Mat4::translation(-2., -2., -2.));
    let hollow = boolean(&mut t, BooleanOp::Cut, block, cube).unwrap();
    let cavity = t.solid(hollow).unwrap().inner_shells().to_vec();
    assert_eq!(cavity.len(), 1);
    let outer = t.solid(cap).unwrap().outer_shell();
    let a = t.add_solid(remus_topology::solid::Solid::new(outer, cavity));
    let want = cap_volume(1., 0.7) - 0.001;
    for op in [BooleanOp::Fuse, BooleanOp::Intersect] {
        let plain = boolean(&mut t, op, a, a).unwrap();
        let (traced, _) = boolean_with_evolution(&mut t, op, a, a).unwrap();
        for copy in [plain, traced] {
            assert_eq!(t.solid(copy).unwrap().inner_shells().len(), 1);
            let volume = mass_properties(&t, copy).unwrap().mass;
            assert!((volume - want).abs() < 1e-10, "{op:?}: {volume} vs {want}");
        }
        let before = remus_topology::topology::live_state(&t);
        assert!(boolean_with_entity_evolution(&mut t, op, a, a).is_err());
        assert!(boolean_regions(&mut t, op, a, a).is_err());
        assert_eq!(remus_topology::topology::live_state(&t), before);
    }
    check_packed_routes(&mut t, BooleanOp::Cut, a, a, 0.);
}

/// `outer` with the `size` cube at `corner` as its cavity, stored as given:
/// nothing checks that the cube lies in the material.
fn with_cube_cavity(
    t: &mut Topology,
    outer: SolidId,
    size: f64,
    corner: (f64, f64, f64),
) -> SolidId {
    let cube = make_box(t, size, size, size).unwrap();
    transform_solid(t, cube, &Mat4::translation(corner.0, corner.1, corner.2)).unwrap();
    // A larger block less the cube states the cube's shell facing inwards.
    let block = make_box(t, 20., 20., 20.).unwrap();
    transform_solid(t, block, &Mat4::translation(-10., -10., -10.)).unwrap();
    let hollow = boolean(t, BooleanOp::Cut, block, cube).unwrap();
    let cavity = t.solid(hollow).unwrap().inner_shells().to_vec();
    assert_eq!(cavity.len(), 1);
    let shell = t.solid(outer).unwrap().outer_shell();
    t.add_solid(remus_topology::solid::Solid::new(shell, cavity))
}

/// A stored cavity outside its body bounds nothing: the routes that place
/// cavities refuse the body, also when it is combined with itself. The one in
/// the notch lies within the body's box. A cavity in the material stays.
#[test]
fn a_cavity_outside_its_body_is_not_copied_into_a_region() {
    use remus_operations::boolean::{boolean_regions, boolean_with_entity_evolution};
    let mut t = Topology::new();
    let unit = make_box(&mut t, 1., 1., 1.).unwrap();
    let beside = with_cube_cavity(&mut t, unit, 0.5, (2., 2., 2.));
    let blank = make_box(&mut t, 2., 2., 2.).unwrap();
    let corner = make_box(&mut t, 1.5, 1.5, 3.).unwrap();
    transform_solid(&mut t, corner, &Mat4::translation(1., 1., -0.5)).unwrap();
    let notched = boolean(&mut t, BooleanOp::Cut, blank, corner).unwrap();
    let in_notch = with_cube_cavity(&mut t, notched, 0.4, (1.3, 1.3, 0.8));
    // One cavity shell of two cubes: one in the material, one in the notch.
    let real = with_cube_cavity(&mut t, notched, 0.4, (0.3, 0.3, 0.8));
    let [real_faces, stray_faces] = [real, in_notch].map(|body| {
        let shell = t.solid(body).unwrap().inner_shells()[0];
        t.shell(shell).unwrap().faces().to_vec()
    });
    let half_real = [
        [real_faces.clone(), stray_faces.clone()].concat(),
        [stray_faces, real_faces].concat(),
    ]
    .map(|faces| {
        let cavity = t.add_shell(remus_topology::shell::Shell::new(faces).unwrap());
        let outer = t.solid(notched).unwrap().outer_shell();
        t.add_solid(remus_topology::solid::Solid::new(outer, vec![cavity]))
    });
    let before = remus_topology::topology::live_state(&t);
    for op in [BooleanOp::Fuse, BooleanOp::Intersect] {
        for (name, body) in [
            ("beside", beside),
            ("in the notch", in_notch),
            ("half in the notch", half_real[0]),
            ("half in the notch, stated first", half_real[1]),
        ] {
            let regions = boolean_regions(&mut t, op, body, body);
            assert!(regions.is_err(), "{op:?} {name}");
            let entities = boolean_with_entity_evolution(&mut t, op, body, body);
            assert!(entities.is_err(), "{op:?} {name}");
            assert_eq!(remus_topology::topology::live_state(&t), before);
        }
    }
    let inside = with_cube_cavity(&mut t, notched, 0.4, (0.3, 0.3, 0.8));
    for op in [BooleanOp::Fuse, BooleanOp::Intersect] {
        check_packed_routes(&mut t, op, inside, inside, 6. - 0.064);
        let regions = boolean_regions(&mut t, op, inside, inside).unwrap();
        assert_eq!(regions.regions.len(), 1);
        let whole = t.solid(regions.regions[0].solid).unwrap();
        assert_eq!(whole.inner_shells().len(), 1);
    }
}

/// A deleted operand is reported as missing, not as an empty difference.
#[test]
fn a_deleted_solid_less_itself_is_not_found() {
    use remus_operations::boolean::{
        boolean_regions, boolean_with_entity_evolution, boolean_with_evolution,
    };
    let mut t = Topology::new();
    let cube = make_box(&mut t, 1., 1., 1.).unwrap();
    t.delete_solid(cube).unwrap();
    for op in [BooleanOp::Fuse, BooleanOp::Intersect, BooleanOp::Cut] {
        for refusal in [
            boolean_with_evolution(&mut t, op, cube, cube).unwrap_err(),
            boolean_with_entity_evolution(&mut t, op, cube, cube).unwrap_err(),
            boolean_regions(&mut t, op, cube, cube).unwrap_err(),
        ] {
            assert!(
                refusal.to_string().contains("not found"),
                "{op:?}: {refusal}"
            );
        }
    }
}
