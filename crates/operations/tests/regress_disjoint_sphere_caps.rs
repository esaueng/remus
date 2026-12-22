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
