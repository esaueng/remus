//! A knife edge: two planes a tenth of a degree apart, rounded along their
//! sharp edge (conformance case `fillet-knife-edge-at-zero-degrees`).
//!
//! The concavity probe's quadrant points landed within the classifier's
//! tolerance of the edge and read the edge as unknown; the rolling-ball
//! engine then took the fallback that lays each contact one radius out along
//! its face, which is the ball's contact only where the planes are square,
//! and rounded a different, smaller corner. Held to the closed-form spandrel
//! `r² (cot(θ/2) − (π − θ)/2)` times the height.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, missing_docs)]

use std::collections::BTreeMap;
use std::f64::consts::PI;

use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::blend_ops::fillet_cascade_mitered;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::distance::point_to_edge;
use remus_operations::extrude::extrude;
use remus_operations::measure::solid_volume;
use remus_operations::query::{EdgeConcavity, edge_concavity};
use remus_operations::tessellate::tessellate_solid;
use remus_operations::transform::{rotation_degrees, transform_solid};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::builder::make_polygon_wire;
use remus_topology::edge::EdgeId;
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{Face, FaceSurface};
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
fn assert_sound(topo: &Topology, solid: SolidId, label: &str, deflection: f64) {
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: {:?}", report.issues);
    let mesh = tessellate_solid(topo, solid, deflection).unwrap();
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

/// The material a round of radius `r` takes off a straight convex edge whose
/// faces meet at the interior angle `theta`, per unit length.
fn spandrel(r: f64, theta: f64) -> f64 {
    r * r * (1.0 / (theta / 2.0).tan() - (PI - theta) / 2.0)
}

/// The knife's length, half width at its far end, and height.
const KNIFE: (f64, f64, f64) = (
    51.926_168_748_778_71,
    0.047_105_975_261_703_785,
    8.665_697_843_182_699,
);
/// The round's radius: its contacts land half way along the knife.
const RADIUS: f64 = 0.023_246_351_174_692_013;

/// A prism over `profile` (in `z = z0`), `height` tall.
fn prism(topo: &mut Topology, profile: &[(f64, f64)], z0: f64, height: f64) -> SolidId {
    let points: Vec<Point3> = profile
        .iter()
        .map(|&(x, y)| Point3::new(x, y, z0))
        .collect();
    let wire = make_polygon_wire(topo, &points, 1e-7).unwrap();
    let up = Vec3::new(0.0, 0.0, 1.0);
    let face = topo.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane { normal: up, d: z0 },
    ));
    extrude(topo, face, up, height).unwrap()
}

/// The knife's apex angle.
fn knife_angle() -> f64 {
    2.0 * (KNIFE.1 / KNIFE.0).atan()
}

/// Identity, or a turn about a skew axis and a move a million out.
fn placements() -> [(&'static str, Mat4); 2] {
    let turn =
        rotation_degrees(Vec3::new(1.0, 2.0, 3.0), 37.0, Point3::new(0.0, 0.0, 0.0)).unwrap();
    [
        ("at the origin", Mat4::identity()),
        ("turned, 1e6 out", Mat4::translation(1e6, -2e6, 5e5) * turn),
    ]
}

/// The relative volume error allowed: rounding of the coordinates against
/// the material the round moves.
fn allowance(scale: f64, placed: &Mat4) -> f64 {
    let far = placed.mul_point(Point3::new(0.0, 0.0, 0.0));
    let reach = far.x().abs().max(far.y().abs()).max(far.z().abs()) / scale;
    1e-8_f64.max(1e-15 * reach * reach)
}

#[test]
fn knife_edge_rounds_to_the_closed_form_spandrel() {
    for scale in [1e-2, 1.0, 1e2] {
        for (place, placed) in placements() {
            let label = format!("scale {scale}, {place}");
            let (length, half_width, height) = (KNIFE.0 * scale, KNIFE.1 * scale, KNIFE.2 * scale);
            let radius = RADIUS * scale;
            let mut topo = Topology::new();
            let knife = prism(
                &mut topo,
                &[(0.0, 0.0), (length, -half_width), (length, half_width)],
                0.0,
                height,
            );
            transform_solid(&mut topo, knife, &placed).unwrap();
            let edge = edge_at(
                &topo,
                knife,
                placed.mul_point(Point3::new(0.0, 0.0, height / 2.0)),
            );

            // The apex is a tenth of a degree wide: quadrant probes a
            // thousandth of the knife's height out land within the
            // classifier's tolerance of the edge. Still convex.
            assert_eq!(
                edge_concavity(&topo, knife, edge, 1e-3 * scale).unwrap(),
                EdgeConcavity::Convex,
                "{label}"
            );

            let before = solid_volume(&topo, knife, 1e-3 * scale).unwrap();
            let rounded = fillet_cascade_mitered(&mut topo, knife, &[edge], radius)
                .unwrap_or_else(|e| panic!("{label}: {e}"))
                .solid;
            assert_sound(&topo, rounded, &label, 1e-2 * scale);
            let want = spandrel(radius, knife_angle()) * height;
            let removed = before - solid_volume(&topo, rounded, 1e-3 * scale).unwrap();
            assert!(
                (removed - want).abs() <= allowance(scale, &placed) * want,
                "{label}: removed {removed}, closed form {want}"
            );
        }
    }
}

/// The knife mirrored: a slot a tenth of a degree wide cut into a block, its
/// apex a concave edge with 359.9° of material round it. The round fills
/// the same spandrel the knife's round takes off.
#[test]
fn reflex_slot_apex_rounds_to_the_closed_form_spandrel() {
    let (length, half_width, height) = KNIFE;
    let mut topo = Topology::new();
    let block = prism(
        &mut topo,
        &[(-5.0, -5.0), (50.0, -5.0), (50.0, 5.0), (-5.0, 5.0)],
        0.0,
        height,
    );
    let tool = prism(
        &mut topo,
        &[(0.0, 0.0), (length, -half_width), (length, half_width)],
        -1.0,
        height + 2.0,
    );
    let slotted = boolean(&mut topo, BooleanOp::Cut, block, tool).unwrap();
    let edge = edge_at(&topo, slotted, Point3::new(0.0, 0.0, height / 2.0));
    assert_eq!(
        edge_concavity(&topo, slotted, edge, 1e-3).unwrap(),
        EdgeConcavity::Concave
    );
    let before = solid_volume(&topo, slotted, 1e-3).unwrap();
    let rounded = fillet_cascade_mitered(&mut topo, slotted, &[edge], RADIUS)
        .unwrap()
        .solid;
    assert_sound(&topo, rounded, "reflex slot", 1e-2);
    let want = spandrel(RADIUS, knife_angle()) * height;
    let added = solid_volume(&topo, rounded, 1e-3).unwrap() - before;
    assert!(
        (added - want).abs() <= 1e-8 * want,
        "added {added}, closed form {want}"
    );
}

/// A channel 40 long whose floor is a ridge at `(0, 1)`, each side sloping
/// down `1e-4` rad to the walls at `x = ±0.5`, which rise to `y = 3` above a
/// base at `y = −5`.
fn channel(topo: &mut Topology) -> SolidId {
    let drop = 0.5 * 1e-4_f64.tan();
    let profile: Vec<(f64, f64)> = vec![
        (-1.5, -5.0),
        (1.5, -5.0),
        (1.5, 3.0),
        (0.5, 3.0),
        (0.5, 1.0 - drop),
        (0.0, 1.0),
        (-0.5, 1.0 - drop),
        (-0.5, 3.0),
        (-1.5, 3.0),
    ];
    let points: Vec<Point3> = profile
        .iter()
        .map(|&(x, y)| Point3::new(x, y, 0.0))
        .collect();
    let wire = make_polygon_wire(topo, &points, 1e-7).unwrap();
    let up = Vec3::new(0.0, 0.0, 1.0);
    let face = topo.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane { normal: up, d: 0.0 },
    ));
    extrude(topo, face, up, 40.0).unwrap()
}

/// The nearly flat ridge is convex. A probe one unit out reaches the walls
/// beside it if it travels along the floor, so its quadrants are not taken
/// out along the faces: the edge reads convex or stays unknown, never
/// concave. A rolling-ball round whose side stays undecided between planes
/// that are not square is refused, the input unchanged; a round that is
/// built takes off the ridge's spandrel `r² (tan α − α)` per unit length.
#[test]
fn shallow_ridge_beside_walls_is_never_read_concave() {
    let mut topo = Topology::new();
    let solid = channel(&mut topo);
    let ridge = edge_at(&topo, solid, Point3::new(0.0, 1.0, 20.0));
    for probe in [1.0, 0.25, 1e-2] {
        let concavity = edge_concavity(&topo, solid, ridge, probe).unwrap();
        assert!(
            matches!(concavity, EdgeConcavity::Convex | EdgeConcavity::Unknown),
            "probe {probe}: {concavity:?}"
        );
    }
    let faces = solid_faces(&topo, solid).unwrap();
    let before = solid_volume(&topo, solid, 1e-3).unwrap();
    if let Ok(result) = fillet_cascade_mitered(&mut topo, solid, &[ridge], 1.0) {
        assert_sound(&topo, result.solid, "shallow ridge", 1e-2);
        let removed = before - solid_volume(&topo, result.solid, 1e-3).unwrap();
        assert!(removed.abs() <= 1e-9, "removed {removed}");
    } else {
        assert_eq!(solid_faces(&topo, solid).unwrap(), faces);
        assert_eq!(
            solid_volume(&topo, solid, 1e-3).unwrap().to_bits(),
            before.to_bits()
        );
    }
}

/// A seam between two coplanar sides (a profile vertex in the middle of a
/// straight side) has no sharp edge for a ball to round: the rolling-ball
/// engine says so, rather than that the planes are not square, and leaves
/// its input unchanged.
#[test]
#[allow(deprecated)]
fn coplanar_seam_is_refused_as_tangent() {
    let mut topo = Topology::new();
    let solid = prism(
        &mut topo,
        &[(0.0, 0.0), (5.0, 0.0), (10.0, 0.0), (10.0, 4.0), (0.0, 4.0)],
        0.0,
        3.0,
    );
    let seam = edge_at(&topo, solid, Point3::new(5.0, 0.0, 1.5));
    assert_eq!(
        edge_concavity(&topo, solid, seam, 0.1).unwrap(),
        EdgeConcavity::Tangent
    );
    let faces = solid_faces(&topo, solid).unwrap();
    let edges = solid_edges(&topo, solid).unwrap();
    let before = solid_volume(&topo, solid, 1e-3).unwrap();
    let error = remus_operations::fillet::fillet_rolling_ball(&mut topo, solid, &[seam], 0.5)
        .expect_err("a coplanar seam has nothing to round");
    let message = error.to_string();
    assert!(message.contains("tangentially"), "{message}");
    assert_eq!(solid_faces(&topo, solid).unwrap(), faces);
    assert_eq!(solid_edges(&topo, solid).unwrap(), edges);
    assert_eq!(
        solid_volume(&topo, solid, 1e-3).unwrap().to_bits(),
        before.to_bits()
    );
}

/// A block 12 × 2 with a slot open at `x = −1` whose walls stand at
/// `y = ±gap`, and a knife fin in the slot: apex at the origin, `±1e-4` wide
/// at `x = 10` (a wedge `2e-5` rad wide), all scaled by `scale`.
fn fin_in_slot(topo: &mut Topology, gap: f64, scale: f64) -> SolidId {
    let half_width = 1e-4;
    let profile: Vec<(f64, f64)> = [
        (-1.0, -1.0),
        (11.0, -1.0),
        (11.0, 1.0),
        (-1.0, 1.0),
        (-1.0, gap),
        (10.0, gap),
        (10.0, half_width),
        (0.0, 0.0),
        (10.0, -half_width),
        (10.0, -gap),
        (-1.0, -gap),
    ]
    .iter()
    .map(|&(x, y)| (x * scale, y * scale))
    .collect();
    prism(topo, &profile, 0.0, scale)
}

/// The fin's apex is convex. Where its faces nearly fold, only the pair
/// along the wedge's bisector is taken out past the probe: the pair across
/// the faces keeps its length, so a slot wall a few probes beside the fin
/// is never reached and read as material round the apex (it read the apex
/// concave). Probes far enough to reach the walls on the first pass are a
/// separate, earlier limit and are not asked here.
#[test]
fn knife_fin_in_a_narrow_slot_is_never_read_concave() {
    for scale in [1.0, 1e-1] {
        for (place, placed) in placements() {
            for gap in [0.05, 0.5] {
                let label = format!("scale {scale}, {place}, walls at ±{gap}");
                let mut topo = Topology::new();
                let solid = fin_in_slot(&mut topo, gap, scale);
                transform_solid(&mut topo, solid, &placed).unwrap();
                let apex = edge_at(
                    &topo,
                    solid,
                    placed.mul_point(Point3::new(0.0, 0.0, scale / 2.0)),
                );
                for probe in [1e-2, 1e-3] {
                    let concavity = edge_concavity(&topo, solid, apex, probe * scale).unwrap();
                    assert_eq!(concavity, EdgeConcavity::Convex, "{label}, probe {probe}");
                }
            }
        }
    }
}

/// The fin's apex, rounded at a radius whose contacts land a fifth of the
/// way along it, takes off the closed-form spandrel: rounded as a convex
/// edge, not as a concave one (which adds material). A control: the round's
/// own side reading already got this right before the slot-wall fix. The allowance is the
/// volume reading's rounding over the whole block, `1e-11` of its volume
/// (a hundredth of the spandrel), plus the placement's coordinate rounding
/// (`allowance`), which far out is a sizeable part of so thin a spandrel
/// but never turns material taken off into material added.
#[test]
fn knife_fin_in_a_narrow_slot_rounds_to_the_closed_form_spandrel() {
    let theta = 2.0 * (1e-4_f64 / 10.0).atan();
    for scale in [1.0, 1e-1] {
        for (place, placed) in placements() {
            let label = format!("scale {scale}, {place}");
            let mut topo = Topology::new();
            let solid = fin_in_slot(&mut topo, 0.05, scale);
            transform_solid(&mut topo, solid, &placed).unwrap();
            let apex = edge_at(
                &topo,
                solid,
                placed.mul_point(Point3::new(0.0, 0.0, scale / 2.0)),
            );
            let radius = 2e-5 * scale;
            let before = solid_volume(&topo, solid, 1e-3 * scale).unwrap();
            let rounded = fillet_cascade_mitered(&mut topo, solid, &[apex], radius)
                .unwrap_or_else(|e| panic!("{label}: {e}"))
                .solid;
            let report = validate_solid(&topo, rounded).unwrap();
            assert!(report.is_valid(), "{label}: {:?}", report.issues);
            let want = spandrel(radius, theta) * scale;
            let removed = before - solid_volume(&topo, rounded, 1e-3 * scale).unwrap();
            assert!(
                (removed - want).abs() <= 1e-11 * before + allowance(scale, &placed) * want,
                "{label}: removed {removed}, closed form {want}"
            );
        }
    }
}
