//! Regression: rim blends whose plate contact runs away from the cylinder.
//!
//! A boss's foot, a hole's mouth and a counterbore's seat all move their
//! plate contact out onto the plate, to `r_c + size`, so the plate's boundary
//! and the wall's length bound the blend and the cylinder's radius does not.
//! Fillets of the cylinder's radius or more were refused all the same
//! (#2918), and so were hole chamfers wider than the hole's radius (#2919).
//!
//! A chamfer on a plate a cut left (its face is `reversed`: a counterbore's
//! seat, a pocket's floor, a milled step, a post cut to length) set its wall
//! contact off on the empty side of the plate. The band hung there attached
//! to a wall running through thin air, and the result still passed
//! validation, so sizes are checked here against closed forms.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::HashMap;
use std::f64::consts::PI;

use remus_blend::BlendError;
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::blend_ops::{chamfer_v2, fillet_v2};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::tessellate::tessellate_solid_with_tolerance;
use remus_operations::transform::{rotation_degrees, transform_solid};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

/// A part, its one rim under test, and what the drawing says about it. Every
/// rim lies at `z = 0` about the z axis, and the plate is 20 wide.
struct Part {
    name: &'static str,
    build: fn(&mut Topology) -> SolidId,
    /// Radius of the rim.
    radius: f64,
    /// The plate contact runs out from the rim (`true`) or in.
    outward: bool,
    /// The blend adds material (a foot) or takes it away.
    adds: bool,
    /// Whether the plate's face is stored `reversed`.
    plate_reversed: bool,
}

fn block(topo: &mut Topology, lo: [f64; 3], hi: [f64; 3]) -> SolidId {
    let solid = make_box(topo, hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]).unwrap();
    transform_solid(topo, solid, &Mat4::translation(lo[0], lo[1], lo[2])).unwrap();
    solid
}

fn rod(topo: &mut Topology, radius: f64, z0: f64, z1: f64) -> SolidId {
    let solid = make_cylinder(topo, radius, z1 - z0).unwrap();
    transform_solid(topo, solid, &Mat4::translation(0.0, 0.0, z0)).unwrap();
    solid
}

fn cut(topo: &mut Topology, body: SolidId, tool: SolidId) -> SolidId {
    boolean(topo, BooleanOp::Cut, body, tool).unwrap()
}

/// A post of radius 2 and height 9 on a plate 3 thick.
fn boss(topo: &mut Topology) -> SolidId {
    let plate = block(topo, [-10.0, -10.0, -3.0], [10.0, 10.0, 0.0]);
    let post = rod(topo, 2.0, 0.0, 9.0);
    boolean(topo, BooleanOp::Fuse, plate, post).unwrap()
}

/// The same post left standing by a pocket, so the plate is a cut's face.
fn boss_in_a_pocket(topo: &mut Topology) -> SolidId {
    let blank = block(topo, [-12.0, -12.0, -3.0], [12.0, 12.0, 9.0]);
    let around = block(topo, [-10.0, -10.0, 0.0], [10.0, 10.0, 12.0]);
    let post = rod(topo, 2.0, -1.0, 13.0);
    let pocket = cut(topo, around, post);
    cut(topo, blank, pocket)
}

/// A radius 2 hole through a plate 9 thick.
fn hole(topo: &mut Topology) -> SolidId {
    let plate = block(topo, [-10.0, -10.0, -9.0], [10.0, 10.0, 0.0]);
    let drill = rod(topo, 2.0, -10.0, 1.0);
    cut(topo, plate, drill)
}

/// A radius 2 hole through the floor of a radius 9.5 counterbore.
fn counterbore(topo: &mut Topology) -> SolidId {
    let plate = block(topo, [-10.0, -10.0, -9.0], [10.0, 10.0, 4.0]);
    let bore = rod(topo, 9.5, 0.0, 5.0);
    let plate = cut(topo, plate, bore);
    let drill = rod(topo, 2.0, -10.0, 5.0);
    cut(topo, plate, drill)
}

/// A drilled block milled down on one side, across the hole.
fn milled_step(topo: &mut Topology) -> SolidId {
    let plate = block(topo, [-10.0, -10.0, -9.0], [12.0, 10.0, 4.0]);
    let drill = rod(topo, 2.0, -10.0, 5.0);
    let plate = cut(topo, plate, drill);
    let mill = block(topo, [-11.0, -11.0, 0.0], [10.0, 11.0, 5.0]);
    cut(topo, plate, mill)
}

/// The counterbore from the other side: its seat faces down.
fn counterbore_from_below(topo: &mut Topology) -> SolidId {
    let part = counterbore(topo);
    let over = rotation_degrees(Vec3::new(1.0, 0.0, 0.0), 180.0, Point3::new(0.0, 0.0, 0.0));
    transform_solid(topo, part, &over.unwrap()).unwrap();
    part
}

/// A radius 3 post cut to length by a block.
fn post_cut_to_length(topo: &mut Topology) -> SolidId {
    let post = rod(topo, 3.0, -9.0, 4.0);
    let saw = block(topo, [-11.0, -11.0, 0.0], [11.0, 11.0, 5.0]);
    cut(topo, post, saw)
}

/// The same post cut off at its lower end.
fn post_cut_below(topo: &mut Topology) -> SolidId {
    let post = rod(topo, 3.0, -4.0, 9.0);
    let saw = block(topo, [-11.0, -11.0, -5.0], [11.0, 11.0, 0.0]);
    cut(topo, post, saw)
}

const FEET: [Part; 2] = [
    part("boss", boss, 2.0, true, true, false),
    part("boss in a pocket", boss_in_a_pocket, 2.0, true, true, true),
];
const MOUTHS: [Part; 4] = [
    part("hole", hole, 2.0, true, false, false),
    part("counterbore", counterbore, 2.0, true, false, true),
    part("milled step", milled_step, 2.0, true, false, true),
    part(
        "turned over",
        counterbore_from_below,
        2.0,
        true,
        false,
        true,
    ),
];
const POSTS: [Part; 2] = [
    part("post", post_cut_to_length, 3.0, false, false, true),
    part("post cut below", post_cut_below, 3.0, false, false, true),
];

const fn part(
    name: &'static str,
    build: fn(&mut Topology) -> SolidId,
    radius: f64,
    outward: bool,
    adds: bool,
    plate_reversed: bool,
) -> Part {
    Part {
        name,
        build,
        radius,
        outward,
        adds,
        plate_reversed,
    }
}

impl Part {
    /// The body, its rim, and the rim's plate and whether that is the first of
    /// the edge's two faces, the one a chamfer's first distance is on.
    fn made(&self, topo: &mut Topology) -> (SolidId, EdgeId, bool) {
        let solid = (self.build)(topo);
        let rims: Vec<EdgeId> = solid_edges(topo, solid)
            .unwrap()
            .into_iter()
            .filter(|&edge| {
                matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::Circle(c)
                    if (c.radius() - self.radius).abs() < 1e-9 && c.center().z().abs() < 1e-9)
            })
            .collect();
        let [rim] = rims[..] else {
            panic!("{}: one rim expected, got {rims:?}", self.name);
        };
        let adjacency = topo.build_adjacency(solid).unwrap();
        let faces = adjacency.faces_for_edge(rim).to_vec();
        let is_plate = |face: FaceId| {
            matches!(
                topo.face(face).unwrap().surface(),
                FaceSurface::Plane { .. }
            )
        };
        let plate = faces.iter().position(|&face| is_plate(face)).unwrap();
        assert_eq!(
            topo.face(faces[plate]).unwrap().is_reversed(),
            self.plate_reversed,
            "{}: the fixture's plate no longer has the orientation under test",
            self.name
        );
        (solid, rim, plate == 0)
    }

    /// Volume of the ring between the rim and a section of the given area
    /// whose centroid lies `reach` from the wall (Pappus).
    fn ring(&self, area: f64, reach: f64) -> f64 {
        let centroid = if self.outward {
            self.radius + reach
        } else {
            self.radius - reach
        };
        let volume = 2.0 * PI * area * centroid;
        if self.adds { volume } else { -volume }
    }

    fn fillet_change(&self, r: f64) -> f64 {
        // The square on the corner less its quarter disc.
        let area = r * r * (1.0 - PI / 4.0);
        let moment = r * r * r / 2.0 - PI * r * r / 4.0 * (r - 4.0 * r / (3.0 * PI));
        self.ring(area, moment / area)
    }

    fn chamfer_change(&self, on_plate: f64, on_wall: f64) -> f64 {
        self.ring(on_plate * on_wall / 2.0, on_plate / 3.0)
    }
}

/// The blended body is sound, closed, and changed by exactly `want`.
fn assert_built(topo: &Topology, before: f64, solid: SolidId, want: f64, what: &str) {
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{what}: {report:?}");
    let options = remus_check::validate::ValidateOptions::default();
    let report = remus_check::validate::validate_solid(topo, solid, &options).unwrap();
    assert!(report.is_valid(), "{what}: {report:?}");

    let change = solid_volume(topo, solid, 0.01).unwrap() - before;
    assert!(
        (change - want).abs() < 1e-6 * before,
        "{what}: changed by {change}, not {want}"
    );

    // Every mesh edge is run once each way, seams welded by position.
    let mesh = tessellate_solid_with_tolerance(topo, solid, 0.01, 0.1).unwrap();
    #[allow(clippy::cast_possible_truncation)]
    let corner = |index: u32| {
        let p = mesh.positions[index as usize];
        [p.x(), p.y(), p.z()].map(|x| (x * 1e6).round() as i64)
    };
    let mut runs: HashMap<_, i32> = HashMap::new();
    let mut volume = 0.0;
    for triangle in mesh.indices.chunks_exact(3) {
        for (from, to) in [(0, 1), (1, 2), (2, 0)] {
            let (a, b) = (corner(triangle[from]), corner(triangle[to]));
            if a != b {
                *runs.entry((a.min(b), a.max(b))).or_default() += if a < b { 1 } else { -1 };
            }
        }
        let [a, b, c] =
            [0, 1, 2].map(|k| mesh.positions[triangle[k] as usize] - Point3::new(0.0, 0.0, 0.0));
        volume += a.dot(b.cross(c)) / 6.0;
    }
    let open = runs.values().filter(|&&sum| sum != 0).count();
    assert_eq!(open, 0, "{what}: the mesh must close");
    assert!(
        (volume - before - want).abs() < 5e-3 * before,
        "{what}: the mesh holds {volume}, not {}",
        before + want
    );
}

fn volume_of(topo: &Topology, solid: SolidId) -> f64 {
    solid_volume(topo, solid, 0.01).unwrap()
}

/// Number of live entities of each kind.
fn counts(topo: &Topology) -> [usize; 6] {
    [
        topo.num_vertices(),
        topo.num_edges(),
        topo.num_wires(),
        topo.num_faces(),
        topo.num_shells(),
        topo.num_solids(),
    ]
}

#[test]
fn fillets_pass_the_cylinder_radius() {
    for part in FEET.iter().chain(&MOUTHS) {
        for radius in [1.9, 2.0, 2.000_001, 3.0, 7.0] {
            let mut topo = Topology::new();
            let (solid, rim, _) = part.made(&mut topo);
            let before = volume_of(&topo, solid);
            let what = format!("{}, fillet {radius}", part.name);
            let result = fillet_v2(&mut topo, solid, &[rim], radius)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            let want = part.fillet_change(radius);
            assert_built(&topo, before, result.solid, want, &what);
            let majors: Vec<f64> = solid_faces(&topo, result.solid)
                .unwrap()
                .into_iter()
                .filter_map(|face| match topo.face(face).unwrap().surface() {
                    FaceSurface::Torus(torus) => Some(torus.major_radius()),
                    _ => None,
                })
                .collect();
            assert!(
                matches!(majors[..], [major] if (major - 2.0 - radius).abs() < 1e-9),
                "{what}: one torus on the ball's centre circle expected, got {majors:?}"
            );
        }
    }
}

#[test]
fn hole_chamfers_pass_the_hole_radius() {
    for part in &MOUTHS {
        for (d1, d2) in [
            (2.0, 2.0),
            (2.000_001, 2.000_001),
            (3.0, 3.0),
            (7.0, 7.0),
            (2.0, 5.0),
            (5.0, 2.0),
        ] {
            check_chamfer(part, d1, d2);
        }
    }
}

/// A plate left by a cut is stored `reversed`, and the chamfer still goes into
/// the material behind it at every size.
#[test]
fn chamfers_go_into_the_material_behind_a_cut_plate() {
    for part in MOUTHS.iter().chain(&POSTS) {
        for (d1, d2) in [(0.5, 0.5), (1.0, 1.0), (1.9, 1.9), (0.6, 1.1), (1.1, 0.6)] {
            check_chamfer(part, d1, d2);
        }
    }
    for part in &POSTS {
        check_chamfer(part, 2.9, 2.9);
    }
}

fn check_chamfer(part: &Part, d1: f64, d2: f64) {
    let mut topo = Topology::new();
    let (solid, rim, plate_first) = part.made(&mut topo);
    let before = volume_of(&topo, solid);
    let what = format!("{}, chamfer {d1} x {d2}", part.name);
    let result =
        chamfer_v2(&mut topo, solid, &[rim], d1, d2).unwrap_or_else(|e| panic!("{what}: {e}"));
    let (on_plate, on_wall) = if plate_first { (d1, d2) } else { (d2, d1) };
    let want = part.chamfer_change(on_plate, on_wall);
    assert_built(&topo, before, result.solid, want, &what);
    let cones = solid_faces(&topo, result.solid)
        .unwrap()
        .into_iter()
        .filter(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Cone(_)))
        .count();
    assert_eq!(cones, 1, "{what}: one conical band expected");
}

/// The construction reads the plate's direction from the body, not from the
/// world's axes or the part's size.
#[test]
fn wide_rim_blends_hold_when_turned_moved_and_scaled() {
    let turned = rotation_degrees(Vec3::new(0.3, -0.7, 0.5), 37.0, Point3::new(0.0, 0.0, 0.0));
    let turned = turned.unwrap();
    for part in FEET.iter().chain(&MOUTHS) {
        for (scale, frame) in [
            (1.0, Mat4::translation(400.0, -300.0, 200.0) * turned),
            (0.05, turned),
            (40.0, turned),
        ] {
            let mut topo = Topology::new();
            let (solid, rim, _) = part.made(&mut topo);
            let placed = frame * Mat4::scale(scale, scale, scale);
            transform_solid(&mut topo, solid, &placed).unwrap();
            let before = volume_of(&topo, solid);
            let size = 3.0 * scale;
            let cube = scale * scale * scale;

            let what = format!("{} at {scale}, fillet {size}", part.name);
            let mut filleted = topo.clone();
            let result = fillet_v2(&mut filleted, solid, &[rim], size)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            let change = volume_of(&filleted, result.solid) - before;
            let want = part.fillet_change(3.0) * cube;
            assert!(
                (change - want).abs() < 1e-6 * before,
                "{what}: changed by {change}, not {want}"
            );
            if part.adds {
                continue;
            }
            let what = format!("{} at {scale}, chamfer {size}", part.name);
            let result = chamfer_v2(&mut topo, solid, &[rim], size, size)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            let change = volume_of(&topo, result.solid) - before;
            let want = part.chamfer_change(3.0, 3.0) * cube;
            assert!(
                (change - want).abs() < 1e-6 * before,
                "{what}: changed by {change}, not {want}"
            );
        }
    }
}

/// What does bound these blends: the plate's edge 10 away (8 past the rim; the
/// counterbore's wall 7.5 past it) and a wall 9 long. Each is refused by
/// name and leaves the arena as it was.
#[test]
fn the_plate_and_the_wall_still_bound_a_wide_blend() {
    let mut topo = Topology::new();
    let short = {
        let plate = block(&mut topo, [-10.0, -10.0, -3.0], [10.0, 10.0, 0.0]);
        let post = rod(&mut topo, 2.0, 0.0, 3.0);
        boolean(&mut topo, BooleanOp::Fuse, plate, post).unwrap()
    };
    let foot = |topo: &Topology, solid| {
        solid_edges(topo, solid)
            .unwrap()
            .into_iter()
            .find(|&edge| {
                matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::Circle(c)
                    if c.center().z().abs() < 1e-9)
            })
            .unwrap()
    };
    let rim = foot(&topo, short);
    let state = counts(&topo);
    // The post is 3 tall: past its radius, but short of its top.
    assert!(fillet_v2(&mut topo.clone(), short, &[rim], 2.9).is_ok());
    let refusal = fillet_v2(&mut topo, short, &[rim], 3.1).err();
    assert!(
        matches!(
            refusal,
            Some(OperationsError::Blend(BlendError::CliffEncountered { .. }))
        ),
        "a fillet over the post's top: {refusal:?}"
    );
    assert_eq!(state, counts(&topo));

    for (part, fits, reaches) in [
        (&FEET[0], 7.9, 8.0),
        (&FEET[1], 7.9, 8.0),
        (&MOUTHS[0], 7.9, 8.0),
        (&MOUTHS[1], 7.4, 7.5),
        (&MOUTHS[2], 7.9, 8.0),
    ] {
        let mut topo = Topology::new();
        let (solid, rim, _) = part.made(&mut topo);
        let state = counts(&topo);
        let name = part.name;
        assert!(
            fillet_v2(&mut topo.clone(), solid, &[rim], fits).is_ok(),
            "{name}: a fillet of {fits} fits"
        );
        for size in [reaches, reaches + 2.0] {
            let refusal = fillet_v2(&mut topo, solid, &[rim], size).err();
            assert!(
                matches!(
                    refusal,
                    Some(OperationsError::Blend(BlendError::CliffEncountered { .. }))
                ),
                "{name}, fillet {size}: {refusal:?}"
            );
            assert_eq!(state, counts(&topo), "{name}, fillet {size}");
        }
        if part.adds {
            continue;
        }
        assert!(
            chamfer_v2(&mut topo.clone(), solid, &[rim], fits, fits).is_ok(),
            "{name}: a chamfer of {fits} fits"
        );
        for size in [reaches, reaches + 2.0] {
            let refusal = chamfer_v2(&mut topo, solid, &[rim], size, size).err();
            assert!(
                matches!(
                    refusal,
                    Some(OperationsError::Blend(BlendError::RadiusTooLarge { .. }))
                ),
                "{name}, chamfer {size}: {refusal:?}"
            );
            assert_eq!(state, counts(&topo), "{name}, chamfer {size}");
        }
    }
}

/// Where the plate contact runs in, towards the axis, the cylinder's radius
/// stays the limit: a blind hole's floor and a post's own rim.
#[test]
fn inward_contacts_keep_the_cylinder_radius_as_their_limit() {
    let floor = |topo: &mut Topology| {
        let plate = block(topo, [-10.0, -10.0, -5.0], [10.0, 10.0, 9.0]);
        let drill = rod(topo, 2.0, 0.0, 10.0);
        cut(topo, plate, drill)
    };
    let floor = part("blind hole's floor", floor, 2.0, false, true, true);
    for (part, sizes) in [(&floor, [2.1, 4.0]), (&POSTS[0], [3.1, 4.0])] {
        for size in sizes {
            let mut topo = Topology::new();
            let (solid, rim, _) = part.made(&mut topo);
            let state = counts(&topo);
            let what = format!("{}, {size}", part.name);
            assert!(
                fillet_v2(&mut topo, solid, &[rim], size).is_err(),
                "{what}: fillet"
            );
            assert!(
                chamfer_v2(&mut topo, solid, &[rim], size, size).is_err(),
                "{what}: chamfer"
            );
            assert_eq!(state, counts(&topo), "{what}");
        }
    }
}
