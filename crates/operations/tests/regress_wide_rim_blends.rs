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
//! validation, so sizes are checked here against closed forms. So did the
//! chamfer of a rim that ends at the plate's edge (a round notch), whose cone
//! was not flagged as facing into the hole.
//!
//! Past the cylinder's radius a band also reaches whatever else lies near the
//! rim. One that ran through a pocket under the plate, a shelf over the foot
//! or the band of the next rim still closed and passed validation; it is
//! refused, or built by the cutter with the right volume.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::HashMap;
use std::f64::consts::PI;

use remus_blend::BlendError;
use remus_math::compact_sort::CompactSort;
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

/// Every radius 2 rim at `z = 0`, in arena order.
fn rims(topo: &Topology, solid: SolidId) -> Vec<EdgeId> {
    let mut rims: Vec<EdgeId> = solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::Circle(c)
                if (c.radius() - 2.0).abs() < 1e-9 && c.center().z().abs() < 1e-9)
        })
        .collect();
    rims.compact_sort_unstable();
    rims
}

/// `solid` moved by `(x, y, 0)`.
fn shifted(topo: &mut Topology, solid: SolidId, x: f64, y: f64) -> SolidId {
    transform_solid(topo, solid, &Mat4::translation(x, y, 0.0)).unwrap();
    solid
}

/// The blend is refused and leaves the arena as it was.
fn assert_refused(
    topo: &mut Topology,
    what: &str,
    blend: impl FnOnce(&mut Topology) -> Result<remus_blend::BlendResult, OperationsError>,
) {
    let state = counts(topo);
    let outcome = blend(topo);
    assert!(outcome.is_err(), "{what}: refusal expected");
    assert_eq!(state, counts(topo), "{what}");
}

/// The hole with a pocket milled in from the side, `depths` below the plate
/// and as far as `x0`.
fn hole_over_a_pocket(topo: &mut Topology, x0: f64, depths: [f64; 2]) -> (SolidId, SolidId) {
    let plate = hole(topo);
    let mill = block(topo, [x0, -2.0, -depths[1]], [11.0, 2.0, -depths[0]]);
    (cut(topo, plate, mill), mill)
}

/// The first review case of #2925: the plate's own loops and the wall leave
/// room for the band, but a pocket under the plate lies in its way.
#[test]
fn a_band_that_runs_through_a_pocket_is_not_built() {
    // From the band's corner a ball of 3 is 0.764 deep at x = 3, one of 1.9
    // is 0.613 deep at x = 2.5, and a chamfer of 3 is 2 deep at x = 3.
    for (x0, depths, radius) in [(3.0, [0.5, 1.5], 3.0), (2.5, [0.2, 0.8], 1.9)] {
        let mut topo = Topology::new();
        let (solid, _) = hole_over_a_pocket(&mut topo, x0, depths);
        let rim = rims(&topo, solid);
        assert_refused(&mut topo, &format!("fillet {radius}"), |topo| {
            fillet_v2(topo, solid, &rim, radius)
        });
        assert_refused(&mut topo, "chamfer 3", |topo| {
            chamfer_v2(topo, solid, &rim, 3.0, 3.0)
        });
    }

    // Below the radius the cutter builds the chamfer: the same body as the
    // chamfered hole with the pocket milled afterwards.
    for (x0, depths, d) in [(3.0, [0.5, 1.5], 1.9), (2.5, [0.2, 0.8], 1.5)] {
        let mut topo = Topology::new();
        let (solid, _) = hole_over_a_pocket(&mut topo, x0, depths);
        let rim = rims(&topo, solid);
        let built = chamfer_v2(&mut topo, solid, &rim, d, d).unwrap().solid;
        let built = volume_of(&topo, built);

        let plate = hole(&mut topo);
        let rim = rims(&topo, plate);
        let bevelled = chamfer_v2(&mut topo, plate, &rim, d, d).unwrap().solid;
        let mill = block(&mut topo, [x0, -2.0, -depths[1]], [11.0, 2.0, -depths[0]]);
        let milled = cut(&mut topo, bevelled, mill);
        let want = volume_of(&topo, milled);
        assert!(
            (built - want).abs() < 1e-3,
            "chamfer {d} over the pocket from {x0}: {built}, not {want}"
        );
    }
}

/// The second review's case: a chamfer far wider than it is deep. Everything
/// about its band has to be read against its depth, not against the hole's
/// radius of 200.
#[test]
fn a_shallow_wide_chamfer_is_measured_by_its_depth() {
    let bored = |topo: &mut Topology| {
        let plate = block(topo, [-2000.0, -2000.0, -9.0], [2000.0, 2000.0, 0.0]);
        let drill = rod(topo, 200.0, -10.0, 1.0);
        cut(topo, plate, drill)
    };
    // At 290 from the axis the first band is 0.000098 deep and the second,
    // narrower than the hole's radius, 0.000112.
    for (setback, depth, pocket, clear) in [
        (300.0, 0.000_14, [0.000_042, 0.000_084], false),
        (150.0, 0.000_28, [0.000_04, 0.000_1], false),
        (300.0, 0.000_14, [0.01, 0.02], true),
        (150.0, 0.000_28, [0.01, 0.02], true),
    ] {
        let mut topo = Topology::new();
        let plate = bored(&mut topo);
        let mill = block(
            &mut topo,
            [290.0, -100.0, -pocket[1]],
            [2200.0, 100.0, -pocket[0]],
        );
        let solid = cut(&mut topo, plate, mill);
        let rim: Vec<EdgeId> = solid_edges(&topo, solid)
            .unwrap()
            .into_iter()
            .filter(|&edge| {
                matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::Circle(c)
                    if c.center().z().abs() < 1e-9)
            })
            .collect();
        assert_eq!(rim.len(), 1);
        let adjacency = topo.build_adjacency(solid).unwrap();
        let first = adjacency.faces_for_edge(rim[0])[0];
        let plate_first = matches!(
            topo.face(first).unwrap().surface(),
            FaceSurface::Plane { .. }
        );
        let (d1, d2) = if plate_first {
            (setback, depth)
        } else {
            (depth, setback)
        };
        let what = format!("{setback} x {depth} over a pocket at {pocket:?}");
        if clear {
            let result = chamfer_v2(&mut topo, solid, &rim, d1, d2);
            assert!(result.is_ok(), "{what}: {:?}", result.err());
        } else {
            assert_refused(&mut topo, &what, |topo| {
                chamfer_v2(topo, solid, &rim, d1, d2)
            });
            let axis = Vec3::new(0.3, -0.7, 0.5);
            let turned = rotation_degrees(axis, 37.0, Point3::new(0.0, 0.0, 0.0)).unwrap();
            transform_solid(&mut topo, solid, &turned).unwrap();
            assert_refused(&mut topo, &format!("{what}, turned"), |topo| {
                chamfer_v2(topo, solid, &rim, d1, d2)
            });
        }
    }
}

/// The third review's case: a hole so nearly upright that its axis's z rounds
/// to one. The plate still climbs by 0.005 out to the band's edge, which is
/// where the pocket lies.
#[test]
fn a_barely_tilted_rim_is_searched_as_high_as_it_climbs() {
    let origin = Point3::new(0.0, 0.0, 0.0);
    // The wide band at a tilt whose cosine is one and at one whose is not,
    // then a band far narrower than the hole's radius.
    for (tilt, size, inner) in [
        (1e-8_f64, 300_000.0, -290_000.0),
        (2e-8, 300_000.0, -290_000.0),
        (1e-8, 3.0, -200_001.8),
    ] {
        let mut topo = Topology::new();
        let plate = block(&mut topo, [-2e6, -2e6, -9.0], [2e6, 2e6, 0.0]);
        let drill = rod(&mut topo, 200_000.0, -10.0, 1.0);
        let plate = cut(&mut topo, plate, drill);
        let turned = rotation_degrees(Vec3::new(0.0, 1.0, 0.0), tilt.to_degrees(), origin);
        transform_solid(&mut topo, plate, &turned.unwrap()).unwrap();
        let mill = block(&mut topo, [-2.2e6, -1e5, 0.0005], [inner, 1e5, 0.001]);
        let solid = cut(&mut topo, plate, mill);
        let rim: Vec<EdgeId> = solid_edges(&topo, solid)
            .unwrap()
            .into_iter()
            .filter(|&edge| {
                matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::Circle(c)
                    if c.center().z().abs() < 1e-6)
            })
            .collect();
        assert_eq!(rim.len(), 1);
        let adjacency = topo.build_adjacency(solid).unwrap();
        let first = adjacency.faces_for_edge(rim[0])[0];
        let plate_first = matches!(
            topo.face(first).unwrap().surface(),
            FaceSurface::Plane { .. }
        );
        let (d1, d2) = if plate_first {
            (size, 3.0)
        } else {
            (3.0, size)
        };
        assert_refused(&mut topo, &format!("{size} x 3 tilted {tilt}"), |topo| {
            chamfer_v2(topo, solid, &rim, d1, d2)
        });
    }
}

/// A shelf over a post's foot stands in a fillet's way as a pocket does.
#[test]
fn a_foot_fillet_does_not_run_through_a_shelf() {
    // At x = 3 the fillet of 3 is 0.764 high.
    for (bottom, clear) in [(0.5, false), (0.763, false), (0.765, true)] {
        let mut topo = Topology::new();
        let foot = boss(&mut topo);
        let bracket = block(&mut topo, [8.0, -2.0, -1.0], [10.0, 2.0, 2.0]);
        let solid = boolean(&mut topo, BooleanOp::Fuse, foot, bracket).unwrap();
        let shelf = block(&mut topo, [3.0, -2.0, bottom], [10.0, 2.0, 1.5]);
        let solid = boolean(&mut topo, BooleanOp::Fuse, solid, shelf).unwrap();
        let rim = rims(&topo, solid);
        if clear {
            let before = volume_of(&topo, solid);
            let result = fillet_v2(&mut topo, solid, &rim, 3.0).unwrap();
            let want = FEET[0].fillet_change(3.0);
            assert_built(&topo, before, result.solid, want, "under the shelf");
        } else {
            assert_refused(&mut topo, "through the shelf", |topo| {
                fillet_v2(topo, solid, &rim, 3.0)
            });
        }
    }
}

/// A curved wall can bulge into the band with every one of its edges far
/// away. A hole drilled across under the mouth stops the band when it reaches
/// it and not before.
#[test]
fn a_cross_drilled_hole_stops_a_band_only_where_it_reaches_it() {
    let drilled_across = |topo: &mut Topology, radius: f64, x: f64, z: f64| {
        let plate = hole(topo);
        let drill = make_cylinder(topo, radius, 30.0).unwrap();
        let lie = rotation_degrees(Vec3::new(1.0, 0.0, 0.0), 90.0, Point3::new(0.0, 0.0, 0.0));
        let place = Mat4::translation(x, 15.0, z) * lie.unwrap();
        transform_solid(topo, drill, &place).unwrap();
        cut(topo, plate, drill)
    };
    let mouth = &MOUTHS[0];
    // Its axis passes 3 / sqrt(2) = 2.121 from the chamfer's generator.
    for (radius, clear) in [(1.0, true), (2.1, true), (2.13, false), (2.7, false)] {
        let mut topo = Topology::new();
        let solid = drilled_across(&mut topo, radius, 5.0, -3.0);
        let rim = rims(&topo, solid);
        let what = format!("chamfer 3 over a cross hole of {radius}");
        if clear {
            let before = volume_of(&topo, solid);
            let result = chamfer_v2(&mut topo, solid, &rim, 3.0, 3.0)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            let want = mouth.chamfer_change(3.0, 3.0);
            assert_built(&topo, before, result.solid, want, &what);
        } else {
            assert_refused(&mut topo, &what, |topo| {
                chamfer_v2(topo, solid, &rim, 3.0, 3.0)
            });
        }
    }
    // And 1 / sqrt(2) from the centre of the ball: 2.293 lies inside it.
    for (radius, clear) in [(2.2, true), (2.3, false)] {
        let mut topo = Topology::new();
        let solid = drilled_across(&mut topo, radius, 4.5, -2.5);
        let rim = rims(&topo, solid);
        let what = format!("fillet 3 over a cross hole of {radius}");
        if clear {
            let before = volume_of(&topo, solid);
            let result =
                fillet_v2(&mut topo, solid, &rim, 3.0).unwrap_or_else(|e| panic!("{what}: {e}"));
            let want = mouth.fillet_change(3.0);
            assert_built(&topo, before, result.solid, want, &what);
        } else {
            assert_refused(&mut topo, &what, |topo| fillet_v2(topo, solid, &rim, 3.0));
        }
    }
}

/// The second review case of #2925: each of two bands clears the other's rim,
/// but not the other's band. The later one is measured against the plate as
/// the earlier one left it, whichever comes first.
#[test]
fn neighbouring_bands_are_measured_against_each_other() {
    let pair = |topo: &mut Topology, gap: f64, posts: bool| {
        let depth = if posts { -3.0 } else { -9.0 };
        let mut solid = block(topo, [-15.0, -12.0, depth], [15.0, 12.0, 0.0]);
        for x in [-gap / 2.0, gap / 2.0] {
            let (rod, op) = if posts {
                (rod(topo, 2.0, 0.0, 9.0), BooleanOp::Fuse)
            } else {
                (rod(topo, 2.0, -10.0, 1.0), BooleanOp::Cut)
            };
            let rod = shifted(topo, rod, x, 0.0);
            solid = boolean(topo, op, solid, rod).unwrap();
        }
        solid
    };
    // Two contacts of radius 5 meet at 10 apart, two of 3.4 at 6.8.
    for (gap, size, clear) in [
        (10.001, 3.0, true),
        (9.999, 3.0, false),
        (6.801, 1.4, true),
        (6.799, 1.4, false),
    ] {
        for posts in [false, true] {
            let part = if posts { &FEET[0] } else { &MOUTHS[0] };
            for backwards in [false, true] {
                let mut topo = Topology::new();
                let solid = pair(&mut topo, gap, posts);
                let mut both = rims(&topo, solid);
                assert_eq!(both.len(), 2);
                if backwards {
                    both.reverse();
                }
                let before = volume_of(&topo, solid);
                let what = format!("{} {gap} apart, {size}", part.name);
                if clear {
                    let mut filleted = topo.clone();
                    let result = fillet_v2(&mut filleted, solid, &both, size)
                        .unwrap_or_else(|e| panic!("{what}: {e}"));
                    let want = 2.0 * part.fillet_change(size);
                    assert_built(&filleted, before, result.solid, want, &what);
                } else {
                    assert_refused(&mut topo, &what, |topo| fillet_v2(topo, solid, &both, size));
                }
                if posts {
                    continue;
                }
                let want = 2.0 * part.chamfer_change(size, size);
                if clear {
                    let result = chamfer_v2(&mut topo, solid, &both, size, size)
                        .unwrap_or_else(|e| panic!("{what}: {e}"));
                    assert_built(&topo, before, result.solid, want, &what);
                } else if size > 2.0 {
                    assert_refused(&mut topo, &what, |topo| {
                        chamfer_v2(topo, solid, &both, size, size)
                    });
                } else {
                    // The cutter merges the two bands, which share next to
                    // nothing at this gap.
                    let result = chamfer_v2(&mut topo, solid, &both, size, size)
                        .unwrap_or_else(|e| panic!("{what}: {e}"));
                    let change = volume_of(&topo, result.solid) - before;
                    assert!(
                        (change - want).abs() < 1e-3,
                        "{what}: changed by {change}, not {want}"
                    );
                }
            }
        }
    }
}

/// A round notch in the plate's edge: its rim is half a turn that ends on the
/// plate's side, and its chamfer half the ring of a whole hole's. The larger
/// the plate, the more a band facing the wrong way could be out by before the
/// volume check noticed.
#[test]
fn a_round_notch_is_chamfered_into_the_plate() {
    let mouth = &MOUTHS[0];
    let turned = rotation_degrees(Vec3::new(0.3, -0.7, 0.5), 37.0, Point3::new(0.0, 0.0, 0.0));
    let turned = turned.unwrap();
    for (half, bored_first) in [(10.0, true), (15.0, true), (30.0, true), (15.0, false)] {
        for (d1, d2) in [(0.5, 0.5), (1.5, 1.5), (3.0, 3.0), (1.5, 2.5)] {
            for frame in [Mat4::identity(), turned] {
                let mut topo = Topology::new();
                let plate = block(&mut topo, [-half, -half, -9.0], [half, half, 0.0]);
                let drill = rod(&mut topo, 2.0, -10.0, 1.0);
                let saw = block(
                    &mut topo,
                    [0.0, -half - 1.0, -10.0],
                    [half + 1.0, half + 1.0, 1.0],
                );
                let tools = if bored_first {
                    [drill, saw]
                } else {
                    [saw, drill]
                };
                let solid = tools
                    .into_iter()
                    .fold(plate, |body, tool| cut(&mut topo, body, tool));
                let arcs = rims(&topo, solid);
                transform_solid(&mut topo, solid, &frame).unwrap();
                let before = volume_of(&topo, solid);

                let adjacency = topo.build_adjacency(solid).unwrap();
                let first = adjacency.faces_for_edge(arcs[0])[0];
                let plate_first = matches!(
                    topo.face(first).unwrap().surface(),
                    FaceSurface::Plane { .. }
                );
                let (on_plate, on_wall) = if plate_first { (d1, d2) } else { (d2, d1) };
                let want = mouth.chamfer_change(on_plate, on_wall) / 2.0;
                let what =
                    format!("notch in {half}, bored first {bored_first}, chamfer {d1} x {d2}");
                let result = chamfer_v2(&mut topo, solid, &arcs, d1, d2)
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                assert_built(&topo, before, result.solid, want, &what);
            }
        }
    }
}

/// A notch's band clears what lies near it as a whole rim's does.
#[test]
fn a_notch_chamfer_does_not_run_through_a_pocket() {
    let notch = |topo: &mut Topology| {
        let plate = block(topo, [-15.0, -12.0, -9.0], [15.0, 12.0, 0.0]);
        let drill = rod(topo, 2.0, -10.0, 1.0);
        let plate = cut(topo, plate, drill);
        let saw = block(topo, [0.0, -13.0, -10.0], [16.0, 13.0, 1.0]);
        cut(topo, plate, saw)
    };
    let pocket = |topo: &mut Topology, body: SolidId| {
        let mill = block(topo, [-16.0, -2.0, -0.8], [-2.5, 2.0, -0.2]);
        cut(topo, body, mill)
    };
    for d in [0.5, 1.5, 3.0] {
        let mut topo = Topology::new();
        let plain = notch(&mut topo);
        let rim = rims(&topo, plain);
        let bevelled = chamfer_v2(&mut topo, plain, &rim, d, d).unwrap().solid;
        let milled = pocket(&mut topo, bevelled);
        let want = volume_of(&topo, milled);

        let milled_first = notch(&mut topo);
        let milled_first = pocket(&mut topo, milled_first);
        let rim = rims(&topo, milled_first);
        let state = counts(&topo);
        match chamfer_v2(&mut topo, milled_first, &rim, d, d) {
            Ok(built) => {
                let built = volume_of(&topo, built.solid);
                assert!(
                    (built - want).abs() < 1e-3,
                    "chamfer {d}: {built}, not {want}"
                );
            }
            Err(error) => {
                assert!(d > 2.0, "chamfer {d}: {error}");
                assert_eq!(state, counts(&topo), "chamfer {d}");
            }
        }
    }
}
