//! Regression: direct edits beside a chamfered boss foot.
//!
//! The edit-qualify generator chamfers a boss's foot ring (the concave
//! circle where the boss meets the block top) with an equal-distance bevel:
//! a cone that fills the corner. Blend recognition read only bevels that
//! cut material away, so this one was not a blend, and two edits refused:
//!
//! - a boss resize, as `unsupported_neighbor` from the partial-wall
//!   certificate, which reads only planes beside the wall (60 generator
//!   cases);
//! - a move of the block side the bevel ends on, as `unsupported_neighbor`
//!   from the planar move (35 cases).
//!
//! Both have group routes that remove a recognized blend group to its sharp
//! body, edit that exactly and rebuild the group at its recorded size
//! (`resize_cylinder_through_group`, `move_faces_through_neighbor_group`).
//! Recognition now reads a filling cone bevel as a concave chamfer band: its
//! contacts with the block top and the boss wall sit at one setback from the
//! circle they meet in, and that circle lies inside the material. Removal
//! restores the circle; the rebuild chamfers it at the recorded distance.
//!
//! Every edit below is checked against a twin built fresh at the edited
//! parameters (block, boss, fuse, unify, the same chamfer): the same faces
//! by surface type, the same volume to 1e-9, strict validation, watertight
//! meshes and agreeing material probes. A move the sharp body cannot take
//! keeps main's refusal with the source arena unchanged.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::BTreeMap;

use remus_check::classify::{ClassifyOptions, classify_point};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::journal_ops::{move_faces_journaled, resize_cylindrical_face_journaled};
use remus_operations::measure::solid_volume;
use remus_operations::prepared_move::PreparedFaceMove;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::push_pull::{move_faces, resize_cylindrical_face};
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::journal::{EntityKind, OpId};
use remus_topology::naming::{PersistentRef, Resolution, resolve};
use remus_topology::solid::SolidId;

/// The generator's block-and-boss part, its foot ring chamfered.
#[derive(Clone, Copy, Debug)]
struct Part {
    /// Block corner `(x0, y0)`.
    min: [f64; 2],
    /// Block extents; the block stands on `z = 0`.
    size: [f64; 3],
    /// Boss axis.
    centre: [f64; 2],
    radius: f64,
    /// Boss height (above the block top).
    height: f64,
    /// Foot chamfer setback.
    chamfer: f64,
}

impl Part {
    /// The part with block side `side` (0 `x_min`, 1 `x_max`, 2 `y_min`,
    /// 3 `y_max`) moved `distance` along its outward normal.
    fn moved(mut self, side: usize, distance: f64) -> Self {
        match side {
            0 => {
                self.min[0] -= distance;
                self.size[0] += distance;
            }
            1 => self.size[0] += distance,
            2 => {
                self.min[1] -= distance;
                self.size[1] += distance;
            }
            _ => self.size[1] += distance,
        }
        self
    }

    /// The outward offset of block side `side`, as `side_faces` reads it.
    fn side(&self, side: usize) -> (usize, f64) {
        match side {
            0 => (0, self.min[0]),
            1 => (0, self.min[0] + self.size[0]),
            2 => (1, self.min[1]),
            _ => (1, self.min[1] + self.size[1]),
        }
    }
}

/// Fuse, unify and chamfer the foot ring the way the generator does: the
/// planar bevel first, the walking chamfer when that does not build.
fn build(topo: &mut Topology, part: Part) -> SolidId {
    let block = make_box(topo, part.size[0], part.size[1], part.size[2]).unwrap();
    transform_solid(
        topo,
        block,
        &Mat4::translation(part.min[0], part.min[1], 0.0),
    )
    .unwrap();
    let boss = make_cylinder(topo, part.radius, part.height).unwrap();
    transform_solid(
        topo,
        boss,
        &Mat4::translation(part.centre[0], part.centre[1], 0.0),
    )
    .unwrap();
    let body = remus_operations::compound_ops::fuse_solids(topo, &[block, boss]).unwrap();
    remus_operations::heal::unify_faces_checked(topo, body).unwrap();
    let near = |a: f64, b: f64| (a - b).abs() <= 1e-6;
    let edges: Vec<EdgeId> = explorer::solid_edges(topo, body)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let EdgeCurve::Circle(circle) = topo.edge(edge).unwrap().curve() else {
                return false;
            };
            let c = circle.center();
            near(circle.radius(), part.radius)
                && near(c.x(), part.centre[0])
                && near(c.y(), part.centre[1])
                && near(c.z(), part.size[2])
        })
        .collect();
    assert!(!edges.is_empty(), "the foot ring's edges");
    let snapshot = topo.clone();
    if let Ok((chamfered, _)) =
        remus_operations::blend_ops::planar_chamfer_with_origins(topo, body, &edges, part.chamfer)
        && closed(topo, chamfered)
    {
        return chamfered;
    }
    topo.restore_preserving_handle_slots(&snapshot);
    remus_operations::blend_ops::chamfer_v2(topo, body, &edges, part.chamfer, part.chamfer)
        .unwrap()
        .solid
}

fn closed(topo: &Topology, solid: SolidId) -> bool {
    topo.solid(solid)
        .and_then(|data| topo.shell(data.outer_shell()))
        .is_ok_and(|shell| remus_topology::validation::validate_shell_closed(shell, topo).is_ok())
}

/// The planar faces of `solid` on `axis = level` (`axis` 0 for x, 1 for y).
fn side_faces(topo: &Topology, solid: SolidId, (axis, level): (usize, f64)) -> Vec<FaceId> {
    let faces: Vec<FaceId> = explorer::solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| match topo.face(face).unwrap().surface() {
            FaceSurface::Plane { normal, d } => {
                let along = [normal.x(), normal.y(), normal.z()][axis];
                (along.abs() - normal.length()).abs() < 1e-12 && (d / along - level).abs() < 1e-9
            }
            _ => false,
        })
        .collect();
    assert!(!faces.is_empty(), "a face on axis {axis} = {level}");
    faces
}

/// The boss wall of `solid`.
fn boss_wall(topo: &Topology, solid: SolidId, part: Part) -> FaceId {
    let walls: Vec<FaceId> = explorer::solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(c)
                if (c.radius() - part.radius).abs() < 1e-9)
        })
        .collect();
    assert_eq!(walls.len(), 1, "one boss wall");
    walls[0]
}

/// The faces of `solid` counted by surface type.
fn census(topo: &Topology, solid: SolidId) -> BTreeMap<&'static str, usize> {
    let mut census = BTreeMap::new();
    for face in explorer::solid_faces(topo, solid).unwrap() {
        *census
            .entry(topo.face(face).unwrap().surface().type_tag())
            .or_default() += 1;
    }
    census
}

/// Strict validation and a watertight manifold mesh; the volume.
fn sound(topo: &Topology, solid: SolidId, label: &str) -> f64 {
    let strict = remus_check::validate::validate_solid(
        topo,
        solid,
        &remus_check::validate::ValidateOptions::default(),
    )
    .unwrap();
    assert!(strict.is_valid(), "{label}: {:?}", strict.issues);
    for deflection in [0.05, 0.01] {
        let mesh = tessellate_solid(topo, solid, deflection).unwrap();
        assert_eq!(
            boundary_edge_count(&mesh),
            0,
            "{label}: open at {deflection}"
        );
        assert_eq!(non_manifold_edge_count(&mesh), 0, "{label} at {deflection}");
    }
    solid_volume(topo, solid, 1e-4).unwrap()
}

/// `solid` matches `twin`: census, volume to 1e-9, and material at a
/// lattice of points about the chamfer (each decided on both bodies).
fn assert_matches_twin(topo: &Topology, solid: SolidId, part: Part, label: &str) {
    let volume = sound(topo, solid, label);
    let mut twin_topo = Topology::new();
    let twin = build(&mut twin_topo, part);
    let twin_volume = sound(&twin_topo, twin, &format!("{label} twin"));
    assert!(
        (volume - twin_volume).abs() <= 1e-9 * twin_volume,
        "{label}: volume {volume} vs twin {twin_volume}"
    );
    assert_eq!(census(topo, solid), census(&twin_topo, twin), "{label}");
    let options = ClassifyOptions::default();
    let mut decided = 0;
    let reach = part.radius + 3.0 * part.chamfer;
    // An irrational lattice about the foot ring keeps probes off the
    // boundaries of both bodies.
    for i in 0..9 {
        for j in 0..9 {
            for k in 0..5 {
                let step = |n: i32, count: i32| f64::from(2 * n - count + 1) / f64::from(count);
                let probe = Point3::new(
                    reach.mul_add(step(i, 9), part.centre[0]) + 0.017_32,
                    reach.mul_add(step(j, 9), part.centre[1]) - 0.011_41,
                    (1.5 * part.chamfer).mul_add(step(k, 5), part.size[2]) + 0.003_7,
                );
                let (Ok(edited), Ok(fresh)) = (
                    classify_point(topo, solid, probe, &options),
                    classify_point(&twin_topo, twin, probe, &options),
                ) else {
                    continue;
                };
                assert_eq!(edited, fresh, "{label}: probe {probe:?}");
                decided += 1;
            }
        }
    }
    assert!(decided >= 300, "{label}: only {decided} probes decided");
}

/// Seed 275 (`boss_radius`): an r6 boss on the block's `x_min` edge, foot
/// chamfered 1, shrunk and grown over the generator's ladder.
const SEED_275: Part = Part {
    min: [-29.0, 12.0],
    size: [74.5, 55.5, 29.0],
    centre: [-29.0, 67.5],
    radius: 6.0,
    height: 38.5,
    chamfer: 1.0,
};

/// Seed 935 (`boss_radius`): an r7 boss inside the `y_max` side.
const SEED_935: Part = Part {
    min: [14.0, -22.0],
    size: [35.5, 34.5, 11.5],
    centre: [17.75, 12.5],
    radius: 7.0,
    height: 20.0,
    chamfer: 1.5,
};

/// Seed 203 (`boss_radius`): an r13.5 boss on the block's `x_min` side
/// overhanging `y_max` (the generator's distance oracle cannot read a
/// block corner beside the bevel's spline trace, so it leaves these
/// undecided).
const SEED_203: Part = Part {
    min: [35.0, 26.0],
    size: [77.5, 72.0, 10.5],
    centre: [35.0, 96.0],
    radius: 13.5,
    height: 20.0,
    chamfer: 1.0,
};

/// Seed 112 (`move_face`), foot chamfer only: an r14.25 boss over the
/// block's `x_min`/`y_min` corner.
const SEED_112: Part = Part {
    min: [-0.5, 5.5],
    size: [71.5, 67.0, 34.5],
    centre: [8.0, 12.25],
    radius: 14.25,
    height: 54.5,
    chamfer: 1.5,
};

/// Seed 129 (`move_face`): an r12.75 boss over the block's `y_max` side.
const SEED_129: Part = Part {
    min: [-4.0, -10.0],
    size: [48.5, 55.0, 12.5],
    centre: [0.0, 50.0],
    radius: 12.75,
    height: 24.0,
    chamfer: 1.5,
};

#[test]
fn boss_resizes_through_a_chamfered_foot_match_the_fresh_part() {
    for (name, part, radii) in [
        ("seed 275", SEED_275, &[3.5, 5.0, 5.75, 6.25, 7.25, 9.0][..]),
        (
            "seed 935",
            SEED_935,
            &[4.25, 6.0, 6.75, 7.25, 8.5, 10.5][..],
        ),
        ("seed 203", SEED_203, &[8.0, 11.5, 14.25, 20.25][..]),
    ] {
        for &radius in radii {
            let label = format!("{name} r{radius}");
            let mut topo = Topology::new();
            let body = build(&mut topo, part);
            let wall = boss_wall(&topo, body, part);
            let resized = resize_cylindrical_face(&mut topo, body, wall, radius)
                .unwrap_or_else(|error| panic!("{label}: {error}"));
            assert_matches_twin(&topo, resized, Part { radius, ..part }, &label);
        }
    }
}

/// The journaled resize takes the same route and builds the same body.
#[test]
fn journaled_boss_resize_through_a_chamfered_foot_matches_the_plain_resize() {
    let signature = |topo: &Topology, solid: SolidId| {
        (
            census(topo, solid),
            explorer::solid_entity_counts(topo, solid).unwrap(),
            solid_volume(topo, solid, 1e-4).unwrap().to_bits(),
        )
    };
    for radius in [3.5, 9.0] {
        let mut topo = Topology::new();
        let body = build(&mut topo, SEED_275);
        let wall = boss_wall(&topo, body, SEED_275);
        let plain = resize_cylindrical_face(&mut topo, body, wall, radius).unwrap();

        let mut journaled_topo = Topology::new();
        let body = build(&mut journaled_topo, SEED_275);
        let wall = boss_wall(&journaled_topo, body, SEED_275);
        let journaled =
            resize_cylindrical_face_journaled(&mut journaled_topo, body, wall, radius).unwrap();
        assert_eq!(
            signature(&journaled_topo, journaled.solid),
            signature(&topo, plain),
            "r{radius}"
        );
    }
}

#[test]
fn side_moves_beside_a_chamfered_foot_match_the_fresh_part() {
    for (name, part, side, distances) in [
        ("seed 112", SEED_112, 0, &[-7.25, -1.5, 1.5][..]),
        ("seed 129", SEED_129, 3, &[-5.5, -1.0, 1.0][..]),
    ] {
        for &distance in distances {
            let label = format!("{name} side {side} by {distance}");
            let mut topo = Topology::new();
            let body = build(&mut topo, part);
            let faces = side_faces(&topo, body, part.side(side));
            let moved = move_faces(&mut topo, body, &faces, distance)
                .unwrap_or_else(|error| panic!("{label}: {error}"));
            assert_matches_twin(&topo, moved, part.moved(side, distance), &label);
        }
    }
}

/// Prepared moves (plain and journaled) and the journaled move build what
/// the unprepared move builds.
#[test]
fn prepared_and_journaled_moves_beside_a_chamfered_foot_match_the_plain_move() {
    let distance = -7.25;
    let select = |topo: &mut Topology| {
        let body = build(topo, SEED_112);
        let faces = side_faces(topo, body, SEED_112.side(0));
        (body, faces)
    };
    let signature = |topo: &Topology, solid: SolidId| {
        (
            census(topo, solid),
            explorer::solid_entity_counts(topo, solid).unwrap(),
            solid_volume(topo, solid, 1e-4).unwrap().to_bits(),
        )
    };
    let mut topo = Topology::new();
    let (body, faces) = select(&mut topo);
    let plain = move_faces(&mut topo, body, &faces, distance).unwrap();
    let want = signature(&topo, plain);

    let mut journaled_topo = Topology::new();
    let (body, faces) = select(&mut journaled_topo);
    let journaled = move_faces_journaled(&mut journaled_topo, body, &faces, distance).unwrap();
    assert_eq!(
        signature(&journaled_topo, journaled.solid),
        want,
        "journaled"
    );

    let mut prepared_topo = Topology::new();
    let (body, faces) = select(&mut prepared_topo);
    let mut prepared = PreparedFaceMove::prepare(&prepared_topo, body, &faces).unwrap();
    let solid = prepared
        .move_faces(&mut prepared_topo, distance)
        .unwrap_or_else(|error| panic!("prepared move refused: {error}"))
        .solid;
    assert_eq!(signature(&prepared_topo, solid), want, "prepared");

    let mut prepared_topo = Topology::new();
    let (body, faces) = select(&mut prepared_topo);
    let mut prepared = PreparedFaceMove::prepare(&prepared_topo, body, &faces).unwrap();
    let solid = prepared
        .move_faces_journaled(&mut prepared_topo, distance)
        .unwrap_or_else(|error| panic!("prepared journaled move refused: {error}"))
        .solid;
    assert_eq!(signature(&prepared_topo, solid), want, "prepared journaled");
}

/// Seed 112's side moved out past the boss axis: the sharp body's move is a
/// topology change it cannot take, so the route declines and the planar
/// move's refusal stands, with the source arena unchanged.
#[test]
fn a_move_the_sharp_body_cannot_take_keeps_its_refusal() {
    let mut topo = Topology::new();
    let body = build(&mut topo, SEED_112);
    let faces = side_faces(&topo, body, SEED_112.side(0));
    let image = format!("{:?}", topo.to_image());
    let error = move_faces(&mut topo, body, &faces, 7.25).expect_err("the move refuses");
    let message = error.to_string();
    assert!(
        message.contains("(cone): face is adjacent to selected move boundary edge"),
        "the unsupported-neighbour refusal stands: {message}"
    );
    assert_eq!(
        format!("{:?}", topo.to_image()),
        image,
        "the source is unchanged"
    );
}

/// An entity of `kind` recorded by operation `op` that resolves to `index`.
fn reference_to(topo: &Topology, op: OpId, kind: EntityKind, index: usize) -> PersistentRef {
    (0..usize::MAX)
        .map(|at| PersistentRef::operation_output(op, kind, at))
        .take_while(|reference| !matches!(resolve(topo, reference), Resolution::NoMatch { .. }))
        .find(|reference| {
            matches!(resolve(topo, reference), Resolution::Bound { entity, .. }
                if entity.index == index)
        })
        .unwrap_or_else(|| panic!("operation {op:?} records {kind:?} {index}"))
}

/// The edge of `solid` on the bottom (`z = 0`) of the block side `x = x`,
/// with its vertices at the far corner (`y = y_max`) and at the boss wall.
fn bottom_edge_of_side(topo: &Topology, solid: SolidId, x: f64, y_max: f64) -> [usize; 3] {
    let on = |p: Point3| (p.x() - x).abs() < 1e-9 && p.z().abs() < 1e-9;
    for edge in explorer::solid_edges(topo, solid).unwrap() {
        let data = topo.edge(edge).unwrap();
        let (a, b) = (data.start(), data.end());
        let (pa, pb) = (
            topo.vertex(a).unwrap().point(),
            topo.vertex(b).unwrap().point(),
        );
        if on(pa) && on(pb) {
            let (corner, wall) = if (pa.y() - y_max).abs() < 1e-9 {
                (a, b)
            } else {
                (b, a)
            };
            return [edge.index(), corner.index(), wall.index()];
        }
    }
    panic!("no bottom edge on x = {x}");
}

/// Review of #2159: a journaled move through the neighbour's blend group
/// records edge and vertex history, induced from its face history by face
/// incidence (an edge between two faces the move kept is still that edge;
/// a tie names no source). Seed 112's `x_min` side moved in by 7.25 through
/// the chamfered foot: references to the side's bottom edge, its far corner
/// and its vertex on the boss wall, recorded by an earlier journaled move,
/// resolve to the moved edge and vertices after the plain and the prepared
/// journaled moves.
#[test]
fn a_journaled_group_move_keeps_references_to_the_moved_sides_edges_and_vertices() {
    let part = SEED_112;
    let y_max = part.min[1] + part.size[1];
    for prepared in [false, true] {
        let label = if prepared { "prepared" } else { "plain" };
        let mut topo = Topology::new();
        let body = build(&mut topo, part);
        // Anchor: a journaled move of the far `x_max` side records every
        // edge and vertex of the body.
        let far = side_faces(&topo, body, part.side(1));
        let anchor = move_faces_journaled(&mut topo, body, &far, 0.25).unwrap();
        let anchored = part.moved(1, 0.25);
        let before = bottom_edge_of_side(&topo, anchor.solid, part.min[0], y_max);
        let references = [
            reference_to(&topo, anchor.op, EntityKind::Edge, before[0]),
            reference_to(&topo, anchor.op, EntityKind::Vertex, before[1]),
            reference_to(&topo, anchor.op, EntityKind::Vertex, before[2]),
        ];

        let distance = -7.25;
        let faces = side_faces(&topo, anchor.solid, anchored.side(0));
        let moved = if prepared {
            PreparedFaceMove::prepare(&topo, anchor.solid, &faces)
                .unwrap()
                .move_faces_journaled(&mut topo, distance)
                .unwrap_or_else(|error| panic!("{label}: {error}"))
        } else {
            move_faces_journaled(&mut topo, anchor.solid, &faces, distance)
                .unwrap_or_else(|error| panic!("{label}: {error}"))
        };
        let result = anchored.moved(0, distance);
        assert_matches_twin(&topo, moved.solid, result, label);
        let after = bottom_edge_of_side(&topo, moved.solid, result.min[0], y_max);
        for ((reference, index), what) in
            references
                .iter()
                .zip(after)
                .zip(["bottom edge", "far corner", "vertex on the wall"])
        {
            match resolve(&topo, reference) {
                Resolution::Bound { entity, .. } => {
                    assert_eq!(entity.index, index, "{label}: {what}");
                }
                other => panic!("{label}: the reference to the {what}: {other:?}"),
            }
        }
    }
}
