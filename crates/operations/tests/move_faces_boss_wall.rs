//! A boss's cylindrical wall moved along its outward normal, through every
//! `move_faces` entry point.
//!
//! The move used to refuse every wall that is not a bore's
//! (`radial_move_outward_wall`). A full-turn outward wall between two
//! circles square to its axis now goes to radius `r + distance`, keeping
//! every face, edge and vertex, so the routes that return a history build
//! it too. Results are held to closed-form volumes and areas, both
//! validators, a closed mesh, the source's face, edge and vertex counts and
//! ray-cast probes, at three scales and three placements. Moves that take
//! the wall to its axis, or into anything beside it, refuse with the arena
//! as it was.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

mod face_move_support;

use face_move_support::{Part, SCALES, block, placements, post};
use remus_math::mat::Mat4;
use remus_offset::{OffsetError, UnsupportedMoveCause};
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::journal_ops::{move_faces_journaled, solid_entity_keys};
use remus_operations::prepared_move::PreparedFaceMove;
use remus_operations::push_pull::{move_faces, move_faces_with_evolution};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;
use std::f64::consts::PI;

type Build = fn(&mut Topology, f64) -> SolidId;

fn with(topo: &mut Topology, op: BooleanOp, body: SolidId, tool: SolidId) -> SolidId {
    boolean(topo, op, body, tool).expect("the fixture's boolean")
}

/// A cylinder of radius 3, 5 high.
fn bare(topo: &mut Topology, s: f64) -> SolidId {
    post(topo, s, [0.0; 3], 3.0, 5.0)
}

/// The cylinder with a bore of radius 1 along its axis.
fn tube(topo: &mut Topology, s: f64) -> SolidId {
    let body = bare(topo, s);
    let tool = post(topo, s, [0.0, 0.0, -1.0], 1.0, 7.0);
    with(topo, BooleanOp::Cut, body, tool)
}

/// A shaft of radius 5 up to `z = 5` and radius 3 up to `z = 10`.
fn shaft(topo: &mut Topology, s: f64) -> SolidId {
    let body = post(topo, s, [0.0; 3], 5.0, 5.0);
    let step = post(topo, s, [0.0, 0.0, 5.0], 3.0, 5.0);
    with(topo, BooleanOp::Fuse, body, step)
}

/// A 20 × 20 × 4 plate with a boss of radius 3, 5 high, its axis 8 from the
/// plate's nearest side.
fn plate(topo: &mut Topology, s: f64) -> SolidId {
    let body = block(topo, s, [0.0; 3], [20.0, 20.0, 4.0]);
    let boss = post(topo, s, [10.0, 8.0, 4.0], 3.0, 5.0);
    with(topo, BooleanOp::Fuse, body, boss)
}

/// The plate with a second boss of radius 2, its axis 6 from the first's.
fn two_bosses(topo: &mut Topology, s: f64) -> SolidId {
    let body = plate(topo, s);
    let second = post(topo, s, [16.0, 8.0, 4.0], 2.0, 3.0);
    with(topo, BooleanOp::Fuse, body, second)
}

/// The plate with a bore of radius 1 through it, its axis 6 from the boss's.
fn bored_plate(topo: &mut Topology, s: f64) -> SolidId {
    let body = plate(topo, s);
    let bore = post(topo, s, [16.0, 8.0, -1.0], 1.0, 6.0);
    with(topo, BooleanOp::Cut, body, bore)
}

/// The cylinder with a sealed 2 × 2 × 2 cavity on its axis.
fn hollow(topo: &mut Topology, s: f64) -> SolidId {
    let body = bare(topo, s);
    let tool = block(topo, s, [-1.0, -1.0, 1.0], [1.0, 1.0, 3.0]);
    with(topo, BooleanOp::Cut, body, tool)
}

/// The cylinder drilled across.
fn cross_drilled(topo: &mut Topology, s: f64) -> SolidId {
    let body = bare(topo, s);
    let tool = post(topo, s, [0.0; 3], 1.0, 10.0);
    let across =
        Mat4::translation(-5.0 * s, 0.0, 2.5 * s) * Mat4::rotation_y(std::f64::consts::FRAC_PI_2);
    transform_solid(topo, tool, &across).unwrap();
    with(topo, BooleanOp::Cut, body, tool)
}

/// The boss of radius `from` goes to radius `to`, at every scale and
/// placement, to the stated volume and area.
fn builds(
    name: &str,
    build: Build,
    (from, to): (f64, f64),
    volume: f64,
    area: f64,
    inside: &[[f64; 3]],
    outside: &[[f64; 3]],
) {
    for scale in SCALES {
        for place in placements(scale) {
            let mut part = Part::new(name, scale, place, build);
            let wall = part.wall(from);
            let census = part.census(part.solid);
            let result = move_faces(&mut part.topo, part.solid, &[wall], (to - from) * scale)
                .unwrap_or_else(|error| panic!("{} to {to}: {error}", part.label));
            assert_eq!(part.census(result), census, "{} to {to}", part.label);
            part.assert_body(result, volume, area, inside, outside);
            // The source still has its own wall.
            assert_eq!(part.wall(from), wall, "{}", part.label);
        }
    }
}

#[test]
fn a_bare_cylinder_and_a_tube_change_radius() {
    for to in [4.0, 2.0, 0.5, 30.0] {
        builds(
            "a cylinder",
            bare,
            (3.0, to),
            PI * to * to * 5.0,
            2.0 * PI * to * (to + 5.0),
            &[[0.9 * to, 0.0, 2.5]],
            &[[1.1 * to, 0.0, 2.5]],
        );
    }
    for to in [4.0, 1.5] {
        builds(
            "a tube",
            tube,
            (3.0, to),
            PI * (to * to - 1.0) * 5.0,
            2.0 * PI * (to * to - 1.0) + 2.0 * PI * (to + 1.0) * 5.0,
            &[[0.95 * to, 0.0, 2.5]],
            &[[1.05 * to, 0.0, 2.5], [0.0, 0.0, 2.5]],
        );
    }
}

#[test]
fn a_boss_on_a_plate_changes_radius() {
    for to in [4.0, 2.0, 7.5] {
        builds(
            "a boss on a plate",
            plate,
            (3.0, to),
            1600.0 + PI * to * to * 5.0,
            1120.0 + 2.0 * PI * to * 5.0,
            &[[10.0 + 0.9 * to, 8.0, 6.0], [1.0, 1.0, 2.0]],
            &[[10.0 + 1.05 * to, 8.0, 6.0]],
        );
    }
}

/// Either step of a shaft, whose shoulder rings the other.
#[test]
fn either_step_of_a_shaft_changes_radius() {
    for to in [4.0, 2.0] {
        builds(
            "the smaller step",
            shaft,
            (3.0, to),
            PI * (25.0 + to * to) * 5.0,
            2.0 * PI * 25.0 + 2.0 * PI * (5.0 + to) * 5.0,
            &[[0.9 * to, 0.0, 7.0], [4.9, 0.0, 2.0]],
            &[[1.1 * to, 0.0, 7.0]],
        );
    }
    for to in [7.0, 4.0] {
        builds(
            "the larger step",
            shaft,
            (5.0, to),
            PI * (to * to + 9.0) * 5.0,
            2.0 * PI * to * to + 2.0 * PI * (to + 3.0) * 5.0,
            &[[0.95 * to, 0.0, 2.0], [2.9, 0.0, 7.0]],
            &[[1.05 * to, 0.0, 2.0], [3.1, 0.0, 7.0]],
        );
    }
}

/// Up to a neighbour, a bore or a sealed cavity, never into it.
#[test]
fn a_boss_changes_radius_beside_its_neighbours() {
    builds(
        "beside a second boss",
        two_bosses,
        (3.0, 3.9),
        1600.0 + PI * (3.9 * 3.9 * 5.0 + 12.0),
        1120.0 + 2.0 * PI * (3.9 * 5.0 + 6.0),
        &[[13.8, 8.0, 6.0], [14.1, 8.0, 5.0]],
        &[[13.95, 8.0, 5.0]],
    );
    builds(
        "round a sealed cavity",
        hollow,
        (3.0, 2.0),
        PI * 20.0 - 8.0,
        PI * 28.0 + 24.0,
        &[[1.5, 0.0, 2.0]],
        &[[0.0, 0.0, 2.0], [2.1, 0.0, 2.0]],
    );
}

/// The wall on its axis, past it, or thinner than the tolerance is a typed
/// limit; into anything beside it, over the plate's side or up to the other
/// step's rim refuses. The arena is as it was.
#[test]
fn a_boss_never_collapses_or_runs_into_anything() {
    let collapses = [-3.0, -3.0 + 5e-8, -4.0, -1e6];
    for place in placements(1.0) {
        for distance in collapses {
            for build in [bare as Build, plate, tube] {
                let mut part = Part::new("a boss to nothing", 1.0, place, build);
                let wall = part.wall(3.0);
                let error = part.refuses(|topo, solid| move_faces(topo, solid, &[wall], distance));
                assert!(
                    matches!(
                        &error,
                        OperationsError::Offset(OffsetError::TopologyChange { face, .. })
                            if *face == Some(wall)
                    ) && error.to_string().contains("collapses the boss"),
                    "{} {distance}: {error}",
                    part.label
                );
            }
        }
        let cases: [(&str, Build, f64, &[f64]); 6] = [
            ("onto its bore", tube, 3.0, &[-2.0, -2.5]),
            (
                "over the plate's side",
                plate,
                3.0,
                &[5.0, 5.0 + 1e-6, 6.0, 20.0],
            ),
            ("into a second boss", two_bosses, 3.0, &[1.0, 1.5, 9.0]),
            ("over a bore", bored_plate, 3.0, &[2.0, 2.5]),
            ("up to the larger step", shaft, 3.0, &[2.0, 3.0]),
            ("down to the smaller step", shaft, 5.0, &[-2.0, -3.0]),
        ];
        for (name, build, radius, distances) in cases {
            for &distance in distances {
                let mut part = Part::new(name, 1.0, place, build);
                let wall = part.wall(radius);
                part.refuses(|topo, solid| move_faces(topo, solid, &[wall], distance));
            }
        }
        for distance in [-1.7, -2.2] {
            let mut part = Part::new("into a cavity", 1.0, place, hollow);
            let wall = part.wall(3.0);
            part.refuses(|topo, solid| move_faces(topo, solid, &[wall], distance));
        }
        for distance in [f64::NAN, f64::INFINITY, 0.0] {
            let mut part = Part::new("no distance", 1.0, place, bare);
            let wall = part.wall(3.0);
            part.refuses(|topo, solid| move_faces(topo, solid, &[wall], distance));
        }
    }
}

/// So far out that the wall's rebuild fails its own checks: every route
/// refuses, and none retires a handle slot, so the next vertex gets the
/// handle it would have had without the edit. The rebuild once ran in the
/// caller's arena.
#[test]
fn a_boss_that_does_not_rebuild_leaves_no_slots() {
    let (_, turned) = placements(1.0)[1];
    let place = (
        "turned, very far out",
        Mat4::translation(1e9, -8e8, 6e8) * turned,
    );
    for distance in [50.0, -50.0, 100.0] {
        let mut part = Part::new("a boss very far out", 100.0, place, plate);
        let wall = part.wall(3.0);
        part.refuses(|topo, solid| move_faces(topo, solid, &[wall], distance));
        part.refuses(|topo, solid| move_faces_with_evolution(topo, solid, &[wall], distance));
        part.refuses(|topo, solid| move_faces_journaled(topo, solid, &[wall], distance));
        part.refuses(|topo, solid| {
            remus_operations::multi_move::move_faces_multi(topo, solid, &[wall], &[distance])
        });
        let mut prepared = PreparedFaceMove::prepare(&part.topo, part.solid, &[wall]).unwrap();
        part.refuses(|topo, _| prepared.move_faces(topo, distance));
        let FaceSurface::Cylinder(cylinder) = part.topo.face(wall).unwrap().surface().clone()
        else {
            panic!("a cylinder");
        };
        let wider = remus_math::surfaces::CylindricalSurface::with_ref_dir(
            cylinder.origin(),
            cylinder.axis(),
            cylinder.radius() + distance,
            cylinder.x_axis(),
        )
        .unwrap();
        part.refuses(|topo, solid| {
            remus_operations::replace_surface::replace_surface(
                topo,
                solid,
                wall,
                FaceSurface::Cylinder(wider),
            )
        });
    }
}

/// An outward wall that is not a full turn between two circles keeps the
/// typed refusal.
#[test]
fn a_wall_with_a_hole_or_a_partial_turn_keeps_its_refusal() {
    // A quarter of the cylinder.
    let quarter: Build = |topo, s| {
        let body = bare(topo, s);
        let tool = block(topo, s, [0.0, 0.0, -1.0], [4.0, 4.0, 6.0]);
        with(topo, BooleanOp::Intersect, body, tool)
    };
    for (name, build) in [
        ("cross-drilled", cross_drilled as Build),
        ("a quarter", quarter),
    ] {
        for distance in [0.5, -0.5] {
            let mut part = Part::new(name, 1.0, placements(1.0)[0], build);
            let wall = part.wall(3.0);
            let error = part.refuses(|topo, solid| move_faces(topo, solid, &[wall], distance));
            assert!(
                matches!(
                    &error,
                    OperationsError::Offset(OffsetError::UnsupportedMoveFace {
                        cause: UnsupportedMoveCause::RadialMoveOutwardWall,
                        ..
                    })
                ),
                "{name} {distance}: {error}"
            );
        }
    }
}

/// The face, edge and vertex maps are one to one, so the evolution,
/// journaled and prepared routes build the same body, each entity with its
/// own image, and a second move carries on from the first.
#[test]
fn every_route_with_a_history_builds_the_boss() {
    for place in placements(1.0) {
        let mut part = Part::new("a boss's history", 1.0, place, plate);
        let wall = part.wall(3.0);
        let volume = 1600.0 + PI * 80.0;
        let area = 1120.0 + PI * 40.0;
        let faces = part.census(part.solid).0;

        let moved = move_faces_with_evolution(&mut part.topo, part.solid, &[wall], 1.0).unwrap();
        part.assert_body(moved.solid, volume, area, &[], &[]);
        assert!(moved.evolution.unresolved.is_empty());
        assert!(moved.evolution.generated.is_empty());
        assert!(moved.evolution.deleted.is_empty());
        assert_eq!(moved.evolution.modified.len(), faces);
        assert!(moved.evolution.modified.values().all(|to| to.len() == 1));

        let mut prepared = PreparedFaceMove::prepare(&part.topo, part.solid, &[wall]).unwrap();
        let again = prepared.move_faces(&mut part.topo, 1.0).unwrap();
        part.assert_body(again.solid, volume, area, &[], &[]);

        let journaled = move_faces_journaled(&mut part.topo, part.solid, &[wall], 1.0).unwrap();
        part.assert_body(journaled.solid, volume, area, &[], &[]);
        assert_eq!(
            solid_entity_keys(&part.topo, journaled.solid)
                .unwrap()
                .len(),
            solid_entity_keys(&part.topo, part.solid).unwrap().len()
        );

        // Refused alike on every route.
        part.refuses(|topo, solid| move_faces_with_evolution(topo, solid, &[wall], 6.0));
        part.refuses(|topo, solid| move_faces_journaled(topo, solid, &[wall], 6.0));
        part.refuses(|topo, _| prepared.move_faces(topo, 6.0));

        // Back again from the moved body.
        let grown = part.wall_of(moved.solid, 4.0);
        let back = move_faces(&mut part.topo, moved.solid, &[grown], -1.0).unwrap();
        part.assert_body(back, 1600.0 + PI * 45.0, 1120.0 + PI * 30.0, &[], &[]);
        assert!(matches!(
            part.topo.face(part.wall_of(back, 3.0)).unwrap().surface(),
            FaceSurface::Cylinder(_)
        ));
    }
}
