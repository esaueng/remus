//! Cavity shells against the outer shell they must lie in: a box whose
//! void lies 30 beside it, enclosed, flush and crossing voids, placements far
//! out and turned, several voids at once, and the readings left open.
#![allow(clippy::unwrap_used, clippy::expect_used)]

use remus_math::mat::Mat4;
use remus_topology::Topology;
use remus_topology::face::FaceId;
use remus_topology::shell::{Shell, ShellId};
use remus_topology::solid::{Solid, SolidId};

use crate::primitives::{make_box, make_cylinder, make_sphere};
use crate::transform::transform_solid;
use crate::validate::{Severity, ValidationReport, validate_solid};

/// A box of the given size placed by `placement`.
fn placed_box(topo: &mut Topology, size: [f64; 3], placement: &Mat4) -> SolidId {
    let solid = make_box(topo, size[0], size[1], size[2]).unwrap();
    transform_solid(topo, solid, placement).unwrap();
    solid
}

/// A cavity shell bounding the solid's material: reversed copies of its faces.
fn cavity_of(topo: &mut Topology, solid: SolidId) -> ShellId {
    let faces: Vec<FaceId> = remus_topology::explorer::solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .map(|face| {
            let mut copy = topo.face(face).unwrap().clone();
            copy.set_reversed(!copy.is_reversed());
            topo.add_face(copy)
        })
        .collect();
    topo.add_shell(Shell::new(faces).unwrap())
}

fn with_cavities(topo: &mut Topology, outer: SolidId, cavities: Vec<ShellId>) -> SolidId {
    let shell = topo.solid(outer).unwrap().outer_shell();
    topo.add_solid(Solid::new(shell, cavities))
}

fn outside_issues(report: &ValidationReport) -> Vec<&str> {
    report
        .issues
        .iter()
        .filter(|i| i.description.contains("lies outside the outer shell"))
        .inspect(|i| assert_eq!(i.severity, Severity::Error))
        .map(|i| i.description.as_str())
        .collect()
}

fn translation(x: f64, y: f64, z: f64) -> Mat4 {
    Mat4::translation(x, y, z)
}

/// The placements each layout is read at: as built, far out, and turned.
fn placements() -> Vec<Mat4> {
    vec![
        translation(0.0, 0.0, 0.0),
        translation(1e6, -2e5, 3e5),
        translation(-40.0, 7.0, 1e3) * Mat4::rotation_z(0.7) * Mat4::rotation_x(-0.3),
        translation(2.5e5, 2.5e5, -2.5e5) * Mat4::rotation_y(1.1),
    ]
}

/// Two individually valid boxes are separated by a gap of 30. Only strict
/// validation checks that the inner shell belongs inside the outer one.
#[test]
fn a_void_beside_its_box_is_an_error() {
    for placement in placements() {
        let mut topo = Topology::new();
        let outer = placed_box(&mut topo, [10.0, 20.0, 30.0], &placement);
        let void = placed_box(
            &mut topo,
            [10.0, 20.0, 30.0],
            &(placement * translation(40.0, 0.0, 0.0)),
        );
        let cavity = cavity_of(&mut topo, void);
        let solid = with_cavities(&mut topo, outer, vec![cavity]);
        let relaxed = crate::validate::validate_solid_relaxed(&topo, solid).unwrap();
        assert!(relaxed.is_valid(), "{:?}", relaxed.issues);
        let report = validate_solid(&topo, solid).unwrap();
        assert!(!report.is_valid(), "{:?}", report.issues);
        let outside = outside_issues(&report);
        assert_eq!(outside.len(), 1, "{:?}", report.issues);
        assert_eq!(report.error_count(), 1, "{:?}", report.issues);
        assert!(outside[0].contains(&format!("cavity shell {}", cavity.index())));
    }
}

/// An enclosed void, one flush with the wall, one a hair (under the linear
/// tolerance) past it: none is outside.
#[test]
fn enclosed_and_flush_voids_are_not_outside() {
    for placement in placements() {
        for (corner, size, enclosed) in [
            ([1.0, 1.0, 1.0], [2.0, 2.0, 2.0], true),
            ([0.0, 1.0, 1.0], [2.0, 2.0, 2.0], false),
            ([1.0, 1.0, 2.0], [2.0, 2.0, 2.0 + 5e-8], false),
        ] {
            let mut topo = Topology::new();
            let outer = placed_box(&mut topo, [4.0, 4.0, 4.0], &placement);
            let void = placed_box(
                &mut topo,
                size,
                &(placement * translation(corner[0], corner[1], corner[2])),
            );
            let cavity = cavity_of(&mut topo, void);
            let solid = with_cavities(&mut topo, outer, vec![cavity]);
            let report = validate_solid(&topo, solid).unwrap();
            assert!(outside_issues(&report).is_empty(), "{:?}", report.issues);
            if enclosed {
                assert!(report.is_valid(), "{:?}", report.issues);
            }
        }
    }
}

/// A void crossing the wall by 0.5, and one 1e-5 past it: both outside, as
/// built and far out. Turned, the outer shell's axis-aligned box reaches past
/// the turned wall, so the 1e-5 crossing lies inside it and is left unread,
/// while the 0.5 crossing still passes it.
#[test]
fn a_void_through_the_wall_is_an_error() {
    let turned = translation(-40.0, 7.0, 1e3) * Mat4::rotation_z(0.7) * Mat4::rotation_x(-0.3);
    let cases = [
        (translation(0.0, 0.0, 0.0), 0.5, 1),
        (translation(0.0, 0.0, 0.0), 1e-5, 1),
        (translation(1e6, -2e5, 3e5), 0.5, 1),
        (translation(1e6, -2e5, 3e5), 1e-5, 1),
        (turned, 0.5, 1),
        (turned, 1e-5, 0),
    ];
    for (placement, past, expected) in cases {
        let mut topo = Topology::new();
        let outer = placed_box(&mut topo, [4.0, 4.0, 4.0], &placement);
        let void = placed_box(
            &mut topo,
            [2.0, 2.0, 2.0 + past],
            &(placement * translation(1.0, 1.0, 2.0)),
        );
        let cavity = cavity_of(&mut topo, void);
        let solid = with_cavities(&mut topo, outer, vec![cavity]);
        let report = validate_solid(&topo, solid).unwrap();
        assert_eq!(
            outside_issues(&report).len(),
            expected,
            "{past}: {:?}",
            report.issues
        );
    }
}

/// Three voids, the middle one outside: exactly that one is named.
#[test]
fn only_the_void_outside_is_named() {
    let mut topo = Topology::new();
    let outer = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
    let a = placed_box(&mut topo, [2.0, 2.0, 2.0], &translation(1.0, 1.0, 1.0));
    let b = placed_box(&mut topo, [2.0, 2.0, 2.0], &translation(1.0, 1.0, 20.0));
    let c = placed_box(&mut topo, [2.0, 2.0, 2.0], &translation(6.0, 6.0, 6.0));
    let cavities = vec![
        cavity_of(&mut topo, a),
        cavity_of(&mut topo, b),
        cavity_of(&mut topo, c),
    ];
    let outside_shell = cavities[1];
    let solid = with_cavities(&mut topo, outer, cavities);
    let report = validate_solid(&topo, solid).unwrap();
    let outside = outside_issues(&report);
    assert_eq!(outside.len(), 1, "{:?}", report.issues);
    assert!(outside[0].contains(&format!("cavity shell {}", outside_shell.index())));
}

/// A sphere bounds its region by its carrier: a void beside it is outside,
/// one inside it is not.
#[test]
fn a_sphere_reads_its_voids() {
    for (corner, outside) in [([-1.0, -1.0, -1.0], false), ([20.0, 0.0, 0.0], true)] {
        let mut topo = Topology::new();
        let outer = make_sphere(&mut topo, 5.0, 16).unwrap();
        let void = placed_box(
            &mut topo,
            [2.0, 2.0, 2.0],
            &translation(corner[0], corner[1], corner[2]),
        );
        let cavity = cavity_of(&mut topo, void);
        let solid = with_cavities(&mut topo, outer, vec![cavity]);
        let report = validate_solid(&topo, solid).unwrap();
        assert_eq!(
            outside_issues(&report).len(),
            usize::from(outside),
            "{:?}",
            report.issues
        );
    }
}

/// The readings left open: a cylinder's wall has no certain bound from its
/// edges, so a void beside it is not proven outside; a void in the notch of
/// an L-shaped part lies inside the part's box and is not proven outside.
#[test]
fn unresolved_layouts_are_left_unread() {
    let mut topo = Topology::new();
    let outer = make_cylinder(&mut topo, 5.0, 10.0).unwrap();
    let void = placed_box(&mut topo, [2.0, 2.0, 2.0], &translation(30.0, 0.0, 0.0));
    let cavity = cavity_of(&mut topo, void);
    let solid = with_cavities(&mut topo, outer, vec![cavity]);
    let report = validate_solid(&topo, solid).unwrap();
    assert!(outside_issues(&report).is_empty(), "{:?}", report.issues);

    let mut topo = Topology::new();
    let foot = make_box(&mut topo, 10.0, 10.0, 2.0).unwrap();
    let post = placed_box(&mut topo, [2.0, 10.0, 10.0], &translation(0.0, 0.0, 0.0));
    let l =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Fuse, foot, post).unwrap();
    let void = placed_box(&mut topo, [2.0, 2.0, 2.0], &translation(6.0, 4.0, 6.0));
    let cavity = cavity_of(&mut topo, void);
    let solid = with_cavities(&mut topo, l, vec![cavity]);
    let report = validate_solid(&topo, solid).unwrap();
    assert!(outside_issues(&report).is_empty(), "{:?}", report.issues);
}

/// The closed torus carries a seam vertex even though it has only one face.
#[test]
fn closed_torus_cavity_uses_its_seam_vertex() {
    for (x, outside) in [(0.0, false), (25.0, true)] {
        let mut topo = Topology::new();
        let outer = make_sphere(&mut topo, 10.0, 16).unwrap();
        let torus = crate::primitives::make_torus(&mut topo, 3.0, 1.0, 16).unwrap();
        transform_solid(&mut topo, torus, &translation(x, 0., 0.)).unwrap();
        let cavity = cavity_of(&mut topo, torus);
        let solid = with_cavities(&mut topo, outer, vec![cavity]);
        let report = validate_solid(&topo, solid).unwrap();
        assert_eq!(
            outside_issues(&report).len(),
            usize::from(outside),
            "{:?}",
            report.issues
        );
    }
}
