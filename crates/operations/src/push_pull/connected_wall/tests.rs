//! Connected walls and pipe tees on both #2456 fixtures, natively built tees
//! of every radius order (exterior and bore), and the walls and bodies the
//! recognizer must leave unrecognized: blends, unrelated coaxial walls,
//! blind bores and unsupported axes.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::FRAC_PI_2;

use remus_math::mat::Mat4;

use super::*;
use crate::boolean::{BooleanOp, boolean};
use crate::primitives::{make_box, make_cylinder};
use crate::transform::transform_solid;

/// The two #2456 fixtures: the Remus export and the closed-form file.
const FIXTURES: [(&str, &str); 2] = [
    (
        "remus export",
        include_str!("../../../../io/tests/data/pipe-tee.step"),
    ),
    (
        "independent",
        include_str!("../../../../io/tests/data/pipe-tee-independent.step"),
    ),
];

const OUTER: f64 = 15.0;
const BORE: f64 = 12.0;

fn load(text: &str) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let read = remus_io::step::read_step_structure(text, &mut topo).unwrap();
    assert_eq!(read.solids.len(), 1);
    (topo, read.solids[0])
}

/// The cylindrical faces of `solid` of `radius` whose axis is along `axis`.
fn cylinder_faces(topo: &Topology, solid: SolidId, radius: f64, axis: Vec3) -> Vec<FaceId> {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| match topo.face(face).unwrap().surface() {
            FaceSurface::Cylinder(cylinder) => {
                (cylinder.radius() - radius).abs() < 1e-9
                    && cylinder.axis().cross(axis).length() < 1e-9
            }
            _ => false,
        })
        .collect()
}

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

/// Every edge of the wall's faces is a seam or exactly one contact, and no
/// edge is both.
fn assert_partition(topo: &Topology, wall: &ConnectedWall, label: &str) {
    let mut used = BTreeSet::new();
    for &face in &wall.faces {
        let data = topo.face(face).unwrap();
        for wire in std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied()) {
            for oriented in topo.wire(wire).unwrap().edges() {
                used.insert(oriented.edge());
            }
        }
    }
    let mut sorted: Vec<EdgeId> = wall.seams.clone();
    for contact in wall.caps.iter().chain(&wall.sides).chain(&wall.crossings) {
        assert!(
            wall.faces.contains(&contact.wall_face),
            "{label}: contact face"
        );
        assert!(
            !wall.faces.contains(&contact.neighbour),
            "{label}: contact neighbour"
        );
        sorted.push(contact.edge);
    }
    let count = sorted.len();
    let sorted: BTreeSet<EdgeId> = sorted.into_iter().collect();
    assert_eq!(sorted.len(), count, "{label}: an edge sorted twice");
    assert_eq!(sorted, used, "{label}: edges sorted");
}

/// The point halfway along `edge`'s parameter range.
fn edge_middle(topo: &Topology, edge: EdgeId) -> Point3 {
    let data = topo.edge(edge).unwrap();
    let start = topo.vertex(data.start()).unwrap().point();
    let end = topo.vertex(data.end()).unwrap().point();
    let (t0, t1) = data.domain_with_endpoints(start, end);
    data.curve()
        .evaluate_with_endpoints(0.5 * (t0 + t1), start, end)
}

/// The chains walk their edges end to end, cover the crossing edges once,
/// and hold the tee's facts every reading agrees on.
fn assert_chains(topo: &Topology, tee: &PipeTee, label: &str) {
    let mut covered = BTreeSet::new();
    for chain in &tee.chains {
        let mut at = None;
        for oriented in &chain.edges {
            assert!(
                covered.insert(oriented.edge()),
                "{label}: edge chained twice"
            );
            let data = topo.edge(oriented.edge()).unwrap();
            let (from, to) = if oriented.is_forward() {
                (data.start(), data.end())
            } else {
                (data.end(), data.start())
            };
            if let Some(at) = at {
                assert_eq!(at, from, "{label}: chain breaks");
            }
            at = Some(to);
        }
        let first = chain.edges.first().unwrap();
        let first_data = topo.edge(first.edge()).unwrap();
        let start = if first.is_forward() {
            first_data.start()
        } else {
            first_data.end()
        };
        match chain.ends {
            Some(ends) => assert_eq!(ends, (start, at.unwrap()), "{label}: chain ends"),
            None => assert_eq!(start, at.unwrap(), "{label}: closed chain"),
        }
    }
    let crossings: BTreeSet<EdgeId> = tee.run.crossings.iter().map(|c| c.edge).collect();
    let branch: BTreeSet<EdgeId> = tee.branch.crossings.iter().map(|c| c.edge).collect();
    assert_eq!(covered, crossings, "{label}: chains cover the crossings");
    assert_eq!(branch, crossings, "{label}: both walls share the crossings");
    assert_eq!(tee.concavity, tee.run.concavity, "{label}");
    assert_eq!(tee.concavity, tee.branch.concavity, "{label}");
    assert!(
        tee.centre.x().abs() < 1e-9,
        "{label}: centre {:?}",
        tee.centre
    );
    assert!(
        tee.centre.y().abs() < 1e-9,
        "{label}: centre {:?}",
        tee.centre
    );
    assert!(
        tee.centre.z().abs() < 1e-9,
        "{label}: centre {:?}",
        tee.centre
    );
    assert!((tee.branch_direction - Z).length() < 1e-12, "{label}");
}

#[test]
fn fixture_walls_gather_every_patch() {
    // (seams, caps, crossings) of the run's and the branch's wall, outer and
    // bore alike: the Remus export splits each end circle in four and each
    // half-ellipse at its apex; the closed-form file splits the end circles
    // in three and one half-ellipse at its apex.
    for ((label, text), run_counts, branch_counts) in [
        (FIXTURES[0], (5, 8, 4), (1, 1, 4)),
        (FIXTURES[1], (5, 6, 3), (1, 1, 3)),
    ] {
        let (topo, solid) = load(text);
        for (radius, concavity) in [(OUTER, Concavity::Boss), (BORE, Concavity::Hole)] {
            for (axis, patches, counts) in [(X, 4, run_counts), (Z, 1, branch_counts)] {
                let faces = cylinder_faces(&topo, solid, radius, axis);
                assert_eq!(faces.len(), patches, "{label} r{radius}");
                for &face in &faces {
                    let wall = connected_wall(&topo, solid, face).unwrap().unwrap();
                    let case = format!("{label} r{radius} face {}", face.index());
                    assert_eq!(wall.faces, faces, "{case}: the wall is every patch");
                    assert_eq!(wall.concavity, concavity, "{case}");
                    assert!((wall.cylinder.radius() - radius).abs() < 1e-12, "{case}");
                    assert_eq!(
                        (wall.seams.len(), wall.caps.len(), wall.crossings.len()),
                        counts,
                        "{case}: seams, caps, crossings"
                    );
                    assert!(wall.sides.is_empty(), "{case}: no sides");
                    assert_partition(&topo, &wall, &case);
                }
            }
        }
    }
}

#[test]
fn fixture_tees_are_equal_with_both_tangent_junctions() {
    for (label, text) in FIXTURES {
        let (topo, solid) = load(text);
        for (radius, concavity) in [(OUTER, Concavity::Boss), (BORE, Concavity::Hole)] {
            let run = cylinder_faces(&topo, solid, radius, X);
            let branch = cylinder_faces(&topo, solid, radius, Z);
            let mut readings = Vec::new();
            for (faces, selected) in [(&run, TeePipe::Run), (&branch, TeePipe::Branch)] {
                for &face in faces {
                    let case = format!("{label} r{radius} face {}", face.index());
                    let tee = pipe_tee(&topo, solid, face).unwrap().unwrap();
                    assert_eq!(tee.selected, selected, "{case}");
                    assert!(tee.wall(selected).faces.contains(&face), "{case}");
                    assert_eq!(tee.concavity, concavity, "{case}");
                    assert_eq!(tee.order, RadiusOrder::Equal, "{case}");
                    assert_eq!(tee.foot, BranchFoot::Junctions, "{case}");
                    assert_eq!(&tee.run.faces, &run, "{case}");
                    assert_eq!(&tee.branch.faces, &branch, "{case}");
                    assert_chains(&topo, &tee, &case);

                    // The junctions are the vertices at (0, ∓r, 0), and they
                    // split the crossing into its halves at x < 0 and x > 0.
                    let points: Vec<Point3> = tee
                        .junctions
                        .iter()
                        .map(|&v| topo.vertex(v).unwrap().point())
                        .collect();
                    assert_eq!(points.len(), 2, "{case}");
                    let mut ys: Vec<f64> = points.iter().map(|p| p.y()).collect();
                    ys.sort_by(f64::total_cmp);
                    assert!((ys[0] + radius).abs() < 1e-9 && (ys[1] - radius).abs() < 1e-9);
                    assert!(
                        points
                            .iter()
                            .all(|p| p.x().abs() < 1e-9 && p.z().abs() < 1e-9)
                    );
                    assert_eq!(tee.chains.len(), 2, "{case}");
                    let sides: Vec<f64> = tee
                        .chains
                        .iter()
                        .map(|chain| {
                            let xs: Vec<f64> = chain
                                .edges
                                .iter()
                                .map(|e| edge_middle(&topo, e.edge()).x())
                                .collect();
                            assert!(
                                xs.iter()
                                    .all(|x| x.signum() == xs[0].signum() && x.abs() > 1.0),
                                "{case}: a chain crosses x = 0: {xs:?}"
                            );
                            xs[0].signum()
                        })
                        .collect();
                    assert!(sides[0] * sides[1] < 0.0, "{case}: one chain each side");
                    readings.push(tee.junctions.clone());
                }
            }
            assert!(
                readings.windows(2).all(|pair| pair[0] == pair[1]),
                "{label} r{radius}: every patch reads the same junctions"
            );
        }
    }
}

/// A cylinder of `radius` along x over `from..from + length`, its axis
/// through `(0, y, 0)`.
fn along_x(topo: &mut Topology, radius: f64, from: f64, length: f64, y: f64) -> SolidId {
    let solid = make_cylinder(topo, radius, length).unwrap();
    let placement = Mat4::translation(from, y, 0.0) * Mat4::rotation_y(FRAC_PI_2);
    transform_solid(topo, solid, &placement).unwrap();
    solid
}

/// A cylinder of `radius` along z over `from..to`, its axis through
/// `(x, y)`, its seam facing +y (clear of where a larger branch crosses the
/// run, where the boolean's crossing vertex lands farther off both carriers
/// than its edges state).
fn along_z(topo: &mut Topology, radius: f64, from: f64, to: f64, x: f64, y: f64) -> SolidId {
    let solid = make_cylinder(topo, radius, to - from).unwrap();
    let placement = Mat4::translation(x, y, from) * Mat4::rotation_z(FRAC_PI_2);
    transform_solid(topo, solid, &placement).unwrap();
    solid
}

fn fuse(topo: &mut Topology, a: SolidId, b: SolidId) -> SolidId {
    boolean(topo, BooleanOp::Fuse, a, b).unwrap()
}

fn cut(topo: &mut Topology, a: SolidId, b: SolidId) -> SolidId {
    boolean(topo, BooleanOp::Cut, a, b).unwrap()
}

/// The fixtures' tee built by booleans with (outer, bore) radii for the run
/// (along x over -50..50) and the branch (along z from 0 to 50), the branch
/// bore starting at `branch_bore_from`.
fn native_tee(
    topo: &mut Topology,
    run: (f64, f64),
    branch: (f64, f64),
    branch_bore_from: f64,
) -> SolidId {
    let run_solid = along_x(topo, run.0, -50.0, 100.0, 0.0);
    let branch_solid = along_z(topo, branch.0, 0.0, 50.0, 0.0, 0.0);
    let body = fuse(topo, run_solid, branch_solid);
    let run_bore = along_x(topo, run.1, -52.0, 104.0, 0.0);
    let body = cut(topo, body, run_bore);
    let branch_bore = along_z(topo, branch.1, branch_bore_from, 52.0, 0.0, 0.0);
    cut(topo, body, branch_bore)
}

/// The tee read from every patch of the walls of `radii` (run, branch).
fn tees(topo: &Topology, solid: SolidId, radii: (f64, f64), label: &str) -> Vec<PipeTee> {
    let run = cylinder_faces(topo, solid, radii.0, X);
    let branch = cylinder_faces(topo, solid, radii.1, Z);
    assert!(!run.is_empty() && !branch.is_empty(), "{label}: walls");
    run.iter()
        .chain(&branch)
        .map(|&face| {
            let tee = pipe_tee(topo, solid, face).unwrap();
            let tee = tee.unwrap_or_else(|| panic!("{label}: face {} reads no tee", face.index()));
            assert_eq!(tee.run.faces, run, "{label}");
            assert_eq!(tee.branch.faces, branch, "{label}");
            assert_chains(topo, &tee, label);
            tee
        })
        .collect()
}

/// The least level of the branch wall's vertices along the branch.
fn branch_low(topo: &Topology, tee: &PipeTee) -> f64 {
    vertex_levels(topo, &tee.branch, tee.centre, tee.branch_direction)
        .unwrap()
        .0
}

#[test]
fn native_tees_classify_every_radius_order() {
    let tol = Tolerance::new();
    // (label, run radii, branch radii, outer order, bore order)
    for (label, run, branch, outer, bore) in [
        (
            "equal",
            (15.0, 12.0),
            (15.0, 12.0),
            RadiusOrder::Equal,
            RadiusOrder::Equal,
        ),
        (
            "run outer larger",
            (20.0, 12.0),
            (15.0, 12.0),
            RadiusOrder::RunLarger,
            RadiusOrder::Equal,
        ),
        (
            "branch outer larger",
            (15.0, 12.0),
            (20.0, 12.0),
            RadiusOrder::BranchLarger,
            RadiusOrder::Equal,
        ),
        (
            "run bore larger",
            (15.0, 13.0),
            (15.0, 10.0),
            RadiusOrder::Equal,
            RadiusOrder::RunLarger,
        ),
        (
            "branch bore larger",
            (15.0, 10.0),
            (15.0, 11.5),
            RadiusOrder::Equal,
            RadiusOrder::BranchLarger,
        ),
    ] {
        let mut topo = Topology::new();
        let solid = native_tee(&mut topo, run, branch, 0.0);
        for (wall, radii, order, concavity) in [
            ("outer", (run.0, branch.0), outer, Concavity::Boss),
            ("bore", (run.1, branch.1), bore, Concavity::Hole),
        ] {
            let case = format!("{label} {wall}");
            for tee in tees(&topo, solid, radii, &case) {
                assert_eq!(tee.order, order, "{case}");
                assert_eq!(tee.concavity, concavity, "{case}");
                assert!(tee.branch.sides.is_empty(), "{case}");
                match order {
                    RadiusOrder::Equal => {
                        assert_eq!(tee.foot, BranchFoot::Junctions, "{case}");
                        assert_eq!(tee.junctions.len(), 2, "{case}");
                        assert!(tee.run.sides.is_empty(), "{case}");
                    }
                    RadiusOrder::RunLarger => {
                        // The branch's end inside the run is not part of the
                        // boundary: no cap there, nothing reported below its
                        // lowest crossing point.
                        assert_eq!(tee.foot, BranchFoot::Buried, "{case}");
                        assert!(tee.junctions.is_empty(), "{case}");
                        assert_eq!(tee.chains.len(), 1, "{case}");
                        assert!(tee.chains[0].ends.is_none(), "{case}: closed");
                        assert_eq!(tee.branch.caps.len(), 1, "{case}: the top cap only");
                        assert!(branch_low(&topo, &tee) > 1.0, "{case}");
                        assert!(tee.run.sides.is_empty(), "{case}");
                    }
                    RadiusOrder::BranchLarger => {
                        let BranchFoot::Plane(feet) = &tee.foot else {
                            panic!("{case}: foot {:?}", tee.foot);
                        };
                        assert!(!feet.is_empty(), "{case}");
                        for &foot in feet {
                            let surface = topo.face(foot).unwrap().surface();
                            let FaceSurface::Plane { normal, d } = surface else {
                                panic!("{case}: foot is not a plane");
                            };
                            assert!(normal.cross(Z).length() < 1e-12, "{case}");
                            assert!(d.abs() < 1e-9, "{case}");
                        }
                        assert!(tee.junctions.is_empty(), "{case}");
                        assert_eq!(tee.chains.len(), 2, "{case}");
                        assert!(!tee.run.sides.is_empty(), "{case}");
                        assert!(
                            tee.run.sides.iter().all(|s| feet.contains(&s.neighbour)),
                            "{case}: the run's sides lie on the foot"
                        );
                        assert!(branch_low(&topo, &tee).abs() <= tol.linear, "{case}");
                    }
                }
            }
        }
    }
}

#[test]
fn unrelated_coaxial_walls_stay_apart() {
    // Two coaxial cylinders of one radius, end to end but separate solids.
    let mut topo = Topology::new();
    let lower = make_cylinder(&mut topo, 10.0, 30.0).unwrap();
    let upper = make_cylinder(&mut topo, 10.0, 30.0).unwrap();
    transform_solid(&mut topo, upper, &Mat4::translation(0.0, 0.0, 30.0)).unwrap();
    for solid in [lower, upper] {
        let faces = cylinder_faces(&topo, solid, 10.0, Z);
        assert_eq!(faces.len(), 1);
        let wall = connected_wall(&topo, solid, faces[0]).unwrap().unwrap();
        assert_eq!(wall.faces, faces, "a separate solid's wall stays its own");
        assert_eq!((wall.seams.len(), wall.caps.len()), (1, 2));
        assert_eq!(wall.concavity, Concavity::Boss);
        assert!(
            pipe_tee(&topo, solid, faces[0]).unwrap().is_none(),
            "no crossing"
        );
    }

    // A shaft grooved between two coaxial walls of one radius: the groove's
    // floor and shoulders lie between them, so each stays its own wall.
    let mut topo = Topology::new();
    let shaft = make_cylinder(&mut topo, 10.0, 30.0).unwrap();
    let ring = along_z(&mut topo, 12.0, 10.0, 20.0, 0.0, 0.0);
    let core = along_z(&mut topo, 8.0, 9.0, 21.0, 0.0, 0.0);
    let ring = cut(&mut topo, ring, core);
    let shaft = cut(&mut topo, shaft, ring);
    let walls = cylinder_faces(&topo, shaft, 10.0, Z);
    assert_eq!(walls.len(), 2, "two walls of radius 10");
    for &face in &walls {
        let wall = connected_wall(&topo, shaft, face).unwrap().unwrap();
        assert_eq!(wall.faces, vec![face], "the groove separates the walls");
        assert!(pipe_tee(&topo, shaft, face).unwrap().is_none());
    }
}

#[test]
fn blended_tee_walls_are_unrecognized() {
    let (mut topo, solid) = load(FIXTURES[0].1);
    let outer = cylinder_faces(&topo, solid, OUTER, X);
    let tee = pipe_tee(&topo, solid, outer[0]).unwrap().unwrap();
    let seam: Vec<EdgeId> = tee.run.crossings.iter().map(|c| c.edge).collect();
    let edges = crate::query::filter_filletable_edges(&topo, solid, &seam).unwrap();
    let rounded = crate::blend_ops::fillet_cascade(&mut topo, solid, &edges, 0.5)
        .unwrap()
        .solid;
    for axis in [X, Z] {
        for face in cylinder_faces(&topo, rounded, OUTER, axis) {
            assert!(
                connected_wall(&topo, rounded, face).unwrap().is_none(),
                "a wall meeting a blend is not recognized"
            );
            assert!(pipe_tee(&topo, rounded, face).unwrap().is_none());
        }
    }
    // The bore, which the round does not touch, still reads as the tee.
    let bore = cylinder_faces(&topo, rounded, BORE, X);
    let tee = pipe_tee(&topo, rounded, bore[0]).unwrap().unwrap();
    assert_eq!(tee.order, RadiusOrder::Equal);
    assert_eq!(tee.concavity, Concavity::Hole);
}

#[test]
fn blind_bores_are_walls_but_not_tees() {
    // A blind bore in a block: one wall, capped by its floor and its rim.
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 40.0, 40.0, 40.0).unwrap();
    let drill = along_z(&mut topo, 5.0, 20.0, 45.0, 20.0, 20.0);
    let drilled = cut(&mut topo, block, drill);
    let bore = cylinder_faces(&topo, drilled, 5.0, Z);
    assert_eq!(bore.len(), 1);
    let wall = connected_wall(&topo, drilled, bore[0]).unwrap().unwrap();
    assert_eq!(wall.concavity, Concavity::Hole);
    assert_eq!(wall.caps.len(), 2, "floor and rim");
    assert!(wall.sides.is_empty() && wall.crossings.is_empty());
    assert!(pipe_tee(&topo, drilled, bore[0]).unwrap().is_none());

    // A partial blind bore breaking out through the block's side.
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 40.0, 40.0, 40.0).unwrap();
    let drill = along_z(&mut topo, 5.0, 20.0, 45.0, 3.0, 20.0);
    let drilled = cut(&mut topo, block, drill);
    let partial = cylinder_faces(&topo, drilled, 5.0, Z);
    assert!(!partial.is_empty());
    for face in partial {
        if let Some(wall) = connected_wall(&topo, drilled, face).unwrap() {
            assert_eq!(wall.concavity, Concavity::Hole);
            assert!(wall.crossings.is_empty());
        }
        assert!(pipe_tee(&topo, drilled, face).unwrap().is_none());
    }

    // A tee whose branch bore stops short of the run's: the bores do not
    // cross, so neither bore wall is a tee, while the exterior still is.
    let mut topo = Topology::new();
    let solid = native_tee(&mut topo, (15.0, 12.0), (15.0, 12.0), 20.0);
    for axis in [X, Z] {
        for face in cylinder_faces(&topo, solid, BORE, axis) {
            assert!(pipe_tee(&topo, solid, face).unwrap().is_none());
        }
    }
    let branch_bore = cylinder_faces(&topo, solid, BORE, Z);
    let wall = connected_wall(&topo, solid, branch_bore[0])
        .unwrap()
        .unwrap();
    assert_eq!(wall.caps.len(), 2, "floor and mouth");
    let outer = cylinder_faces(&topo, solid, OUTER, Z);
    let tee = pipe_tee(&topo, solid, outer[0]).unwrap().unwrap();
    assert_eq!(tee.order, RadiusOrder::Equal);
}

#[test]
fn unsupported_axes_are_unrecognized() {
    // A branch leaning 0.3 rad off square to the run.
    let mut topo = Topology::new();
    let run = along_x(&mut topo, 15.0, -50.0, 100.0, 0.0);
    let branch = make_cylinder(&mut topo, 10.0, 50.0).unwrap();
    transform_solid(&mut topo, branch, &Mat4::rotation_y(0.3)).unwrap();
    let leaning = fuse(&mut topo, run, branch);
    let walls = cylinder_faces(&topo, leaning, 15.0, X);
    assert!(!walls.is_empty());
    for face in walls {
        assert!(connected_wall(&topo, leaning, face).unwrap().is_none());
        assert!(pipe_tee(&topo, leaning, face).unwrap().is_none());
    }

    // A square branch whose axis misses the run's by 3.
    let mut topo = Topology::new();
    let run = along_x(&mut topo, 15.0, -50.0, 100.0, 0.0);
    let branch = along_z(&mut topo, 8.0, 0.0, 50.0, 0.0, 3.0);
    let offset = fuse(&mut topo, run, branch);
    let walls = cylinder_faces(&topo, offset, 15.0, X);
    assert!(!walls.is_empty());
    for face in walls {
        assert!(connected_wall(&topo, offset, face).unwrap().is_none());
        assert!(pipe_tee(&topo, offset, face).unwrap().is_none());
    }

    // A cross: the second pipe passes through, so neither stands on one side
    // of the other's axis.
    let mut topo = Topology::new();
    let run = along_x(&mut topo, 15.0, -50.0, 100.0, 0.0);
    let through = along_z(&mut topo, 10.0, -50.0, 50.0, 0.0, 0.0);
    let cross = fuse(&mut topo, run, through);
    for (radius, axis) in [(15.0, X), (10.0, Z)] {
        let walls = cylinder_faces(&topo, cross, radius, axis);
        assert!(!walls.is_empty());
        for face in walls {
            let wall = connected_wall(&topo, cross, face).unwrap().unwrap();
            assert!(!wall.crossings.is_empty());
            assert!(pipe_tee(&topo, cross, face).unwrap().is_none());
        }
    }
}
