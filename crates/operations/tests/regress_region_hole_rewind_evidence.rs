//! Booleans rewind a hole only where the shell itself contradicts it
//! (#2377 review).
//!
//! A boolean rewinds a plane face's hole that winds like its outer
//! wire (#2376). Its winding is read from samples, about sixteen per curved
//! edge, and a thin hole can read the wrong way: a crescent between a unit
//! semicircle and a 32-segment chain whose inner corners sit at radius
//! 0.999 holds `+0.0056` of area, but the sampled arc loses `0.0101` to its
//! chords, so the samples read the hole as wound like its outer wire. A
//! rewind on that reading alone turned a correctly wound hole round: its
//! cap and the wall below it then ran their shared edges the same way, and
//! the boolean still succeeded. A disjoint fuse also hands its operands
//! back as regions, so the rewind reached into an input solid.
//!
//! The block with the crescent through-hole is fused with a box well clear
//! of it, through `boolean_regions`, `boolean_compound_regions` and
//! `boolean`, and cut at a corner.
//! The block must come out exactly as it went in, and every result must
//! validate.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_math::curves::Circle3D;
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, boolean, boolean_compound_regions, boolean_regions};
use remus_operations::extrude::extrude;
use remus_operations::primitives::make_box;
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::compound::Compound;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

const TOL: f64 = 1e-7;

/// A 4 × 4 × 1 block with a crescent through-hole: between the unit
/// semicircle above the x axis and a chain of 32 straight segments whose
/// inner corners lie at radius 0.999.
fn crescent_block(topo: &mut Topology) -> SolidId {
    let up = Vec3::new(0.0, 0.0, 1.0);
    let circle = Circle3D::new(Point3::new(0.0, 0.0, 0.0), up, 1.0).unwrap();
    let mut vertex = |p: Point3| topo.add_vertex(Vertex::new(p, TOL));
    let corners: Vec<_> = [(-2.0, -2.0), (2.0, -2.0), (2.0, 2.0), (-2.0, 2.0)]
        .into_iter()
        .map(|(x, y)| vertex(Point3::new(x, y, 0.0)))
        .collect();
    // The chain from the arc's start to its end, through 31 inner corners.
    let chain: Vec<_> = (0..=32)
        .map(|k| {
            let p = circle.evaluate(f64::from(k) * PI / 32.0);
            let scale = if k == 0 || k == 32 { 1.0 } else { 0.999 };
            vertex(Point3::new(p.x() * scale, p.y() * scale, 0.0))
        })
        .collect();
    let mut line = |a, b| topo.add_edge(Edge::new(a, b, EdgeCurve::Line));
    let outer: Vec<_> = (0..4)
        .map(|i| OrientedEdge::new(line(corners[i], corners[(i + 1) % 4]), true))
        .collect();
    // Wound clockwise about +z, opposite the outer square: out along the
    // chain, back along the arc.
    let mut hole: Vec<_> = chain
        .windows(2)
        .map(|pair| OrientedEdge::new(line(pair[0], pair[1]), true))
        .collect();
    let mut arc = Edge::new(chain[0], chain[32], EdgeCurve::Circle(circle));
    arc.set_trim(Some((0.0, PI)));
    hole.push(OrientedEdge::new(topo.add_edge(arc), false));

    let outer = topo.add_wire(Wire::new(outer, true).unwrap());
    let hole = topo.add_wire(Wire::new(hole, true).unwrap());
    let face = topo.add_face(Face::new(
        outer,
        vec![hole],
        FaceSurface::Plane { normal: up, d: 0.0 },
    ));
    extrude(topo, face, up, 1.0).unwrap()
}

/// A unit box ten units clear of the block.
fn far_box(topo: &mut Topology) -> SolidId {
    let solid = make_box(topo, 1.0, 1.0, 1.0).unwrap();
    transform_solid(topo, solid, &Mat4::translation(10.0, 0.0, 0.0)).unwrap();
    solid
}

/// Every face's wires as (edge, sense) lists, in face order.
fn wiring(topo: &Topology, solid: SolidId) -> Vec<Vec<Vec<(usize, bool)>>> {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .map(|fid| {
            let face = topo.face(fid).unwrap();
            std::iter::once(face.outer_wire())
                .chain(face.inner_wires().iter().copied())
                .map(|wid| {
                    topo.wire(wid)
                        .unwrap()
                        .edges()
                        .iter()
                        .map(|oe| (oe.edge().index(), oe.is_forward()))
                        .collect()
                })
                .collect()
        })
        .collect()
}

fn assert_valid(topo: &Topology, solid: SolidId, what: &str) {
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{what}: {report:?}");
}

#[test]
fn a_region_fuse_leaves_a_crescent_hole_as_wound() {
    let mut topo = Topology::new();
    let block = crescent_block(&mut topo);
    let other = far_box(&mut topo);
    assert_valid(&topo, block, "the block as extruded");
    let before = wiring(&topo, block);

    let result = boolean_regions(&mut topo, BooleanOp::Fuse, block, other).unwrap();
    let regions = topo.compound(result.compound).unwrap().solids().to_vec();
    assert_eq!(regions.len(), 2, "the block and the box, apart");
    for region in regions {
        assert_valid(&topo, region, "a region");
    }
    assert_eq!(wiring(&topo, block), before, "the block operand changed");
    assert_valid(&topo, block, "the block after the fuse");
}

#[test]
fn a_compound_region_fuse_leaves_its_members_as_they_were() {
    let mut topo = Topology::new();
    let block = crescent_block(&mut topo);
    let other = far_box(&mut topo);
    let before = wiring(&topo, block);
    let a = topo.add_compound(Compound::new(vec![block]));
    let b = topo.add_compound(Compound::new(vec![other]));

    let result = boolean_compound_regions(&mut topo, BooleanOp::Fuse, a, b).unwrap();
    let regions = topo.compound(result.compound).unwrap().solids().to_vec();
    assert_eq!(
        regions,
        [block, other],
        "a disjoint fuse passes its members"
    );
    assert_eq!(wiring(&topo, block), before, "the block member changed");
    for region in regions {
        assert_valid(&topo, region, "a region");
    }
}

/// The single-solid boolean rewinds at its result boundary by the same
/// rule: a fuse beside the block and a cut through its corner keep the
/// crescent as it was wound, and the fuse leaves its operand alone.
#[test]
fn a_single_solid_boolean_leaves_a_crescent_hole_as_wound() {
    let mut topo = Topology::new();
    let block = crescent_block(&mut topo);
    let other = far_box(&mut topo);
    let before = wiring(&topo, block);
    let fused = boolean(&mut topo, BooleanOp::Fuse, block, other).unwrap();
    assert_valid(&topo, fused, "the fuse");
    assert_eq!(wiring(&topo, block), before, "the block operand changed");

    let mut topo = Topology::new();
    let block = crescent_block(&mut topo);
    let corner = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
    transform_solid(&mut topo, corner, &Mat4::translation(1.5, 1.5, 0.5)).unwrap();
    let cut = boolean(&mut topo, BooleanOp::Cut, block, corner).unwrap();
    assert_valid(&topo, cut, "the cut");
}
