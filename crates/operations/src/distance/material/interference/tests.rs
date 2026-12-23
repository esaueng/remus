#![allow(clippy::unwrap_used, clippy::float_cmp, clippy::unreadable_literal)]

use super::{Body, separates, separating_corners};
use crate::boolean::{BooleanOp, boolean};
use crate::distance::{material_distance, solid_interference};
use crate::primitives::make_box;
use crate::transform::transform_solid;
use remus_math::aabb::Aabb3;
use remus_math::mat::Mat4;
use remus_topology::{SolidId, Topology};

fn placed(t: &mut Topology, size: [f64; 3], m: &Mat4) -> SolidId {
    let id = make_box(t, size[0], size[1], size[2]).unwrap();
    transform_solid(t, id, m).unwrap();
    id
}

fn turned(angles: [f64; 3], slot: [f64; 3], offset: [f64; 3]) -> Mat4 {
    let [x, y, z] = slot;
    let [u, v, w] = offset;
    Mat4::translation(x, y, z)
        * Mat4::rotation_z(angles[0])
        * Mat4::rotation_y(angles[1])
        * Mat4::rotation_x(angles[2])
        * Mat4::translation(u, v, w)
}

// (fan triangles, corner triples), each in both orders.
fn certified(t: &Topology, a: SolidId, b: SolidId) -> (bool, bool) {
    let (l, r) = (Body::prepare(t, a).unwrap(), Body::prepare(t, b).unwrap());
    let fans = |l: &Body<'_>, r: &Body<'_>| {
        l.triangles(t)
            .unwrap()
            .into_iter()
            .chain(r.triangles(t).unwrap())
            .any(|plane| separates(plane, l, r))
    };
    let bounds = |b: &Body<'_>| Aabb3::try_from_points(b.vertices.iter().copied()).unwrap();
    let corners = |l: &Body<'_>, r: &Body<'_>| separating_corners((l, bounds(l)), (r, bounds(r)));
    assert_eq!(fans(&l, &r), fans(&r, &l));
    assert_eq!(corners(&l, &r), corners(&r, &l));
    (fans(&l, &r), corners(&l, &r))
}

// Rotated placements whose rounded faces carry no fan triangle the other
// body's vertices respect, yet a plane through stored corners of both
// bodies separates them exactly.
const CORNER_WITNESSES: [([f64; 3], [f64; 3], bool); 2] = [
    (
        [0.3270123557393618, -3.1364368102411238, 2.8666720524451317],
        [28.343829534256088, -30.59520771838345, -2.9371230624386726],
        true,
    ),
    (
        [-0.8728405395714542, 2.739305151066189, -1.3858350760672604],
        [-7.18703698006631, 83.66037361043414, -98.01922174154556],
        false,
    ),
];

fn witness(t: &mut Topology, angles: [f64; 3], slot: [f64; 3], equal: bool) -> [SolidId; 2] {
    let a = placed(t, [3.; 3], &turned(angles, slot, [0.; 3]));
    let b = if equal {
        placed(t, [3.; 3], &turned(angles, slot, [3., 0., 0.]))
    } else {
        placed(t, [2., 5., 1.], &turned(angles, slot, [-2., -1., 0.5]))
    };
    [a, b]
}

#[test]
fn corners_certify_contacts_no_fan_triangle_does() {
    for (angles, slot, equal) in CORNER_WITNESSES {
        let mut t = Topology::new();
        let [a, b] = witness(&mut t, angles, slot, equal);
        assert_eq!(certified(&t, a, b), (false, true));
        // The public query reads exact contact, in either order.
        assert_eq!(solid_interference(&t, a, b).unwrap(), (0., 0.));
        assert_eq!(solid_interference(&t, b, a).unwrap(), (0., 0.));
        assert_eq!(material_distance(&t, a, b).unwrap().distance, 0.);
    }
}

#[test]
fn corners_never_certify_shared_material() {
    // Unit blocks sharing a slab 1e-14 thick, axis-aligned: a few roundings
    // of their coordinates, but material all the same.
    let mut t = Topology::new();
    let a = placed(&mut t, [1.; 3], &Mat4::identity());
    let b = placed(&mut t, [1.; 3], &Mat4::translation(1. - 1e-14, 0., 0.));
    assert_eq!(certified(&t, a, b), (false, false));
    // Turned blocks pushed into each other by more than their roundings.
    for (angles, slot, equal) in CORNER_WITNESSES {
        for depth in [1e-12, 1e-9] {
            let mut t = Topology::new();
            let a = placed(&mut t, [3.; 3], &turned(angles, slot, [0.; 3]));
            let at = if equal {
                [3. - depth, 0., 0.]
            } else {
                [-2. + depth, -1., 0.5]
            };
            let size = if equal { [3.; 3] } else { [2., 5., 1.] };
            let b = placed(&mut t, size, &turned(angles, slot, at));
            assert_eq!(certified(&t, a, b), (false, false), "{depth}");
        }
    }
}

#[test]
fn corners_need_every_vertex_of_each_body_on_its_side() {
    // A key resting in an open notch meets planes on both sides of each
    // face it touches. No single plane separates the bodies.
    let mut t = Topology::new();
    let base = placed(&mut t, [6., 3., 3.], &Mat4::identity());
    let notch = placed(&mut t, [2., 3., 2.], &Mat4::translation(2., 0., 1.));
    let notched = boolean(&mut t, BooleanOp::Cut, base, notch).unwrap();
    let key = placed(&mut t, [2., 3., 2.], &Mat4::translation(2., 0., 1.));
    assert_eq!(certified(&t, notched, key), (false, false));
}

#[test]
fn corners_search_every_triple_of_two_blocks() {
    // With at most eight vertices a body, every triple of both bodies is
    // tried: a refused pair of blocks has no separating plane at all, so
    // its stored vertex hulls share interior points.
    let mut s = 0x9e37_79b9_7f4a_7c15_u64;
    let mut unit = || {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        (s >> 11) as f64 / (1_u64 << 53) as f64
    };
    for case in 0..48 {
        let angles = [0; 3].map(|_| unit().mul_add(6.2, -3.1));
        let slot = [0; 3].map(|_| unit().mul_add(200., -100.));
        let mut t = Topology::new();
        let [a, b] = witness(&mut t, angles, slot, case % 2 == 0);
        let (l, r) = (Body::prepare(&t, a).unwrap(), Body::prepare(&t, b).unwrap());
        let all = [l.vertices.clone(), r.vertices.clone()].concat();
        let n = all.len();
        let exhaustive = (0..n).any(|i| {
            (i + 1..n).any(|j| (j + 1..n).any(|k| separates([all[i], all[j], all[k]], &l, &r)))
        });
        assert_eq!(certified(&t, a, b).1, exhaustive, "{angles:?} {slot:?}");
    }
}
