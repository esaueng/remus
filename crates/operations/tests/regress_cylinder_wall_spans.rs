//! What a cylinder wall's triangles span, and what they share.
//!
//! A triangle on a cylinder that spans the angle `s` around it lies
//! `r (1 - cos(s / 2))` off it at most, however tall it is. One wall broke
//! this: its rim steps down part of the way (a notch) over a base rim that is a
//! spline, so it was read as an ordinary two-rim wall and given no points
//! beside the notch. Its triangles then ran from the notch's corners right
//! round it: 1.35 mm off an 18 mm wall meshed to 0.006 mm, and a mesh 0.9 %
//! short of the solid.
//!
//! The oracles are closed forms: the wall's own distance from its axis, and
//! the solid's volume from its circular segments.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_math::curves::Circle3D;
use remus_math::mat::Mat4;
use remus_math::nurbs::NurbsCurve;
use remus_math::vec::Point3;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::tessellate::{
    TriangleMesh, edge_census, tessellate_solid_grouped_with_tolerance,
};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

/// The trimmed part `t0..t1` of a circle as a rational quadratic over the same
/// span, one arc of at most a quarter turn to a knot span.
fn arc(circle: &Circle3D, (t0, t1): (f64, f64)) -> NurbsCurve {
    let spans = ((t1 - t0) / (0.5 * PI)).ceil().max(1.0);
    let step = (t1 - t0) / spans;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let count = spans as usize;
    let mut poles = vec![circle.evaluate(t0)];
    let mut weights = vec![1.0];
    let mut knots = vec![t0; 3];
    for i in 0..count {
        #[allow(clippy::cast_precision_loss)]
        let from = t0 + step * i as f64;
        let weight = (0.5 * step).cos();
        let middle = circle.evaluate(from + 0.5 * step);
        poles.push(circle.center() + (middle - circle.center()) * (1.0 / weight));
        poles.push(circle.evaluate(from + step));
        weights.extend([weight, 1.0]);
        knots.extend([from + step; 2]);
    }
    knots.push(t1);
    NurbsCurve::new(2, knots, poles, weights).unwrap()
}

/// Triangles, the farthest any point of an edge's middle or a triangle's
/// centre lies off its cylinder wall, and six times the enclosed volume.
struct Reading {
    triangles: usize,
    off_wall: f64,
    /// The same for the chords along the walls' edges alone. Those are sampled
    /// once for both faces, and a spline edge by an estimate of its sag.
    off_rims: f64,
    volume: f64,
    mesh: TriangleMesh,
}

fn read(topo: &Topology, solid: SolidId, deflection: f64, angular: f64) -> Reading {
    let (mesh, offsets) =
        tessellate_solid_grouped_with_tolerance(topo, solid, deflection, angular).unwrap();
    let mut off_wall = 0.0_f64;
    let mut sides = std::collections::BTreeMap::new();
    for (i, &face) in solid_faces(topo, solid).unwrap().iter().enumerate() {
        let FaceSurface::Cylinder(wall) = topo.face(face).unwrap().surface().clone() else {
            continue;
        };
        for t in mesh.indices[offsets[i] as usize..offsets[i + 1] as usize].chunks_exact(3) {
            let [a, b, c] = [t[0], t[1], t[2]].map(|v| mesh.positions[v as usize]);
            let centre = a + ((b - a) + (c - a)) * (1.0 / 3.0);
            let off = |p: Point3| {
                let from = p - wall.origin();
                let radial = from - wall.axis() * wall.axis().dot(from);
                (radial.length() - wall.radius()).abs()
            };
            off_wall = off_wall.max(off(centre));
            for (p, q) in [(0, 1), (1, 2), (2, 0)].map(|(i, j)| (t[i], t[j])) {
                let (from, to) = (mesh.positions[p as usize], mesh.positions[q as usize]);
                let distance = off(from + (to - from) * 0.5);
                off_wall = off_wall.max(distance);
                let key = (i, p.min(q), p.max(q));
                sides.entry(key).or_insert((0, distance)).0 += 1;
            }
        }
    }
    let off_rims = sides
        .values()
        .filter(|&&(uses, _)| uses == 1)
        .map(|&(_, distance)| distance)
        .fold(0.0, f64::max);
    let origin = Point3::new(0.0, 0.0, 0.0);
    let volume = mesh
        .indices
        .chunks_exact(3)
        .map(|t| {
            let [a, b, c] = [t[0], t[1], t[2]].map(|v| mesh.positions[v as usize] - origin);
            a.dot(b.cross(c)) / 6.0
        })
        .sum();
    Reading {
        triangles: mesh.indices.len() / 3,
        off_wall,
        off_rims,
        volume,
        mesh,
    }
}

fn assert_closed(mesh: &TriangleMesh) {
    let census = edge_census(mesh);
    assert_eq!(
        (census.boundary_edges, census.non_manifold_edges),
        (0, 0),
        "{census:?}"
    );
}

/// A half disc of radius 20 standing 12 high, with a slot 3 wide and 2.5 deep
/// cut into its top rim. The base rim is `spline`d.
fn notched_half_disc(spline: bool) -> (Topology, SolidId, f64) {
    let (r, h, half, deep) = (20.0, 12.0, 1.5, 2.5);
    let mut topo = Topology::new();
    let disc = make_cylinder(&mut topo, r, h).unwrap();
    let half_space = make_box(&mut topo, 60.0, 30.0, 30.0).unwrap();
    transform_solid(&mut topo, half_space, &Mat4::translation(-30.0, 0.0, -9.0)).unwrap();
    let body = boolean(&mut topo, BooleanOp::Intersect, disc, half_space).unwrap();
    let slot = make_box(&mut topo, 2.0 * half, 25.0, 10.0).unwrap();
    transform_solid(&mut topo, slot, &Mat4::translation(-half, 10.0, h - deep)).unwrap();
    let body = boolean(&mut topo, BooleanOp::Cut, body, slot).unwrap();
    if spline {
        let mut splined = 0;
        for id in solid_edges(&topo, body).unwrap() {
            let edge = topo.edge(id).unwrap();
            let EdgeCurve::Circle(circle) = edge.curve() else {
                continue;
            };
            if circle.center().z().abs() > 1e-9 {
                continue;
            }
            let domain = edge.strict_domain().unwrap();
            let curve = arc(circle, domain);
            let edge = topo.edge_mut(id).unwrap();
            edge.set_curve(EdgeCurve::NurbsCurve(curve));
            edge.set_trim(Some(domain));
            splined += 1;
        }
        assert!(splined > 0);
    }
    // The slot's floor is the half disc's strip over |x| <= half, from y = 10
    // out to the wall.
    let strip = half * (r * r - half * half).sqrt() + r * r * (half / r).asin() - 20.0 * half;
    (topo, body, 0.5 * PI * r * r * h - strip * deep)
}

#[test]
fn a_wall_notched_at_its_rim_stays_within_the_deflection() {
    for (spline, most) in [(false, 40_000), (true, 1500)] {
        let (topo, body, expected) = notched_half_disc(spline);
        for deflection in [0.02, 0.005] {
            let got = read(&topo, body, deflection, 0.12);
            assert_closed(&got.mesh);
            assert!(
                got.off_wall <= deflection.max(got.off_rims) * (1.0 + 1e-6),
                "spline {spline}, {deflection}: {} off the wall, {} off along its edges",
                got.off_wall,
                got.off_rims
            );
            assert!(got.off_rims <= 1.1 * deflection, "{}", got.off_rims);
            assert!(
                (got.volume - expected).abs() <= deflection * 40.0 * 12.0,
                "spline {spline}, {deflection}: volume {} for {expected}",
                got.volume
            );
            assert!(
                got.triangles <= most,
                "spline {spline}, {deflection}: {} triangles",
                got.triangles
            );
        }
    }
}
