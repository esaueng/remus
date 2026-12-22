//! The bottom of an inclined box cuts a single disk out of the tube of
//! a ring torus. Integrate the solid independently in radial half-planes
//! through its axis. Each meridian cuts an ordinary circle segment, with
//! no fitted curve, surface trim or tessellation in the reference.

#![allow(clippy::unwrap_used)]

use remus_check::properties::PropertiesOptions;
use remus_check::properties::face_integrator::{integrate_face_about, integrate_face_area};
use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::quadrature::gauss_legendre_points;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, BooleanQuality, boolean_with_context};
use remus_operations::measure::{mass_properties, solid_surface_area, solid_volume};
use remus_operations::primitives::{make_box, make_torus};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};
use std::f64::consts::PI;

const BIG: f64 = 3.;
const SMALL: f64 = 1.25;

// ∫ (1, x, z, x², y², z², xz) dV. Odd y moments vanish by symmetry.
type Moments = [f64; 7];

fn plus(a: Moments, b: Moments, sign: f64) -> Moments {
    std::array::from_fn(|i| a[i] + sign * b[i])
}

/// Volume moments, cut area and curved area on the side outside the box.
fn segment(tilt: f64, height: f64, panels: u32) -> (Moments, f64, f64) {
    let (s, c) = tilt.sin_cos();
    // In the meridian at azimuth u the projected unit normal (g,b)
    // measures the offset q from the tube centre towards the box.
    let project = |u: f64| {
        let x = s * u.cos();
        let length = c.hypot(x);
        ((-height - BIG * x) / length, x / length, c / length, length)
    };
    let (mut start, mut end) = (0., PI);
    assert!(project(start).0 < -SMALL && project(end).0.abs() < SMALL);
    for _ in 0..64 {
        let u = f64::midpoint(start, end);
        if project(u).0 < -SMALL {
            start = u;
        } else {
            end = u;
        }
    }
    let mut out = [0.; 7];
    let (mut disk, mut skin) = (0., 0.);
    let strips = (0..panels).flat_map(|i| gauss_legendre_points(20).iter().map(move |p| (i, p)));
    for (i, p) in strips {
        // Square the distance to first contact to remove the square root
        // there. Double for the reflected half of the tube.
        let t = (f64::from(i) + f64::midpoint(1., p.x)) / f64::from(panels);
        let u = end + (PI - end) * t * t;
        let w = 2. * (PI - end) * t * p.w / f64::from(panels);
        let (q0, g, b, length) = project(u);
        let theta = (-q0 / SMALL).acos();
        disk += w * 2. * (BIG + g * q0) * SMALL * theta.sin() / length;
        skin += w * 2. * SMALL * (BIG * theta - g * SMALL * theta.sin());
        for node in gauss_legendre_points(20) {
            let a = theta * (1. + node.x) / 2.;
            let q = -SMALL * a.cos();
            let half = SMALL * a.sin();
            // The radial Jacobian times a second moment is at most
            // cubic along the chord, exactly integrated by two nodes.
            for chord in gauss_legendre_points(2) {
                let y = half * chord.x;
                let rho = BIG + g * q - b * y;
                let z = b * q + g * y;
                let x = rho * u.cos();
                let sy = rho * u.sin();
                let weight = w * theta * 0.5 * node.w * half * half * rho * chord.w;
                out = plus(out, [1., x, z, x * x, sy * sy, z * z, x * z], weight);
            }
        }
    }
    (out, disk, skin)
}

fn reference(tilt: f64, h: f64, op: BooleanOp, ring_first: bool, panels: u32) -> [f64; 11] {
    let (cap, disk, skin) = segment(tilt, h, panels);
    let v = 2. * PI * PI * BIG * SMALL.powi(2);
    let xx = v * (BIG.powi(2) + 0.75 * SMALL.powi(2)) / 2.;
    let ring = [v, 0., 0., xx, xx, v * SMALL.powi(2) / 4., 0.];
    let rest = plus(ring, cap, -1.);
    let ring_area = 4. * PI * PI * BIG * SMALL;
    let x = tilt.sin() * (6. - h);
    let z = tilt.cos() * (6. - h);
    let blank = [1., x, z, 12. + x * x, 12., 12. + z * z, x * z].map(|m| m * 12_f64.powi(3));
    let (moments, area) = match op {
        BooleanOp::Cut if ring_first => (cap, disk + skin),
        BooleanOp::Cut => (plus(blank, rest, -1.), 864. - disk + ring_area - skin),
        BooleanOp::Fuse => (plus(blank, cap, 1.), 864. - disk + skin),
        BooleanOp::Intersect => (rest, disk + ring_area - skin),
    };
    let [mass, mx, mz, xx, yy, zz, xz] = moments;
    let (cx, cz) = (mx / mass, mz / mass);
    let (xx, zz, xz) = (xx - cx * mx, zz - cz * mz, xz - cx * mz);
    [
        mass,
        area,
        cx,
        0.,
        cz,
        yy + zz,
        xx + zz,
        xx + yy,
        0.,
        xz,
        0.,
    ]
}

fn check(tilt: f64, h: f64, scale: f64, op: BooleanOp, ring_first: bool) {
    let expected = reference(tilt, h, op, ring_first, 4);
    let coarse = reference(tilt, h, op, ring_first, 2);
    for (a, b) in expected.into_iter().zip(coarse) {
        assert!(
            (a - b).abs() < 1e-9 * a.abs().max(1.),
            "meridian reference: {a} vs {b}"
        );
    }
    let mut topo = Topology::new();
    let ring = make_torus(&mut topo, BIG * scale, SMALL * scale, 32).unwrap();
    let blank = make_box(&mut topo, 12. * scale, 12. * scale, 12. * scale).unwrap();
    let pose = Mat4::rotation_y(tilt) * Mat4::translation(-6. * scale, -6. * scale, -h * scale);
    transform_solid(&mut topo, blank, &pose).unwrap();
    let (a, b) = if ring_first {
        (ring, blank)
    } else {
        (blank, ring)
    };
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    let result = boolean_with_context(&mut topo, op, a, b, &context).unwrap();
    assert_eq!(result.quality, BooleanQuality::Exact);
    let solid = result.solid;
    assert!(validate_solid(&topo, solid).unwrap().is_valid());
    let tag = format!("{op:?}, ring first {ring_first}, tilt {tilt}, scale {scale}");
    let compare = |value: f64, idx: usize| {
        let want = expected[idx];
        assert!(
            (value - want).abs() < 1e-7 * want.abs().max(1.),
            "{tag}, field {idx}: {value} vs {want}"
        );
    };
    let props = mass_properties(&topo, solid).unwrap();
    compare(props.mass / scale.powi(3), 0);
    for (i, x) in props.center.0.into_iter().enumerate() {
        compare(x / scale, i + 2);
    }
    for (i, tensor) in props.inertia.into_iter().enumerate() {
        compare(tensor / scale.powi(5), i + 5);
    }
    for delta in [0.05, 0.01] {
        compare(
            solid_volume(&topo, solid, delta * scale).unwrap() / scale.powi(3),
            0,
        );
        compare(
            solid_surface_area(&topo, solid, delta * scale).unwrap() / scale.powi(2),
            1,
        );
    }
}

#[test]
fn oblique_ring_section_measures_both_sides_in_either_order() {
    for first in [true, false] {
        for op in [BooleanOp::Cut, BooleanOp::Intersect, BooleanOp::Fuse] {
            check(0.18, 0.75, 1., op, first);
        }
    }
}

#[test]
fn oblique_ring_section_measures_the_small_cap_and_its_complement_at_scale() {
    for s in [0.05, 10.] {
        check(0.06, 1.25, s, BooleanOp::Cut, true);
        check(0.36, 0.25, s, BooleanOp::Intersect, false);
    }
}

const TILT: f64 = 0.18;

/// The cap of the ring below an inclined box standing 0.75 under its centre.
fn small_cap(topo: &mut Topology) -> SolidId {
    let ring = make_torus(topo, BIG, SMALL, 32).unwrap();
    let blank = make_box(topo, 12., 12., 12.).unwrap();
    let pose = Mat4::rotation_y(TILT) * Mat4::translation(-6., -6., -0.75);
    transform_solid(topo, blank, &pose).unwrap();
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    boolean_with_context(topo, BooleanOp::Cut, ring, blank, &context)
        .unwrap()
        .solid
}

/// A face's area is the same about every reference. A far one along the cut
/// once sent the face back to its sampled trim, 1e-6 of the area away.
#[test]
fn torus_cut_area_does_not_depend_on_the_reference() {
    let mut topo = Topology::new();
    let cap = small_cap(&mut topo);
    let face = solid_faces(&topo, cap)
        .unwrap()
        .into_iter()
        .find(|&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Torus(_)))
        .unwrap();
    let (_, _, skin) = segment(TILT, 0.75, 4);
    let options = PropertiesOptions::default();
    let (sin, cos) = TILT.sin_cos();
    let along = Vec3::new(cos, 0., -sin);
    for direction in [along, Vec3::new(0., 1., 0.), Vec3::new(sin, 0., cos)] {
        for distance in [0., 1e2, -1e4, 1e6, 1e8] {
            let reference = Point3::new(0., 0., 0.) + direction * distance;
            let area = integrate_face_about(&topo, face, &options, reference)
                .unwrap()
                .area;
            assert!(
                (area - skin).abs() < 1e-10 * skin,
                "about {reference:?}: {area} vs {skin}"
            );
        }
    }
    let area = integrate_face_area(&topo, face, options.gauss_order).unwrap();
    assert!((area - skin).abs() < 1e-10 * skin, "{area} vs {skin}");
}

/// The small cap, wound inside out, and two loose squares facing opposite
/// ways 8 apart. The area vectors sum to zero, and the squares are sized so
/// the signed volumes cancel too. The shell is open and has no volume.
#[test]
fn an_open_shell_whose_area_vectors_cancel_has_no_volume() {
    let side = 2.425_777_954_012_198;
    let mut topo = Topology::new();
    let cut = small_cap(&mut topo);
    let mut faces = solid_faces(&topo, cut).unwrap();
    for &id in &faces {
        let face = topo.face_mut(id).unwrap();
        face.set_reversed(!face.is_reversed());
    }
    for (z, up) in [(8., false), (16., true)] {
        let mut corners = [[0., 0.], [side, 0.], [side, side], [0., side]];
        if !up {
            corners.reverse();
        }
        let ids = corners.map(|[x, y]| topo.add_vertex(Vertex::new(Point3::new(x, y, z), 1e-7)));
        let edges = (0..4)
            .map(|k| Edge::new(ids[k], ids[(k + 1) % 4], EdgeCurve::Line))
            .map(|edge| OrientedEdge::new(topo.add_edge(edge), true))
            .collect();
        let wire = topo.add_wire(Wire::new(edges, true).unwrap());
        let n = if up { 1. } else { -1. };
        let plane = FaceSurface::Plane {
            normal: Vec3::new(0., 0., n),
            d: n * z,
        };
        faces.push(topo.add_face(Face::new(wire, vec![], plane)));
    }
    let shell = topo.add_shell(Shell::new(faces).unwrap());
    let open = topo.add_solid(Solid::new(shell, vec![]));
    assert!(!validate_solid(&topo, open).unwrap().is_valid());
    let volume = solid_volume(&topo, open, 0.05);
    assert!(volume.is_err(), "{volume:?}");
}

/// Splits one straight edge of a face without an oval at its middle, on
/// that face only. The rest of the body keeps the whole edge.
fn split_on_one_face(topo: &mut Topology, faces: &mut [FaceId]) {
    let straight = |topo: &Topology, id: FaceId| {
        let wire = topo.wire(topo.face(id).unwrap().outer_wire()).unwrap();
        let mut edges = wire.edges().iter();
        edges.all(|oe| matches!(topo.edge(oe.edge()).unwrap().curve(), EdgeCurve::Line))
    };
    let index = faces.iter().position(|&id| straight(topo, id)).unwrap();
    let face = topo.face(faces[index]).unwrap();
    let (surface, inner) = (face.surface().clone(), face.inner_wires().to_vec());
    let reversed = face.is_reversed();
    let mut edges = topo.wire(face.outer_wire()).unwrap().edges().to_vec();
    let first = edges[0];
    let edge = topo.edge(first.edge()).unwrap();
    let mut ends = [edge.start(), edge.end()];
    if !first.is_forward() {
        ends.reverse();
    }
    let [a, b] = ends.map(|v| topo.vertex(v).unwrap().point());
    let middle = topo.add_vertex(Vertex::new(a + (b - a) * 0.5, 1e-7));
    let halves = [(ends[0], middle), (middle, ends[1])]
        .map(|(a, b)| topo.add_edge(Edge::new(a, b, EdgeCurve::Line)))
        .map(|id| OrientedEdge::new(id, true));
    edges.splice(0..1, halves);
    let wire = topo.add_wire(Wire::new(edges, true).unwrap());
    let mut face = Face::new(wire, inner, surface);
    face.set_reversed(reversed);
    faces[index] = topo.add_face(face);
}

/// An edge split on one of its two faces only is used once, and so are its
/// halves. The body is unsewn there and still closed, so it is measured, by
/// the general route. The split sits on the outer shell or on a cavity's.
#[test]
fn an_edge_split_on_one_face_does_not_open_the_shell() {
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    let mut topo = Topology::new();
    let ring = make_torus(&mut topo, BIG, SMALL, 32).unwrap();
    let blank = make_box(&mut topo, 12., 12., 12.).unwrap();
    let pose = Mat4::rotation_y(TILT) * Mat4::translation(-6., -6., -0.75);
    transform_solid(&mut topo, blank, &pose).unwrap();
    let fused = boolean_with_context(&mut topo, BooleanOp::Fuse, ring, blank, &context)
        .unwrap()
        .solid;
    let whole = solid_volume(&topo, fused, 0.05).unwrap();
    let mut faces = solid_faces(&topo, fused).unwrap();
    split_on_one_face(&mut topo, &mut faces);
    let shell = topo.add_shell(Shell::new(faces).unwrap());
    let split = topo.add_solid(Solid::new(shell, vec![]));
    let volume = solid_volume(&topo, split, 0.05).unwrap();
    assert!((volume - whole).abs() < 1e-6 * whole, "{volume} vs {whole}");

    let hole = make_box(&mut topo, 1., 1., 1.).unwrap();
    transform_solid(&mut topo, hole, &(pose * Mat4::translation(5., 5., 5.))).unwrap();
    let mut walls = solid_faces(&topo, hole).unwrap();
    for &id in &walls {
        let face = topo.face_mut(id).unwrap();
        face.set_reversed(!face.is_reversed());
    }
    split_on_one_face(&mut topo, &mut walls);
    let cavity = topo.add_shell(Shell::new(walls).unwrap());
    let outer = topo.solid(fused).unwrap().outer_shell();
    let hollow = topo.add_solid(Solid::new(outer, vec![cavity]));
    let volume = solid_volume(&topo, hollow, 0.05).unwrap();
    assert!((volume - whole + 1.).abs() < 1e-6 * whole, "{volume}");
}
