//! A sphere face bounded by one latitude ring must be integrated on its own
//! side of that ring.
//!
//! `solid_volume` sends a sphere face whose outer wire is a constant-`v`
//! parallel to the analytic cap integrator, which picks the cap above or
//! below the ring from the ring's `u`-winding in the sphere's own frame
//! (B50, PR #612). The 2026-09-25 mutation run left that choice unpinned:
//! reversing it, or letting a full ring read as zero winding, survived the
//! whole operations suite. Two blind spots hid it:
//!
//! * A sphere centred at the origin gives both caps of a ring the same
//!   volume term, `(1/3)∫ P·n dA` with `P·n = r`, so either side "measures
//!   right". Only the centre's offset along the sphere axis separates them,
//!   so every body here is placed off the origin along that axis.
//! * The two hemispheres of a whole sphere swap together: a reversed choice
//!   integrates each hemisphere on the other's side and the sum is unchanged.
//!   A body with ONE cap face exposes a reversed choice; a whole sphere
//!   exposes a choice that puts both hemispheres on the same side.
//! * A ring that reads as zero winding falls back to projecting the ring's
//!   centroid. Off the equator that centroid sits on the axis on the cap's
//!   own side and still answers right; ON the equator it is the sphere centre
//!   and carries no side at all. The exact booleans here never produce a
//!   single-circle equatorial rim (a box face through the centre is refused
//!   as `ExactOnlyUnattainable`), so that case is a hand-assembled dome, the
//!   shape an imported part with a hemispherical boss carries.
//!
//! Oracles: closed forms (spherical cap `πh²(3r − h)/3`, box, bore), the
//! boundary-trimmed Gauss integral (`mass_properties`) as a second route,
//! and rigid-translation invariance.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_math::mat::Mat4;
use remus_math::surfaces::SphericalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::{mass_properties, solid_volume};
use remus_operations::primitives::{make_box, make_cylinder, make_sphere};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::wire::{OrientedEdge, Wire};

/// Both routes within round-off of the closed form. The analytic cap and
/// the Gauss integral are exact here (measured to 1 ulp), so any cap on the
/// wrong side of its ring, off by a whole-cap term, fails by orders of
/// magnitude.
fn assert_volume(topo: &Topology, solid: SolidId, expected: f64, what: &str) {
    let measured = solid_volume(topo, solid, 1e-3).unwrap();
    let gauss = mass_properties(topo, solid).unwrap().mass;
    for (route, v) in [("solid_volume", measured), ("mass_properties", gauss)] {
        assert!(
            (v - expected).abs() <= 1e-9 * expected,
            "{what}: {route} {v} vs closed form {expected}"
        );
    }
}

/// The number of sphere faces bounded by a single ring (no holes), the
/// premise every body here relies on.
fn ring_bounded_sphere_faces(topo: &Topology, solid: SolidId) -> usize {
    remus_topology::explorer::solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&f| {
            let face = topo.face(f).unwrap();
            matches!(face.surface(), FaceSurface::Sphere(_)) && face.inner_wires().is_empty()
        })
        .count()
}

/// Rigid placements of a finished body. Each moves the sphere centre off
/// the origin ALONG the sphere axis, the only offset that separates a cap
/// from its complement.
fn placements() -> [Mat4; 3] {
    [
        Mat4::translation(7.0, -3.0, 11.0),
        Mat4::translation(-4.0, 2.0, -9.0),
        Mat4::translation(1.0, 1.0, 25.0) * Mat4::rotation_x(0.6),
    ]
}

/// A 10×10×5 box with a spherical cap of radius 3 and height 2 on it: fused
/// on the top (a dome) or cut from the bottom (a dimple). The sphere is
/// placed with its axis up, or flipped upside down, so the cap is the upper
/// or the lower cap of its own frame and the ring is traversed each way.
fn capped_box(op: BooleanOp, flip: bool) -> (Topology, SolidId, f64) {
    let (r, h) = (3.0_f64, 2.0_f64);
    let cap = PI * h * h * (3.0 * r - h) / 3.0;
    let (centre_z, expected) = match op {
        BooleanOp::Fuse => (5.0 - (r - h), 500.0 + cap),
        BooleanOp::Cut => (-(r - h), 500.0 - cap),
        BooleanOp::Intersect => unreachable!("only a dome and a dimple are built"),
    };
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 10.0, 10.0, 5.0).unwrap();
    let sphere = make_sphere(&mut topo, r, 16).unwrap();
    let frame = if flip {
        Mat4::rotation_x(PI)
    } else {
        Mat4::identity()
    };
    transform_solid(
        &mut topo,
        sphere,
        &(Mat4::translation(5.0, 5.0, centre_z) * frame),
    )
    .unwrap();
    let body = boolean(&mut topo, op, block, sphere).unwrap();
    (topo, body, expected)
}

/// One cap face per body: its side of the ring decides the volume.
#[test]
fn a_single_sphere_cap_is_measured_on_its_own_side_of_the_ring() {
    for (op, what) in [(BooleanOp::Fuse, "dome"), (BooleanOp::Cut, "dimple")] {
        for flip in [false, true] {
            let what = format!("{what} (sphere axis flipped: {flip})");
            let (topo, body, expected) = capped_box(op, flip);
            assert_eq!(
                ring_bounded_sphere_faces(&topo, body),
                1,
                "{what}: premise: one ring-bounded cap face"
            );
            assert_volume(&topo, body, expected, &what);
            for place in placements() {
                let mut moved = topo.clone();
                transform_solid(&mut moved, body, &place).unwrap();
                assert_volume(&moved, body, expected, &format!("{what} moved"));
            }
        }
    }
}

/// A plate with a through bore (so the body takes the per-face route) and a
/// separate whole sphere: its two hemispheres meet on one equator ring and
/// must land on opposite sides of it.
#[test]
fn the_hemispheres_of_a_whole_sphere_land_on_opposite_sides_of_their_ring() {
    let r = 1.5_f64;
    let expected = 30.0 * 30.0 * 10.0 - PI * 9.0 * 10.0 + 4.0 / 3.0 * PI * r.powi(3);
    for (i, place) in [
        Mat4::translation(40.0, 5.0, 3.0),
        Mat4::translation(40.0, 5.0, 3.0) * Mat4::rotation_x(PI),
        Mat4::translation(40.0, 5.0, -7.0) * Mat4::rotation_y(0.7),
    ]
    .into_iter()
    .enumerate()
    {
        let mut topo = Topology::new();
        let plate = make_box(&mut topo, 30.0, 30.0, 10.0).unwrap();
        let bore = make_cylinder(&mut topo, 3.0, 30.0).unwrap();
        transform_solid(&mut topo, bore, &Mat4::translation(15.0, 15.0, -10.0)).unwrap();
        let bored = boolean(&mut topo, BooleanOp::Cut, plate, bore).unwrap();
        let sphere = make_sphere(&mut topo, r, 13).unwrap();
        transform_solid(&mut topo, sphere, &place).unwrap();
        let body = boolean(&mut topo, BooleanOp::Fuse, bored, sphere).unwrap();
        assert_eq!(
            ring_bounded_sphere_faces(&topo, body),
            2,
            "placement {i}: premise: two hemispheres on one ring"
        );
        assert_volume(&topo, body, expected, &format!("placement {i}"));
    }
}

/// A 10×10×5 block with a radius-3 hemispherical dome on its top, centred at
/// (5, 5, 5): the dome's only boundary is one closed circle edge on the
/// sphere's own equator, which the block's top keeps as its hole.
///
/// `rim_ccw` chooses the circle's parametric direction (counter-clockwise
/// about +z, so the dome runs it forward, or clockwise, so the dome runs it
/// reversed) and `start` the angle of its seam vertex in the sphere frame.
fn domed_block(topo: &mut Topology, rim_ccw: bool, start: f64) -> SolidId {
    let block = make_box(topo, 10.0, 10.0, 5.0).unwrap();
    let mut faces = remus_topology::explorer::solid_faces(topo, block).unwrap();
    let top = *faces
        .iter()
        .find(|&&f| {
            matches!(topo.face(f).unwrap().surface(),
                FaceSurface::Plane { normal, d } if normal.z() > 0.5 && (*d - 5.0).abs() < 1e-12)
        })
        .unwrap();
    let centre = Point3::new(5.0, 5.0, 5.0);
    let up = Vec3::new(0.0, 0.0, 1.0);
    let rim = remus_topology::builder::make_circle_edge_with_ref(
        topo,
        centre,
        if rim_ccw { up } else { -up },
        3.0,
        Vec3::new(start.cos(), start.sin(), 0.0),
        1e-7,
    )
    .unwrap();
    // The top runs the rim clockwise about +z (a hole), the dome
    // counter-clockwise about its outward normal.
    let hole = topo.add_wire(Wire::new(vec![OrientedEdge::new(rim, !rim_ccw)], true).unwrap());
    let outer = topo.face(top).unwrap().outer_wire();
    topo.set_face_boundary_wires(top, outer, vec![hole])
        .unwrap();
    let dome_rim = topo.add_wire(Wire::new(vec![OrientedEdge::new(rim, rim_ccw)], true).unwrap());
    let sphere = SphericalSurface::with_frame(centre, 3.0, up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    faces.push(topo.add_face(Face::new(dome_rim, vec![], FaceSurface::Sphere(sphere))));
    remus_operations::sew::make_solid_from_shared_faces(topo, &faces).unwrap()
}

/// The dome is the cap ABOVE its equatorial rim for every rim direction and
/// seam angle: the rim's winding decides it, and the centroid fallback
/// cannot (on the equator it is the sphere centre).
#[test]
fn an_equatorial_dome_is_measured_above_its_rim() {
    let expected = 500.0 + 2.0 / 3.0 * PI * 27.0;
    // Seam angles: the frame's x-axis, and two where the ring's first and
    // last samples sit in the windows that a wrong closing step would push
    // below a half turn.
    for rim_ccw in [true, false] {
        for start in [0.0, -0.3 * PI, 1.1] {
            let what = format!("dome (rim counter-clockwise: {rim_ccw}, seam at {start:.3})");
            let mut topo = Topology::new();
            let body = domed_block(&mut topo, rim_ccw, start);
            assert!(
                remus_operations::validate::validate_solid(&topo, body)
                    .unwrap()
                    .is_valid(),
                "{what}: premise: the assembled dome validates"
            );
            assert_eq!(ring_bounded_sphere_faces(&topo, body), 1, "{what}");
            assert_volume(&topo, body, expected, &what);
            for place in placements() {
                let mut moved = topo.clone();
                transform_solid(&mut moved, body, &place).unwrap();
                assert_volume(&moved, body, expected, &format!("{what} moved"));
            }
        }
    }
}

/// Each result has its own oracle. Conservation alone can hide opposite
/// errors in the two readings of the same circular section.
fn check_pair(topo: &Topology, a: SolidId, b: SolidId, av: f64, bv: f64, common: f64) {
    for (x, y, xv) in [(a, b, av), (b, a, bv)] {
        for (op, expected) in [
            (BooleanOp::Intersect, common),
            (BooleanOp::Fuse, av + bv - common),
            (BooleanOp::Cut, xv - common),
        ] {
            let mut t = topo.clone();
            let result = boolean(&mut t, op, x, y).unwrap();
            assert_volume(&t, result, expected, &format!("{x:?} {op:?} {y:?}"));
        }
    }
}

#[test]
fn oblique_sphere_sections_preserve_volume_in_both_orders() {
    let r: f64 = 3.5;
    let ball = 4.0 * PI * r.powi(3) / 3.0;
    // A 32-piece equator plus a hole also exercises the partition
    // recovery path above the ordinary trim sampling budget.
    for (segments, place) in [
        (32, Mat4::identity()),
        (
            16,
            Mat4::translation(-7.0, 2.0, 11.0) * Mat4::rotation_x(0.34),
        ),
    ] {
        let mut topo = Topology::new();
        let a = make_sphere(&mut topo, r, segments).unwrap();
        transform_solid(&mut topo, a, &place).unwrap();
        let tilt = place * Mat4::rotation_z(0.7) * Mat4::rotation_y(0.83);

        // Plane clipping a cap split by the stored equator. Moving the
        // plane to the pole must also preserve the circular boundary.
        for d in [1.0, r * 0.83_f64.cos()] {
            let b = make_box(&mut topo, 14.0, 14.0, 14.0).unwrap();
            transform_solid(&mut topo, b, &(tilt * Mat4::translation(-7.0, -7.0, d))).unwrap();
            let h = r - d;
            let cap = PI * h * h * (r - h / 3.0);
            check_pair(&topo, a, b, ball, 14.0_f64.powi(3), cap);

            // Integrate the disks at axial station z independently of
            // the boundary integral, including all mixed inertia terms.
            let mut t = topo.clone();
            let result = boolean(&mut t, BooleanOp::Intersect, a, b).unwrap();
            let props = mass_properties(&t, result).unwrap();
            let expected_area = 2.0 * PI * r * h + PI * (r - d) * (r + d);
            let area: f64 = remus_topology::explorer::solid_faces(&t, result)
                .unwrap()
                .into_iter()
                .map(|face| {
                    remus_check::properties::face_integrator::integrate_face_area(&t, face, 8)
                        .unwrap()
                })
                .sum();
            assert!(
                (area - expected_area).abs() < 1e-9 * r * r,
                "{area} vs {expected_area}"
            );
            let centre = tilt.mul_point(Point3::new(0.0, 0.0, 0.0));
            let axis = tilt.mul_point(Point3::new(0.0, 0.0, 1.0)) - centre;
            let z_bar = PI * (r * r - d * d).powi(2) / (4.0 * cap);
            assert!((props.center - (centre + axis * z_bar)).length() < 1e-9 * r);
            let axial = |z: f64| PI * (r * r * z.powi(3) / 3.0 - z.powi(5) / 5.0);
            let radial = |z: f64| {
                PI / 4.0 * (r.powi(4) * z - 2.0 * r * r * z.powi(3) / 3.0 + z.powi(5) / 5.0)
            };
            let zz = axial(r) - axial(d) - cap * z_bar * z_bar;
            let xx = radial(r) - radial(d);
            for (i, row) in props.matrix_of_inertia().iter().enumerate() {
                for (j, &got) in row.iter().enumerate() {
                    let expected =
                        if i == j { xx + zz } else { 0.0 } + (xx - zz) * axis.0[i] * axis.0[j];
                    assert!(
                        (got - expected).abs() < 1e-9 * cap * r * r,
                        "I[{i},{j}] {got} vs {expected}"
                    );
                }
            }
        }

        // A central bore leaves a napkin ring of height 2z. Its two
        // patches have a split great circle and a tilted circular hole.
        let bore = 1.4;
        let b = make_cylinder(&mut topo, bore, 14.0).unwrap();
        transform_solid(&mut topo, b, &(tilt * Mat4::translation(0.0, 0.0, -7.0))).unwrap();
        let z = (r * r - bore * bore).sqrt();
        check_pair(
            &topo,
            a,
            b,
            ball,
            PI * bore * bore * 14.0,
            ball - 4.0 * PI * z.powi(3) / 3.0,
        );
    }
}

#[test]
fn sphere_lens_keeps_its_volume_far_from_the_origin() {
    let (r, s) = (9.470_262_541_821_26_f64, 7.252_971_928_803_256_f64);
    let place = Mat4([
        [
            0.802_363_461_244_599_8,
            -0.181_876_235_969_075_07,
            0.568_448_687_965_155_8,
            -8_626.195_617_618_08,
        ],
        [
            -0.513_711_948_626_386_6,
            -0.695_310_097_777_354_1,
            0.502_636_948_271_142_6,
            19_599.241_797_850_435,
        ],
        [
            0.303_830_396_599_922_95,
            -0.695_316_404_752_949_9,
            -0.651_323_412_279_464_9,
            26_848.301_545_999_8,
        ],
        [0.0, 0.0, 0.0, 1.0],
    ]);
    let other = Point3::new(
        -8_622.592_740_430_784,
        19_596.935_061_377_57,
        26_849.665_844_921_16,
    );
    let offset = other - place.mul_point(Point3::new(0.0, 0.0, 0.0));
    let d = offset.length();
    let lens =
        PI * (r + s - d).powi(2) * (d * d + 2.0 * d * (r + s) - 3.0 * (r - s).powi(2)) / (12.0 * d);
    let mut topo = Topology::new();
    let a = make_sphere(&mut topo, r, 16).unwrap();
    let b = make_sphere(&mut topo, s, 16).unwrap();
    transform_solid(&mut topo, a, &place).unwrap();
    let mut second = place;
    for (row, x) in second.0.iter_mut().zip(other.0) {
        row[3] = x;
    }
    transform_solid(&mut topo, b, &second).unwrap();
    check_pair(
        &topo,
        a,
        b,
        4.0 * PI * r.powi(3) / 3.0,
        4.0 * PI * s.powi(3) / 3.0,
        lens,
    );
}

fn split_circle(
    topo: &mut Topology,
    circle: &remus_math::curves::Circle3D,
    n: u32,
) -> remus_topology::wire::WireId {
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::vertex::Vertex;

    let phase = |i| 2. * PI * f64::from(i) / f64::from(n);
    let verts = (0..n)
        .map(|i| topo.add_vertex(Vertex::new(circle.evaluate(phase(i)), 1e-9)))
        .collect::<Vec<_>>();
    let edges = (0..n)
        .map(|i| {
            let mut e = Edge::new(
                verts[i as usize],
                verts[((i + 1) % n) as usize],
                EdgeCurve::Circle(circle.clone()),
            );
            e.set_trim(Some((phase(i), phase(i + 1))));
            OrientedEdge::new(topo.add_edge(e), true)
        })
        .collect();
    topo.add_wire(Wire::new(edges, true).unwrap())
}

#[test]
fn a_shallow_two_rim_band_preserves_volume_about_the_pole() {
    use remus_check::properties::face_integrator::integrate_face_fixed_about;
    use remus_math::curves::Circle3D;
    let origin = Point3::new(0., 0., 0.);
    let axis = Vec3::new(0.6, 0., 0.8);
    let tilt = 1e-4_f64;
    let inner = axis * tilt.cos() + Vec3::new(0., 1., 0.) * tilt.sin();
    let (h, k) = (5e-7_f64, 2e-7_f64);
    let rim = |n: Vec3, z: f64, sense: f64| {
        Circle3D::new(origin + n * (1. - z), n * sense, (z * (2. - z)).sqrt()).unwrap()
    };
    let mut topo = Topology::new();
    let outer = split_circle(&mut topo, &rim(axis, h, 1.), 64);
    let hole = split_circle(&mut topo, &rim(inner, k, -1.), 4);
    let sphere = SphericalSurface::new(origin, 1.).unwrap();
    let face = topo.add_face(Face::new(outer, vec![hole], FaceSurface::Sphere(sphere)));
    let m = integrate_face_fixed_about(&topo, face, 8, origin + axis).unwrap();
    let loss = 2. * (tilt / 2.).sin().powi(2);
    let expected = PI / 3. * (h * h - k * k - loss * k * (2. - k));
    assert!((m.area - 2. * PI * (h - k)).abs() < 1e-16);
    assert!(
        (m.volume - expected).abs() < 1e-6 * expected,
        "{} vs {expected}",
        m.volume
    );
}

#[test]
fn a_partitioned_oblique_rim_has_the_same_area_and_flux() {
    use remus_check::properties::face_integrator::{integrate_face, integrate_face_area};
    use remus_math::curves::Circle3D;
    let origin = Point3::new(0., 0., 0.);
    let axis = Vec3::new(0.6, 0., 0.8);
    let r: f64 = 5.;
    for height in [2.0_f64, 5e-5] {
        let rho = (height * (2. * r - height)).sqrt();
        let circle = Circle3D::new(origin + axis * (r - height), axis, rho).unwrap();
        let expected = 2. * PI * r * height;
        for n in [4_u32, 64] {
            let mut topo = Topology::new();
            let wire = split_circle(&mut topo, &circle, n);
            let sphere = SphericalSurface::new(origin, r).unwrap();
            let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Sphere(sphere)));
            let full = integrate_face(&topo, face, 8).unwrap();
            let area = integrate_face_area(&topo, face, 8).unwrap();
            assert!((full.area - expected).abs() < 1e-10);
            assert!((area - expected).abs() < 1e-10);
            assert!((full.volume - r * expected / 3.).abs() < 1e-10);
        }
    }
}

#[test]
fn tiny_tilted_lens_preserves_the_cap_volume_scale() {
    let (r, s, d) = (
        16.947_156_662_805_704,
        8.908_054_247_249_326,
        25.855_202_002_000_78,
    );
    let place = Mat4::translation(62., 86., 74.) * Mat4::rotation_z(0.72) * Mat4::rotation_y(-0.82);
    let mut topo = Topology::new();
    let a = make_sphere(&mut topo, r, 16).unwrap();
    let b = make_sphere(&mut topo, s, 16).unwrap();
    transform_solid(&mut topo, b, &Mat4::translation(d, 0., 0.)).unwrap();
    for solid in [a, b] {
        transform_solid(&mut topo, solid, &place).unwrap();
    }
    // Factored heights avoid subtracting two nearly equal ball volumes.
    let cap = |r: f64, s: f64| {
        let h = (r + s - d) * (d + s - r) / (2. * d);
        PI * h * h * (r - h / 3.)
    };
    let expected = cap(r, s) + cap(s, r);
    for (left, right) in [(a, b), (b, a)] {
        let mut copy = topo.clone();
        let solid = boolean(&mut copy, BooleanOp::Intersect, left, right).unwrap();
        let mass = mass_properties(&copy, solid).unwrap().mass;
        assert!(
            (mass - expected).abs() < expected * 1e-3,
            "{mass} vs {expected}"
        );
    }
}
