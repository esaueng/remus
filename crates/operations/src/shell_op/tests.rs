// Modified for Remus by Esau Engineering. See NOTICE for attribution.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::print_stderr,
    clippy::cast_possible_wrap,
    clippy::panic
)]

use remus_math::tolerance::Tolerance;
use remus_topology::Topology;
use remus_topology::test_utils::make_unit_cube_manifold;

use super::*;

#[test]
fn rim_containment_work_limit_is_bounded() {
    let loop_count = 1_024_usize;
    let members: Vec<_> = (0..loop_count).collect();
    let polygons = vec![vec![Point3::new(0.0, 0.0, 0.0); 4]; loop_count];
    assert!(
        rim_containment_work(&members, &polygons)
            .is_none_or(|work| work > MAX_RIM_CONTAINMENT_WORK)
    );

    let ordinary_members: Vec<_> = (0..4).collect();
    assert!(
        rim_containment_work(&ordinary_members, &polygons)
            .is_some_and(|work| work <= MAX_RIM_CONTAINMENT_WORK)
    );
}

/// Helper: get face IDs matching a given normal direction.
fn find_faces_by_normal(topo: &Topology, solid: SolidId, target_normal: Vec3) -> Vec<FaceId> {
    let tol = Tolerance::loose();
    let s = topo.solid(solid).unwrap();
    let sh = topo.shell(s.outer_shell()).unwrap();
    let mut result = Vec::new();
    for &fid in sh.faces() {
        let f = topo.face(fid).unwrap();
        if let FaceSurface::Plane { normal, .. } = f.surface()
            && tol.approx_eq(normal.x(), target_normal.x())
            && tol.approx_eq(normal.y(), target_normal.y())
            && tol.approx_eq(normal.z(), target_normal.z())
        {
            result.push(fid);
        }
    }
    result
}

#[test]
fn shell_closed_box() {
    let mut topo = Topology::new();
    let cube = make_unit_cube_manifold(&mut topo);

    let result = shell(&mut topo, cube, 0.1, &[]).unwrap();

    let s = topo.solid(result).unwrap();
    let sh = topo.shell(s.outer_shell()).unwrap();

    assert_eq!(sh.faces().len(), 6);
    assert_eq!(s.inner_shells().len(), 1);
    assert_eq!(topo.shell(s.inner_shells()[0]).unwrap().faces().len(), 6);
    assert_eq!(
        remus_topology::explorer::solid_faces(&topo, result)
            .unwrap()
            .len(),
        12
    );
}

#[test]
fn closed_hollows_have_inward_cavities_and_subtract_their_moments() {
    use crate::measure::{mass_properties, shell_signed_volume};
    use crate::primitives::{make_box, make_cylinder, make_sphere};
    use remus_io::arena_io::serialize_solid;
    use std::f64::consts::PI;

    // Similar concentric solids with half-extent r = 4 outside, 3 inside.
    // Volume is k r³ and each principal moment is c times volume times r².
    let mut topo = Topology::new();
    for (source, center, k, factors) in [
        (
            make_box(&mut topo, 8.0, 8.0, 8.0).unwrap(),
            Point3::new(4.0, 4.0, 4.0),
            8.0,
            [2.0 / 3.0; 3],
        ),
        (
            make_cylinder(&mut topo, 4.0, 8.0).unwrap(),
            Point3::new(0.0, 0.0, 4.0),
            2.0 * PI,
            [7.0 / 12.0, 7.0 / 12.0, 0.5],
        ),
        (
            make_sphere(&mut topo, 4.0, 32).unwrap(),
            Point3::new(0.0, 0.0, 0.0),
            4.0 * PI / 3.0,
            [0.4; 3],
        ),
    ] {
        let before = serialize_solid(&topo, source).unwrap();
        let hollow = shell(&mut topo, source, 1.0, &[]).unwrap();
        assert_eq!(serialize_solid(&topo, source).unwrap(), before);
        let report = crate::validate::validate_solid(&topo, hollow).unwrap();
        assert!(report.is_valid(), "{report:?}");
        let body = topo.solid(hollow).unwrap();
        assert_eq!(body.inner_shells().len(), 1);
        let outer = shell_signed_volume(&topo, body.outer_shell(), 8).unwrap();
        let inner = shell_signed_volume(&topo, body.inner_shells()[0], 8).unwrap();
        assert!((outer - k * 64.0).abs() < 1e-9 * outer);
        assert!((inner + k * 27.0).abs() < 1e-9 * -inner);
        let props = mass_properties(&topo, hollow).unwrap();
        assert!((props.mass - k * (64.0 - 27.0)).abs() < 1e-9 * props.mass);
        assert!((props.center - center).length() < 1e-9);
        for (actual, factor) in props.inertia[..3].iter().zip(factors) {
            let expected = factor * k * (4.0_f64.powi(5) - 3.0_f64.powi(5));
            assert!((actual - expected).abs() < 1e-9 * expected, "{props:?}");
        }
        assert!(props.inertia[3..].iter().all(|p| p.abs() < 1e-9));
    }
}

#[test]
fn only_sealed_lumps_get_inner_shells() {
    use crate::primitives::make_box;
    use remus_math::mat::Mat4;
    use remus_topology::explorer::solid_faces;
    use remus_topology::shell::Shell;
    use remus_topology::solid::Solid;

    let mut topo = Topology::new();
    let left = make_box(&mut topo, 4.0, 4.0, 4.0).unwrap();
    let right = make_box(&mut topo, 4.0, 4.0, 4.0).unwrap();
    crate::transform::transform_solid(&mut topo, right, &Mat4::translation(10.0, 0.0, 0.0))
        .unwrap();
    let top = find_faces_by_normal(&topo, left, Vec3::new(0.0, 0.0, 1.0));
    let mut faces = solid_faces(&topo, left).unwrap();
    faces.extend(solid_faces(&topo, right).unwrap());
    let outer = topo.add_shell(Shell::new(faces).unwrap());
    let pair = topo.add_solid(Solid::new(outer, vec![]));
    for (open, cavities, outer_count) in [(&[][..], 2, 12), (top.as_slice(), 1, 17)] {
        let hollow = shell(&mut topo, pair, 0.5, open).unwrap();
        let report = crate::validate::validate_solid(&topo, hollow).unwrap();
        assert!(report.is_valid(), "{report:?}");
        let body = topo.solid(hollow).unwrap();
        assert_eq!(
            topo.shell(body.outer_shell()).unwrap().faces().len(),
            outer_count
        );
        assert_eq!(body.inner_shells().len(), cavities);
        for &cavity in body.inner_shells() {
            assert_eq!(topo.shell(cavity).unwrap().faces().len(), 6);
        }
    }
}

#[test]
fn shell_open_top() {
    let mut topo = Topology::new();
    let cube = make_unit_cube_manifold(&mut topo);

    let top_faces = find_faces_by_normal(&topo, cube, Vec3::new(0.0, 0.0, 1.0));
    assert_eq!(top_faces.len(), 1, "should find exactly one +Z face");

    let result = shell(&mut topo, cube, 0.1, &top_faces).unwrap();

    let s = topo.solid(result).unwrap();
    let sh = topo.shell(s.outer_shell()).unwrap();

    // 5 outer + 5 inner + 1 annular rim = 11 faces
    assert!(s.inner_shells().is_empty());
    assert_eq!(sh.faces().len(), 11, "open-top shell should have 11 faces");

    // Check volume accuracy: 1 - 0.8*0.8*0.9 = 0.424
    let vol = crate::measure::solid_volume(&topo, result, 0.01).unwrap();
    let expected = 1.0 - 0.8 * 0.8 * 0.9;
    eprintln!("[shell_open_top] volume: {vol:.6}, expected: {expected:.6}");
}

#[test]
fn open_shell_requires_room_between_all_opposing_walls() {
    use crate::primitives::make_box;
    use remus_math::mat::Mat4;
    let mut topo = Topology::new();
    let up = Vec3::new(0., 0., 1.);
    for (w, d, h, t) in [
        // Both pairs of side walls cross and the floor rises past the opening.
        (
            6.553_092_719_288_192,
            4.526_565_423_850_819,
            3.201_104_312_269_773_5,
            3.473_912_045_568_288,
        ),
        (6.5, 4.5, 3.2, 3.5),
        (6.5, 4.5, 9., 3.5),
        (6.5, 4.5, 9., 2.25),
        (6.5, 4.5, 1., 1.25),
    ] {
        let solid = make_box(&mut topo, w, d, h).unwrap();
        let top = find_faces_by_normal(&topo, solid, up);
        let counts = |topo: &Topology| {
            (
                topo.num_vertices(),
                topo.num_edges(),
                topo.num_wires(),
                topo.num_faces(),
                topo.num_shells(),
                topo.num_solids(),
            )
        };
        let before = counts(&topo);
        let result = shell(&mut topo, solid, t, &top);
        assert!(
            matches!(result, Err(crate::OperationsError::InvalidInput { .. })),
            "{w} × {d} × {h}, wall {t}: {result:?}"
        );
        assert_eq!(counts(&topo), before);
    }

    let body = make_box(&mut topo, 6.5, 4.5, 3.2).unwrap();
    let top = find_faces_by_normal(&topo, body, up);
    let placement =
        Mat4::translation(-23., 17., 5.) * Mat4::rotation_x(0.8) * Mat4::rotation_y(-0.4);
    crate::transform::transform_solid(&mut topo, body, &placement).unwrap();
    assert!(matches!(
        shell(&mut topo, body, 3.5, &top),
        Err(crate::OperationsError::InvalidInput { .. })
    ));
    let thin = shell(&mut topo, body, 2.24, &top).unwrap();
    let volume = crate::measure::solid_volume(&topo, thin, 0.01).unwrap();
    assert!((volume - (6.5 * 4.5 * 3.2 - 2.02 * 0.02 * 0.96)).abs() < 1e-5);

    // Removing both end faces leaves no floor. Thickness can exceed the height.
    let solid = make_box(&mut topo, 6.5, 4.5, 1.).unwrap();
    let mut ends = find_faces_by_normal(&topo, solid, up);
    ends.extend(find_faces_by_normal(&topo, solid, -up));
    let sleeve = shell(&mut topo, solid, 1.25, &ends).unwrap();
    let volume = crate::measure::solid_volume(&topo, sleeve, 0.01).unwrap();
    assert!((volume - (6.5 * 4.5 - 4. * 2.)).abs() < 1e-9);
}

#[test]
fn nearly_opposite_shell_walls_use_the_available_span() {
    let mut topo = Topology::new();
    let body = crate::primitives::make_box(&mut topo, 4.5, 10., 6.).unwrap();
    let top = find_faces_by_normal(&topo, body, Vec3::new(0., 0., 1.));
    let left = find_faces_by_normal(&topo, body, Vec3::new(-1., 0., 0.))[0];
    // A small tilt of a stored normal keeps every vertex on the support
    // within its tolerance. Only the X walls run out of room.
    topo.face_mut(left)
        .unwrap()
        .set_surface(FaceSurface::Plane {
            normal: Vec3::new(-1., 2e-17, 0.),
            d: 0.,
        });
    assert!(matches!(
        shell(&mut topo, body, 2.5, &top),
        Err(crate::OperationsError::InvalidInput { .. })
    ));
    let valid = shell(&mut topo, body, 2., &top).unwrap();
    let volume = crate::measure::solid_volume(&topo, valid, 0.01).unwrap();
    assert!((volume - (4.5 * 10. * 6. - 0.5 * 6. * 4.)).abs() < 1e-8);
}

#[test]
fn shell_volume_decrease() {
    let mut topo = Topology::new();
    let cube = make_unit_cube_manifold(&mut topo);

    let original_vol = crate::measure::solid_volume(&topo, cube, 0.1).unwrap();

    let result = shell(&mut topo, cube, 0.1, &[]).unwrap();
    let shell_vol = crate::measure::solid_volume(&topo, result, 0.1).unwrap();

    // The shelled solid should have less volume than the original
    // (we removed the interior).
    assert!(
        shell_vol < original_vol,
        "shell volume ({shell_vol}) should be less than original ({original_vol})"
    );
    assert!(
        shell_vol > 0.0,
        "shell volume should be positive, got {shell_vol}"
    );
}

#[test]
fn shell_zero_thickness_error() {
    let mut topo = Topology::new();
    let cube = make_unit_cube_manifold(&mut topo);
    assert!(shell(&mut topo, cube, 0.0, &[]).is_err());
}

#[test]
fn shell_negative_thickness_error() {
    let mut topo = Topology::new();
    let cube = make_unit_cube_manifold(&mut topo);
    assert!(shell(&mut topo, cube, -0.1, &[]).is_err());
}

#[test]
fn shell_two_open_faces_volume() {
    let mut topo = Topology::new();
    let cube = make_unit_cube_manifold(&mut topo);

    let top = find_faces_by_normal(&topo, cube, Vec3::new(0.0, 0.0, 1.0));
    let bot = find_faces_by_normal(&topo, cube, Vec3::new(0.0, 0.0, -1.0));
    let mut open_faces = top;
    open_faces.extend(bot);
    assert_eq!(open_faces.len(), 2);

    let result = shell(&mut topo, cube, 0.1, &open_faces).unwrap();
    let vol = crate::measure::solid_volume(&topo, result, 0.01).unwrap();
    // Expected: 1.0 - 0.8*0.8*1.0 = 0.36
    assert!(vol > 0.1, "tube shell volume should be positive, got {vol}");
    assert!(
        vol < 1.0,
        "tube shell volume should be < original 1.0, got {vol}"
    );
}

/// Simulates the gridfinity "1×1 flat no-lip" pipeline:
/// rounded rectangle → extrude → shell (open top).
/// Reports face count and volume for debugging parity issues.
#[test]
fn shell_rounded_rect_extrude_diagnostics() {
    use crate::primitives::make_box;

    let mut topo = Topology::new();

    // Gridfinity dimensions: 41.5×41.5×21mm, 4mm corner radius, 1.2mm wall thickness
    let w = 41.5;
    let d = 41.5;
    let h = 21.0;
    let thickness = 1.2;

    // Use a simple box (no rounded corners) to isolate shell behavior.
    let box_solid = make_box(&mut topo, w, d, h).unwrap();

    let box_shell_data = topo
        .shell(topo.solid(box_solid).unwrap().outer_shell())
        .unwrap();
    let extrude_face_count = box_shell_data.faces().len();
    eprintln!("[diag] Box extrude face count: {extrude_face_count}");
    assert_eq!(extrude_face_count, 6);

    let top_faces = find_faces_by_normal(&topo, box_solid, Vec3::new(0.0, 0.0, 1.0));
    assert_eq!(top_faces.len(), 1, "should find exactly one top face");

    let shelled = shell(&mut topo, box_solid, thickness, &top_faces).unwrap();
    let sh = topo
        .shell(topo.solid(shelled).unwrap().outer_shell())
        .unwrap();
    let shell_face_count = sh.faces().len();
    eprintln!("[diag] Box shell face count: {shell_face_count}");
    // 5 outer + 5 inner + 1 annular rim = 11
    assert_eq!(shell_face_count, 11, "box shell should have 11 faces");

    let box_vol = crate::measure::solid_volume(&topo, box_solid, 0.01).unwrap();
    let expected_box_vol = w * d * h;
    eprintln!("[diag] Box volume: {box_vol:.2}, expected: {expected_box_vol:.2}");

    let vol = crate::measure::solid_volume(&topo, shelled, 0.01).unwrap();
    let expected_vol = w * d * h - (w - 2.0 * thickness) * (d - 2.0 * thickness) * (h - thickness);
    let pct = (vol - expected_vol).abs() / expected_vol;
    eprintln!("[diag] Shell volume: {vol:.2}, expected: {expected_vol:.2}, diff: {pct:.4}");

    for &fid in sh.faces() {
        let f = topo.face(fid).unwrap();
        let kind = match f.surface() {
            FaceSurface::Plane { .. } => "Plane",
            FaceSurface::Cylinder(_) => "Cylinder",
            FaceSurface::Cone(_) => "Cone",
            FaceSurface::Sphere(_) => "Sphere",
            FaceSurface::Torus(_) => "Torus",
            FaceSurface::Nurbs(_) => "Nurbs",
        };
        let wire = topo.wire(f.outer_wire()).unwrap();
        eprintln!(
            "[diag]   Face {}: {kind}, {} edges",
            fid.index(),
            wire.edges().len()
        );
    }

    assert!(
        pct < 0.05,
        "shell volume should be within 5% of expected, got {pct:.4}"
    );
}

/// Gridfinity exact parameters (r=4mm corner radius) diagnostic.
#[test]
fn shell_gridfinity_exact_params() {
    use remus_math::curves::Circle3D;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::Face;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    let mut topo = Topology::new();
    let tol = Tolerance::new();

    // Exact gridfinity 1×1 flat no-lip parameters
    let w = 41.5_f64; // 1 × 42 - 0.5 clearance
    let d = 41.5_f64;
    let h = 21.0_f64; // 3 height units × 7mm
    let r = 4.0_f64; // CORNER_RADIUS = SOCKET_CORNER_RADIUS = 4mm
    let thickness = 1.2_f64;

    let hw = w / 2.0;
    let hd = d / 2.0;

    let v0 = Point3::new(hw - r, -hd, 0.0);
    let v1 = Point3::new(hw, -hd + r, 0.0);
    let v2 = Point3::new(hw, hd - r, 0.0);
    let v3 = Point3::new(hw - r, hd, 0.0);
    let v4 = Point3::new(-hw + r, hd, 0.0);
    let v5 = Point3::new(-hw, hd - r, 0.0);
    let v6 = Point3::new(-hw, -hd + r, 0.0);
    let v7 = Point3::new(-hw + r, -hd, 0.0);

    let vids: Vec<_> = [v0, v1, v2, v3, v4, v5, v6, v7]
        .iter()
        .map(|p| topo.add_vertex(Vertex::new(*p, tol.linear)))
        .collect();

    let c_br = Point3::new(hw - r, -hd + r, 0.0);
    let c_tr = Point3::new(hw - r, hd - r, 0.0);
    let c_tl = Point3::new(-hw + r, hd - r, 0.0);
    let c_bl = Point3::new(-hw + r, -hd + r, 0.0);

    let z_axis = Vec3::new(0.0, 0.0, 1.0);

    let mk_line = |topo: &mut Topology, s, e| topo.add_edge(Edge::new(s, e, EdgeCurve::Line));
    let mk_arc = |topo: &mut Topology, s, e, center: Point3| {
        let circle = Circle3D::new(center, z_axis, r).unwrap();
        topo.add_edge(Edge::new(s, e, EdgeCurve::Circle(circle)))
    };

    let e_bot = mk_line(&mut topo, vids[7], vids[0]);
    let e_br = mk_arc(&mut topo, vids[0], vids[1], c_br);
    let e_right = mk_line(&mut topo, vids[1], vids[2]);
    let e_tr = mk_arc(&mut topo, vids[2], vids[3], c_tr);
    let e_top = mk_line(&mut topo, vids[3], vids[4]);
    let e_tl = mk_arc(&mut topo, vids[4], vids[5], c_tl);
    let e_left = mk_line(&mut topo, vids[5], vids[6]);
    let e_bl = mk_arc(&mut topo, vids[6], vids[7], c_bl);

    let wire = Wire::new(
        vec![
            OrientedEdge::new(e_bot, true),
            OrientedEdge::new(e_br, true),
            OrientedEdge::new(e_right, true),
            OrientedEdge::new(e_tr, true),
            OrientedEdge::new(e_top, true),
            OrientedEdge::new(e_tl, true),
            OrientedEdge::new(e_left, true),
            OrientedEdge::new(e_bl, true),
        ],
        true,
    )
    .unwrap();
    let wire_id = topo.add_wire(wire);
    let face = Face::new(
        wire_id,
        vec![],
        FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        },
    );
    let face_id = topo.add_face(face);

    let solid = crate::extrude::extrude(&mut topo, face_id, Vec3::new(0.0, 0.0, 1.0), h).unwrap();

    let sh_before = topo
        .shell(topo.solid(solid).unwrap().outer_shell())
        .unwrap();
    let fc_before = sh_before.faces().len();
    eprintln!("[gf-exact] Faces after extrude: {fc_before}");

    let top = find_faces_by_normal(&topo, solid, Vec3::new(0.0, 0.0, 1.0));
    assert_eq!(top.len(), 1, "one top face");

    let shelled = shell(&mut topo, solid, thickness, &top).unwrap();
    let sh2 = topo
        .shell(topo.solid(shelled).unwrap().outer_shell())
        .unwrap();
    let fc_after = sh2.faces().len();
    eprintln!("[gf-exact] Faces after shell: {fc_after}");

    let (f, e, v) = remus_topology::explorer::solid_entity_counts(&topo, shelled).unwrap();
    let chi = v as i64 - e as i64 + f as i64;
    eprintln!("[gf-exact] F={f}, E={e}, V={v}, χ={chi}");

    let vol = crate::measure::solid_volume(&topo, shelled, 0.01).unwrap();
    eprintln!("[gf-exact] Volume: {vol:.2}");

    let result = crate::validate::validate_solid(&topo, shelled);
    eprintln!("[gf-exact] Validation: {result:?}");

    let removed = crate::heal::unify_faces(&mut topo, shelled).unwrap();
    let sh3 = topo
        .shell(topo.solid(shelled).unwrap().outer_shell())
        .unwrap();
    let fc_unified = sh3.faces().len();
    eprintln!("[gf-exact] After unify_faces (removed {removed}): {fc_unified} faces");

    let (f2, e2, v2) = remus_topology::explorer::solid_entity_counts(&topo, shelled).unwrap();
    let chi2 = v2 as i64 - e2 as i64 + f2 as i64;
    eprintln!("[gf-exact] After unify: F={f2}, E={e2}, V={v2}, χ={chi2}");
}

/// Rounded rectangle extrusion → shell: the gridfinity "1×1 flat no-lip" path.
/// This test creates a face with lines + circle arcs, extrudes, then shells.
#[test]
fn shell_rounded_rect_with_arcs() {
    use remus_math::curves::Circle3D;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::Face;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    let mut topo = Topology::new();
    let tol = Tolerance::new();

    // Parameters matching gridfinity 1×1.
    let w = 41.5_f64;
    let d = 41.5_f64;
    let h = 21.0_f64;
    let r = 2.6_f64; // corner radius
    let thickness = 1.2_f64;

    // Rounded rectangle on XY at z=0:
    //   4 line segments + 4 quarter-circle arcs.
    // Vertices at the tangent points (where lines meet arcs).
    let hw = w / 2.0;
    let hd = d / 2.0;

    // Tangent points (CCW from bottom-right):
    let v0 = Point3::new(hw - r, -hd, 0.0);
    let v1 = Point3::new(hw, -hd + r, 0.0);
    let v2 = Point3::new(hw, hd - r, 0.0);
    let v3 = Point3::new(hw - r, hd, 0.0);
    let v4 = Point3::new(-hw + r, hd, 0.0);
    let v5 = Point3::new(-hw, hd - r, 0.0);
    let v6 = Point3::new(-hw, -hd + r, 0.0);
    let v7 = Point3::new(-hw + r, -hd, 0.0);

    let vids: Vec<_> = [v0, v1, v2, v3, v4, v5, v6, v7]
        .iter()
        .map(|p| topo.add_vertex(Vertex::new(*p, tol.linear)))
        .collect();

    // Corner centers:
    let c_br = Point3::new(hw - r, -hd + r, 0.0);
    let c_tr = Point3::new(hw - r, hd - r, 0.0);
    let c_tl = Point3::new(-hw + r, hd - r, 0.0);
    let c_bl = Point3::new(-hw + r, -hd + r, 0.0);

    let z_axis = Vec3::new(0.0, 0.0, 1.0);

    let mk_line = |topo: &mut Topology, s, e| topo.add_edge(Edge::new(s, e, EdgeCurve::Line));
    let mk_arc = |topo: &mut Topology, s, e, center: Point3| {
        let circle = Circle3D::new(center, z_axis, r).unwrap();
        topo.add_edge(Edge::new(s, e, EdgeCurve::Circle(circle)))
    };

    let e_bot = mk_line(&mut topo, vids[7], vids[0]);
    let e_br = mk_arc(&mut topo, vids[0], vids[1], c_br);
    let e_right = mk_line(&mut topo, vids[1], vids[2]);
    let e_tr = mk_arc(&mut topo, vids[2], vids[3], c_tr);
    let e_top = mk_line(&mut topo, vids[3], vids[4]);
    let e_tl = mk_arc(&mut topo, vids[4], vids[5], c_tl);
    let e_left = mk_line(&mut topo, vids[5], vids[6]);
    let e_bl = mk_arc(&mut topo, vids[6], vids[7], c_bl);

    let wire = Wire::new(
        vec![
            OrientedEdge::new(e_bot, true),
            OrientedEdge::new(e_br, true),
            OrientedEdge::new(e_right, true),
            OrientedEdge::new(e_tr, true),
            OrientedEdge::new(e_top, true),
            OrientedEdge::new(e_tl, true),
            OrientedEdge::new(e_left, true),
            OrientedEdge::new(e_bl, true),
        ],
        true,
    )
    .unwrap();
    let wire_id = topo.add_wire(wire);

    let normal = Vec3::new(0.0, 0.0, 1.0);
    let face = Face::new(wire_id, vec![], FaceSurface::Plane { normal, d: 0.0 });
    let face_id = topo.add_face(face);

    let solid = crate::extrude::extrude(&mut topo, face_id, Vec3::new(0.0, 0.0, 1.0), h).unwrap();

    let sh = topo
        .shell(topo.solid(solid).unwrap().outer_shell())
        .unwrap();
    let extrude_fc = sh.faces().len();
    eprintln!("[rounded] Extrude faces: {extrude_fc}");
    // Expected: 2 caps + 8 sides (4 planar + 4 cylindrical) = 10
    assert_eq!(extrude_fc, 10, "extruded rounded rect should have 10 faces");

    let mut plane_count = 0;
    let mut cyl_count = 0;
    for &fid in sh.faces() {
        let f = topo.face(fid).unwrap();
        match f.surface() {
            FaceSurface::Plane { .. } => plane_count += 1,
            FaceSurface::Cylinder(_) => cyl_count += 1,
            _ => {}
        }
    }
    eprintln!("[rounded] Extrude: {plane_count} planar, {cyl_count} cylinder");
    assert_eq!(plane_count, 6, "4 flat sides + 2 caps = 6 planar");
    assert_eq!(cyl_count, 4, "4 corner cylinders");

    // Expected: A = w*d - 4*r^2*(1-pi/4), V = A*h
    let expected_area = w * d - 4.0 * r * r * (1.0 - std::f64::consts::FRAC_PI_4);
    let expected_vol = expected_area * h;
    let extrude_vol = crate::measure::solid_volume(&topo, solid, 0.01).unwrap();
    let rel_err = (extrude_vol - expected_vol).abs() / expected_vol;
    eprintln!(
        "[rounded] Extrude volume: {extrude_vol:.2} (expected {expected_vol:.2}, diff {:.4}%)",
        rel_err * 100.0
    );
    assert!(
        rel_err < 0.001,
        "extrude volume error {rel_err:.6} exceeds 0.1%"
    );

    let top = find_faces_by_normal(&topo, solid, Vec3::new(0.0, 0.0, 1.0));
    assert_eq!(top.len(), 1, "one top face");

    let shelled = shell(&mut topo, solid, thickness, &top).unwrap();
    let sh2 = topo
        .shell(topo.solid(shelled).unwrap().outer_shell())
        .unwrap();
    let shell_fc = sh2.faces().len();
    eprintln!("[rounded] Shell faces: {shell_fc}");

    let mut sp = 0;
    let mut sc = 0;
    for &fid in sh2.faces() {
        let f = topo.face(fid).unwrap();
        match f.surface() {
            FaceSurface::Plane { .. } => sp += 1,
            FaceSurface::Cylinder(_) => sc += 1,
            _ => {}
        }
        let w2 = topo.wire(f.outer_wire()).unwrap();
        let kind = match f.surface() {
            FaceSurface::Plane { .. } => "Plane",
            FaceSurface::Cylinder(_) => "Cyl",
            _ => "Other",
        };
        eprintln!(
            "[rounded]   Face {}: {kind}, {} edges",
            fid.index(),
            w2.edges().len()
        );
    }
    eprintln!("[rounded] Shell: {sp} planar, {sc} cylinder");

    {
        let rim_fid = *sh2.faces().last().unwrap();
        let rim_f = topo.face(rim_fid).unwrap();
        let outer_w = topo.wire(rim_f.outer_wire()).unwrap();
        eprintln!(
            "[rim-diag] Rim face {}: outer wire has {} edges, {} inner wires",
            rim_fid.index(),
            outer_w.edges().len(),
            rim_f.inner_wires().len()
        );
        for (i, oe) in outer_w.edges().iter().enumerate() {
            let e = topo.edge(oe.edge()).unwrap();
            let sv = topo.vertex(e.start()).unwrap().point();
            let ev = topo.vertex(e.end()).unwrap().point();
            let kind = match e.curve() {
                remus_topology::edge::EdgeCurve::Line => "Line",
                remus_topology::edge::EdgeCurve::Circle(_) => "Circle",
                _ => "Other",
            };
            eprintln!(
                "[rim-diag]   outer[{i}]: {kind} fwd={} ({:.2},{:.2},{:.2})->({:.2},{:.2},{:.2})",
                oe.is_forward(),
                sv.x(),
                sv.y(),
                sv.z(),
                ev.x(),
                ev.y(),
                ev.z()
            );
        }
        for (iw_idx, &iw_id) in rim_f.inner_wires().iter().enumerate() {
            let iw = topo.wire(iw_id).unwrap();
            eprintln!("[rim-diag] Inner wire {iw_idx}: {} edges", iw.edges().len());
            for (i, oe) in iw.edges().iter().enumerate() {
                let e = topo.edge(oe.edge()).unwrap();
                let sv = topo.vertex(e.start()).unwrap().point();
                let ev = topo.vertex(e.end()).unwrap().point();
                let kind = match e.curve() {
                    remus_topology::edge::EdgeCurve::Line => "Line",
                    remus_topology::edge::EdgeCurve::Circle(_) => "Circle",
                    _ => "Other",
                };
                eprintln!(
                    "[rim-diag]   inner[{i}]: {kind} fwd={} ({:.2},{:.2},{:.2})->({:.2},{:.2},{:.2})",
                    oe.is_forward(),
                    sv.x(),
                    sv.y(),
                    sv.z(),
                    ev.x(),
                    ev.y(),
                    ev.z()
                );
            }
        }
    }

    for &fid in sh2.faces() {
        let f = topo.face(fid).unwrap();
        let kind = match f.surface() {
            FaceSurface::Plane { .. } => "Plane",
            FaceSurface::Cylinder(_) => "Cyl",
            _ => "Other",
        };
        if f.is_reversed() {
            eprintln!("[rounded]   Face {}: {kind} REVERSED", fid.index());
        }
    }

    let vol = crate::measure::solid_volume(&topo, shelled, 0.01).unwrap();
    eprintln!("[rounded] Shell volume: {vol:.2}");

    let result = crate::validate::validate_solid(&topo, shelled);
    eprintln!("[rounded] Validation: {result:?}");
}

/// CW-wound rounded rectangle (brepjs convention) → extrude → shell.
/// This is the exact scenario where the shell bbox was expanding outward.
#[test]
fn shell_cw_rounded_rect_bounds_preserved() {
    use remus_math::curves::Circle3D;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::Face;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    let mut topo = Topology::new();
    let tol = Tolerance::new();

    let w = 41.5_f64;
    let d = 41.5_f64;
    let h = 21.0_f64;
    let r = 4.0_f64;
    let thickness = 1.2_f64;

    let hw = w / 2.0;
    let hd = d / 2.0;

    // CW winding (brepjs convention): BOTTOM→RIGHT→TOP→LEFT
    // Start at bottom-left tangent point, go right
    let pts = [
        Point3::new(-hw + r, -hd, 0.0), // 0: bottom-left straight start
        Point3::new(hw - r, -hd, 0.0),  // 1: bottom-right straight end
        Point3::new(hw, -hd + r, 0.0),  // 2: right-bottom straight start
        Point3::new(hw, hd - r, 0.0),   // 3: right-top straight end
        Point3::new(hw - r, hd, 0.0),   // 4: top-right straight start
        Point3::new(-hw + r, hd, 0.0),  // 5: top-left straight end
        Point3::new(-hw, hd - r, 0.0),  // 6: left-top straight start
        Point3::new(-hw, -hd + r, 0.0), // 7: left-bottom straight end
    ];
    let vids: Vec<_> = pts
        .iter()
        .map(|p| topo.add_vertex(Vertex::new(*p, tol.linear)))
        .collect();

    let c_br = Point3::new(hw - r, -hd + r, 0.0);
    let c_tr = Point3::new(hw - r, hd - r, 0.0);
    let c_tl = Point3::new(-hw + r, hd - r, 0.0);
    let c_bl = Point3::new(-hw + r, -hd + r, 0.0);
    let z_axis = Vec3::new(0.0, 0.0, 1.0);

    let mk_line = |topo: &mut Topology, s, e| topo.add_edge(Edge::new(s, e, EdgeCurve::Line));
    let mk_arc = |topo: &mut Topology, s, e, center: Point3| {
        let circle = Circle3D::new(center, z_axis, r).unwrap();
        topo.add_edge(Edge::new(s, e, EdgeCurve::Circle(circle)))
    };

    // CW order: bottom→br_arc→right→tr_arc→top→tl_arc→left→bl_arc
    let e_bot = mk_line(&mut topo, vids[0], vids[1]);
    let e_br = mk_arc(&mut topo, vids[1], vids[2], c_br);
    let e_right = mk_line(&mut topo, vids[2], vids[3]);
    let e_tr = mk_arc(&mut topo, vids[3], vids[4], c_tr);
    let e_top = mk_line(&mut topo, vids[4], vids[5]);
    let e_tl = mk_arc(&mut topo, vids[5], vids[6], c_tl);
    let e_left = mk_line(&mut topo, vids[6], vids[7]);
    let e_bl = mk_arc(&mut topo, vids[7], vids[0], c_bl);

    let wire = Wire::new(
        vec![
            OrientedEdge::new(e_bot, true),
            OrientedEdge::new(e_br, true),
            OrientedEdge::new(e_right, true),
            OrientedEdge::new(e_tr, true),
            OrientedEdge::new(e_top, true),
            OrientedEdge::new(e_tl, true),
            OrientedEdge::new(e_left, true),
            OrientedEdge::new(e_bl, true),
        ],
        true,
    )
    .unwrap();
    let wire_id = topo.add_wire(wire);

    // CW winding → face normal should be -Z
    let face = Face::new(
        wire_id,
        vec![],
        FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, -1.0),
            d: 0.0,
        },
    );
    let face_id = topo.add_face(face);

    let solid = crate::extrude::extrude(&mut topo, face_id, Vec3::new(0.0, 0.0, 1.0), h).unwrap();

    let top = find_faces_by_normal(&topo, solid, Vec3::new(0.0, 0.0, 1.0));
    assert_eq!(top.len(), 1, "one top face");

    let shelled = shell(&mut topo, solid, thickness, &top).unwrap();

    // Key assertion: bounding box should NOT expand beyond the original
    let bbox = crate::measure::solid_bounding_box(&topo, shelled).unwrap();
    let bbox_x = bbox.max.x() - bbox.min.x();
    let bbox_y = bbox.max.y() - bbox.min.y();
    eprintln!("[cw-shell] bbox X={bbox_x:.3}, Y={bbox_y:.3} (expected ~{w})");
    assert!(
        (bbox_x - w).abs() < 0.5,
        "bbox X should be ~{w}, got {bbox_x:.3} (expanded by {:.3})",
        bbox_x - w
    );
    assert!(
        (bbox_y - d).abs() < 0.5,
        "bbox Y should be ~{d}, got {bbox_y:.3} (expanded by {:.3})",
        bbox_y - d
    );
}

/// Regression oracle for arc-edge identity in shelled rounded rects.
///
/// When wire traversal runs u-decreasing around a corner cylinder, the
/// stored `EdgeCurve::Circle` arc must still be the intended 90-degree
/// corner arc, not its 270-degree complement. The complement corrupts
/// face areas, the synthesized rim annulus, the floor trim, and makes
/// tessellation non-watertight.
#[test]
#[allow(
    clippy::cast_possible_truncation,
    clippy::too_many_lines,
    clippy::items_after_statements
)]
fn shell_rounded_rect_watertight() {
    use std::collections::HashMap;

    use remus_math::curves::Circle3D;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::Face;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    let mut topo = Topology::new();
    let tol = Tolerance::new();

    // Gridfinity 1x1 bin body: 41.5 x 41.5, corner radius 3.75.
    let w = 41.5_f64;
    let d = 41.5_f64;
    let h = 21.0_f64;
    let r = 3.75_f64;
    let thickness = 1.2_f64;

    let hw = w / 2.0;
    let hd = d / 2.0;

    let pts = [
        Point3::new(hw - r, -hd, 0.0),
        Point3::new(hw, -hd + r, 0.0),
        Point3::new(hw, hd - r, 0.0),
        Point3::new(hw - r, hd, 0.0),
        Point3::new(-hw + r, hd, 0.0),
        Point3::new(-hw, hd - r, 0.0),
        Point3::new(-hw, -hd + r, 0.0),
        Point3::new(-hw + r, -hd, 0.0),
    ];
    let vids: Vec<_> = pts
        .iter()
        .map(|p| topo.add_vertex(Vertex::new(*p, tol.linear)))
        .collect();

    let c_br = Point3::new(hw - r, -hd + r, 0.0);
    let c_tr = Point3::new(hw - r, hd - r, 0.0);
    let c_tl = Point3::new(-hw + r, hd - r, 0.0);
    let c_bl = Point3::new(-hw + r, -hd + r, 0.0);
    let z_axis = Vec3::new(0.0, 0.0, 1.0);

    let mk_line = |topo: &mut Topology, s, e| topo.add_edge(Edge::new(s, e, EdgeCurve::Line));
    let mk_arc = |topo: &mut Topology, s, e, center: Point3| {
        let circle = Circle3D::new(center, z_axis, r).unwrap();
        let start = circle.project(topo.vertex(s).unwrap().point());
        let span = (circle.project(topo.vertex(e).unwrap().point()) - start)
            .rem_euclid(std::f64::consts::TAU);
        let mut edge = Edge::new(s, e, EdgeCurve::Circle(circle));
        edge.set_trim(Some((start, start + span)));
        topo.add_edge(edge)
    };

    let e_bot = mk_line(&mut topo, vids[7], vids[0]);
    let e_br = mk_arc(&mut topo, vids[0], vids[1], c_br);
    let e_right = mk_line(&mut topo, vids[1], vids[2]);
    let e_tr = mk_arc(&mut topo, vids[2], vids[3], c_tr);
    let e_top = mk_line(&mut topo, vids[3], vids[4]);
    let e_tl = mk_arc(&mut topo, vids[4], vids[5], c_tl);
    let e_left = mk_line(&mut topo, vids[5], vids[6]);
    let e_bl = mk_arc(&mut topo, vids[6], vids[7], c_bl);

    let wire = Wire::new(
        vec![
            OrientedEdge::new(e_bot, true),
            OrientedEdge::new(e_br, true),
            OrientedEdge::new(e_right, true),
            OrientedEdge::new(e_tr, true),
            OrientedEdge::new(e_top, true),
            OrientedEdge::new(e_tl, true),
            OrientedEdge::new(e_left, true),
            OrientedEdge::new(e_bl, true),
        ],
        true,
    )
    .unwrap();
    let wire_id = topo.add_wire(wire);

    let normal = Vec3::new(0.0, 0.0, 1.0);
    let face = Face::new(wire_id, vec![], FaceSurface::Plane { normal, d: 0.0 });
    let face_id = topo.add_face(face);

    let solid = crate::extrude::extrude(&mut topo, face_id, Vec3::new(0.0, 0.0, 1.0), h).unwrap();

    let top = find_faces_by_normal(&topo, solid, Vec3::new(0.0, 0.0, 1.0));
    assert_eq!(top.len(), 1, "one top face");

    let shelled = shell(&mut topo, solid, thickness, &top).unwrap();

    // Analytic reference values.
    let r_in = r - thickness;
    let h_in = h - thickness;
    let outer_corner_area = std::f64::consts::FRAC_PI_2 * r * h; // 123.70
    let inner_corner_area = std::f64::consts::FRAC_PI_2 * r_in * h_in; // 79.31
    let outer_section = w * d - (4.0 - std::f64::consts::PI) * r * r;
    let inner_section =
        (w - 2.0 * thickness) * (d - 2.0 * thickness) - (4.0 - std::f64::consts::PI) * r_in * r_in;
    let rim_area = outer_section - inner_section; // 186.95
    let floor_area = inner_section; // 1523.23
    let expected_volume = outer_section * h - inner_section * h_in; // 5753.8

    let face_ids = remus_topology::explorer::solid_faces(&topo, shelled).unwrap();

    let mut outer_corners = 0;
    let mut inner_corners = 0;
    let mut rim_total = 0.0;
    let mut floor_total = 0.0;
    for &fid in &face_ids {
        let f = topo.face(fid).unwrap();
        let area = crate::measure::face_area(&topo, fid, 0.01).unwrap();
        match f.surface() {
            FaceSurface::Cylinder(_) => {
                if (area - outer_corner_area).abs() < 0.1 {
                    outer_corners += 1;
                } else if (area - inner_corner_area).abs() < 0.1 {
                    inner_corners += 1;
                } else {
                    unreachable!(
                        "cylinder face {} area {area:.2} matches neither outer corner \
                             {outer_corner_area:.2} nor inner corner {inner_corner_area:.2}",
                        fid.index()
                    );
                }
            }
            FaceSurface::Plane { normal, .. } if normal.z().abs() > 0.9 => {
                let ow = topo.wire(f.outer_wire()).unwrap();
                let oe0 = ow.edges()[0];
                let z0 = topo
                    .vertex(topo.edge(oe0.edge()).unwrap().start())
                    .unwrap()
                    .point()
                    .z();
                if (z0 - h).abs() < 1e-6 {
                    rim_total += area;
                } else if (z0 - thickness).abs() < 1e-6 {
                    floor_total += area;
                }
            }
            _ => {}
        }
    }
    assert_eq!(outer_corners, 4, "4 outer corner cylinder faces");
    assert_eq!(inner_corners, 4, "4 inner corner cylinder faces");
    assert!(
        (rim_total - rim_area).abs() < 0.5,
        "rim annulus area {rim_total:.2} != expected {rim_area:.2}"
    );
    assert!(
        (floor_total - floor_area).abs() < 0.5,
        "floor area {floor_total:.2} != expected {floor_area:.2}"
    );

    // Measured at deflection 0.005 so the corner-cylinder chord deviation is
    // negligible: the constant-curvature corners tessellate to the exact chord
    // count (no curvature floor), and a coarse inscribed-polygon mesh of those
    // corners legitimately under-fills volume.
    let vol = crate::measure::solid_volume(&topo, shelled, 0.005).unwrap();
    assert!(
        (vol - expected_volume).abs() < 1.0,
        "shell volume {vol:.2} != expected {expected_volume:.2}"
    );

    // Watertightness: every quantized mesh edge must be shared by
    // exactly two triangles at all deflections.
    type QuantPoint = (i64, i64, i64);
    for defl in [0.01_f64, 0.1, 0.5] {
        let mesh = crate::tessellate::tessellate_solid(&topo, shelled, defl).unwrap();
        let q = |x: f64| (x * 1e4).round() as i64;
        let mut edge_counts: HashMap<(QuantPoint, QuantPoint), u32> = HashMap::new();
        for tri in mesh.indices.chunks_exact(3) {
            let keys: Vec<_> = tri
                .iter()
                .map(|&i| {
                    let p = mesh.positions[i as usize];
                    (q(p.x()), q(p.y()), q(p.z()))
                })
                .collect();
            for i in 0..3 {
                let a = keys[i];
                let b = keys[(i + 1) % 3];
                let key = if a < b { (a, b) } else { (b, a) };
                *edge_counts.entry(key).or_insert(0) += 1;
            }
        }
        let boundary = edge_counts.values().filter(|&&c| c == 1).count();
        let nonmanifold = edge_counts.values().filter(|&&c| c > 2).count();
        assert_eq!(
            (boundary, nonmanifold),
            (0, 0),
            "mesh at deflection {defl} has {boundary} boundary and {nonmanifold} \
                 non-manifold edges"
        );
    }
}

/// CW-wound rounded-rect prism (the brepjs bin profile): half-extents `w/2` and
/// `d/2`, corner radius `r`, extruded `h` in +Z.
fn rounded_rect_prism(topo: &mut Topology, w: f64, d: f64, h: f64, r: f64) -> SolidId {
    use remus_math::curves::Circle3D;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::Face;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    let tol = Tolerance::new();
    let hw = w / 2.0;
    let hd = d / 2.0;
    let pts = [
        Point3::new(-hw + r, -hd, 0.0),
        Point3::new(hw - r, -hd, 0.0),
        Point3::new(hw, -hd + r, 0.0),
        Point3::new(hw, hd - r, 0.0),
        Point3::new(hw - r, hd, 0.0),
        Point3::new(-hw + r, hd, 0.0),
        Point3::new(-hw, hd - r, 0.0),
        Point3::new(-hw, -hd + r, 0.0),
    ];
    let vids: Vec<_> = pts
        .iter()
        .map(|p| topo.add_vertex(Vertex::new(*p, tol.linear)))
        .collect();

    let z_axis = Vec3::new(0.0, 0.0, 1.0);
    let mk_line = |topo: &mut Topology, s, e| topo.add_edge(Edge::new(s, e, EdgeCurve::Line));
    let mk_arc = |topo: &mut Topology, s, e, center: Point3| {
        let circle = Circle3D::new(center, z_axis, r).unwrap();
        topo.add_edge(Edge::new(s, e, EdgeCurve::Circle(circle)))
    };

    let e_bot = mk_line(topo, vids[0], vids[1]);
    let e_br = mk_arc(topo, vids[1], vids[2], Point3::new(hw - r, -hd + r, 0.0));
    let e_right = mk_line(topo, vids[2], vids[3]);
    let e_tr = mk_arc(topo, vids[3], vids[4], Point3::new(hw - r, hd - r, 0.0));
    let e_top = mk_line(topo, vids[4], vids[5]);
    let e_tl = mk_arc(topo, vids[5], vids[6], Point3::new(-hw + r, hd - r, 0.0));
    let e_left = mk_line(topo, vids[6], vids[7]);
    let e_bl = mk_arc(topo, vids[7], vids[0], Point3::new(-hw + r, -hd + r, 0.0));

    let wire = Wire::new(
        vec![
            OrientedEdge::new(e_bot, true),
            OrientedEdge::new(e_br, true),
            OrientedEdge::new(e_right, true),
            OrientedEdge::new(e_tr, true),
            OrientedEdge::new(e_top, true),
            OrientedEdge::new(e_tl, true),
            OrientedEdge::new(e_left, true),
            OrientedEdge::new(e_bl, true),
        ],
        true,
    )
    .unwrap();
    let wire_id = topo.add_wire(wire);
    let face = Face::new(
        wire_id,
        vec![],
        FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, -1.0),
            d: 0.0,
        },
    );
    let face_id = topo.add_face(face);
    crate::extrude::extrude(topo, face_id, Vec3::new(0.0, 0.0, 1.0), h).unwrap()
}

/// Below the corner radius, the cavity corner must land on the miter of the two
/// neighbouring offset walls — `half - thickness` — not on the fillet's own
/// tangent extent `half - radius`.
///
/// Upstream (andymai/remus#1243) reached this only after handling the
/// swallowed fillet; this fork's miter already places it, which is what makes
/// the collapse case below the only one still open here. Pinned so a future
/// change to the collapse handling cannot regress the working range.
#[test]
fn shell_cavity_corner_is_mitered_below_the_corner_radius() {
    let w = 41.5_f64;
    let r = 3.75_f64;
    let half = w / 2.0;

    for thickness in [1.2_f64, 3.0, 3.7, 3.74] {
        let mut topo = Topology::new();
        let solid = rounded_rect_prism(&mut topo, w, w, 21.0, r);
        let top = find_faces_by_normal(&topo, solid, Vec3::new(0.0, 0.0, 1.0));
        let shelled = shell(&mut topo, solid, thickness, &top).unwrap();

        let mitered = half - thickness;
        let tangent = half - r;
        assert!(
            mitered > tangent,
            "the test geometry must distinguish the two, got {mitered} vs {tangent}"
        );

        let mut worst = 0.0_f64;
        for fid in remus_topology::explorer::solid_faces(&topo, shelled).unwrap() {
            let face = topo.face(fid).unwrap();
            for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                for oe in topo.wire(wid).unwrap().edges() {
                    let e = topo.edge(oe.edge()).unwrap();
                    for vid in [e.start(), e.end()] {
                        let p = topo.vertex(vid).unwrap().point();
                        // Only the INNER cavity is at issue; outer walls sit at `half`.
                        if p.x().abs() <= half - 0.001 && p.y().abs() <= half - 0.001 {
                            worst = worst.max(p.x().abs().max(p.y().abs()));
                        }
                    }
                }
            }
        }
        assert!(
            (worst - mitered).abs() <= 1e-6,
            "thickness {thickness}: cavity reaches {worst:.4}, expected the miter at \
             {mitered:.4} (the un-collapsed tangent extent is {tangent:.4})"
        );
    }
}

/// A thickness that exceeds the corner radius collapses the corner fillet to a
/// SHARP edge: the two neighbouring offset walls must meet at their own
/// intersection, `half - thickness`. Before the collapse was handled they each
/// kept the original tangent extent `half - radius` and overshot past each
/// other by `thickness - radius`, leaving a sub-tolerance chamfer that later
/// booleans could not fuse against.
///
/// From the gridfinity bin at `wallThickness` 3.8 against a 3.75 corner radius,
/// where the overshoot was 0.05mm and broke the export.
#[test]
fn shell_thickness_past_corner_radius_gives_a_sharp_corner() {
    let w = 41.5_f64;
    let r = 3.75_f64;
    let thickness = 3.8_f64;
    let half = w / 2.0;

    let mut topo = Topology::new();
    let solid = rounded_rect_prism(&mut topo, w, w, 21.0, r);
    let top = find_faces_by_normal(&topo, solid, Vec3::new(0.0, 0.0, 1.0));
    let shelled = shell(&mut topo, solid, thickness, &top).unwrap();

    // Every cavity vertex must lie inside the sharp corner, i.e. no coordinate
    // may exceed `half - thickness`. The overshoot put them at `half - r`.
    let sharp = half - thickness;
    let tangent = half - r;
    assert!(tangent > sharp, "the test geometry must actually collapse");

    let mut worst = 0.0_f64;
    for fid in remus_topology::explorer::solid_faces(&topo, shelled).unwrap() {
        let face = topo.face(fid).unwrap();
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for oe in topo.wire(wid).unwrap().edges() {
                let e = topo.edge(oe.edge()).unwrap();
                for vid in [e.start(), e.end()] {
                    let p = topo.vertex(vid).unwrap().point();
                    // Only the INNER cavity is at issue; outer walls sit at `half`.
                    if p.x().abs() <= half - 0.001 && p.y().abs() <= half - 0.001 {
                        worst = worst.max(p.x().abs().max(p.y().abs()));
                    }
                }
            }
        }
    }
    assert!(
        worst <= sharp + 0.01,
        "cavity reaches {worst:.4}, past the sharp corner at {sharp:.4} \
         (the collapsed-fillet overshoot lands at {tangent:.4})"
    );

    // The rim must stay in its own plane. Simply dropping corner strips
    // without merging the tangencies used to thread this wire down to the floor.
    let rim = find_faces_by_normal(&topo, shelled, Vec3::new(0.0, 0.0, 1.0));
    let mut openings = 0;
    for id in rim {
        for &wid in topo.face(id).unwrap().inner_wires() {
            openings += 1;
            let edges = topo.wire(wid).unwrap().edges();
            assert_eq!(edges.len(), 4);
            for oe in edges {
                let edge = topo.edge(oe.edge()).unwrap();
                let p = topo.vertex(oe.oriented_start(edge)).unwrap().point();
                assert!((p.z() - 21.0).abs() < 1e-9);
                assert!((p.x().abs() - sharp).abs() < 1e-9);
                assert!((p.y().abs() - sharp).abs() < 1e-9);
            }
        }
    }
    assert_eq!(openings, 1);
    assert_eq!(same_sense_pair_count(&topo, shelled), 0);
    assert!(
        crate::validate::validate_solid(&topo, shelled)
            .unwrap()
            .is_valid()
    );
    let mesh = crate::tessellate::tessellate_solid(&topo, shelled, 0.01).unwrap();
    assert!(crate::tessellate::welded_mesh_quality(&mesh).is_watertight());
}

/// Reversal-corrected traversal: shared edges whose two face uses carry the
/// SAME effective sense (`is_forward != is_reversed`). A consistently wound
/// closed shell has zero.
fn same_sense_pair_count(topo: &Topology, solid: SolidId) -> usize {
    use std::collections::HashMap;
    let faces = remus_topology::explorer::solid_faces(topo, solid).unwrap();
    let mut uses: HashMap<remus_topology::edge::EdgeId, Vec<bool>> = HashMap::new();
    for &fid in &faces {
        let face = topo.face(fid).unwrap();
        let rev = face.is_reversed();
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for oe in topo.wire(wid).unwrap().edges() {
                uses.entry(oe.edge())
                    .or_default()
                    .push(oe.is_forward() != rev);
            }
        }
    }
    uses.values()
        .filter(|u| u.len() == 2 && u[0] == u[1])
        .count()
}

/// The orientation-emission campaign pin: shell_op is strict-clean across
/// its face arms. The cavity lateral (a reversed CylindricalFace) used to
/// double-flip — reversed vertex winding AND the reversed face flag — so all
/// 64 rim arcs paired same-sense with the caps; the Phase-5 rim annulus
/// additionally mirrored the raw `is_forward` without correcting for the
/// neighbor face's reversal flag. Covers the Planar (box), CylindricalFace
/// (cylinder), and Surface (sphere) arms.
#[test]
fn shell_emits_no_same_sense_edge_pairs() {
    // Open-top cylinder cup: reversed cavity lateral + Phase-5 rim annulus.
    let mut topo = Topology::new();
    let cyl = crate::primitives::make_cylinder(&mut topo, 10.0, 16.0).unwrap();
    let tops = find_faces_by_normal(&topo, cyl, Vec3::new(0.0, 0.0, 1.0));
    let shelled = shell(&mut topo, cyl, 1.2, &tops).unwrap();
    assert_eq!(
        same_sense_pair_count(&topo, shelled),
        0,
        "shelled cylinder cup must be strictly consistently wound"
    );
    let vol = crate::measure::solid_volume(&topo, shelled, 0.01).unwrap();
    let expected = std::f64::consts::PI * ((100.0 - 8.8 * 8.8) * 16.0 + 8.8 * 8.8 * 1.2);
    assert!(
        (vol - expected).abs() / expected < 0.01,
        "cup volume {vol:.3} vs exact {expected:.3}"
    );

    // Closed hollow sphere: the Surface arm, inner shell in its own right.
    let mut t2 = Topology::new();
    let sph = crate::primitives::make_sphere(&mut t2, 8.0, 16).unwrap();
    let hollow = shell(&mut t2, sph, 1.0, &[]).unwrap();
    assert_eq!(
        same_sense_pair_count(&t2, hollow),
        0,
        "hollow sphere must be strictly consistently wound"
    );

    // Open-top box: the all-Planar arm (regression guard for the shared
    // winding change).
    let mut t3 = Topology::new();
    let bx = crate::primitives::make_box(&mut t3, 10.0, 10.0, 10.0).unwrap();
    let tops = find_faces_by_normal(&t3, bx, Vec3::new(0.0, 0.0, 1.0));
    let shelled_box = shell(&mut t3, bx, 1.0, &tops).unwrap();
    assert_eq!(
        same_sense_pair_count(&t3, shelled_box),
        0,
        "shelled box must be strictly consistently wound"
    );
}

/// B25 scale matrix: shell volume matches closed forms at 1e-3, 1, and 1e3.
///
/// Box (closed hollow), cylinder cup (open top), and hollow sphere each
/// carry exact analytic inner skins — planes, re-radiused cylinders, and
/// re-radiused spheres — so the shelled volume must equal the closed form
/// at every scale, not merely at unit size. Two deflections per cell pin
/// convergence rather than a single clamped tessellation.
#[test]
fn shell_scale_matrix_matches_closed_forms() {
    let pi = std::f64::consts::PI;
    for scale in [1e-3_f64, 1.0, 1e3] {
        // Closed hollow box 10³ − 8³.
        let mut topo = Topology::new();
        let bx = crate::primitives::make_box(&mut topo, 10.0 * scale, 10.0 * scale, 10.0 * scale)
            .unwrap();
        let hollow = shell(&mut topo, bx, 1.0 * scale, &[]).unwrap();
        let expected = (10.0 * scale).powi(3) - (8.0 * scale).powi(3);
        for deflection in [0.001 * scale, 0.0001 * scale] {
            let vol = crate::measure::solid_volume(&topo, hollow, deflection).unwrap();
            assert!(
                (vol - expected).abs() / expected < 1e-6,
                "scale={scale:e} box hollow: {vol} vs closed form {expected}"
            );
        }

        // Open-top cylinder cup: wall π(R²−r²)h plus floor πr²t.
        let mut topo = Topology::new();
        let cyl = crate::primitives::make_cylinder(&mut topo, 5.0 * scale, 12.0 * scale).unwrap();
        let top = find_faces_by_normal(&topo, cyl, Vec3::new(0.0, 0.0, 1.0));
        assert_eq!(top.len(), 1);
        let cup = shell(&mut topo, cyl, 1.0 * scale, &top).unwrap();
        let expected = pi * ((25.0 - 16.0) * 12.0 + 16.0 * 1.0) * scale.powi(3);
        for deflection in [0.001 * scale, 0.0001 * scale] {
            let vol = crate::measure::solid_volume(&topo, cup, deflection).unwrap();
            // Curved-wall tessellation leaves ~1e-6 relative at millimetre
            // scale; the bound below separates that from real drift.
            assert!(
                (vol - expected).abs() / expected < 1e-5,
                "scale={scale:e} cylinder cup: {vol} vs closed form {expected}"
            );
        }

        // Closed hollow sphere 4/3·π(R³−r³).
        let mut topo = Topology::new();
        let sph = crate::primitives::make_sphere(&mut topo, 6.0 * scale, 24).unwrap();
        let hollow = shell(&mut topo, sph, 1.0 * scale, &[]).unwrap();
        let expected = 4.0 / 3.0 * pi * (216.0 - 125.0) * scale.powi(3);
        for deflection in [0.001 * scale, 0.0001 * scale] {
            let vol = crate::measure::solid_volume(&topo, hollow, deflection).unwrap();
            assert!(
                (vol - expected).abs() / expected < 1e-6,
                "scale={scale:e} hollow sphere: {vol} vs closed form {expected}"
            );
        }
    }
}

fn filleted_rect_prism(topo: &mut Topology, w: f64, d: f64, h: f64, r: f64) -> SolidId {
    let body = crate::primitives::make_box(topo, w, d, h).unwrap();
    let edges = remus_topology::explorer::solid_edges(topo, body).unwrap();
    let vertical: Vec<_> = edges
        .into_iter()
        .filter(|edge| {
            let data = topo.edge(*edge).unwrap();
            let a = topo.vertex(data.start()).unwrap().point();
            let b = topo.vertex(data.end()).unwrap().point();
            (a.x() - b.x()).abs() < 1e-9 && (a.y() - b.y()).abs() < 1e-9
        })
        .collect();
    assert_eq!(vertical.len(), 4);
    crate::blend_ops::fillet_v2(topo, body, &vertical, r)
        .unwrap()
        .solid
}

/// Across the disappearance of a convex round, the cavity has the inset
/// profile with radius max(r - t, 0). Probe just inside each sharp corner:
/// a diagonal joining the displaced tangencies fills those points with metal.
#[test]
fn shell_rounded_cavity_conserves_area_volume_and_material() {
    use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};

    let (w, d, h, r) = (12.0, 10.0, 7.0, 1.0);
    for fillet in [false, true] {
        let mut topo = Topology::new();
        let (solid, x0, y0) = if fillet {
            (filleted_rect_prism(&mut topo, w, d, h, r), 0.0, 0.0)
        } else {
            (
                rounded_rect_prism(&mut topo, w, d, h, r),
                -w / 2.0,
                -d / 2.0,
            )
        };
        let top = find_faces_by_normal(&topo, solid, Vec3::new(0.0, 0.0, 1.0));
        assert_eq!(top.len(), 1);
        assert!(matches!(
            shell(&mut topo, solid, -r, &top),
            Err(crate::OperationsError::InvalidInput { .. })
        ));
        for t in [0.5, r, 1.25] {
            let shelled = shell(&mut topo, solid, t, &top).unwrap();
            let k = 4.0 - std::f64::consts::PI;
            let ri = (r - t).max(0.0);
            let outer = w * d - k * r * r;
            let inner = (w - 2.0 * t) * (d - 2.0 * t) - k * ri * ri;
            let volume = outer * h - inner * (h - t);
            let area = 2.0 * outer
                + 2.0 * (w + d - k * r) * h
                + 2.0 * (w + d - 4.0 * t - k * ri) * (h - t);
            let v = crate::measure::solid_volume(&topo, shelled, 0.001).unwrap();
            let a = crate::measure::solid_surface_area(&topo, shelled, 0.001).unwrap();
            assert!(
                (v - volume).abs() < 1e-8,
                "fillet={fillet}, t={t}: {v} vs {volume}"
            );
            assert!(
                (a - area).abs() < 1e-8,
                "fillet={fillet}, t={t}: {a} vs {area}"
            );
            for (x, sx) in [(x0, 1.0), (x0 + w, -1.0)] {
                for (y, sy) in [(y0, 1.0), (y0 + d, -1.0)] {
                    for (inset, want) in [
                        (t + 0.25, PointClassification::Outside),
                        (t - 0.1, PointClassification::Inside),
                    ] {
                        let p = Point3::new(x + sx * inset, y + sy * inset, h / 2.0);
                        let got =
                            classify_point(&topo, shelled, p, &ClassifyOptions::default()).unwrap();
                        assert_eq!(got, want, "fillet={fillet}, t={t}, p={p:?}");
                    }
                }
            }
        }
    }
}

#[test]
fn shell_collapsed_round_turned_and_open_at_bottom() {
    use remus_math::mat::Mat4;

    let mut topo = Topology::new();
    let body = rounded_rect_prism(&mut topo, 12.0, 10.0, 7.0, 1.0);
    let bottom = find_faces_by_normal(&topo, body, Vec3::new(0.0, 0.0, -1.0));
    assert_eq!(bottom.len(), 1);
    let placement =
        Mat4::translation(2e4, -3e4, 1e4) * Mat4::rotation_x(0.7) * Mat4::rotation_z(-1.1);
    crate::transform::transform_solid(&mut topo, body, &placement).unwrap();
    let shelled = shell(&mut topo, body, 1.25, &bottom).unwrap();
    let vertices = remus_topology::explorer::solid_vertices(&topo, shelled).unwrap();
    for x in [-4.75, 4.75] {
        for y in [-3.75, 3.75] {
            for z in [0.0, 5.75] {
                let corner = placement.mul_point(Point3::new(x, y, z));
                assert!(
                    vertices
                        .iter()
                        .any(|&id| (topo.vertex(id).unwrap().point() - corner).length() < 1e-9),
                    "missing {corner:?}"
                );
            }
        }
    }
}

#[test]
fn shell_collapsed_round_refuses_inverted_cavity() {
    // The first cavity reverses both transverse dimensions, the second
    // puts the floor past the opening. Either can still pair all its edges.
    for (h, t) in [(7.0, 6.1), (3.0, 3.1)] {
        let mut topo = Topology::new();
        let body = rounded_rect_prism(&mut topo, 12.0, 10.0, h, 1.0);
        for z in [-1.0, 1.0] {
            let open = find_faces_by_normal(&topo, body, Vec3::new(0.0, 0.0, z));
            assert_eq!(open.len(), 1);
            assert!(matches!(
                shell(&mut topo, body, t, &open),
                Err(crate::OperationsError::Unsupported { .. })
            ));
        }
    }
}

/// A unit-radius nose on a long wedge. At t = 1.25 the inner walls
/// x = -0.25 and -cos(δ)x + sin(δ)y = -0.25 meet far down the wedge.
#[test]
fn shell_collapsed_round_nearly_antiparallel_walls() {
    use remus_math::curves::Circle3D;
    use remus_topology::{
        edge::{Edge, EdgeCurve},
        face::Face,
        vertex::Vertex,
        wire::Wire,
    };
    for delta in [2e-6_f64, 0.0] {
        let mut topo = Topology::new();
        let z = Vec3::new(0.0, 0.0, 1.0);
        let (s, c) = delta.sin_cos();
        let circle = Circle3D::new(Point3::new(0.0, 0.0, 0.0), z, 1.0).unwrap();
        let points = [
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(-c, s, 0.0),
            Point3::new(-c - 1e6 * s, s - 1e6 * c, 0.0),
            Point3::new(1.0, -1e6, 0.0),
        ];
        let vids = points.map(|p| topo.add_vertex(Vertex::new(p, Tolerance::new().linear)));
        let mut edges = Vec::new();
        for i in 0..4 {
            let curve = if i == 0 {
                EdgeCurve::Circle(circle.clone())
            } else {
                EdgeCurve::Line
            };
            let edge = topo.add_edge(Edge::new(vids[i], vids[(i + 1) % 4], curve));
            edges.push(OrientedEdge::new(edge, true));
        }
        let wire = topo.add_wire(Wire::new(edges, true).unwrap());
        let face = topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Plane { normal: -z, d: 0.0 },
        ));
        let solid = crate::extrude::extrude(&mut topo, face, z, 7.0).unwrap();
        let top = find_faces_by_normal(&topo, solid, z);
        let result = shell(&mut topo, solid, 1.25, &top);
        if delta <= Tolerance::new().angular {
            // At a semicircle the two offset planes have no intersection.
            assert!(matches!(
                result,
                Err(crate::OperationsError::Unsupported { .. })
            ));
            continue;
        }
        let body = result.unwrap();
        let vertices = remus_topology::explorer::solid_vertices(&topo, body).unwrap();
        for height in [1.25, 7.0] {
            let corner = Point3::new(-0.25, -0.25 * (1.0 + c) / s, height);
            let best = vertices
                .iter()
                .map(|&id| (topo.vertex(id).unwrap().point() - corner).length())
                .fold(f64::INFINITY, f64::min);
            assert!(
                best <= Tolerance::new().linear,
                "missed {corner:?} by {best}"
            );
        }
    }
}

fn split_round_arc(
    topo: &mut Topology,
    body: SolidId,
    height: f64,
) -> remus_topology::edge::EdgeId {
    use remus_topology::{
        edge::{Edge, EdgeCurve},
        vertex::Vertex,
        wire::Wire,
    };
    let centre = Point3::new(5.0, -4.0, height);
    let old = remus_topology::explorer::solid_edges(topo, body)
        .unwrap()
        .into_iter()
        .find(|&id| {
            matches!(topo.edge(id).unwrap().curve(), EdgeCurve::Circle(c) if c.center() == centre)
        })
        .unwrap();
    let edge = topo.edge(old).unwrap();
    let EdgeCurve::Circle(circle) = edge.curve().clone() else {
        unreachable!()
    };
    let (a, b) = (edge.start(), edge.end());
    let (u, v) = edge.strict_domain().unwrap();
    let mid = f64::midpoint(u, v);
    let m = topo.add_vertex(Vertex::new(circle.evaluate(mid), Tolerance::new().linear));
    let [first, second] = [(a, m, u, mid), (m, b, mid, v)].map(|(i, j, start, end)| {
        let mut arc = Edge::new(i, j, EdgeCurve::Circle(circle.clone()));
        arc.set_trim(Some((start, end)));
        topo.add_edge(arc)
    });
    let mut uses = 0;
    for face in remus_topology::explorer::solid_faces(topo, body).unwrap() {
        let wire = topo.face(face).unwrap().outer_wire();
        let mut edges = topo.wire(wire).unwrap().edges().to_vec();
        if let Some(i) = edges.iter().position(|oe| oe.edge() == old) {
            let forward = edges[i].is_forward();
            let parts = if forward {
                [first, second]
            } else {
                [second, first]
            };
            edges.splice(i..=i, parts.map(|e| OrientedEdge::new(e, forward)));
            // Start the wire between the halves to exercise wraparound.
            edges.rotate_left(i + 1);
            topo.replace_boundary_wire(wire, Wire::new(edges, true).unwrap())
                .unwrap();
            uses += 1;
        }
    }
    assert_eq!(uses, 2);
    first
}

#[test]
fn shell_collapsed_round_split_rims() {
    for heights in [&[7.0][..], &[0.0], &[0.0, 7.0]] {
        let mut topo = Topology::new();
        let solid = rounded_rect_prism(&mut topo, 12.0, 10.0, 7.0, 1.0);
        for &z in heights {
            split_round_arc(&mut topo, solid, z);
        }
        let top = find_faces_by_normal(&topo, solid, Vec3::new(0.0, 0.0, 1.0));
        for t in [1.0, 1.25] {
            let body = shell(&mut topo, solid, t, &top).unwrap();
            assert_sharp_round_shell(&topo, body, t);
        }
    }
}

fn assert_sharp_round_shell(topo: &Topology, body: SolidId, t: f64) {
    let k = 4.0 - std::f64::consts::PI;
    let outer = 120.0 - k;
    let inner = (12.0 - 2.0 * t) * (10.0 - 2.0 * t);
    let volume = outer * 7.0 - inner * (7.0 - t);
    let area = 2.0 * outer + 2.0 * (22.0 - k) * 7.0 + 2.0 * (22.0 - 4.0 * t) * (7.0 - t);
    let v = crate::measure::solid_volume(topo, body, 0.001).unwrap();
    let a = crate::measure::solid_surface_area(topo, body, 0.001).unwrap();
    assert!((v - volume).abs() < 1e-8, "t={t}: {v} vs {volume}");
    assert!((a - area).abs() < 1e-8, "t={t}: {a} vs {area}");
    assert_eq!(same_sense_pair_count(topo, body), 0);
    assert!(
        crate::validate::validate_solid(topo, body)
            .unwrap()
            .is_valid()
    );
}

#[test]
fn shell_collapsed_round_rejects_inconsistent_rim_and_wall() {
    for damage_trim in [true, false] {
        let mut topo = Topology::new();
        let solid = rounded_rect_prism(&mut topo, 12.0, 10.0, 7.0, 1.0);
        let arc = split_round_arc(&mut topo, solid, 7.0);
        let top = find_faces_by_normal(&topo, solid, Vec3::new(0.0, 0.0, 1.0));
        if damage_trim {
            let edge = topo.edge_mut(arc).unwrap();
            let (u, v) = edge.strict_domain().unwrap();
            edge.set_trim(Some((u, f64::midpoint(u, v))));
        } else {
            let normal = Vec3::new(1.0, 0.0, 0.0);
            let wall = find_faces_by_normal(&topo, solid, normal)[0];
            topo.face_mut(wall)
                .unwrap()
                .set_surface(FaceSurface::Plane { normal, d: 6.001 });
        }
        let counts = (topo.num_faces(), topo.num_edges(), topo.num_vertices());
        assert!(matches!(
            shell(&mut topo, solid, 1.25, &top),
            Err(crate::OperationsError::Unsupported { .. })
        ));
        assert_eq!(
            counts,
            (topo.num_faces(), topo.num_edges(), topo.num_vertices())
        );
    }
}

/// Split a cap from the middle of the south-east arc to the north-west
/// tangency. The new line is shared by the two cap faces in opposite senses.
fn partition_round_cap(topo: &mut Topology, solid: SolidId, height: f64) -> [FaceId; 2] {
    split_cap_by_chord(topo, solid, height, false)
}

fn split_cap_by_chord(
    topo: &mut Topology,
    solid: SolidId,
    height: f64,
    local: bool,
) -> [FaceId; 2] {
    use remus_topology::{
        edge::{Edge, EdgeCurve},
        face::Face,
        shell::Shell,
        wire::Wire,
    };
    split_round_arc(topo, solid, height);
    if local {
        split_round_arc(topo, solid, height);
        split_round_arc(topo, solid, height);
    }
    let normal = Vec3::new(0.0, 0.0, if height == 0.0 { -1.0 } else { 1.0 });
    let id = find_faces_by_normal(topo, solid, normal)[0];
    let cap = topo.face(id).unwrap();
    let surface = cap.surface().clone();
    let wire = cap.outer_wire();
    let mut edges = topo.wire(wire).unwrap().edges().to_vec();
    let start = |oe: &OrientedEdge| oe.oriented_start(topo.edge(oe.edge()).unwrap());
    let at = if local {
        // Cut off the middle two of the four arcs. Both endpoints
        // of the shared chord are strictly inside one original rim.
        let n = edges.len();
        let first = (0..n)
            .find(|&i| {
                (0..4).all(|k| {
                    matches!(topo.edge(edges[(i+k)%n].edge()).unwrap().curve(),
                EdgeCurve::Circle(c) if c.center() == Point3::new(5.0, -4.0, height))
                })
            })
            .unwrap();
        edges.rotate_left((first + 1) % n);
        2
    } else {
        edges
            .iter()
            .position(|oe| {
                topo.vertex(start(oe)).unwrap().point() == Point3::new(-5.0, 5.0, height)
            })
            .unwrap()
    };
    let mut rest = edges.split_off(at);
    let seam = topo.add_edge(Edge::new(
        start(&edges[0]),
        start(&rest[0]),
        EdgeCurve::Line,
    ));
    edges.push(OrientedEdge::new(seam, false));
    rest.push(OrientedEdge::new(seam, true));
    topo.replace_boundary_wire(wire, Wire::new(edges, true).unwrap())
        .unwrap();
    let other = topo.add_wire(Wire::new(rest, true).unwrap());
    let second = topo.add_face(Face::new(other, vec![], surface));
    let shell = topo.solid(solid).unwrap().outer_shell();
    let mut faces = topo.shell(shell).unwrap().faces().to_vec();
    faces.push(second);
    *topo.shell_mut(shell).unwrap() = Shell::new(faces).unwrap();
    assert_eq!(same_sense_pair_count(topo, solid), 0);
    let report = crate::validate::validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{report:?}");
    [id, second]
}

#[test]
fn shell_collapsed_round_partitioned_cap() {
    use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
    for z in [7.0, 0.0] {
        let mut topo = Topology::new();
        let solid = rounded_rect_prism(&mut topo, 12.0, 10.0, 7.0, 1.0);
        partition_round_cap(&mut topo, solid, z);
        let top = find_faces_by_normal(&topo, solid, Vec3::new(0.0, 0.0, 1.0));
        for t in [1.0, 1.25] {
            let body = shell(&mut topo, solid, t, &top).unwrap();
            assert_sharp_round_shell(&topo, body, t);
            for s in [-1.0, 1.0] {
                for (d, want) in [
                    (t + 0.1, PointClassification::Outside),
                    (t - 0.1, PointClassification::Inside),
                ] {
                    let p = Point3::new(s * (6.0 - d), s * (d - 5.0), 3.5);
                    assert_eq!(
                        classify_point(&topo, body, p, &ClassifyOptions::default()).unwrap(),
                        want,
                        "{p:?}"
                    );
                }
            }
        }
    }
}

#[test]
fn shell_collapsed_round_absorbs_a_cap_segment_on_one_rim() {
    let mut topo = Topology::new();
    let solid = rounded_rect_prism(&mut topo, 12.0, 10.0, 7.0, 1.0);
    split_cap_by_chord(&mut topo, solid, 0.0, true);
    let top = find_faces_by_normal(&topo, solid, Vec3::new(0.0, 0.0, 1.0));
    for t in [1.0, 1.25] {
        let body = shell(&mut topo, solid, t, &top).unwrap();
        assert_sharp_round_shell(&topo, body, t);
    }
}

#[test]
fn shell_collapsed_round_refuses_inconsistent_partitions() {
    use remus_topology::{
        edge::{Edge, EdgeCurve},
        wire::Wire,
    };
    for damage in [
        "mixed opening",
        "different plane",
        "tilted plane",
        "curved seam",
        "unshared seam",
    ] {
        let mut topo = Topology::new();
        let solid = rounded_rect_prism(&mut topo, 12.0, 10.0, 7.0, 1.0);
        let caps = partition_round_cap(&mut topo, solid, 7.0);
        let mut open = &caps[..];
        match damage {
            "mixed opening" => open = &caps[..1],
            "different plane" => topo
                .face_mut(caps[1])
                .unwrap()
                .set_surface(FaceSurface::Plane {
                    normal: Vec3::new(0.0, 0.0, 1.0),
                    d: 7.001,
                }),
            "tilted plane" => topo
                .face_mut(caps[1])
                .unwrap()
                .set_surface(FaceSurface::Plane {
                    normal: Vec3::new(1e-6, 0.0, 1.0).normalize().unwrap(),
                    d: 7.0,
                }),
            "curved seam" => {
                let wire = topo.face(caps[1]).unwrap().outer_wire();
                let seam = topo.wire(wire).unwrap().edges().last().unwrap().edge();
                let edge = topo.edge(seam).unwrap();
                let a = topo.vertex(edge.start()).unwrap().point();
                let b = topo.vertex(edge.end()).unwrap().point();
                let centre = a + (b - a) * 0.5;
                let arc = remus_math::curves::Circle3D::new(
                    centre,
                    Vec3::new(0.0, 0.0, 1.0),
                    (a - centre).length(),
                )
                .unwrap();
                topo.edge_mut(seam)
                    .unwrap()
                    .set_curve(EdgeCurve::Circle(arc));
            }
            "unshared seam" => {
                // Identical coordinates and contributors, but two free edges.
                let wire = topo.face(caps[1]).unwrap().outer_wire();
                let mut edges = topo.wire(wire).unwrap().edges().to_vec();
                let seam = edges.last_mut().unwrap();
                let edge = topo.edge(seam.edge()).unwrap();
                let duplicate = topo.add_edge(Edge::new(edge.start(), edge.end(), EdgeCurve::Line));
                *seam = OrientedEdge::new(duplicate, seam.is_forward());
                topo.replace_boundary_wire(wire, Wire::new(edges, true).unwrap())
                    .unwrap();
            }
            _ => unreachable!(),
        }
        let counts = (topo.num_faces(), topo.num_edges(), topo.num_vertices());
        let result = shell(&mut topo, solid, 1.25, open);
        assert!(
            matches!(result, Err(crate::OperationsError::Unsupported { .. })),
            "{damage}: {result:?}"
        );
        assert_eq!(
            counts,
            (topo.num_faces(), topo.num_edges(), topo.num_vertices())
        );
    }
}

/// B25 filleted-box shell: vertical corner cylinders offset exactly.
///
/// A box with its four vertical edges filleted (r=2) carries exact cylinder
/// inner skins at r−t after shelling, so the open-top shelled volume must
/// match the closed form (outer filleted volume minus the open-top cavity
/// with shrunk corner radius), and every ray-cast probe must agree with the
/// intended material: cavity points Outside, wall points Inside.
#[test]
fn shell_filleted_box_matches_closed_form_and_classification() {
    let mut topo = Topology::new();
    let filleted = filleted_rect_prism(&mut topo, 40.0, 20.0, 10.0, 2.0);
    let top = find_faces_by_normal(&topo, filleted, Vec3::new(0.0, 0.0, 1.0));
    assert_eq!(top.len(), 1);
    let shelled = shell(&mut topo, filleted, 0.5, &top).unwrap();

    // Inner cylinder skins must carry the shrunk radius r−t = 1.5.
    let mut inner_radii: Vec<f64> = Vec::new();
    for fid in remus_topology::explorer::solid_faces(&topo, shelled).unwrap() {
        if let FaceSurface::Cylinder(cyl) = topo.face(fid).unwrap().surface() {
            inner_radii.push(cyl.radius());
        }
    }
    assert!(
        inner_radii.iter().any(|r| (*r - 1.5).abs() < 1e-9),
        "inner corner cylinders must carry r−t = 1.5, got {inner_radii:?}"
    );

    // Closed form: outer filleted volume minus the open-top cavity
    // (39×19×9.5 box with four r=1.5 corner columns removed).
    let pi = std::f64::consts::PI;
    let outer = crate::measure::solid_volume(&topo, filleted, 0.001).unwrap();
    let cavity = 39.0 * 19.0 * 9.5 - 4.0 * (1.5 * 1.5 * (1.0 - pi / 4.0)) * 9.5;
    let expected = outer - cavity;
    for deflection in [0.001, 0.0001] {
        let vol = crate::measure::solid_volume(&topo, shelled, deflection).unwrap();
        assert!(
            (vol - expected).abs() / expected < 1e-6,
            "filleted open-top shell: {vol} vs closed form {expected}"
        );
    }

    let report = crate::validate::validate_solid(&topo, shelled).unwrap();
    assert!(
        report.is_valid(),
        "filleted open-top shell must validate: {:?}",
        report.issues
    );
    let mesh = crate::tessellate::tessellate_solid(&topo, shelled, 0.01).unwrap();
    assert!(
        crate::tessellate::welded_mesh_quality(&mesh).is_watertight(),
        "filleted open-top shell must tessellate watertight"
    );
    let options = remus_check::classify::ClassifyOptions::default();
    for (name, point, inside) in [
        ("cavity", Point3::new(20.0, 10.0, 5.0), false),
        ("bottom wall", Point3::new(20.0, 10.0, 0.25), true),
        ("above floor", Point3::new(20.0, 10.0, 0.6), false),
        ("side wall", Point3::new(39.9, 10.0, 5.0), true),
        ("outside", Point3::new(20.0, 10.0, 11.0), false),
    ] {
        let got = remus_check::classify::classify_point(&topo, shelled, point, &options).unwrap();
        assert_eq!(
            got == remus_check::classify::PointClassification::Inside,
            inside,
            "{name} probe disagrees with intended material: {got:?}"
        );
    }
}

/// B25 exact-only shell refuses NURBS inner skins with a typed error, and
/// the opt-in outcome discloses the sampled faces instead of failing.
///
/// Fixture: a `loft_smooth` solid carries four genuine curved NURBS side
/// walls (the census `nurbs-loft` row); a `convert_to_bspline` box does not
/// qualify — its degree-1 planar patches are singular under the sampled
/// refit and fail the interpolation itself.
#[test]
fn shell_nurbs_policy_refuses_exact_and_discloses_approximation() {
    use crate::shell_op::{ShellQuality, shell_outcome_with_evolution};

    fn square_at(topo: &mut Topology, size: f64, z: f64) -> FaceId {
        use remus_topology::edge::{Edge, EdgeCurve};
        use remus_topology::face::Face;
        use remus_topology::vertex::Vertex;
        use remus_topology::wire::{OrientedEdge, Wire};

        let half = size / 2.0;
        let corners = [(-half, -half), (half, -half), (half, half), (-half, half)];
        let verts: Vec<_> = corners
            .iter()
            .map(|(x, y)| {
                topo.add_vertex(Vertex::new(Point3::new(*x, *y, z), Tolerance::new().linear))
            })
            .collect();
        let edges: Vec<_> = (0..4)
            .map(|i| topo.add_edge(Edge::new(verts[i], verts[(i + 1) % 4], EdgeCurve::Line)))
            .collect();
        let wire = topo.add_wire(
            Wire::new(
                edges
                    .iter()
                    .map(|id| OrientedEdge::new(*id, true))
                    .collect(),
                true,
            )
            .unwrap(),
        );
        topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: z,
            },
        ))
    }

    let mut topo = Topology::new();
    let profiles = [
        square_at(&mut topo, 6.0, 0.0),
        square_at(&mut topo, 3.0, 5.0),
        square_at(&mut topo, 6.0, 10.0),
    ];
    let lofted = crate::loft::loft_smooth(&mut topo, &profiles).unwrap();
    let nurbs_kept: Vec<_> = remus_topology::explorer::solid_faces(&topo, lofted)
        .unwrap()
        .into_iter()
        .filter(|face| matches!(topo.face(*face).unwrap().surface(), FaceSurface::Nurbs(_)))
        .collect();
    assert_eq!(
        nurbs_kept.len(),
        4,
        "the loft fixture must carry four NURBS side walls"
    );

    // Exact-only shell names the refusal instead of refitting silently.
    let error = shell(&mut topo, lofted, 0.3, &[]).unwrap_err();
    assert!(
        matches!(
            error,
            crate::OperationsError::Unsupported {
                operation: "shell",
                ..
            }
        ),
        "exact-only NURBS shell must refuse typed, got {error:?}"
    );
    assert!(
        error.to_string().contains("NURBS"),
        "the refusal must name the NURBS cause: {error}"
    );

    // Opt-in approximation discloses every sampled face.
    let outcome = shell_outcome_with_evolution(&mut topo, lofted, 0.3, &[], Some(0.1)).unwrap();
    match outcome.outcome.quality {
        ShellQuality::Approximate {
            deflection,
            sampled_faces,
        } => {
            assert!(
                (deflection - 0.1).abs() < 1e-12,
                "the outcome must disclose the requested spacing, got {deflection}"
            );
            assert_eq!(
                sampled_faces.len(),
                nurbs_kept.len(),
                "every kept NURBS face must be disclosed, got {sampled_faces:?}"
            );
        }
        ShellQuality::Exact => panic!("a NURBS shell cannot report Exact"),
    }
    // The approximated shell still gates closed.
    let report = crate::validate::validate_solid_relaxed(&topo, outcome.outcome.solid).unwrap();
    assert!(
        report.is_valid(),
        "approximate NURBS shell must still gate closed: {:?}",
        report.issues
    );
}

fn l_bracket(topo: &mut Topology, scale: f64, origin: Point3) -> SolidId {
    l_profile_prism(topo, scale, origin, 1.0, 1.0)
}

fn l_profile_prism(
    topo: &mut Topology,
    scale: f64,
    origin: Point3,
    horizontal_arm: f64,
    vertical_arm: f64,
) -> SolidId {
    let point =
        |x: f64, y: f64| Point3::new(origin.x() + x * scale, origin.y() + y * scale, origin.z());
    let profile = remus_topology::builder::make_planar_face(
        topo,
        &[
            point(0.0, 0.0),
            point(4.0, 0.0),
            point(4.0, horizontal_arm),
            point(vertical_arm, horizontal_arm),
            point(vertical_arm, 4.0),
            point(0.0, 4.0),
        ],
        Tolerance::new().linear,
    )
    .unwrap();
    crate::extrude::extrude(topo, profile, Vec3::new(0.0, 0.0, 1.0), 2.0 * scale).unwrap()
}

fn mesh_volume(mesh: &crate::tessellate::TriangleMesh) -> f64 {
    mesh.indices
        .chunks_exact(3)
        .map(|triangle| {
            let a = mesh.positions[triangle[0] as usize];
            let b = mesh.positions[triangle[1] as usize];
            let c = mesh.positions[triangle[2] as usize];
            Vec3::new(a.x(), a.y(), a.z())
                .dot((b - Point3::new(0.0, 0.0, 0.0)).cross(c - Point3::new(0.0, 0.0, 0.0)))
                / 6.0
        })
        .sum::<f64>()
        .abs()
}

#[test]
fn shell_excises_fully_collapsed_l_bracket_inner_prism() {
    let mut topo = Topology::new();
    let bracket = l_bracket(&mut topo, 1.0, Point3::new(0.0, 0.0, 0.0));
    let (result, evolution) = shell_with_evolution(&mut topo, bracket, 0.6, &[]).unwrap();
    assert!(topo.solid(result).unwrap().inner_shells().is_empty());

    let faces = remus_topology::explorer::solid_faces(&topo, result).unwrap();
    assert_eq!(
        faces.len(),
        8,
        "the completely folded eight-face cavity must be excised"
    );
    assert!(
        evolution.generated.is_empty(),
        "excised cavity faces must not remain in evolution"
    );
    assert_eq!(
        evolution.modified.values().map(Vec::len).sum::<usize>(),
        faces.len(),
        "every retained source face must keep its exact modified result"
    );

    let report = crate::validate::validate_solid(&topo, result).unwrap();
    assert!(
        report.is_valid(),
        "excised result must validate: {report:?}"
    );
    let uses = remus_topology::explorer::edge_to_face_map(&topo, result).unwrap();
    assert!(uses.values().all(|faces| faces.len() == 2));

    let brep_volume = crate::measure::solid_volume(&topo, result, 0.01).unwrap();
    assert!((brep_volume - 14.0).abs() < 1e-10, "volume={brep_volume}");
    let mesh = crate::tessellate::tessellate_solid(&topo, result, 0.01).unwrap();
    let quality = crate::tessellate::welded_mesh_quality(&mesh);
    assert!(quality.is_watertight(), "mesh quality: {quality:?}");
    let independent_volume = mesh_volume(&mesh);
    assert!(
        (independent_volume - brep_volume).abs() < 1e-9,
        "mesh volume {independent_volume} vs B-Rep {brep_volume}"
    );
}

#[test]
fn l_bracket_fold_boundary_is_scale_stable_and_partial_fold_refuses() {
    for scale in [1e-3, 1.0, 1e3] {
        let mut topo = Topology::new();
        let bracket = l_bracket(
            &mut topo,
            scale,
            Point3::new(17.0 * scale, -23.0 * scale, 31.0 * scale),
        );
        let below = shell(&mut topo, bracket, 0.4 * scale, &[]).unwrap();
        assert_eq!(
            remus_topology::explorer::solid_faces(&topo, below)
                .unwrap()
                .len(),
            16,
            "scale={scale}: a surviving cavity must not be excised"
        );
        let below_volume = crate::measure::solid_volume(&topo, below, 0.01 * scale).unwrap();
        let expected_below = 12.512 * scale.powi(3);
        assert!(
            (below_volume - expected_below).abs() <= expected_below.abs().max(1e-12) * 1e-8,
            "scale={scale}: below-boundary volume {below_volume} vs {expected_below}"
        );

        let above = shell(&mut topo, bracket, 0.6 * scale, &[]).unwrap();
        let above_volume = crate::measure::solid_volume(&topo, above, 0.01 * scale).unwrap();
        let expected_above = 14.0 * scale.powi(3);
        assert!(
            (above_volume - expected_above).abs() <= expected_above.abs().max(1e-12) * 1e-8,
            "scale={scale}: collapsed volume {above_volume} vs {expected_above}"
        );
    }

    let mut topo = Topology::new();
    let bracket = l_bracket(&mut topo, 1.0, Point3::new(0.0, 0.0, 0.0));
    let top = find_faces_by_normal(&topo, bracket, Vec3::new(0.0, 0.0, 1.0));
    let before = (
        topo.num_vertices(),
        topo.num_edges(),
        topo.num_wires(),
        topo.num_faces(),
        topo.num_shells(),
        topo.num_solids(),
    );
    let error = shell(&mut topo, bracket, 0.6, &top).unwrap_err();
    let error_message = error.to_string();
    assert!(
        matches!(
            error,
            crate::OperationsError::Unsupported {
                operation: "shell",
                ..
            }
        ),
        "a connected open-top fold must refuse, got {error:?}"
    );
    assert!(
        error_message.contains("outside the qualified uniform-L collapse cell"),
        "the refusal must identify the unqualified connected fold: {error_message}"
    );
    assert_eq!(
        before,
        (
            topo.num_vertices(),
            topo.num_edges(),
            topo.num_wires(),
            topo.num_faces(),
            topo.num_shells(),
            topo.num_solids(),
        ),
        "the typed partial-fold refusal must roll back every allocation"
    );

    let mut topo = Topology::new();
    let unequal = l_profile_prism(&mut topo, 1.0, Point3::new(0.0, 0.0, 0.0), 1.0, 2.0);
    let before = (
        topo.num_vertices(),
        topo.num_edges(),
        topo.num_wires(),
        topo.num_faces(),
        topo.num_shells(),
        topo.num_solids(),
    );
    let error = shell(&mut topo, unequal, 0.6, &[]).unwrap_err();
    assert!(
        matches!(
            error,
            crate::OperationsError::Unsupported {
                operation: "shell",
                ..
            }
        ),
        "a fold in only the narrow arm must refuse, got {error:?}"
    );
    assert_eq!(
        before,
        (
            topo.num_vertices(),
            topo.num_edges(),
            topo.num_wires(),
            topo.num_faces(),
            topo.num_shells(),
            topo.num_solids(),
        ),
        "the unequal-arm partial-fold refusal must roll back every allocation"
    );
}

/// OpenZCAD #1247: a reversed planar face bounds material exactly like an
/// un-reversed one. A boolean notch leaves the tool's walls as reversed
/// planes (and a STEP `same_sense = .F.` face imports the same way); the
/// fold detector paired their effective normal with the stored traversal,
/// read every such sound wall as inverted, and refused the hollow as
/// "outside the qualified uniform-L collapse cell".
/// The L-bracket fold boundary close up (#2291 review). Just short of the
/// collapse a cavity survives and builds at its exact volume; past it the
/// collapsed prism is excised. On `main` a 1e-3 bracket excised its surviving
/// cavity at t = 0.499 s (returning 14 s^3), because the fold threshold was
/// an absolute 1e-7 below one unit. A cavity arm 2e-7 wide at 1e-3 (t =
/// 0.4999 s) is two tolerances thin and refuses typed.
#[test]
fn l_bracket_fold_boundary_holds_close_to_the_collapse() {
    let cavity = |t: f64| {
        let w = 1.0 - 2.0 * t;
        (2.0 * (4.0 - 2.0 * t) * w - w * w) * (2.0 - 2.0 * t)
    };
    for scale in [1e-3, 1.0, 1e3] {
        for (t, two_tolerances) in [
            (0.499, false),
            (0.4999, true),
            (0.50001, false),
            (0.5001, false),
        ] {
            let mut topo = Topology::new();
            let bracket = l_bracket(
                &mut topo,
                scale,
                Point3::new(17.0 * scale, -23.0 * scale, 31.0 * scale),
            );
            let result = shell(&mut topo, bracket, t * scale, &[]);
            if scale < 1.0 && two_tolerances {
                let error = result.unwrap_err();
                assert!(
                    matches!(error, crate::OperationsError::Unsupported { .. }),
                    "scale={scale} t={t}: {error:?}"
                );
                continue;
            }
            let hollow = result.unwrap_or_else(|e| panic!("scale={scale} t={t}: {e}"));
            let faces = remus_topology::explorer::solid_faces(&topo, hollow)
                .unwrap()
                .len();
            let expected = if t < 0.5 { 14.0 - cavity(t) } else { 14.0 };
            assert_eq!(faces, if t < 0.5 { 16 } else { 8 }, "scale={scale} t={t}");
            let volume =
                crate::measure::solid_volume(&topo, hollow, 0.01 * scale).unwrap() / scale.powi(3);
            assert!(
                (volume - expected).abs() <= expected * 1e-8,
                "scale={scale} t={t}: volume {volume} vs {expected}"
            );
        }
    }
}

#[test]
fn shell_accepts_reversed_planar_walls() {
    let mut topo = Topology::new();
    let blank = crate::primitives::make_box(&mut topo, 20.0, 16.0, 12.0).unwrap();
    let tool = crate::primitives::make_box(&mut topo, 10.0, 8.0, 20.0).unwrap();
    crate::transform::transform_solid(
        &mut topo,
        tool,
        &remus_math::mat::Mat4::translation(10.0, 8.0, -4.0),
    )
    .unwrap();
    let notched =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, blank, tool).unwrap();
    let faces = remus_topology::explorer::solid_faces(&topo, notched).unwrap();
    assert!(
        faces.iter().any(|face| {
            let face = topo.face(*face).unwrap();
            face.is_reversed() && matches!(face.surface(), FaceSurface::Plane { .. })
        }),
        "the notch must carry reversed planar walls for this regression"
    );
    let top = faces
        .iter()
        .copied()
        .filter(|&face| {
            let FaceSurface::Plane { normal, d } = topo.face(face).unwrap().surface() else {
                return false;
            };
            let sense = if topo.face(face).unwrap().is_reversed() {
                -1.0
            } else {
                1.0
            };
            (normal.z() * sense - 1.0).abs() < 1e-12 && (d * sense - 12.0).abs() < 1e-9
        })
        .collect::<Vec<_>>();
    assert_eq!(top.len(), 1);

    // Outer L: 20x16 less a 10x8 notch, 12 high (2880). Inner L at 2 mm:
    // 16x12 less 10x8 = 112, 8 high closed (896) or 10 high open (1120).
    for (open, expected) in [(&[][..], 1984.0), (&top[..], 1760.0)] {
        let hollow = shell(&mut topo, notched, 2.0, open).unwrap();
        // The closed hollow keeps the native closed-box layout (outer and
        // cavity skins in one shell), which strict validation reports as
        // disconnected for a plain box too; the open shell is one component.
        if !open.is_empty() {
            let report = crate::validate::validate_solid(&topo, hollow).unwrap();
            assert!(report.is_valid(), "{:?}", report.issues);
        }
        let volume = crate::measure::solid_volume(&topo, hollow, 0.01).unwrap();
        assert!(
            (volume - expected).abs() <= expected * 1e-9,
            "open={}: volume {volume} vs {expected}",
            open.len()
        );
    }
}

#[test]
fn frustum_shells_have_exact_parallel_walls_and_subtract_cavity_mass() {
    use remus_math::mat::Mat4;
    for (bottom, top) in [(7.0, 4.0), (4.0, 7.0)] {
        for placement in [
            Mat4::identity(),
            Mat4::translation(-23.0, 17.0, 5.0) * Mat4::rotation_x(0.8) * Mat4::rotation_y(-0.4),
        ] {
            for (open_bottom, open_top) in
                [(false, false), (true, false), (false, true), (true, true)]
            {
                check_frustum_shell(bottom, top, 6.0, 0.7, open_bottom, open_top, &placement);
            }
        }
    }
}

fn check_frustum_shell(
    bottom: f64,
    top: f64,
    height: f64,
    thickness: f64,
    open_bottom: bool,
    open_top: bool,
    placement: &remus_math::mat::Mat4,
) {
    use crate::measure::{mass_properties, shell_signed_volume, solid_volume};
    use remus_check::properties::analytic::cone_props;
    use remus_io::arena_io::serialize_solid;
    use remus_topology::edge::EdgeCurve;
    use remus_topology::explorer::solid_edges;

    let mut topo = Topology::new();
    let body = crate::primitives::make_cone(&mut topo, bottom, top, height).unwrap();
    let mut opened = Vec::new();
    for (open, sign) in [(open_bottom, -1.0), (open_top, 1.0)] {
        if open {
            opened.extend(find_faces_by_normal(&topo, body, Vec3::new(0.0, 0.0, sign)));
        }
    }
    crate::transform::transform_solid(&mut topo, body, placement).unwrap();
    let before = serialize_solid(&topo, body).unwrap();
    let run = shell_outcome_with_evolution(&mut topo, body, thickness, &opened, None).unwrap();
    assert_eq!(serialize_solid(&topo, body).unwrap(), before);
    assert_eq!(run.outcome.quality, ShellQuality::Exact);
    let result = run.outcome.solid;
    let history = run.evolution;
    assert_eq!(history.modified.len(), 3 - opened.len());
    assert_eq!(history.generated.len(), 3 - opened.len());
    assert_eq!(history.unresolved.len(), opened.len());
    for cap in opened {
        assert!(history.deleted.contains(&cap.index()));
    }
    let report = crate::validate::validate_solid(&topo, result).unwrap();
    assert!(report.is_valid(), "{report:?}");
    assert_eq!(same_sense_pair_count(&topo, result), 0);
    let mesh = crate::tessellate::tessellate_solid(&topo, result, 0.01).unwrap();
    assert_eq!(crate::tessellate::boundary_edge_count(&mesh), 0);
    assert_eq!(crate::tessellate::non_manifold_edge_count(&mesh), 0);
    let edges = solid_edges(&topo, result).unwrap();
    assert_eq!(edges.len(), 6);
    let mut cones = Vec::new();
    for id in remus_topology::explorer::solid_faces(&topo, result).unwrap() {
        let face = topo.face(id).unwrap();
        if let FaceSurface::Cone(cone) = face.surface() {
            cones.push((cone, face.is_reversed()));
        }
    }
    let [(outside, false), (inside, true)] = cones.as_slice() else {
        panic!("expected an outward and an inward conical wall");
    };
    let p = outside.evaluate(0.7, 1.0);
    let normal = outside.normal(0.7, 1.0);
    let offset = (inside.apex() - p).dot(normal);
    assert!((offset + thickness).abs() < 1e-10);
    assert!((outside.half_angle() - inside.half_angle()).abs() < 1e-12);
    let slope = (top - bottom) / height;
    let inset = thickness * slope.hypot(1.0);
    let z0 = if open_bottom { 0.0 } else { thickness };
    let z1 = if open_top { height } else { height - thickness };
    let r0 = bottom + slope * z0 - inset;
    let r1 = bottom + slope * z1 - inset;
    for (z, r) in [(0.0, bottom), (height, top), (z0, r0), (z1, r1)] {
        let center = placement.mul_point(Point3::new(0.0, 0.0, z));
        assert!(edges.iter().any(|&id| matches!(topo.edge(id).unwrap().curve(),
            EdgeCurve::Circle(c) if (c.center() - center).length() < 1e-10 && (c.radius() - r).abs() < 1e-10)));
    }
    let outer = cone_props(bottom, top, height);
    let void = cone_props(r0, r1, z1 - z0);
    let expected = outer.mass - void.mass;
    let center_z = (outer.mass * outer.center.z() - void.mass * (z0 + void.center.z())) / expected;
    let center = placement.mul_point(Point3::new(0.0, 0.0, center_z));
    let cavities = topo.solid(result).unwrap().inner_shells();
    assert_eq!(cavities.len(), usize::from(!open_bottom && !open_top));
    for &shell in cavities {
        assert!(
            (shell_signed_volume(&topo, shell, 8).unwrap() + void.mass).abs() < 1e-9 * void.mass
        );
    }
    let measured = solid_volume(&topo, result, 0.01).unwrap();
    assert!(
        (measured - expected).abs() < 1e-9 * expected,
        "{measured} vs {expected}"
    );
    let props = mass_properties(&topo, result).unwrap();
    assert!(
        (props.mass - expected).abs() < 1e-9 * expected,
        "{props:?} vs {expected}"
    );
    assert!(
        (props.center - center).length() < 1e-9,
        "{props:?} vs {center:?}"
    );
}

#[test]
fn frustum_shell_refuses_collapse_and_uncertified_trims_atomically() {
    use remus_io::arena_io::serialize_solid;
    for (radius, height, thickness, open_top, damage) in [
        (4.0, 2.0, 1.0, false, false), // meeting caps
        (4.0, 2.0, 2.1, true, false),  // retained cap beyond the opening
        (1.0, 8.0, 1.0, true, false),  // opening reaches the axis
        (1.0, 8.0, 0.1, false, true),  // shortened rim trim
    ] {
        let mut topo = Topology::new();
        let body = crate::primitives::make_cone(&mut topo, 5.0, radius, height).unwrap();
        let top = find_faces_by_normal(&topo, body, Vec3::new(0.0, 0.0, 1.0))[0];
        if damage {
            let rim = topo
                .wire(topo.face(top).unwrap().outer_wire())
                .unwrap()
                .edges()[0]
                .edge();
            topo.edge_mut(rim)
                .unwrap()
                .set_trim(Some((0.0, std::f64::consts::PI)));
        }
        let before = serialize_solid(&topo, body).unwrap();
        let counts = (topo.num_faces(), topo.num_edges(), topo.num_vertices());
        let opened = if open_top { vec![top] } else { vec![] };
        let err = shell(&mut topo, body, thickness, &opened).unwrap_err();
        assert!(
            matches!(
                err,
                crate::OperationsError::Unsupported { .. }
                    | crate::OperationsError::InvalidInput { .. }
            ),
            "{err}"
        );
        assert_eq!(serialize_solid(&topo, body).unwrap(), before);
        assert_eq!(
            counts,
            (topo.num_faces(), topo.num_edges(), topo.num_vertices())
        );
    }
}

#[test]
fn closed_ball_keeps_a_circular_cavity_equator() {
    use crate::classify::{
        PointClassification::{Inside, OnBoundary, Outside},
        classify_points,
    };
    use crate::primitives::make_sphere;
    use crate::transform::transform_solid;
    use remus_math::mat::Mat4;
    use remus_topology::sphere_trim::circular_sphere_equator_partition;
    let r = 3.788_845_655_967_647_6;
    let wall = 0.849_708_978_419_801_8;
    for (n, pose) in [
        (32, Mat4::rotation_x(0.)),
        (4, Mat4::rotation_x(0.45)),
        (19, Mat4::translation(7., -9., 11.) * Mat4::rotation_y(0.73)),
    ] {
        let mut t = Topology::new();
        let ball = make_sphere(&mut t, r, n).unwrap();
        transform_solid(&mut t, ball, &pose).unwrap();
        let s = shell(&mut t, ball, wall, &[]).unwrap();
        let sample = [
            Point3::new(
                1.244_359_684_896_546,
                -0.767_487_715_536_183_2,
                1.031_081_130_932_766_3,
            ),
            Point3::new(0., 0., 0.),
            Point3::new(0., r - wall, 0.),
            Point3::new(r - wall * 0.5, 0., 0.),
            Point3::new(0., 0., -r),
            Point3::new(0., 0., 2. * r),
        ]
        .map(|p| pose.mul_point(p));
        assert_eq!(
            classify_points(&t, s, &sample, 0.01, 1e-7).unwrap(),
            [Outside, Outside, OnBoundary, Inside, OnBoundary, Outside]
        );
        let [inner] = t.solid(s).unwrap().inner_shells() else {
            panic!("one cavity")
        };
        let cavity = t.shell(*inner).unwrap();
        assert_eq!(cavity.faces().len(), 2);
        for &id in cavity.faces() {
            let f = t.face(id).unwrap();
            assert!(f.is_reversed());
            let FaceSurface::Sphere(sphere) = f.surface() else {
                panic!("expected sphere")
            };
            assert!((sphere.radius() - (r - wall)).abs() < 1e-12);
            let edges = t.wire(f.outer_wire()).unwrap().edges();
            assert_eq!(edges.len(), n);
            assert!(circular_sphere_equator_partition(&t, sphere, edges, 1e-12));
        }
    }
}

#[test]
fn sealed_ball_in_a_disjoint_shell_keeps_its_equator() {
    use crate::primitives::{make_box, make_sphere};
    use remus_math::mat::Mat4;
    use remus_topology::{
        explorer::solid_faces, shell::Shell, solid::Solid,
        sphere_trim::circular_sphere_equator_partition,
    };

    let mut t = Topology::new();
    let block = make_box(&mut t, 6., 6., 6.).unwrap();
    let ball = make_sphere(&mut t, 4., 16).unwrap();
    crate::transform::transform_solid(&mut t, ball, &Mat4::translation(15., 0., 0.)).unwrap();
    let top = find_faces_by_normal(&t, block, Vec3::new(0., 0., 1.));
    let mut faces = solid_faces(&t, block).unwrap();
    faces.extend(solid_faces(&t, ball).unwrap());
    let outer = t.add_shell(Shell::new(faces).unwrap());
    let pair = t.add_solid(Solid::new(outer, vec![]));
    for open in [&[][..], top.as_slice()] {
        let s = shell(&mut t, pair, 0.5, open).unwrap();
        let mut halves = 0;
        for &cavity in t.solid(s).unwrap().inner_shells() {
            for &id in t.shell(cavity).unwrap().faces() {
                let f = t.face(id).unwrap();
                if let FaceSurface::Sphere(sphere) = f.surface() {
                    let edges = t.wire(f.outer_wire()).unwrap().edges();
                    assert_eq!(edges.len(), 16);
                    assert!(circular_sphere_equator_partition(&t, sphere, edges, 1e-12));
                    halves += 1;
                }
            }
        }
        assert_eq!(halves, 2);
    }
}
