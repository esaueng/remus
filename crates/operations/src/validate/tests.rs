// Modified for Remus by Esau Engineering. See NOTICE for attribution.
#![allow(clippy::unwrap_used)]

use remus_topology::Topology;
use remus_topology::test_utils::make_unit_cube_manifold;

use super::*;

#[test]
fn high_fanout_edge_connectivity_uses_all_incident_faces() {
    let mut topo = Topology::new();
    let cube = make_unit_cube_manifold(&mut topo);
    let faces = remus_topology::explorer::solid_faces(&topo, cube).unwrap();

    // Model a malformed edge referenced by a large number of faces. Repeating
    // the cube faces keeps the fixture small while exercising the high-fanout
    // input that must be handled linearly before validation rejects it.
    let incident_faces: Vec<_> = faces.iter().copied().cycle().take(10_000).collect();
    let edge_map = std::collections::BTreeMap::from([(0_usize, incident_faces)]);

    let components = face_connectivity_components(&faces, &edge_map);
    assert_eq!(components.len(), 1);
    assert_eq!(components[0].len(), faces.len());
}

#[test]
fn valid_cube() {
    let mut topo = Topology::new();
    let cube = make_unit_cube_manifold(&mut topo);

    let report = validate_solid(&topo, cube).unwrap();
    assert!(
        report.is_valid(),
        "manifold cube should be valid, got {} error(s): {:?}",
        report.error_count(),
        report.issues
    );
}

#[test]
fn valid_box_primitive() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 2.0, 3.0, 4.0).unwrap();

    let report = validate_solid(&topo, solid).unwrap();
    assert!(
        report.is_valid(),
        "box should be valid: {:?}",
        report.issues
    );
}

#[test]
fn same_wound_planar_hole_is_invalid() {
    use remus_math::vec::{Point3, Vec3};
    use remus_topology::builder::make_polygon_wire;
    use remus_topology::face::{Face, FaceSurface};
    use remus_topology::shell::Shell;
    use remus_topology::solid::Solid;

    let mut topo = Topology::new();
    let outer = make_polygon_wire(
        &mut topo,
        &[
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(4.0, 0.0, 0.0),
            Point3::new(4.0, 4.0, 0.0),
            Point3::new(0.0, 4.0, 0.0),
        ],
        1e-7,
    )
    .unwrap();
    let inner = make_polygon_wire(
        &mut topo,
        &[
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(3.0, 1.0, 0.0),
            Point3::new(3.0, 3.0, 0.0),
            Point3::new(1.0, 3.0, 0.0),
        ],
        1e-7,
    )
    .unwrap();
    let face = topo.add_face(Face::new(
        outer,
        vec![inner],
        FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        },
    ));
    let shell = topo.add_shell(Shell::new(vec![face]).unwrap());
    let solid = topo.add_solid(Solid::new(shell, Vec::new()));

    let report = validate_solid(&topo, solid).unwrap();
    assert!(
        report
            .issues
            .iter()
            .any(|issue| issue.description.contains("same winding")),
        "strict validation must identify the malformed hole: {:?}",
        report.issues
    );
}

#[test]
fn extruded_solid_is_valid() {
    let mut topo = Topology::new();
    let face = remus_topology::test_utils::make_unit_square_face(&mut topo);
    let solid = crate::extrude::extrude(
        &mut topo,
        face,
        remus_math::vec::Vec3::new(0.0, 0.0, 1.0),
        1.0,
    )
    .unwrap();

    let report = validate_solid(&topo, solid).unwrap();
    assert!(
        report.is_valid(),
        "extruded solid should be valid: {:?}",
        report.issues
    );
}

#[test]
fn report_counts_work() {
    let mut topo = Topology::new();
    let cube = make_unit_cube_manifold(&mut topo);

    let report = validate_solid(&topo, cube).unwrap();
    assert_eq!(report.error_count(), 0);
    assert_eq!(report.warning_count(), 0);
}

#[test]
fn open_shell_has_boundary_edges() {
    // A solid with an open shell (missing a face) should report boundary edges
    let mut topo = Topology::new();
    // Make a box but with 5 faces instead of 6 — one face missing
    let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();

    // Remove one face from the shell to make it open
    let shell_id = topo.solid(solid).unwrap().outer_shell();
    let shell = topo.shell(shell_id).unwrap();
    let mut faces: Vec<_> = shell.faces().to_vec();
    faces.pop();

    let open_shell = remus_topology::shell::Shell::new(faces).unwrap();
    *topo.shell_mut(shell_id).unwrap() = open_shell;

    let report = validate_solid(&topo, solid).unwrap();
    assert!(!report.is_valid(), "open shell should not be valid");
    assert!(
        report.error_count() > 0,
        "should have errors for boundary/euler"
    );
    // Check description mentions boundary
    let has_boundary_msg = report
        .issues
        .iter()
        .any(|i| i.description.contains("boundary") || i.description.contains("Euler"));
    assert!(has_boundary_msg, "should mention boundary edges or Euler");
}

#[test]
fn report_is_valid_when_only_warnings() {
    let report = ValidationReport {
        issues: vec![ValidationIssue {
            severity: Severity::Warning,
            description: "minor issue".into(),
        }],
    };
    assert!(report.is_valid(), "warnings alone should not make invalid");
    assert_eq!(report.error_count(), 0);
    assert_eq!(report.warning_count(), 1);
}

#[test]
fn report_not_valid_with_errors() {
    let report = ValidationReport {
        issues: vec![
            ValidationIssue {
                severity: Severity::Error,
                description: "critical issue".into(),
            },
            ValidationIssue {
                severity: Severity::Warning,
                description: "minor issue".into(),
            },
        ],
    };
    assert!(!report.is_valid());
    assert_eq!(report.error_count(), 1);
    assert_eq!(report.warning_count(), 1);
}

#[test]
fn cylinder_solid_validates() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_cylinder(&mut topo, 1.0, 2.0).unwrap();

    let report = validate_solid(&topo, solid).unwrap();
    assert!(
        report.is_valid(),
        "cylinder should be valid: {:?}",
        report.issues
    );
}

#[test]
fn sphere_solid_validates() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_sphere(&mut topo, 2.0, 32).unwrap();

    let report = validate_solid(&topo, solid).unwrap();
    assert!(
        report.is_valid(),
        "sphere should be valid: {:?}",
        report.issues
    );
}

#[test]
fn cone_solid_validates() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_cone(&mut topo, 2.0, 0.0, 3.0).unwrap();

    let report = validate_solid(&topo, solid).unwrap();
    assert!(
        report.is_valid(),
        "cone should be valid: {:?}",
        report.issues
    );
}

#[test]
fn torus_solid_validates() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_torus(&mut topo, 5.0, 1.0, 32).unwrap();

    let report = validate_solid(&topo, solid).unwrap();
    assert!(
        report.is_valid(),
        "torus should be valid: {:?}",
        report.issues
    );
}

#[test]
fn hollow_revolve_is_valid() {
    use remus_math::vec::{Point3, Vec3};
    use remus_topology::face::{Face, FaceSurface};

    let mut topo = Topology::new();

    // Outer: 2×1 rectangle at x=1..3, y=0..1.
    let outer_pts = vec![
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(3.0, 0.0, 0.0),
        Point3::new(3.0, 1.0, 0.0),
        Point3::new(1.0, 1.0, 0.0),
    ];
    let outer_wire =
        remus_topology::builder::make_polygon_wire(&mut topo, &outer_pts, 1e-7).unwrap();

    // Inner: 0.5×0.5 hole.
    let inner_pts = vec![
        Point3::new(1.5, 0.25, 0.0),
        Point3::new(1.5, 0.75, 0.0),
        Point3::new(2.5, 0.75, 0.0),
        Point3::new(2.5, 0.25, 0.0),
    ];
    let inner_wire =
        remus_topology::builder::make_polygon_wire(&mut topo, &inner_pts, 1e-7).unwrap();

    let normal = Vec3::new(0.0, 0.0, 1.0);
    let face = Face::new(
        outer_wire,
        vec![inner_wire],
        FaceSurface::Plane { normal, d: 0.0 },
    );
    let face_id = topo.add_face(face);

    // Full revolution → genus-1 torus topology.
    let solid = crate::revolve::revolve(
        &mut topo,
        face_id,
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        2.0 * std::f64::consts::PI,
    )
    .unwrap();

    let report = validate_solid(&topo, solid).unwrap();
    assert!(
        report.is_valid(),
        "genus-1 hollow revolve should be valid, got {} error(s): {:?}",
        report.error_count(),
        report.issues
    );
}

#[test]
fn extruded_hollow_box_is_valid() {
    use remus_math::vec::{Point3, Vec3};
    use remus_topology::face::{Face, FaceSurface};

    let mut topo = Topology::new();

    // Outer: 2×2 square.
    let outer_pts = vec![
        Point3::new(-1.0, -1.0, 0.0),
        Point3::new(1.0, -1.0, 0.0),
        Point3::new(1.0, 1.0, 0.0),
        Point3::new(-1.0, 1.0, 0.0),
    ];
    let outer_wire =
        remus_topology::builder::make_polygon_wire(&mut topo, &outer_pts, 1e-7).unwrap();

    // Inner: 0.5×0.5 hole.
    let inner_pts = vec![
        Point3::new(-0.25, -0.25, 0.0),
        Point3::new(-0.25, 0.25, 0.0),
        Point3::new(0.25, 0.25, 0.0),
        Point3::new(0.25, -0.25, 0.0),
    ];
    let inner_wire =
        remus_topology::builder::make_polygon_wire(&mut topo, &inner_pts, 1e-7).unwrap();

    let normal = Vec3::new(0.0, 0.0, 1.0);
    let face = Face::new(
        outer_wire,
        vec![inner_wire],
        FaceSurface::Plane { normal, d: 0.0 },
    );
    let face_id = topo.add_face(face);

    // A through-hole has genus one despite a raw V-E+F of two.
    let solid = crate::extrude::extrude(&mut topo, face_id, Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();

    assert_eq!(euler_characteristic(&topo, solid).unwrap(), 2);
    assert_eq!(solid_betti_numbers(&topo, solid).unwrap(), [1, 1, 0]);
    let report = validate_solid(&topo, solid).unwrap();
    assert!(
        report.is_valid(),
        "extruded hollow box should be valid, got {} error(s): {:?}",
        report.error_count(),
        report.issues
    );
}

#[test]
fn wire_closure_check_on_valid_box() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();

    let report = validate_solid(&topo, solid).unwrap();
    // No wire closure errors on a properly-built box.
    let wire_issues: Vec<_> = report
        .issues
        .iter()
        .filter(|i| i.description.contains("wire"))
        .collect();
    assert!(
        wire_issues.is_empty(),
        "valid box should have no wire issues: {wire_issues:?}"
    );
}

#[test]
fn polygon_area_unit_square() {
    use remus_math::vec::Point3;
    let pts = vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(1.0, 1.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
    ];
    let area = polygon_area_3d(&pts);
    assert!(
        (area - 1.0).abs() < 1e-10,
        "unit square area should be 1.0, got {area}"
    );
}

#[test]
fn polygon_area_triangle() {
    use remus_math::vec::Point3;
    let pts = vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(2.0, 0.0, 0.0),
        Point3::new(0.0, 3.0, 0.0),
    ];
    let area = polygon_area_3d(&pts);
    assert!(
        (area - 3.0).abs() < 1e-10,
        "triangle area should be 3.0, got {area}"
    );
}

#[test]
fn polygon_area_degenerate() {
    use remus_math::vec::Point3;
    // Collinear points → area 0.
    let pts = vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(2.0, 0.0, 0.0),
    ];
    let area = polygon_area_3d(&pts);
    assert!(
        area < 1e-15,
        "collinear points should have zero area, got {area}"
    );
}

#[test]
fn validate_detects_non_manifold_edge() {
    // 3 faces sharing one edge is non-manifold
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();

    // Duplicate one face to create a non-manifold edge
    let shell_id = topo.solid(solid).unwrap().outer_shell();
    let shell = topo.shell(shell_id).unwrap();
    let mut faces: Vec<_> = shell.faces().to_vec();
    let extra_face = faces[0];
    faces.push(extra_face);

    let new_shell = remus_topology::shell::Shell::new(faces).unwrap();
    *topo.shell_mut(shell_id).unwrap() = new_shell;

    let report = validate_solid(&topo, solid).unwrap();
    assert!(!report.is_valid(), "non-manifold edge should be invalid");
    let has_nm = report
        .issues
        .iter()
        .any(|i| i.description.contains("non-manifold") || i.description.contains("shared by"));
    assert!(has_nm, "should mention non-manifold: {:?}", report.issues);
}

#[test]
fn validate_detects_zero_length_normal() {
    // A face with a zero-length normal should produce a warning.
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();

    // Corrupt a face normal to zero-length.
    let shell_id = topo.solid(solid).unwrap().outer_shell();
    let face_id = topo.shell(shell_id).unwrap().faces()[0];
    let face = topo.face_mut(face_id).unwrap();
    *face = remus_topology::face::Face::new(
        face.outer_wire(),
        face.inner_wires().to_vec(),
        remus_topology::face::FaceSurface::Plane {
            normal: remus_math::vec::Vec3::new(0.0, 0.0, 0.0),
            d: 0.0,
        },
    );

    let report = validate_solid(&topo, solid).unwrap();
    assert!(
        report.warning_count() > 0,
        "zero-length normal should produce a warning: {:?}",
        report.issues
    );
}

#[test]
fn no_area_warnings_on_valid_box() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();

    let report = validate_solid(&topo, solid).unwrap();
    let area_warnings: Vec<_> = report
        .issues
        .iter()
        .filter(|i| i.description.contains("area"))
        .collect();
    assert!(
        area_warnings.is_empty(),
        "valid box should have no area warnings: {area_warnings:?}"
    );
}

#[test]
fn validate_detects_open_wire() {
    // Construct a solid with a wire that doesn't close
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();

    // Get a wire and break its closure by removing the closed flag
    let shell_id = topo.solid(solid).unwrap().outer_shell();
    let face_id = topo.shell(shell_id).unwrap().faces()[0];
    let wire_id = topo.face(face_id).unwrap().outer_wire();
    let wire = topo.wire(wire_id).unwrap();
    let edges = wire.edges().to_vec();

    // Create an open wire (not closed) with same edges
    if edges.len() > 1 {
        use remus_topology::wire::Wire;
        let open_wire = Wire::new(edges[..edges.len() - 1].to_vec(), false);
        if let Ok(w) = open_wire {
            *topo.wire_mut(wire_id).unwrap() = w;

            let report = validate_solid(&topo, solid).unwrap();
            assert!(
                !report.is_valid(),
                "open wire should be invalid: {:?}",
                report.issues
            );
        }
    }
}

#[test]
fn validate_detects_zero_length_edge() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();

    // Find an edge and make its vertices coincident
    let edges = explorer::solid_edges(&topo, solid).unwrap();
    let edge = topo.edge(edges[0]).unwrap();
    let end_vid = edge.end();
    let start_pos = topo.vertex(edge.start()).unwrap().point();

    // Move end vertex to same position as start
    topo.vertex_mut(end_vid).unwrap().set_point(start_pos);

    let report = validate_solid(&topo, solid).unwrap();
    let has_zero_length = report.issues.iter().any(|i| {
        i.description.contains("zero length") || i.description.contains("near-zero length")
    });
    assert!(
        has_zero_length,
        "should detect zero-length edge: {:?}",
        report.issues
    );
}

// Issue #268: an edge whose endpoints are closer than the global 1e-7 floor
// but within its own declared tolerance (typical for edges minted from
// marched intersection curves) must not fail validation.
#[test]
fn near_zero_length_edge_within_declared_tolerance_is_accepted() {
    use remus_math::vec::Point3;

    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();

    let edges = explorer::solid_edges(&topo, solid).unwrap();
    let edge = topo.edge(edges[0]).unwrap();
    let end_vid = edge.end();
    let start_pos = topo.vertex(edge.start()).unwrap().point();

    // Shrink the edge to 5e-8: below the global floor, above nothing.
    let tiny_end = Point3::new(start_pos.x() + 5e-8, start_pos.y(), start_pos.z());
    topo.vertex_mut(end_vid).unwrap().set_point(tiny_end);

    let is_near_zero_issue = |i: &ValidationIssue| {
        i.description.contains("near-zero length")
            && i.description.contains(&format!("{}", edges[0].index()))
    };

    // Control: with no declared tolerance the global floor flags it.
    let report = validate_solid(&topo, solid).unwrap();
    assert!(
        report.issues.iter().any(is_near_zero_issue),
        "edge below the global floor must be flagged: {:?}",
        report.issues
    );

    // Declaring a tolerance that covers the gap clears the flag.
    topo.edge_mut(edges[0])
        .unwrap()
        .set_tolerance(Some(1e-6))
        .unwrap();
    let report = validate_solid(&topo, solid).unwrap();
    assert!(
        !report.issues.iter().any(is_near_zero_issue),
        "edge within its declared tolerance must not be flagged: {:?}",
        report.issues
    );

    // A declared tolerance smaller than the gap keeps the flag.
    topo.edge_mut(edges[0])
        .unwrap()
        .set_tolerance(Some(1e-9))
        .unwrap();
    let report = validate_solid(&topo, solid).unwrap();
    assert!(
        report.issues.iter().any(is_near_zero_issue),
        "edge longer than its declared tolerance must be flagged: {:?}",
        report.issues
    );
}

#[test]
fn validate_connected_shell_passes() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();

    let report = validate_solid(&topo, solid).unwrap();
    let has_disconnect = report
        .issues
        .iter()
        .any(|i| i.description.contains("disconnected"));
    assert!(
        !has_disconnect,
        "valid box should not be disconnected: {:?}",
        report.issues
    );
}

#[test]
fn validate_detects_redundant_face() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();

    // Duplicate a face in the shell
    let shell_id = topo.solid(solid).unwrap().outer_shell();
    let shell = topo.shell(shell_id).unwrap();
    let mut faces: Vec<_> = shell.faces().to_vec();
    let dup = faces[0];
    faces.push(dup);

    let new_shell = remus_topology::shell::Shell::new(faces).unwrap();
    *topo.shell_mut(shell_id).unwrap() = new_shell;

    let report = validate_solid(&topo, solid).unwrap();
    let has_redundant = report
        .issues
        .iter()
        .any(|i| i.description.contains("redundant") || i.description.contains("appears"));
    assert!(
        has_redundant,
        "should detect redundant face: {:?}",
        report.issues
    );
}

#[test]
fn boolean_fuse_result_validates() {
    let mut topo = Topology::new();
    let a = remus_topology::test_utils::make_unit_cube_manifold_at(&mut topo, 0.0, 0.0, 0.0);
    let b = remus_topology::test_utils::make_unit_cube_manifold_at(&mut topo, 0.5, 0.0, 0.0);

    let result = crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Fuse, a, b).unwrap();

    let report = validate_solid(&topo, result).unwrap();
    assert!(
        report.is_valid(),
        "boolean fuse should produce a valid solid: {:?}",
        report.issues
    );
}

#[test]
fn boolean_cut_result_validates() {
    let mut topo = Topology::new();
    let a = remus_topology::test_utils::make_unit_cube_manifold_at(&mut topo, 0.0, 0.0, 0.0);
    let b = remus_topology::test_utils::make_unit_cube_manifold_at(&mut topo, 0.5, 0.0, 0.0);

    let result = crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, a, b).unwrap();

    let report = validate_solid(&topo, result).unwrap();
    assert!(
        report.is_valid(),
        "boolean cut should produce a valid solid: {:?}",
        report.issues
    );
}

#[test]
fn boolean_intersect_result_validates() {
    let mut topo = Topology::new();
    let a = remus_topology::test_utils::make_unit_cube_manifold_at(&mut topo, 0.0, 0.0, 0.0);
    let b = remus_topology::test_utils::make_unit_cube_manifold_at(&mut topo, 0.5, 0.0, 0.0);

    let result =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Intersect, a, b).unwrap();

    let report = validate_solid(&topo, result).unwrap();
    assert!(
        report.is_valid(),
        "boolean intersect should produce a valid solid: {:?}",
        report.issues
    );
}

#[test]
#[allow(deprecated)]
fn fillet_result_validates() {
    let mut topo = Topology::new();
    let cube = make_unit_cube_manifold(&mut topo);

    // Find edges for fillet
    let s = topo.solid(cube).unwrap();
    let sh = topo.shell(s.outer_shell()).unwrap();
    let mut edges = Vec::new();
    let mut seen = std::collections::HashSet::new();
    for &fid in sh.faces() {
        let face = topo.face(fid).unwrap();
        let wire = topo.wire(face.outer_wire()).unwrap();
        for oe in wire.edges() {
            if seen.insert(oe.edge().index()) {
                edges.push(oe.edge());
            }
        }
    }

    let result = crate::fillet::fillet(&mut topo, cube, &[edges[0]], 0.1).unwrap();

    let report = validate_solid(&topo, result).unwrap();
    assert!(
        report.is_valid(),
        "fillet should produce a valid solid: {:?}",
        report.issues
    );
}

#[test]
fn extrude_result_validates() {
    let mut topo = Topology::new();
    let face = remus_topology::test_utils::make_unit_square_face(&mut topo);
    let solid = crate::extrude::extrude(
        &mut topo,
        face,
        remus_math::vec::Vec3::new(0.0, 0.0, 1.0),
        2.0,
    )
    .unwrap();

    let report = validate_solid(&topo, solid).unwrap();
    assert!(
        report.is_valid(),
        "extrude result should validate: {:?}",
        report.issues
    );
}

#[test]
fn revolve_result_validates() {
    use remus_math::vec::{Point3, Vec3};

    let mut topo = Topology::new();
    let face = remus_topology::test_utils::make_unit_square_face(&mut topo);

    // Move face away from axis to avoid degenerate geometry
    for vid in explorer::face_vertices(&topo, face).unwrap() {
        let v = topo.vertex_mut(vid).unwrap();
        v.set_point(Point3::new(
            v.point().x() + 2.0,
            v.point().y(),
            v.point().z(),
        ));
    }

    let solid = crate::revolve::revolve(
        &mut topo,
        face,
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        std::f64::consts::PI,
    )
    .unwrap();

    let report = validate_solid(&topo, solid).unwrap();
    assert!(
        report.is_valid(),
        "revolve result should validate: {:?}",
        report.issues
    );
}

#[test]
fn repair_clean_box() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 2.0, 3.0, 4.0).unwrap();

    let report = crate::heal::repair_solid(&mut topo, solid, 1e-7).unwrap();
    assert!(
        report.is_valid_after(),
        "clean box should be valid after repair"
    );
    assert_eq!(report.total_repairs(), 0, "clean box needs no repairs");
}

#[test]
fn repair_preserves_volume() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 2.0, 3.0, 4.0).unwrap();

    let vol_before = crate::measure::solid_volume(&topo, solid, 0.1).unwrap();
    let _report = crate::heal::repair_solid(&mut topo, solid, 1e-7).unwrap();
    let vol_after = crate::measure::solid_volume(&topo, solid, 0.1).unwrap();

    assert!(
        (vol_before - vol_after).abs() < 0.01,
        "repair should preserve volume: {vol_before} vs {vol_after}"
    );
}

#[test]
fn repair_cylinder_refuses_invalid_cap_removal() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_cylinder(&mut topo, 1.0, 2.0).unwrap();
    let faces_before = explorer::solid_faces(&topo, solid).unwrap().len();

    let error = crate::heal::repair_solid(&mut topo, solid, 1e-7).unwrap_err();
    assert!(matches!(
        error,
        crate::OperationsError::HealingValidationFailed { ref healing, .. }
            if healing.small_faces_removed == 2
    ));
    assert_eq!(
        explorer::solid_faces(&topo, solid).unwrap().len(),
        faces_before
    );
}

#[test]
fn relaxed_valid_box() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();

    let report = validate_solid_relaxed(&topo, solid).unwrap();
    assert!(
        report.is_valid(),
        "box should pass relaxed validation: {:?}",
        report.issues
    );
}

#[test]
fn relaxed_fillet_passes() {
    let mut topo = Topology::new();
    let cube = crate::primitives::make_box(&mut topo, 20.0, 20.0, 20.0).unwrap();

    let s = topo.solid(cube).unwrap();
    let sh = topo.shell(s.outer_shell()).unwrap();
    let mut edges = Vec::new();
    let mut seen = std::collections::HashSet::new();
    for &fid in sh.faces() {
        let face = topo.face(fid).unwrap();
        let wire = topo.wire(face.outer_wire()).unwrap();
        for oe in wire.edges() {
            if seen.insert(oe.edge().index()) {
                edges.push(oe.edge());
            }
        }
    }

    #[allow(deprecated)]
    let result = crate::fillet::fillet_rolling_ball(&mut topo, cube, &[edges[0]], 2.0).unwrap();

    // Strict validation may pass or fail for oversized fillets (R=2 on unit cube).
    // After the fillet contact direction fix, strict validation now passes for
    // some previously-failing cases. This is not a regression.
    let _strict = validate_solid(&topo, result).unwrap();

    // Relaxed validation should pass
    let relaxed = validate_solid_relaxed(&topo, result).unwrap();
    assert!(
        relaxed.is_valid(),
        "fillet should pass relaxed validation: {:?}",
        relaxed.issues
    );
}

#[test]
fn relaxed_shell_passes() {
    let mut topo = Topology::new();
    let cube = crate::primitives::make_box(&mut topo, 20.0, 20.0, 20.0).unwrap();

    let s = topo.solid(cube).unwrap();
    let sh = topo.shell(s.outer_shell()).unwrap();
    let open_face = sh.faces()[0];

    let result = crate::shell_op::shell(&mut topo, cube, 1.0, &[open_face]).unwrap();

    // Both strict and relaxed validation should pass for properly
    // constructed shells (plane-intersected inner vertex positions
    // ensure watertight geometry).
    let strict = validate_solid(&topo, result).unwrap();
    assert!(
        strict.is_valid(),
        "shell should pass strict validation: {:?}",
        strict.issues
    );

    let relaxed = validate_solid_relaxed(&topo, result).unwrap();
    assert!(
        relaxed.is_valid(),
        "shell should pass relaxed validation: {:?}",
        relaxed.issues
    );
}

#[test]
fn relaxed_boolean_cut_passes() {
    let mut topo = Topology::new();
    let a = crate::primitives::make_box(&mut topo, 20.0, 20.0, 20.0).unwrap();
    let b = crate::primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();

    let mat = remus_math::mat::Mat4::translation(5.0, 5.0, 5.0);
    crate::transform::transform_solid(&mut topo, b, &mat).unwrap();

    let result = crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, a, b).unwrap();

    let relaxed = validate_solid_relaxed(&topo, result).unwrap();
    assert!(
        relaxed.is_valid(),
        "boolean cut should pass relaxed validation: {:?}",
        relaxed.issues
    );
}

#[test]
fn relaxed_detects_open_wire_as_warning() {
    use remus_topology::wire::Wire;

    // Open wire is demoted to Warning in relaxed validation — it doesn't
    // prevent downstream use (tessellation, export) for boolean results.
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();

    let shell_id = topo.solid(solid).unwrap().outer_shell();
    let face_id = topo.shell(shell_id).unwrap().faces()[0];
    let wire_id = topo.face(face_id).unwrap().outer_wire();
    let wire = topo.wire(wire_id).unwrap();
    let edges = wire.edges().to_vec();

    assert!(edges.len() > 1, "box face should have > 1 edge");
    let open_wire = Wire::new(edges[..edges.len() - 1].to_vec(), false).unwrap();
    *topo.wire_mut(wire_id).unwrap() = open_wire;

    let report = validate_solid_relaxed(&topo, solid).unwrap();
    // Relaxed validation reports open wires as warnings, not errors.
    assert!(
        report.is_valid(),
        "open wire should be warning (valid=true) in relaxed validation: {:?}",
        report.issues
    );
    // Should have at least one warning about the open wire.
    assert!(
        report
            .issues
            .iter()
            .any(|i| i.description.contains("not closed")),
        "should warn about open wire"
    );
}

#[test]
fn validation_options_default() {
    let opts = ValidationOptions::default();
    assert!((opts.tolerance_scale - 1.0).abs() < f64::EPSILON);
}

#[test]
fn with_options_default_matches_validate_solid() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 2.0, 3.0, 4.0).unwrap();

    let default_report = validate_solid(&topo, solid).unwrap();
    let opts_report =
        validate_solid_with_options(&topo, solid, &ValidationOptions::default()).unwrap();

    assert_eq!(default_report.error_count(), opts_report.error_count());
    assert_eq!(default_report.warning_count(), opts_report.warning_count());
}

#[test]
fn scaled_tolerance_reduces_normal_warnings() {
    // Corrupt a face normal to be slightly off from unit length.
    // Default tolerance should warn; scaled tolerance should not.
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();

    let shell_id = topo.solid(solid).unwrap().outer_shell();
    let face_id = topo.shell(shell_id).unwrap().faces()[0];
    let face = topo.face_mut(face_id).unwrap();
    *face = remus_topology::face::Face::new(
        face.outer_wire(),
        face.inner_wires().to_vec(),
        remus_topology::face::FaceSurface::Plane {
            // Normal length ~0.99999 — off by ~1e-5 which exceeds default 1e-7
            normal: remus_math::vec::Vec3::new(0.0, 0.0, 0.99999),
            d: 0.0,
        },
    );

    // Default: should warn
    let default_report = validate_solid(&topo, solid).unwrap();
    let normal_warnings_default = default_report
        .issues
        .iter()
        .filter(|i| i.description.contains("non-unit normal"))
        .count();
    assert!(
        normal_warnings_default > 0,
        "default tolerance should warn on non-unit normal"
    );

    // Scaled up 100x: should not warn (1e-5 < 1e-7 * 100 = 1e-5)
    let opts = ValidationOptions {
        tolerance_scale: 100.0,
        ..ValidationOptions::default()
    };
    let scaled_report = validate_solid_with_options(&topo, solid, &opts).unwrap();
    let normal_warnings_scaled = scaled_report
        .issues
        .iter()
        .filter(|i| i.description.contains("non-unit normal"))
        .count();
    assert!(
        normal_warnings_scaled < normal_warnings_default,
        "scaled tolerance should produce fewer normal warnings ({normal_warnings_scaled} vs {normal_warnings_default})"
    );
}

#[test]
fn fillet_box_with_options() {
    let mut topo = Topology::new();
    let cube = crate::primitives::make_box(&mut topo, 20.0, 20.0, 20.0).unwrap();

    let s = topo.solid(cube).unwrap();
    let sh = topo.shell(s.outer_shell()).unwrap();
    let mut edges = Vec::new();
    let mut seen = std::collections::HashSet::new();
    for &fid in sh.faces() {
        let face = topo.face(fid).unwrap();
        let wire = topo.wire(face.outer_wire()).unwrap();
        for oe in wire.edges() {
            if seen.insert(oe.edge().index()) {
                edges.push(oe.edge());
            }
        }
    }

    #[allow(deprecated)]
    let result = crate::fillet::fillet_rolling_ball(&mut topo, cube, &[edges[0]], 2.0).unwrap();

    // With relaxed + scaled options, should pass clean
    let opts = ValidationOptions {
        tolerance_scale: 10.0,
        ..ValidationOptions::default()
    };
    let report = validate_solid_relaxed_with_options(&topo, result, &opts).unwrap();
    assert!(
        report.is_valid(),
        "fillet should pass relaxed+scaled validation: {:?}",
        report.issues
    );
}

#[test]
fn corner_diagonal_disjoint_fuse_is_not_reported_disconnected() {
    // A cylinder standing off the box's CORNER diagonal with a 0.05 clearance:
    // the bodies do not touch anywhere, but their axis-aligned boxes still
    // interpenetrate over the whole corner region. Judging the pair by AABB
    // intersection called this legitimate disjoint union "debris" and reported
    // a disconnected shell — placement-dependent, not contact-dependent.
    let mut topo = Topology::new();
    let bx = crate::primitives::make_box(&mut topo, 60.0, 40.0, 40.0).unwrap();
    let r = 8.0;
    let g = (r + 0.05) / std::f64::consts::SQRT_2;
    let cyl = crate::primitives::make_cylinder(&mut topo, r, 55.0).unwrap();
    crate::transform::transform_solid(
        &mut topo,
        cyl,
        &remus_math::mat::Mat4::translation(-g, -g, -5.0),
    )
    .unwrap();

    let result =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Fuse, bx, cyl).unwrap();

    let report = validate_solid(&topo, result).unwrap();
    assert!(
        !report
            .issues
            .iter()
            .any(|i| i.description.contains("disconnected")),
        "a non-touching corner-diagonal union is not debris: {:?}",
        report.issues
    );
}

#[test]
fn sealed_fragment_floating_inside_the_stock_is_reported_disconnected() {
    // The hazard the overlap veto exists for (the equal-radius cross-drill's
    // sealed bore lobes): a closed fragment left floating INSIDE the stock,
    // packed into the same outer shell. Both components are individually
    // closed and Euler-consistent, so the veto is the only thing that can
    // report it.
    let mut topo = Topology::new();
    let stock = crate::primitives::make_box(&mut topo, 40.0, 40.0, 40.0).unwrap();
    let debris = crate::primitives::make_box(&mut topo, 6.0, 6.0, 6.0).unwrap();
    crate::transform::transform_solid(
        &mut topo,
        debris,
        &remus_math::mat::Mat4::translation(17.0, 17.0, 17.0),
    )
    .unwrap();

    // Snapshot before allocating (the arena cannot be read and written at once).
    let stock_shell = topo.solid(stock).unwrap().outer_shell();
    let debris_shell = topo.solid(debris).unwrap().outer_shell();
    let mut faces = topo.shell(stock_shell).unwrap().faces().to_vec();
    faces.extend_from_slice(topo.shell(debris_shell).unwrap().faces());

    let shell_id = topo.add_shell(remus_topology::shell::Shell::new(faces).unwrap());
    let merged = topo.add_solid(remus_topology::solid::Solid::new(shell_id, vec![]));

    let report = validate_solid(&topo, merged).unwrap();
    assert!(
        report
            .issues
            .iter()
            .any(|i| i.description.contains("disconnected")),
        "a fragment sealed inside the stock must not validate clean: {:?}",
        report.issues
    );
    // Both components are closed and Euler-consistent on their own, so the
    // overlap veto is what reported this — not a stray closure defect. Without
    // this the test could pass for the wrong reason.
    assert!(
        !report.issues.iter().any(|i| {
            i.description.contains("Euler") || i.description.contains("boundary edge")
        }),
        "veto must be the sole reporter here: {:?}",
        report.issues
    );
}

#[test]
fn partially_interpenetrating_components_are_reported_disconnected() {
    let mut topo = Topology::new();
    let a = crate::primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
    let b = crate::primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
    crate::transform::transform_solid(
        &mut topo,
        b,
        &remus_math::mat::Mat4::translation(5.0, 5.0, 5.0),
    )
    .unwrap();

    let a_shell = topo.solid(a).unwrap().outer_shell();
    let b_shell = topo.solid(b).unwrap().outer_shell();
    let mut faces = topo.shell(a_shell).unwrap().faces().to_vec();
    faces.extend_from_slice(topo.shell(b_shell).unwrap().faces());
    let shell = topo.add_shell(remus_topology::shell::Shell::new(faces).unwrap());
    let malformed = topo.add_solid(remus_topology::solid::Solid::new(shell, vec![]));

    let report = validate_solid(&topo, malformed).unwrap();
    assert!(
        report
            .issues
            .iter()
            .any(|issue| issue.description.contains("disconnected")),
        "partially interpenetrating components must not validate clean: {:?}",
        report.issues
    );
}

#[test]
fn overlap_veto_bounds_component_pair_checks() {
    let mut topo = Topology::new();
    let mut faces = Vec::new();
    let mut components = Vec::new();

    // 92 components produce 4,186 pairs, just over the fixed validation
    // budget. Keep them far apart so an unbounded scan would visit every pair.
    for i in 0..92 {
        let component = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        crate::transform::transform_solid(
            &mut topo,
            component,
            &remus_math::mat::Mat4::translation(f64::from(i) * 2.0, 0.0, 0.0),
        )
        .unwrap();
        let shell = topo.solid(component).unwrap().outer_shell();
        let component_faces = topo.shell(shell).unwrap().faces().to_vec();
        faces.extend_from_slice(&component_faces);
        components.push(component_faces);
    }

    let shell = topo.add_shell(remus_topology::shell::Shell::new(faces).unwrap());
    let solid = topo.add_solid(remus_topology::solid::Solid::new(shell, vec![]));
    let genus = vec![0; components.len()];

    assert!(
        outer_components_materially_overlap(&topo, solid, &components, &genus, &[]).unwrap(),
        "exhausting the pair budget must fail closed"
    );
}

#[test]
fn ambiguous_same_order_circle_arcs_are_reported_as_a_warning() {
    use remus_math::curves::Circle3D;
    use remus_math::vec::{Point3, Vec3};
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::{Face, FaceSurface};
    use remus_topology::shell::Shell;
    use remus_topology::solid::Solid;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    let mut topo = Topology::new();
    let circle = Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 2.0).unwrap();
    let a = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
    let b = topo.add_vertex(Vertex::new(circle.evaluate(std::f64::consts::PI), 1e-7));
    let first = topo.add_edge(Edge::new(a, b, EdgeCurve::Circle(circle.clone())));
    let second = topo.add_edge(Edge::new(a, b, EdgeCurve::Circle(circle)));
    let wire0 = topo.add_wire(
        Wire::new(
            vec![
                OrientedEdge::new(first, true),
                OrientedEdge::new(second, false),
            ],
            true,
        )
        .unwrap(),
    );
    let wire1 = topo.add_wire(
        Wire::new(
            vec![
                OrientedEdge::new(first, false),
                OrientedEdge::new(second, true),
            ],
            true,
        )
        .unwrap(),
    );
    let surface = FaceSurface::Plane {
        normal: Vec3::new(0.0, 0.0, 1.0),
        d: 0.0,
    };
    let face0 = topo.add_face(Face::new(wire0, Vec::new(), surface.clone()));
    let face1 = topo.add_face(Face::new(wire1, Vec::new(), surface));
    let shell = topo.add_shell(Shell::new(vec![face0, face1]).unwrap());
    let solid = topo.add_solid(Solid::new(shell, Vec::new()));

    let report = validate_solid(&topo, solid).unwrap();
    assert!(report.issues.iter().any(|issue| {
        issue.severity == Severity::Warning
            && issue
                .description
                .contains("ambiguous complementary circle arcs")
    }));
}

#[test]
fn ambiguous_circle_arc_diagnostics_are_bounded_per_wire() {
    use remus_math::curves::Circle3D;
    use remus_math::vec::{Point3, Vec3};
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::{Face, FaceSurface};
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    let mut topo = Topology::new();
    let circle = Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 2.0).unwrap();
    let a = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
    let b = topo.add_vertex(Vertex::new(circle.evaluate(std::f64::consts::PI), 1e-7));
    let edges = (0..1_000)
        .map(|index| {
            let edge = topo.add_edge(Edge::new(a, b, EdgeCurve::Circle(circle.clone())));
            OrientedEdge::new(edge, index % 2 == 0)
        })
        .collect();
    let wire = topo.add_wire(Wire::new(edges, true).unwrap());
    let face = topo.add_face(Face::new(
        wire,
        Vec::new(),
        FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        },
    ));

    let warnings = ambiguous_circle_arc_warnings(&topo, face, wire, Tolerance::new()).unwrap();
    assert_eq!(warnings.len(), 1);
}

#[test]
fn ambiguous_circle_arc_comparisons_stop_at_the_budget() {
    use remus_math::curves::Circle3D;
    use remus_math::vec::{Point3, Vec3};
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::{Face, FaceSurface};
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    let mut edge_count = 2_usize;
    while edge_count.saturating_mul(edge_count - 1) / 2 <= MAX_AMBIGUOUS_CIRCLE_ARC_COMPARISONS {
        edge_count += 1;
    }

    let mut topo = Topology::new();
    let normal = Vec3::new(0.0, 0.0, 1.0);
    let reference = Circle3D::new(Point3::new(0.0, 0.0, 0.0), normal, 2.0).unwrap();
    let a = topo.add_vertex(Vertex::new(reference.evaluate(0.0), 1e-7));
    let b = topo.add_vertex(Vertex::new(reference.evaluate(std::f64::consts::PI), 1e-7));
    let mut radius = 2.0;
    let edges = (0..edge_count)
        .map(|_| {
            let circle = Circle3D::new(Point3::new(0.0, 0.0, 0.0), normal, radius).unwrap();
            radius += 1.0;
            let edge = topo.add_edge(Edge::new(a, b, EdgeCurve::Circle(circle)));
            OrientedEdge::new(edge, true)
        })
        .collect();
    let wire = topo.add_wire(Wire::new(edges, true).unwrap());
    let face = topo.add_face(Face::new(
        wire,
        Vec::new(),
        FaceSurface::Plane { normal, d: 0.0 },
    ));

    let warnings = ambiguous_circle_arc_warnings(&topo, face, wire, Tolerance::new()).unwrap();
    assert_eq!(warnings.len(), 1);
    assert!(
        warnings[0]
            .description
            .contains("too many same-endpoint circle arcs to check individually")
    );
}

#[test]
fn incomplete_periodic_rim_chain_is_reported_as_a_warning() {
    use remus_math::curves::Circle3D;
    use remus_math::surfaces::CylindricalSurface;
    use remus_math::vec::{Point3, Vec3};
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::{Face, FaceSurface};
    use remus_topology::shell::Shell;
    use remus_topology::solid::Solid;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    let mut topo = Topology::new();
    let axis = Vec3::new(0.0, 0.0, 1.0);
    let cylinder = CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), axis, 2.0).unwrap();
    let rim = Circle3D::new(Point3::new(0.0, 0.0, 1.0), axis, 2.0).unwrap();
    let a = topo.add_vertex(Vertex::new(rim.evaluate(0.0), 1e-7));
    let b = topo.add_vertex(Vertex::new(rim.evaluate(std::f64::consts::FRAC_PI_2), 1e-7));
    let lower = topo.add_vertex(Vertex::new(cylinder.evaluate(0.0, 0.0), 1e-7));
    let seam = topo.add_edge(Edge::new(lower, a, EdgeCurve::Line));
    let partial = topo.add_edge(Edge::new(a, b, EdgeCurve::Circle(rim)));
    let wire = topo.add_wire(
        Wire::new(
            vec![
                OrientedEdge::new(seam, true),
                OrientedEdge::new(partial, true),
                OrientedEdge::new(seam, false),
            ],
            true,
        )
        .unwrap(),
    );
    let face = topo.add_face(Face::new(wire, Vec::new(), FaceSurface::Cylinder(cylinder)));
    let shell = topo.add_shell(Shell::new(vec![face]).unwrap());
    let solid = topo.add_solid(Solid::new(shell, Vec::new()));

    let report = validate_solid(&topo, solid).unwrap();
    assert!(report.issues.iter().any(|issue| {
        issue.severity == Severity::Warning
            && issue
                .description
                .contains("does not form closed or full-turn rim cycles")
    }));
}

/// Pack two solids' outer shells into one shell, the way `fuse_all` joined
/// groups it had proved apart.
fn shell_merge_at(
    topo: &mut Topology,
    a: SolidId,
    b: SolidId,
    (x, y, z): (f64, f64, f64),
) -> SolidId {
    crate::transform::transform_solid(topo, b, &remus_math::mat::Mat4::translation(x, y, z))
        .unwrap();
    crate::compound_ops::merge_disjoint_solids(topo, &[a, b]).unwrap()
}

fn has_internal_wall_issue(report: &ValidationReport) -> bool {
    report
        .issues
        .iter()
        .any(|i| i.severity == Severity::Error && i.description.contains("internal wall"))
}

#[test]
fn cap_to_cap_shell_merge_is_reported_as_internal_wall() {
    // #1738: a hub standing on a flange, shell-merged without a boolean, keeps
    // both coincident cap discs as a double wall through the body. Every
    // component is closed and Euler-consistent and they meet on a slab of zero
    // thickness, so only the coincident-face check can report it. Coaxial,
    // off-axis, and equal radii.
    for (r_hub, x) in [(20.0, 0.0), (20.0, 10.0), (40.0, 0.0)] {
        let mut topo = Topology::new();
        let flange = crate::primitives::make_cylinder(&mut topo, 40.0, 10.0).unwrap();
        let hub = crate::primitives::make_cylinder(&mut topo, r_hub, 30.0).unwrap();
        let walled = shell_merge_at(&mut topo, flange, hub, (x, 0.0, 10.0));
        let report = validate_solid(&topo, walled).unwrap();
        assert!(
            !report.is_valid() && has_internal_wall_issue(&report),
            "hub r{r_hub} at x={x}: internal wall must be reported: {:?}",
            report.issues
        );
    }

    // Box on box: the planar, straight-edged variant.
    let mut topo = Topology::new();
    let base = crate::primitives::make_box(&mut topo, 80.0, 80.0, 10.0).unwrap();
    let post = crate::primitives::make_box(&mut topo, 20.0, 20.0, 30.0).unwrap();
    let walled = shell_merge_at(&mut topo, base, post, (30.0, 30.0, 10.0));
    let report = validate_solid(&topo, walled).unwrap();
    assert!(
        has_internal_wall_issue(&report),
        "box on box: internal wall must be reported: {:?}",
        report.issues
    );
}

#[test]
fn zero_area_contact_shell_merge_is_not_an_internal_wall() {
    // Coplanar, oppositely oriented faces that meet only along an edge or at a
    // point share no area: a legitimate tangent union, not a wall.
    let mut topo = Topology::new();
    let a = crate::primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
    let b = crate::primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
    let edge_contact = shell_merge_at(&mut topo, a, b, (10.0, 0.0, 10.0));
    let report = validate_solid(&topo, edge_contact).unwrap();
    assert!(
        report.is_valid(),
        "boxes meeting along an edge: {:?}",
        report.issues
    );

    // Stacked cylinders whose cap discs touch at one rim point: the exact
    // circle trim must not read near-rim samples as shared.
    let mut topo = Topology::new();
    let a = crate::primitives::make_cylinder(&mut topo, 20.0, 10.0).unwrap();
    let b = crate::primitives::make_cylinder(&mut topo, 20.0, 10.0).unwrap();
    let rim_point = shell_merge_at(&mut topo, a, b, (40.0, 0.0, 10.0));
    let report = validate_solid(&topo, rim_point).unwrap();
    assert!(
        report.is_valid(),
        "cylinders meeting at a rim point: {:?}",
        report.issues
    );
}

#[test]
fn tilted_face_clear_of_its_neighbour_is_not_an_internal_wall() {
    // Two faces with near-opposite normals whose planes both pass through the
    // origin, so normals and offsets match, but one is tilted 1e-5 rad and sits
    // 1e-5 to 2e-5 clear of the other over their projected overlap. Projected
    // trim membership alone read that gap as a shared patch.
    let mut topo = Topology::new();
    let small = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
    crate::transform::transform_solid(
        &mut topo,
        small,
        &remus_math::mat::Mat4::translation(1.0, 0.0, -1.0),
    )
    .unwrap();
    let tilted = crate::primitives::make_box(&mut topo, 20.0, 1.0, 1.0).unwrap();
    crate::transform::transform_solid(
        &mut topo,
        tilted,
        &remus_math::mat::Mat4::translation(-10.0, 0.0, 0.0),
    )
    .unwrap();
    crate::transform::transform_solid(&mut topo, tilted, &remus_math::mat::Mat4::rotation_y(-1e-5))
        .unwrap();
    let merged = crate::compound_ops::merge_disjoint_solids(&mut topo, &[small, tilted]).unwrap();
    let report = validate_solid(&topo, merged).unwrap();
    assert!(
        !has_internal_wall_issue(&report),
        "a 1e-5 gap is not a wall: {:?}",
        report.issues
    );
}

/// A closed hollow stores its cavity skin in the outer shell. Declaring the
/// skin as cavity exempts it from the nested-component veto alone: the
/// correct hollow validates, and a nested component that is not declared, or
/// a declared one with a defect of its own, is still reported.
#[test]
fn declared_cavity_faces_are_read_as_a_cavity_shell() {
    use remus_math::mat::Mat4;
    use remus_topology::shell::Shell;
    use remus_topology::solid::Solid;

    let mut topo = Topology::new();
    let outer = crate::primitives::make_box(&mut topo, 4.0, 4.0, 4.0).unwrap();
    let inner = crate::primitives::make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();
    crate::transform::transform_solid(&mut topo, inner, &Mat4::translation(1.0, 1.0, 1.0)).unwrap();
    let outer_faces = remus_topology::explorer::solid_faces(&topo, outer).unwrap();
    // The cavity skin faces into the cavity: reversed copies of the box's
    // faces, on the same wires.
    let inner_faces: Vec<FaceId> = remus_topology::explorer::solid_faces(&topo, inner)
        .unwrap()
        .into_iter()
        .map(|face| {
            let mut copy = topo.face(face).unwrap().clone();
            copy.set_reversed(!copy.is_reversed());
            topo.add_face(copy)
        })
        .collect();
    let mut all = outer_faces.clone();
    all.extend(&inner_faces);
    let shell = topo.add_shell(Shell::new(all).unwrap());
    let hollow = topo.add_solid(Solid::new(shell, Vec::new()));

    let disconnected = |report: &ValidationReport| {
        report
            .issues
            .iter()
            .any(|i| i.description.starts_with("shell is disconnected"))
    };
    let plain = validate_solid(&topo, hollow).unwrap();
    assert!(disconnected(&plain), "{:?}", plain.issues);
    let declared = validate_solid_with_cavity_faces(&topo, hollow, &inner_faces).unwrap();
    assert!(declared.is_valid(), "{:?}", declared.issues);
    // Declaring part of a component, or the wrong one, exempts nothing that
    // the nested pair needs.
    let part = validate_solid_with_cavity_faces(&topo, hollow, &inner_faces[1..]).unwrap();
    assert!(disconnected(&part), "{:?}", part.issues);
    let wrong = validate_solid_with_cavity_faces(&topo, hollow, &outer_faces[..1]).unwrap();
    assert!(disconnected(&wrong), "{:?}", wrong.issues);

    // A declared component still has to face inward: the same nested box
    // left wound outward validates no better than it would as a cavity shell.
    let outward_faces = remus_topology::explorer::solid_faces(&topo, inner).unwrap();
    let mut both = outer_faces.clone();
    both.extend(&outward_faces);
    let both_shell = topo.add_shell(Shell::new(both).unwrap());
    let solid_inside_solid = topo.add_solid(Solid::new(both_shell, Vec::new()));
    let report =
        validate_solid_with_cavity_faces(&topo, solid_inside_solid, &outward_faces).unwrap();
    assert!(
        report
            .issues
            .iter()
            .any(|i| i.severity == Severity::Error && i.description.contains("wound outward")),
        "{:?}",
        report.issues
    );
    let as_cavity_shell = topo.add_shell(Shell::new(outward_faces.clone()).unwrap());
    let outer_only = topo.add_shell(Shell::new(outer_faces.clone()).unwrap());
    let stored = topo.add_solid(Solid::new(outer_only, vec![as_cavity_shell]));
    assert!(!validate_solid(&topo, stored).unwrap().is_valid());

    // A declared component still has to be closed.
    let mut open = outer_faces;
    open.extend(&inner_faces[1..]);
    let open_shell = topo.add_shell(Shell::new(open).unwrap());
    let leaky = topo.add_solid(Solid::new(open_shell, Vec::new()));
    let report = validate_solid_with_cavity_faces(&topo, leaky, &inner_faces).unwrap();
    assert!(!report.is_valid(), "an open cavity skin must fail");
}

/// `solids`' outer-shell faces gathered into one shell, as a shell-merged
/// union of separate lumps.
fn shell_merged(
    topo: &mut Topology,
    solids: &[remus_topology::solid::SolidId],
) -> remus_topology::solid::SolidId {
    let mut faces = Vec::new();
    for &solid in solids {
        let shell = topo.solid(solid).unwrap().outer_shell();
        faces.extend_from_slice(topo.shell(shell).unwrap().faces());
    }
    let shell = topo.add_shell(remus_topology::shell::Shell::new(faces).unwrap());
    topo.add_solid(remus_topology::solid::Solid::new(shell, vec![]))
}

fn reports_disconnected(topo: &Topology, solid: remus_topology::solid::SolidId) -> bool {
    validate_solid(topo, solid)
        .unwrap()
        .issues
        .iter()
        .any(|issue| issue.description.contains("disconnected"))
}

/// #2375 review (round 4): the overlap veto reads a shell-merged union of
/// lumps alike at every scale and placement. The K10 bar trimmed to
/// `x ∈ [6.8, 30]` and drill trimmed to `z ∈ [9.95, 30]` lie `0.0351` of a
/// unit apart (times the scale; their cap rims are nearest): their disjoint
/// union validates from full scale down to `1e-4`, where the lumps are
/// `3.5e-6` apart, also moved along the bar and placed off the origin. Before,
/// at `1e-4` (and at `3e-4` with the drill `2e-7` higher) it was reported
/// disconnected: the triangle test's coplanarity gate, not dimensionless, read
/// perpendicular cap triangles with areas near `1e-8` as coplanar.
///
/// Round 5: with the drill trimmed to `z ≥ 9.71`, `9.8`, `9.85` or `9.88` its
/// cap meets the bar's in a sliver `0.053` to `0.008` deep by their corner
/// (times the scale), which the first meshes' chords (`1 / 200` of each
/// lump's diagonal, and at small scales the old `1e-4` floor) cut off: it
/// validated at every scale and placement, `3e-4` among them, and no vertex of
/// either lies in the other. The surfaces are now read again where they come
/// near, at a quarter of the deflection three times over, and the sliver is
/// found at every scale and placement, while the drill from `z ≥ 9.92`, about
/// `0.01` clear, still validates. So is a post in an L block's notch whose
/// wall runs `0.2` into the notch's arm (its box inside the block's, its
/// vertices in the notch's air), told from one clear in the notch, and a ball
/// pressed `0.05` into a cube's corner (its box had been read from its
/// equator alone, flat), told from one touching it or `0.05` off. Genuine
/// overlaps stay disconnected at every scale and placement: the untrimmed K10
/// pair, boxes overlapping by half or by a hundredth of their size, a box
/// nested in another, and two slabs crossing in a plus sign (no vertex of
/// either inside the other, so only the triangle test sees it); boxes a
/// hundredth of their size apart validate.
#[test]
fn overlap_veto_reads_alike_at_every_scale() {
    use remus_math::mat::Mat4;
    type Lumps = Box<dyn Fn(&mut Topology) -> Vec<remus_topology::solid::SolidId>>;
    fn placed(topo: &mut Topology, solid: remus_topology::solid::SolidId, steps: &[Mat4]) {
        for step in steps {
            crate::transform::transform_solid(topo, solid, step).unwrap();
        }
    }
    let boxed = |topo: &mut Topology, size: [f64; 3], at: [f64; 3], s: f64, place: &Mat4| {
        let solid =
            crate::primitives::make_box(topo, size[0] * s, size[1] * s, size[2] * s).unwrap();
        placed(
            topo,
            solid,
            &[Mat4::translation(at[0] * s, at[1] * s, at[2] * s), *place],
        );
        solid
    };
    let k10 = |topo: &mut Topology, s: f64, dy: f64, drill_z: Option<f64>, place: &Mat4| {
        let (bar_x, bar_len, drill_z, drill_len) = match drill_z {
            Some(z) => (6.8, 23.2, z, 30.0 - z),
            None => (-30.0, 60.0, -30.0, 60.0),
        };
        let bar = crate::primitives::make_cylinder(topo, 10.0 * s, bar_len * s).unwrap();
        placed(
            topo,
            bar,
            &[
                Mat4::rotation_y(std::f64::consts::FRAC_PI_2),
                Mat4::translation(bar_x * s, 0.0, 0.0),
                *place,
            ],
        );
        let drill = crate::primitives::make_cylinder(topo, 7.0 * s, drill_len * s).unwrap();
        placed(
            topo,
            drill,
            &[Mat4::translation(0.0, (3.0 + dy) * s, drill_z * s), *place],
        );
        [bar, drill]
    };
    let mut wrong = Vec::new();
    for s in [1.0, 7e-4, 3e-4, 1e-4] {
        for (name, place) in [
            ("origin", Mat4::identity()),
            ("along", Mat4::translation(2000.0 * s, 0.0, 0.0)),
            ("off", Mat4::translation(1.0, -2.0, 0.5)),
        ] {
            let mut cases: Vec<(String, bool, Lumps)> = Vec::new();
            for dy in [3e-8, -3e-8, 2e-7] {
                cases.push((
                    format!("K10 trimmed dy {dy}"),
                    false,
                    Box::new(move |t| k10(t, s, dy, Some(9.95), &place).to_vec()),
                ));
            }
            // The drill trimmed lower, so its cap meets the bar's in a sliver
            // by the corner the caps make (contact at `z = 9.9099`): `9.71`,
            // `9.8`, `9.85` and `9.88` overlap `0.053`, `0.031`, `0.0175` and
            // `0.008` deep (times the scale), each thinner than the chords of
            // the first meshes; `9.92` stands about `0.01` clear of the bar.
            for (drill_z, overlapping) in [
                (9.71, true),
                (9.8, true),
                (9.85, true),
                (9.88, true),
                (9.92, false),
            ] {
                cases.push((
                    format!("K10 drill from z {drill_z}"),
                    overlapping,
                    Box::new(move |t| k10(t, s, 3e-8, Some(drill_z), &place).to_vec()),
                ));
            }
            cases.push((
                "K10 whole".into(),
                true,
                Box::new(move |t| k10(t, s, 3e-8, None, &place).to_vec()),
            ));
            let pair = |a: ([f64; 3], [f64; 3]), b: ([f64; 3], [f64; 3])| {
                move |t: &mut Topology| {
                    vec![boxed(t, a.0, a.1, s, &place), boxed(t, b.0, b.1, s, &place)]
                }
            };
            let cube = ([10.0; 3], [0.0; 3]);
            cases.push((
                "boxes half over".into(),
                true,
                Box::new(pair(cube, ([10.0; 3], [5.0; 3]))),
            ));
            cases.push((
                "boxes 0.01 over".into(),
                true,
                Box::new(pair(cube, ([10.0; 3], [9.99, 5.0, 5.0]))),
            ));
            cases.push((
                "box nested".into(),
                true,
                Box::new(pair(cube, ([2.0; 3], [4.0; 3]))),
            ));
            cases.push((
                "slabs crossing".into(),
                true,
                Box::new(pair(
                    ([10.0, 0.2, 1.0], [0.0, 4.9, 0.0]),
                    ([0.2, 10.0, 0.5], [4.9, 0.0, 0.25]),
                )),
            ));
            // A post standing in an L block's notch: its box lies in the
            // block's, and its seam vertices stand in the notch's air, so only
            // its wall reaching `0.2` into the block's arm (radius `2.2`)
            // tells it from the post clear of the arm (radius `2`).
            let notched = move |t: &mut Topology, radius: f64, centre_y: f64| {
                let block = crate::primitives::make_box(t, 10.0 * s, 10.0 * s, 10.0 * s).unwrap();
                let notch = crate::primitives::make_box(t, 6.0 * s, 6.0 * s, 12.0 * s).unwrap();
                placed(t, notch, &[Mat4::translation(5.0 * s, 5.0 * s, -s)]);
                let l_block =
                    crate::boolean::boolean(t, crate::boolean::BooleanOp::Cut, block, notch)
                        .unwrap();
                placed(t, l_block, &[place]);
                let post = crate::primitives::make_cylinder(t, radius * s, 4.0 * s).unwrap();
                placed(
                    t,
                    post,
                    &[Mat4::translation(7.5 * s, centre_y * s, 2.0 * s), place],
                );
                vec![l_block, post]
            };
            cases.push((
                "post into the notch's arm".into(),
                true,
                Box::new(move |t| notched(t, 2.2, 7.0)),
            ));
            cases.push((
                "post clear in the notch".into(),
                false,
                Box::new(move |t| notched(t, 2.0, 7.5)),
            ));
            // A ball of radius 3 by a cube's corner, its centre on the
            // diagonal: pressed `0.05` in (only its wall reaches the cube, no
            // vertex of either inside the other), touching it, or `0.05` off.
            let cornered = move |t: &mut Topology, press: f64| {
                let ball = crate::primitives::make_sphere(t, 3.0 * s, 16).unwrap();
                let at = 10.0 + (3.0 - press) / 3.0_f64.sqrt();
                placed(t, ball, &[Mat4::translation(at * s, at * s, at * s), place]);
                vec![boxed(t, [10.0; 3], [0.0; 3], s, &place), ball]
            };
            for (press, overlapping) in [(0.05, true), (0.0, false), (-0.05, false)] {
                cases.push((
                    format!("ball {press} into a corner"),
                    overlapping,
                    Box::new(move |t| cornered(t, press)),
                ));
            }
            cases.push((
                "boxes 0.01 apart".into(),
                false,
                Box::new(pair(cube, ([10.0; 3], [10.01, 5.0, 5.0]))),
            ));
            for (case, overlapping, build) in &cases {
                let mut topo = Topology::new();
                let lumps = build(&mut topo);
                let union = shell_merged(&mut topo, &lumps);
                if reports_disconnected(&topo, union) != *overlapping {
                    wrong.push(format!(
                        "scale {s}, {name}, {case}: overlapping {overlapping}"
                    ));
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} rows read wrong: {wrong:#?}",
        wrong.len()
    );
}

/// #2375 review (round 6): a crossing of two meshes shares material only when
/// it is deeper than their chords can make it. A cube with a radius-4 notch
/// through it about `(7, 5)`, and a radius-1 post standing in the notch
/// (`z ∈ [2, 6]`), its centre `4 + g` along x, so `g` from the notch's
/// concave wall (its seam turned onto the wall the post faces; at full scale
/// also as built, the seam in the air past the cube, where at `3e-4` the
/// boolean refuses the notch as exact-only): the wall's first chords stand `0.087` into the notch's air
/// and crossed the post `0.05` clear, which was reported disconnected. Now
/// the post `0.05`, `0.01`, `1e-3` and `1e-4` clear and tangent to the wall
/// validates, and one `0.01`, `0.05` or `0.2` into the wall is disconnected.
/// A cube with the corner `x, y ≥ 5` cut away, and a `1 × 1 × 4` post turned
/// `45°` about z standing in the cut at `(7.5, 5 + g, 2)` on one vertical
/// edge: the edge on the cut's floor (`g = 0`) was read from the first
/// meshes' contact and reported disconnected; it validates, as do the post
/// `0.01` and `1e-4` above the floor and a ball touching the floor at a
/// point, while the edge `0.01` and `0.05` into the floor and the ball
/// pressed `0.05` into it are disconnected, and the post unturned, flush on
/// the floor, is an internal wall. Two slabs `1000` long crossing in a plus
/// sign share a cube `0.05` across with no vertex of either inside the other;
/// charged the deflection their meshes would have if they were curved, they
/// crossed less deeply than it and read as contact. Their planes, bounded by
/// straight edges, are charged none: they are disconnected, as is the cross
/// slab turned `45°` about its length with its edge `0.01` into the other,
/// while on its edge, or `0.01` above it, they are valid. Each at full scale and at `3e-4`, at
/// the origin, moved `2000` (times the scale) along x and placed off the
/// origin.
#[test]
fn overlap_veto_reads_concave_walls_and_edge_contacts() {
    use remus_math::mat::Mat4;
    type Lumps = Box<dyn Fn(&mut Topology) -> Vec<remus_topology::solid::SolidId>>;
    #[derive(Clone, Copy, Debug, PartialEq, Eq)]
    enum Reading {
        Valid,
        Disconnected,
        InternalWall,
    }
    fn placed(topo: &mut Topology, solid: remus_topology::solid::SolidId, steps: &[Mat4]) {
        for step in steps {
            crate::transform::transform_solid(topo, solid, step).unwrap();
        }
    }
    let mut wrong = Vec::new();
    for s in [1.0, 3e-4] {
        for (name, place) in [
            ("origin", Mat4::identity()),
            ("along", Mat4::translation(2000.0 * s, 0.0, 0.0)),
            ("off", Mat4::translation(1.0, -2.0, 0.5)),
        ] {
            let notched = move |t: &mut Topology, gap: f64, seam: f64| {
                let cube = crate::primitives::make_box(t, 10.0 * s, 10.0 * s, 10.0 * s).unwrap();
                let notch = crate::primitives::make_cylinder(t, 4.0 * s, 12.0 * s).unwrap();
                placed(
                    t,
                    notch,
                    &[
                        Mat4::rotation_z(seam),
                        Mat4::translation(7.0 * s, 5.0 * s, -s),
                    ],
                );
                let block = crate::boolean::boolean(t, crate::boolean::BooleanOp::Cut, cube, notch)
                    .unwrap();
                placed(t, block, &[place]);
                let post = crate::primitives::make_cylinder(t, s, 4.0 * s).unwrap();
                placed(
                    t,
                    post,
                    &[Mat4::translation((4.0 + gap) * s, 5.0 * s, 2.0 * s), place],
                );
                vec![block, post]
            };
            let cornered = move |t: &mut Topology, stand: &dyn Fn(&mut Topology) -> _| {
                let cube = crate::primitives::make_box(t, 10.0 * s, 10.0 * s, 10.0 * s).unwrap();
                let corner = crate::primitives::make_box(t, 6.0 * s, 6.0 * s, 12.0 * s).unwrap();
                placed(t, corner, &[Mat4::translation(5.0 * s, 5.0 * s, -s)]);
                let block =
                    crate::boolean::boolean(t, crate::boolean::BooleanOp::Cut, cube, corner)
                        .unwrap();
                placed(t, block, &[place]);
                let piece = stand(t);
                vec![block, piece]
            };
            let post = move |turn: f64, gap: f64| {
                move |t: &mut Topology| {
                    let post = crate::primitives::make_box(t, s, s, 4.0 * s).unwrap();
                    placed(
                        t,
                        post,
                        &[
                            Mat4::rotation_z(turn),
                            Mat4::translation(7.5 * s, (5.0 + gap) * s, 2.0 * s),
                            place,
                        ],
                    );
                    post
                }
            };
            let ball = move |press: f64| {
                move |t: &mut Topology| {
                    let ball = crate::primitives::make_sphere(t, s, 16).unwrap();
                    placed(
                        t,
                        ball,
                        &[
                            Mat4::translation(7.5 * s, (6.0 - press) * s, 5.0 * s),
                            place,
                        ],
                    );
                    ball
                }
            };
            let quarter = std::f64::consts::FRAC_PI_4;
            let mut cases: Vec<(String, Reading, Lumps)> = Vec::new();
            for (gap, reading) in [
                (0.05, Reading::Valid),
                (0.01, Reading::Valid),
                (1e-3, Reading::Valid),
                (1e-4, Reading::Valid),
                (0.0, Reading::Valid),
                (-0.01, Reading::Disconnected),
                (-0.05, Reading::Disconnected),
                (-0.2, Reading::Disconnected),
            ] {
                cases.push((
                    format!("post {gap} from the notch wall"),
                    reading,
                    Box::new(move |t| notched(t, gap, std::f64::consts::PI)),
                ));
            }
            if s > 0.5 {
                cases.push((
                    "post 0.05 from the notch wall, the notch's seam in the air".into(),
                    Reading::Valid,
                    Box::new(move |t| notched(t, 0.05, 0.0)),
                ));
            }
            for (gap, reading) in [
                (0.0, Reading::Valid),
                (0.01, Reading::Valid),
                (1e-4, Reading::Valid),
                (-0.01, Reading::Disconnected),
                (-0.05, Reading::Disconnected),
            ] {
                cases.push((
                    format!("turned post's edge {gap} from the floor"),
                    reading,
                    Box::new(move |t| cornered(t, &post(quarter, gap))),
                ));
            }
            for (press, reading) in [(0.0, Reading::Valid), (0.05, Reading::Disconnected)] {
                cases.push((
                    format!("ball {press} into the floor"),
                    reading,
                    Box::new(move |t| cornered(t, &ball(press))),
                ));
            }
            cases.push((
                "post flush on the floor".into(),
                Reading::InternalWall,
                Box::new(move |t| cornered(t, &post(0.0, 0.0))),
            ));
            // Two slabs `1000` long crossing in a plus sign, sharing a cube
            // `0.05` across that holds no vertex of either: planes bounded by
            // straight edges are charged no chord, however coarse their meshes.
            // `turn` stands the cross slab on one edge (`45°` about its length).
            let slabs = move |t: &mut Topology, lift: f64, turn: f64| {
                let a = crate::primitives::make_box(t, 1000.0 * s, 0.05 * s, 0.1 * s).unwrap();
                placed(t, a, &[Mat4::translation(0.0, 499.975 * s, 0.0), place]);
                let b = crate::primitives::make_box(t, 0.05 * s, 1000.0 * s, 0.05 * s).unwrap();
                placed(
                    t,
                    b,
                    &[
                        Mat4::translation(-0.025 * s, 0.0, -0.025 * s),
                        Mat4::rotation_y(turn),
                        Mat4::translation(500.0 * s, 0.0, lift * s),
                        place,
                    ],
                );
                vec![a, b]
            };
            let edge_up = 0.1 + 0.025 * std::f64::consts::SQRT_2;
            for (lift, turn, reading, case) in [
                (0.05, 0.0, Reading::Disconnected, "crossing"),
                (edge_up, quarter, Reading::Valid, "touching on an edge"),
                (edge_up + 0.01, quarter, Reading::Valid, "0.01 apart"),
                (
                    edge_up - 0.01,
                    quarter,
                    Reading::Disconnected,
                    "crossing on an edge",
                ),
            ] {
                cases.push((
                    format!("long slabs {case}"),
                    reading,
                    Box::new(move |t| slabs(t, lift, turn)),
                ));
            }
            for (case, expected, build) in &cases {
                let mut topo = Topology::new();
                let lumps = build(&mut topo);
                let union = shell_merged(&mut topo, &lumps);
                let issues = validate_solid(&topo, union).unwrap().issues;
                let has = |text: &str| issues.iter().any(|i| i.description.contains(text));
                let reading = if has("disconnected") {
                    Reading::Disconnected
                } else if has("internal wall") {
                    Reading::InternalWall
                } else if issues.iter().any(|i| i.severity == Severity::Error) {
                    wrong.push(format!("scale {s}, {name}, {case}: {issues:?}"));
                    continue;
                } else {
                    Reading::Valid
                };
                if reading != *expected {
                    wrong.push(format!(
                        "scale {s}, {name}, {case}: {reading:?}, expected {expected:?}"
                    ));
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} rows read wrong: {wrong:#?}",
        wrong.len()
    );
}

/// #2375 review (rounds 5 and 6): the work the overlap veto's refined surface
/// reading spends is counted and held to its budget, before it is spent where
/// it can be. Every mesh is counted again here, apart from the reading's own
/// count, through the mesher it is handed, by side and level: the faces meshed
/// past the first reading and their triangles match what it records, also when
/// it stops, and no side meshes more at a level than its allowance and the one
/// face whose mesh took it past. The K10 bar and the drill from `z ≥ 9.85`
/// (sharing a sliver) and from `z ≥ 9.95` (`0.0351` apart) reach the same level
/// over the same refined triangles at full scale and at `3e-4` of it (the
/// candidate pairs differ by a few with the meshes' rounding), far under the
/// budget. The disjoint pair, refined to the last level, reads clear with
/// exactly the triangles its widest side took and the pairs it tests, and
/// still reads clear one pair short, or with only what the three established
/// levels took (round 7: past them it keeps their reading); held to those, it
/// fails closed (as sharing material) with one triangle or one pair fewer,
/// with half the triangles, and with one triangle or none, where it meshes no
/// face past the first reading. Each face held, at a refined level, to just the
/// triangles it held at the last, fewer than it is meshed into there, is
/// declined before it is made, so nothing past the allowance is made, failing
/// closed at an established level and reading clear past them: the bar's wall
/// (an analytic grid of `36` triangles, then `66`, `132`, `264`, `526` and
/// `1052`) and the caps (planar disks, `16` triangles, then `31` and more). The
/// drill from `z ≥ 9.905`, turned, shares a sliver the first closer level finds,
/// at full scale and at `3e-4`: short of that level's work it reads contact,
/// and one pair short of the established levels it fails closed. A ball
/// touching a cube's corner reads as contact; two slabs crossing in a plus sign
/// are found at the first reading, which no refined budget limits.
#[test]
fn surface_crossing_work_is_counted_and_bounded() {
    use super::{
        SURFACE_CROSSING_BUDGET, SurfaceCrossingBudget, SurfaceCrossingWork,
        component_surfaces_cross_within, face_triangles,
    };
    use remus_math::mat::Mat4;
    use remus_topology::solid::SolidId;
    /// Every level the reading may mesh past its first.
    const LEVELS: u32 = super::SURFACE_CROSSING_LEVELS + super::SURFACE_CROSSING_CLOSER_LEVELS;
    /// One mesh the reading asked for.
    #[derive(Clone, Copy, Debug)]
    struct Call {
        side: usize,
        level: u32,
        face: FaceId,
        /// The triangles made (none when declined).
        triangles: usize,
        /// Declined before it was made, past the allowance it held.
        declined: bool,
    }
    /// Faces and triangles meshed past the first reading, counted by the
    /// mesher handed to the reading.
    #[derive(Clone, Copy, Debug, PartialEq, Eq)]
    struct Meshed {
        faces: usize,
        triangles: usize,
    }
    fn read(
        topo: &Topology,
        lumps: [SolidId; 2],
        budget: SurfaceCrossingBudget,
    ) -> (bool, SurfaceCrossingWork, Meshed, Vec<Call>) {
        let faces = lumps.map(|solid| {
            let shell = topo.solid(solid).unwrap().outer_shell();
            topo.shell(shell).unwrap().faces().to_vec()
        });
        let boxes = [0, 1].map(|i| crate::measure::face_set_bounding_box(topo, &faces[i]).unwrap());
        let mut work = SurfaceCrossingWork::default();
        let mut calls = Vec::new();
        let mut first = [None::<f64>; 2];
        let crossed = component_surfaces_cross_within(
            topo,
            [&faces[0], &faces[1]],
            [&boxes[0], &boxes[1]],
            budget,
            &mut work,
            &mut |face, deflection, allowance| {
                let mesh = face_triangles(topo, None, face, deflection, allowance)?;
                let side = usize::from(!faces[0].contains(&face));
                let start = *first[side].get_or_insert(deflection);
                // Each level meshes at a quarter of the last one's deflection.
                let (mut level, mut at) = (0, start);
                for _ in 0..LEVELS {
                    if at <= 2.0 * deflection {
                        break;
                    }
                    at /= 4.0;
                    level += 1;
                }
                calls.push(Call {
                    side,
                    level,
                    face,
                    triangles: mesh.as_ref().map_or(0, Vec::len),
                    declined: mesh.is_none(),
                });
                Ok(mesh)
            },
        )
        .unwrap();
        // The first reading meshes every face once, before any refined mesh.
        let refined: Vec<Call> = calls.iter().copied().filter(|c| c.level > 0).collect();
        assert_eq!(
            calls.len() - refined.len(),
            faces[0].len() + faces[1].len(),
            "{calls:?}"
        );
        let meshed = Meshed {
            faces: refined.iter().filter(|c| !c.declined).count(),
            triangles: refined.iter().map(|c| c.triangles).sum(),
        };
        assert_eq!(
            (meshed.faces, meshed.triangles),
            (work.refined_faces, work.refined_triangles),
            "{work:?}"
        );
        // By side and level: never more than the allowance and the mesh of
        // the face that took the side past it.
        for side in 0..2 {
            for level in 1..=LEVELS {
                let meshes: Vec<usize> = refined
                    .iter()
                    .filter(|c| c.side == side && c.level == level && !c.declined)
                    .map(|c| c.triangles)
                    .collect();
                let total: usize = meshes.iter().sum();
                let last = meshes.last().copied().unwrap_or(0);
                assert!(
                    total <= budget.triangles || total - last < budget.triangles,
                    "side {side}, level {level}: {meshes:?} past {}",
                    budget.triangles
                );
            }
        }
        (crossed, work, meshed, calls)
    }
    let k10 = |topo: &mut Topology, s: f64, drill_z: f64| {
        let bar = crate::primitives::make_cylinder(topo, 10.0 * s, 23.2 * s).unwrap();
        for step in [
            Mat4::rotation_y(std::f64::consts::FRAC_PI_2),
            Mat4::translation(6.8 * s, 0.0, 0.0),
        ] {
            crate::transform::transform_solid(topo, bar, &step).unwrap();
        }
        let drill = crate::primitives::make_cylinder(topo, 7.0 * s, (30.0 - drill_z) * s).unwrap();
        let step = Mat4::translation(0.0, (3.0 + 3e-8) * s, drill_z * s);
        crate::transform::transform_solid(topo, drill, &step).unwrap();
        [bar, drill]
    };
    for (drill_z, shared) in [(9.85, true), (9.95, false)] {
        let mut readings = Vec::new();
        for s in [1.0, 3e-4] {
            let mut topo = Topology::new();
            let lumps = k10(&mut topo, s, drill_z);
            let (crossed, work, meshed, calls) = read(&topo, lumps, SURFACE_CROSSING_BUDGET);
            assert_eq!(crossed, shared, "z {drill_z}, scale {s}: {work:?}");
            assert!(work.level > 0, "z {drill_z}, scale {s}: {work:?}");
            assert!(
                work.refined_pairs <= SURFACE_CROSSING_BUDGET.pairs / 1000
                    && work.refined_triangles <= SURFACE_CROSSING_BUDGET.triangles / 20,
                "z {drill_z}, scale {s}: {work:?}"
            );
            if !shared {
                assert_eq!(work.level, LEVELS);
                let exact = SurfaceCrossingBudget {
                    triangles: work.widest_side,
                    pairs: work.refined_pairs,
                };
                let (crossed, spent, counted, _) = read(&topo, lumps, exact);
                assert_eq!((crossed, spent, counted), (false, work, meshed));
                // Short of the closer levels, it keeps the established
                // reading: clear.
                let short = SurfaceCrossingBudget {
                    pairs: work.refined_pairs - 1,
                    ..exact
                };
                assert!(
                    !read(&topo, lumps, short).0,
                    "one pair short of the last level"
                );
                let established = SurfaceCrossingBudget {
                    triangles: work.established_widest,
                    pairs: work.established_pairs,
                };
                let (crossed, spent, _, _) = read(&topo, lumps, established);
                assert!(
                    !crossed
                        && spent.level == super::SURFACE_CROSSING_LEVELS + 1
                        && spent.established_pairs == work.established_pairs,
                    "only the established levels' budget: {spent:?}"
                );
                // Short of the established levels, it fails closed.
                let exact = established;
                let short = SurfaceCrossingBudget {
                    pairs: exact.pairs - 1,
                    ..exact
                };
                assert!(read(&topo, lumps, short).0, "one pair short reads clear");
                for (triangles, meshes) in [
                    (exact.triangles - 1, true),
                    (exact.triangles / 2, true),
                    (1, false),
                    (0, false),
                ] {
                    let budget = SurfaceCrossingBudget { triangles, ..exact };
                    let (crossed, spent, counted, _) = read(&topo, lumps, budget);
                    assert!(crossed, "{triangles} triangles read clear: {spent:?}");
                    assert!(
                        counted.triangles <= meshed.triangles && counted.faces <= meshed.faces,
                        "{triangles} triangles: {counted:?} past {meshed:?}"
                    );
                    if !meshes {
                        assert_eq!(
                            counted,
                            Meshed {
                                faces: 0,
                                triangles: 0
                            },
                            "{triangles}"
                        );
                    }
                }
                // Each face meshed past the first reading that grows from
                // its last mesh, given the triangles the faces before it took
                // on its side at its level and just the triangles it held at
                // the last level: it is declined before it is made (the bar's
                // and the drill's walls are analytic grids, their caps planar
                // disks), and nothing past the allowance is made.
                let order: Vec<(u32, usize)> = (1..=LEVELS)
                    .flat_map(|level| [(level, 0), (level, 1)])
                    .collect();
                let total = |level: u32, side: usize| -> usize {
                    calls
                        .iter()
                        .filter(|c| c.level == level && c.side == side)
                        .map(|c| c.triangles)
                        .sum()
                };
                let mut grown = 0;
                for (at, &(level, side)) in order.iter().enumerate() {
                    let earlier = order[..at]
                        .iter()
                        .map(|&(l, sd)| total(l, sd))
                        .max()
                        .unwrap_or(0);
                    let mut before_it = 0;
                    for call in calls.iter().filter(|c| c.level == level && c.side == side) {
                        let held = calls
                            .iter()
                            .find(|c| c.level == level - 1 && c.face == call.face)
                            .unwrap()
                            .triangles;
                        let allowance = before_it + held;
                        if call.triangles > held && earlier <= allowance {
                            grown += 1;
                            let budget = SurfaceCrossingBudget {
                                triangles: allowance,
                                pairs: work.refined_pairs,
                            };
                            let (crossed, _, _, spent) = read(&topo, lumps, budget);
                            let made: usize = spent
                                .iter()
                                .filter(|c| c.level == level && c.side == side)
                                .map(|c| c.triangles)
                                .sum();
                            // Declined at an established level, it fails
                            // closed; at a closer one, it reads clear.
                            assert_eq!(
                                crossed,
                                level <= super::SURFACE_CROSSING_LEVELS,
                                "level {level}, side {side}: {spent:?}"
                            );
                            assert!(
                                spent
                                    .last()
                                    .is_some_and(|c| c.face == call.face && c.declined)
                                    && made == before_it,
                                "level {level}, side {side}: a mesh past its allowance was \
                                 made: {spent:?}"
                            );
                        }
                        before_it += call.triangles;
                    }
                }
                assert!(grown >= 4, "scale {s}: {grown} faces grow: {calls:?}");
                // The bar's wall, meshed first: its grid's `36` triangles at
                // the first reading double with each level, less the seam.
                let wall: Vec<usize> = calls
                    .iter()
                    .filter(|c| c.face == calls[0].face)
                    .map(|c| c.triangles)
                    .collect();
                assert_eq!(wall, [36, 66, 132, 264, 526, 1052], "scale {s}: {calls:?}");
            }
            readings.push(work);
        }
        assert_eq!(
            (readings[0].level, readings[0].refined_triangles),
            (readings[1].level, readings[1].refined_triangles),
            "z {drill_z}: {readings:?}"
        );
    }

    // The drill from `z ≥ 9.905`, turned (`0.5` about x after an eighth
    // of a turn about y), shares a sliver the established levels miss and the first
    // closer level finds: held to the established levels' budget, or one pair
    // or one triangle short of what the closer level takes, it keeps the
    // established reading (contact); one pair short of the established
    // levels, it fails closed.
    for s in [1.0, 3e-4] {
        let mut topo = Topology::new();
        let lumps = k10(&mut topo, s, 9.905);
        for solid in lumps {
            for step in [
                Mat4::rotation_y(std::f64::consts::FRAC_PI_4),
                Mat4::rotation_x(0.5),
            ] {
                crate::transform::transform_solid(&mut topo, solid, &step).unwrap();
            }
        }
        let (crossed, work, _, _) = read(&topo, lumps, SURFACE_CROSSING_BUDGET);
        assert!(
            crossed && work.level == super::SURFACE_CROSSING_LEVELS + 1,
            "scale {s}: {work:?}"
        );
        let exact = SurfaceCrossingBudget {
            triangles: work.widest_side,
            pairs: work.refined_pairs,
        };
        let established = SurfaceCrossingBudget {
            triangles: work.established_widest,
            pairs: work.established_pairs,
        };
        for (budget, expected) in [
            (exact, true),
            (established, false),
            (
                SurfaceCrossingBudget {
                    pairs: exact.pairs - 1,
                    ..exact
                },
                false,
            ),
            (
                SurfaceCrossingBudget {
                    triangles: exact.triangles - 1,
                    ..exact
                },
                false,
            ),
            (
                SurfaceCrossingBudget {
                    pairs: established.pairs - 1,
                    ..exact
                },
                true,
            ),
        ] {
            let (crossed, spent, _, _) = read(&topo, lumps, budget);
            assert_eq!(crossed, expected, "scale {s}, {budget:?}: {spent:?}");
        }
    }

    let mut topo = Topology::new();
    let ball = crate::primitives::make_sphere(&mut topo, 3.0, 16).unwrap();
    let at = 10.0 + 3.0 / 3.0_f64.sqrt();
    crate::transform::transform_solid(&mut topo, ball, &Mat4::translation(at, at, at)).unwrap();
    let cube = crate::primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
    let (crossed, work, _, _) = read(&topo, [cube, ball], SURFACE_CROSSING_BUDGET);
    assert!(
        !crossed,
        "a ball touching a corner shares no material: {work:?}"
    );

    let mut topo = Topology::new();
    let slab = |topo: &mut Topology, size: [f64; 3], at: [f64; 3]| {
        let solid = crate::primitives::make_box(topo, size[0], size[1], size[2]).unwrap();
        crate::transform::transform_solid(topo, solid, &Mat4::translation(at[0], at[1], at[2]))
            .unwrap();
        solid
    };
    let lumps = [
        slab(&mut topo, [10.0, 0.2, 1.0], [0.0, 4.9, 0.0]),
        slab(&mut topo, [0.2, 10.0, 0.5], [4.9, 0.0, 0.25]),
    ];
    let none = SurfaceCrossingBudget {
        triangles: 0,
        pairs: 0,
    };
    let (crossed, work, meshed, _) = read(&topo, lumps, none);
    assert!(
        crossed && work.level == 0 && work.refined_pairs == 0 && meshed.faces == 0,
        "{work:?}"
    );
}

/// The readings [`overlap_veto_probes_face_middles`] and
/// [`overlap_veto_reads_turned_slivers`] tell apart.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Reading {
    Valid,
    Disconnected,
    InternalWall,
}

/// How strict validation reads `lumps` gathered into one shell, or the issues
/// when it reports another error.
fn read_union(
    topo: &mut Topology,
    lumps: &[remus_topology::solid::SolidId],
) -> Result<Reading, String> {
    let union = shell_merged(topo, lumps);
    let issues = validate_solid(topo, union).unwrap().issues;
    let has = |text: &str| issues.iter().any(|i| i.description.contains(text));
    if has("disconnected") {
        Ok(Reading::Disconnected)
    } else if has("internal wall") {
        Ok(Reading::InternalWall)
    } else if issues.iter().any(|i| i.severity == Severity::Error) {
        Err(format!("{issues:?}"))
    } else {
        Ok(Reading::Valid)
    }
}

/// #2375 review (round 7): a piece whose box lies in another's was probed at
/// one vertex, and a vertex can lie on a face the two share. A `2` cube turned
/// half a turn about z and moved to `(10, 6, 4)` sits in a `10` cube's corner
/// region `[8, 10] × [4, 6]²`, one face flush with the big cube's `x = 10`
/// face: its probe vertex lay on that face, its ray left through it, and it
/// validated though its `8` of volume is buried. So did a square prism
/// inscribed in the cube (its vertical edges on the cube's four sides), full
/// height, read with the prism as the enclosing piece (their boxes alike). The
/// middles of each piece's faces are now probed in the other, clear of its
/// surface by what both meshes' chords allow: both are disconnected, as are
/// the cube unturned at `(8, 4, 4)` and the prism `6` tall, while the cube
/// flush outside (`x ∈ [10, 12]`) is an internal wall, and `0.01` outside or
/// turned `45°` to touch the face along one edge validates. Each at full
/// scale and at `3e-4`, at the origin and placed off it, unturned and turned
/// (`0.5` about x after an eighth of a turn about y), in both face orders.
#[test]
fn overlap_veto_probes_face_middles() {
    use remus_math::mat::Mat4;
    use std::f64::consts::{FRAC_PI_4, PI, SQRT_2};
    type Lumps = Box<dyn Fn(&mut Topology) -> Vec<remus_topology::solid::SolidId>>;
    fn placed(topo: &mut Topology, solid: remus_topology::solid::SolidId, steps: &[Mat4]) {
        for step in steps {
            crate::transform::transform_solid(topo, solid, step).unwrap();
        }
    }
    let mut wrong = Vec::new();
    let mut read = 0;
    for s in [1.0, 3e-4] {
        for (name, place) in [
            ("origin", Mat4::identity()),
            ("off", Mat4::translation(1.0, -2.0, 0.5)),
        ] {
            for turned in [false, true] {
                let frame: Vec<Mat4> = if turned {
                    vec![Mat4::rotation_y(FRAC_PI_4), Mat4::rotation_x(0.5), place]
                } else {
                    vec![place]
                };
                // A `10` cube and a box `size` turned `turn` about z, then
                // moved to `at`, both in `frame`.
                let pair = move |t: &mut Topology, size: [f64; 3], turn: f64, at: [f64; 3]| {
                    let cube =
                        crate::primitives::make_box(t, 10.0 * s, 10.0 * s, 10.0 * s).unwrap();
                    placed(t, cube, &frame);
                    let piece =
                        crate::primitives::make_box(t, size[0] * s, size[1] * s, size[2] * s)
                            .unwrap();
                    placed(
                        t,
                        piece,
                        &[
                            Mat4::rotation_z(turn),
                            Mat4::translation(at[0] * s, at[1] * s, at[2] * s),
                        ],
                    );
                    placed(t, piece, &frame);
                    vec![cube, piece]
                };
                let side = 50.0_f64.sqrt();
                let cases: Vec<(&str, Reading, Lumps)> = vec![
                    (
                        "cube buried flush, turned",
                        Reading::Disconnected,
                        Box::new({
                            let pair = pair.clone();
                            move |t| pair(t, [2.0; 3], PI, [10.0, 6.0, 4.0])
                        }),
                    ),
                    (
                        "cube buried flush",
                        Reading::Disconnected,
                        Box::new({
                            let pair = pair.clone();
                            move |t| pair(t, [2.0; 3], 0.0, [8.0, 4.0, 4.0])
                        }),
                    ),
                    (
                        "prism inscribed, full height",
                        Reading::Disconnected,
                        Box::new({
                            let pair = pair.clone();
                            move |t| pair(t, [side, side, 10.0], FRAC_PI_4, [5.0, 0.0, 0.0])
                        }),
                    ),
                    (
                        "prism inscribed, 6 tall",
                        Reading::Disconnected,
                        Box::new({
                            let pair = pair.clone();
                            move |t| pair(t, [side, side, 6.0], FRAC_PI_4, [5.0, 0.0, 2.0])
                        }),
                    ),
                    (
                        "cube flush outside",
                        Reading::InternalWall,
                        Box::new({
                            let pair = pair.clone();
                            move |t| pair(t, [2.0; 3], 0.0, [10.0, 4.0, 4.0])
                        }),
                    ),
                    (
                        "cube 0.01 outside",
                        Reading::Valid,
                        Box::new({
                            let pair = pair.clone();
                            move |t| pair(t, [2.0; 3], 0.0, [10.01, 4.0, 4.0])
                        }),
                    ),
                    (
                        "cube on an edge outside",
                        Reading::Valid,
                        Box::new({
                            let pair = pair.clone();
                            move |t| pair(t, [2.0; 3], FRAC_PI_4, [10.0 + SQRT_2, 4.0, 4.0])
                        }),
                    ),
                ];
                for (case, expected, build) in &cases {
                    for reversed in [false, true] {
                        let mut topo = Topology::new();
                        let mut lumps = build(&mut topo);
                        if reversed {
                            lumps.reverse();
                        }
                        read += 1;
                        match read_union(&mut topo, &lumps) {
                            Ok(reading) if reading == *expected => {}
                            other => wrong.push(format!(
                                "scale {s}, {name}, turned {turned}, reversed {reversed}, \
                                 {case}: {other:?}, expected {expected:?}"
                            )),
                        }
                    }
                }
            }
        }
    }
    assert_eq!(read, 112);
    assert!(
        wrong.is_empty(),
        "{} rows read wrong: {wrong:#?}",
        wrong.len()
    );
}

/// #2375 review (round 7): the K10 bar trimmed to `x ≥ 6.8` and the drill to
/// `z ≥ 9.905` share a sliver by the corner their caps make (`(6.8002, 1.345,
/// 9.906)` is inside both by `0.062` and `0.018` of squared radius), its
/// inscribed ball `1.6e-3` across in radius; turned (`0.5` about x after an
/// eighth of a turn about y) it validated at full scale and at `3e-4`, where it
/// was found unturned. Turned, the boxes' diagonals (and so the meshes'
/// deflections) change, and the triangles' common span was read along the
/// dominant axis of their line, shortened by its cosine. It is now read as a
/// length, and the refined reading goes on two more levels while faces come
/// near and the budget holds them: the sliver is disconnected from `9.88` to
/// `9.909` (radius `3.2e-4`; at `3e-4` of the scale, `9.5e-8`, about the
/// linear tolerance, so it is held at full scale only), and the drill from
/// `9.91` (`2.5e-6` clear), `9.912` and `9.92` validates, at both scales, at
/// the origin and placed off it, unturned and turned, in both face orders.
/// Thinner slivers (`9.9099`, radius `2.9e-5`) still go unseen: an overlap
/// under the last level's chords is read as contact, never as clearance.
#[test]
fn overlap_veto_reads_turned_slivers() {
    use remus_math::mat::Mat4;
    use std::f64::consts::{FRAC_PI_2, FRAC_PI_4};
    fn placed(topo: &mut Topology, solid: remus_topology::solid::SolidId, steps: &[Mat4]) {
        for step in steps {
            crate::transform::transform_solid(topo, solid, step).unwrap();
        }
    }
    let mut wrong = Vec::new();
    let mut read = 0;
    for s in [1.0, 3e-4] {
        // (drill start, reading, held at full scale only)
        let cases: &[(f64, Reading, bool)] = &[
            (9.88, Reading::Disconnected, false),
            (9.9, Reading::Disconnected, false),
            (9.905, Reading::Disconnected, false),
            (9.907, Reading::Disconnected, false),
            (9.909, Reading::Disconnected, true),
            (9.91, Reading::Valid, false),
            (9.912, Reading::Valid, false),
            (9.92, Reading::Valid, false),
        ];
        for &(drill_z, expected, full_scale_only) in cases {
            if full_scale_only && s < 1.0 {
                continue;
            }
            for (name, place) in [
                ("origin", Mat4::identity()),
                ("off", Mat4::translation(1.0, -2.0, 0.5)),
            ] {
                for turned in [false, true] {
                    for reversed in [false, true] {
                        let mut topo = Topology::new();
                        let bar = crate::primitives::make_cylinder(&mut topo, 10.0 * s, 23.2 * s)
                            .unwrap();
                        placed(
                            &mut topo,
                            bar,
                            &[
                                Mat4::rotation_y(FRAC_PI_2),
                                Mat4::translation(6.8 * s, 0.0, 0.0),
                            ],
                        );
                        let drill = crate::primitives::make_cylinder(
                            &mut topo,
                            7.0 * s,
                            (30.0 - drill_z) * s,
                        )
                        .unwrap();
                        placed(
                            &mut topo,
                            drill,
                            &[Mat4::translation(0.0, (3.0 + 3e-8) * s, drill_z * s)],
                        );
                        for solid in [bar, drill] {
                            if turned {
                                placed(
                                    &mut topo,
                                    solid,
                                    &[Mat4::rotation_y(FRAC_PI_4), Mat4::rotation_x(0.5)],
                                );
                            }
                            placed(&mut topo, solid, &[place]);
                        }
                        let lumps = if reversed { [drill, bar] } else { [bar, drill] };
                        read += 1;
                        match read_union(&mut topo, &lumps) {
                            Ok(reading) if reading == expected => {}
                            other => wrong.push(format!(
                                "scale {s}, {name}, turned {turned}, reversed {reversed}, \
                                 drill from z {drill_z}: {other:?}, expected {expected:?}"
                            )),
                        }
                    }
                }
            }
        }
    }
    assert_eq!(read, 120);
    assert!(
        wrong.is_empty(),
        "{} rows read wrong: {wrong:#?}",
        wrong.len()
    );
}

/// The unit cube `[0, 1]³` as 12 triangles, each face split along a
/// diagonal.
fn unit_cube_triangles() -> Vec<[Point3; 3]> {
    let v = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
    let quads = [
        [v(0., 0., 0.), v(0., 1., 0.), v(1., 1., 0.), v(1., 0., 0.)],
        [v(0., 0., 1.), v(1., 0., 1.), v(1., 1., 1.), v(0., 1., 1.)],
        [v(0., 0., 0.), v(1., 0., 0.), v(1., 0., 1.), v(0., 0., 1.)],
        [v(0., 1., 0.), v(0., 1., 1.), v(1., 1., 1.), v(1., 1., 0.)],
        [v(0., 0., 0.), v(0., 0., 1.), v(0., 1., 1.), v(0., 1., 0.)],
        [v(1., 0., 0.), v(1., 1., 0.), v(1., 1., 1.), v(1., 0., 1.)],
    ];
    quads
        .iter()
        .flat_map(|q| [[q[0], q[1], q[2]], [q[0], q[2], q[3]]])
        .collect()
}

fn aabb(min: f64, max: f64) -> remus_math::aabb::Aabb3 {
    remus_math::aabb::Aabb3::from_points([Point3::new(min, min, min), Point3::new(max, max, max)])
}

/// #2375 review (round 8): the overlap veto's face probes read ray parity
/// with crossings decided exactly. Rays aimed at the diagonals of the unit
/// cube's faces, from inside and outside, passing them within rounding, read
/// each crossing once; lines through an edge, a vertex or a face's plane are
/// not read by `segment_parity`, and `exact_ray_parity` then casts along the
/// next direction (a tetrahedron whose apex lies exactly on the first ray
/// still holds its point), and is undecided when no two rays agree. A mesh
/// with a crack (the cube's top with a square missing where the first ray
/// leaves) is outvoted by the other rays, and a point outside the mesh's box
/// is outside however open the mesh.
#[test]
fn exact_ray_parity_reads_each_crossing_once() {
    let cube = unit_cube_triangles();
    let extent = aabb(-1.0, 2.0);
    let dirs = super::parity_directions().map(|d| d.normalize().unwrap());
    // Points along the first ray's line through a point of each face's
    // diagonal, before and after it: inside the cube on one side, outside on
    // the other.
    let mut read = 0;
    for diagonal in unit_cube_triangles().chunks(2) {
        let [a, _, c] = diagonal[0];
        for k in 1..64 {
            let t = f64::from(k) / 64.0 + 1e-3 / f64::from(k);
            let h = a + (c - a) * t;
            for s in [-0.75, -0.3, -1e-3, 1e-3, 0.3, 0.75] {
                let p = h + dirs[0] * s;
                let inside = (0.0..=1.0).contains(&p.x())
                    && (0.0..=1.0).contains(&p.y())
                    && (0.0..=1.0).contains(&p.z());
                let margin = [p.x(), p.y(), p.z()]
                    .iter()
                    .map(|&x| x.abs().min((x - 1.0).abs()))
                    .fold(f64::INFINITY, f64::min);
                if margin < 1e-6 {
                    continue;
                }
                read += 1;
                assert_eq!(
                    super::exact_ray_parity(p, &cube, &extent),
                    Some(inside),
                    "{p:?}"
                );
            }
        }
    }
    assert!(read > 1000, "{read}");

    // Lines through an edge, a vertex and in a face's plane are not read;
    // a clean one is.
    let pt = Point3::new;
    assert_eq!(
        super::segment_parity(pt(0.5, -1.0, -1.0), pt(0.5, 2.0, 2.0), &cube),
        None,
        "through two edges"
    );
    assert_eq!(
        super::segment_parity(pt(0.25, 0.25, -1.0), pt(0.25, 0.25, 2.0), &cube),
        None,
        "through the bottom's and the top's diagonals"
    );
    assert_eq!(
        super::segment_parity(pt(-1.0, -1.0, -1.0), pt(2.0, 2.0, 2.0), &cube),
        None,
        "through two vertices"
    );
    assert_eq!(
        super::segment_parity(pt(-1.0, 0.3, 1.0), pt(2.0, 0.4, 1.0), &cube),
        None,
        "in the top's plane"
    );
    assert_eq!(
        super::segment_parity(pt(0.3, 0.4, 0.5), pt(0.35, 0.45, 3.0), &cube),
        Some(true)
    );
    assert_eq!(
        super::segment_parity(pt(0.3, 0.4, -0.5), pt(0.35, 0.45, 3.0), &cube),
        Some(false)
    );
    // An exactly degenerate triangle bounds nothing.
    let mut with_sliver = cube.clone();
    with_sliver.push([pt(0.0, 0.0, 0.5), pt(0.5, 0.5, 0.5), pt(1.0, 1.0, 0.5)]);
    assert_eq!(
        super::segment_parity(
            pt(0.3, 0.4, 0.5 - 0.1),
            pt(0.3, 0.4, 0.5 + 0.1),
            &with_sliver
        ),
        Some(false)
    );

    // A tetrahedron round the origin whose apex lies exactly on the first
    // ray: that ray is not read, the next two are.
    let fixed = aabb(-1.0, 1.0);
    let origin = Point3::new(0.0, 0.0, 0.0);
    let reach = 2.0 * ((fixed.max - fixed.min).length() + (origin - fixed.min).length());
    let on_ray = |i: usize, scale: f64| origin + ((origin + dirs[i] * reach) - origin) * scale;
    let apex = on_ray(0, 1.0 / 16.0);
    let base = [
        pt(-0.8, -0.8, -0.5),
        pt(0.8, -0.8, -0.5),
        pt(0.0, 0.8, -0.5),
    ];
    let tetra = vec![
        [base[0], base[2], base[1]],
        [base[0], base[1], apex],
        [base[1], base[2], apex],
        [base[2], base[0], apex],
    ];
    assert_eq!(
        super::segment_parity(origin, origin + dirs[0] * reach, &tetra),
        None
    );
    assert_eq!(super::exact_ray_parity(origin, &tetra, &fixed), Some(true));
    // Every ray through a vertex of some triangle: undecided.
    let mut blocked = tetra;
    for i in 1..super::PARITY_DIRECTIONS {
        let v = on_ray(i, 1.0 / 16.0);
        blocked.push([
            v,
            v + Vec3::new(0.01, 0.0, 0.0),
            v + Vec3::new(0.0, 0.01, 0.003),
        ]);
    }
    assert_eq!(super::exact_ray_parity(origin, &blocked, &fixed), None);

    // A crack where the first ray leaves the cube's top: outvoted.
    let centre = pt(0.5, 0.5, 0.5);
    let exit = centre + dirs[0] * (0.5 / dirs[0].z());
    let (lo, hi) = (
        pt(exit.x() - 0.01, exit.y() - 0.01, 1.0),
        pt(exit.x() + 0.01, exit.y() + 0.01, 1.0),
    );
    let outer = [
        pt(0., 0., 1.),
        pt(1., 0., 1.),
        pt(1., 1., 1.),
        pt(0., 1., 1.),
    ];
    let inner = [lo, pt(hi.x(), lo.y(), 1.0), hi, pt(lo.x(), hi.y(), 1.0)];
    let mut cracked: Vec<[Point3; 3]> = cube
        .iter()
        .filter(|t| t.iter().any(|v| v.z() < 1.0))
        .copied()
        .collect();
    for i in 0..4 {
        let j = (i + 1) % 4;
        cracked.push([outer[i], outer[j], inner[j]]);
        cracked.push([outer[i], inner[j], inner[i]]);
    }
    let crack_extent = aabb(0.0, 1.0);
    assert_eq!(
        super::segment_parity(centre, centre + dirs[0] * 8.0, &cracked),
        Some(false),
        "the first ray leaves through the crack"
    );
    assert_eq!(
        super::exact_ray_parity(centre, &cracked, &crack_extent),
        Some(true)
    );
    // Outside the mesh's box: outside, though one open triangle would read
    // odd.
    let open = vec![[pt(0., 0., 0.), pt(1., 0., 0.), pt(0., 1., 0.)]];
    assert_eq!(
        super::exact_ray_parity(pt(0.2, 0.2, -0.5), &open, &aabb(0.0, 1.0)),
        Some(false)
    );
}

/// The U block of the #2375 round-8 review: the polygon `(0, 0)`, `(10, 0)`,
/// `(10, 10)`, `(8, 10)`, `(8, 2)`, `(2, 2)`, `(2, 10)`, `(0, 10)` extruded
/// `10` along z (a slot `x ∈ [2, 8]`, `y ≥ 2`).
fn u_block(topo: &mut Topology) -> remus_topology::solid::SolidId {
    let pts: Vec<Point3> = [
        (0.0, 0.0),
        (10.0, 0.0),
        (10.0, 10.0),
        (8.0, 10.0),
        (8.0, 2.0),
        (2.0, 2.0),
        (2.0, 10.0),
        (0.0, 10.0),
    ]
    .iter()
    .map(|&(x, y)| Point3::new(x, y, 0.0))
    .collect();
    let face = remus_topology::builder::make_planar_face(topo, &pts, 1e-7).unwrap();
    crate::extrude::extrude(topo, face, Vec3::new(0.0, 0.0, 1.0), 10.0).unwrap()
}

/// #2375 review (round 8): a `0.5` cube standing clear in the U block's slot
/// (at `(4.591666666666667, 2.3589095204708643, 0.12758143082445036)`,
/// `0.3589` above the slot's floor) validated alone and with the block on
/// ab12f49b, and 57988ac5 reported the pair disconnected in both orders: the
/// face probe's ray from `(4.925, 2.3589, 0.2942)` passed the diagonal of
/// the slot wall `x = 8`, between its two triangles, at `(8, 6.125, 5.15625)`,
/// and the watertight test counted it in both, so with the exit through
/// `x = 10` the parity was odd. Crossings are now decided exactly, once each.
/// The cube validates there, moved a few ulps and by small steps about it,
/// and anywhere clear in the slot, while it is disconnected where it reaches
/// `0.1` into the slot's wall or floor or is buried in an arm (also flush
/// with the arm's outside), an internal wall where a face lies flush on the
/// slot's floor, and valid where it touches the wall along an edge. Each at
/// the origin and placed off it, unturned and turned (`0.5` about x after an
/// eighth of a turn about y), in both face orders.
#[test]
fn overlap_veto_reads_a_cube_clear_in_a_slot() {
    use remus_math::mat::Mat4;
    use std::f64::consts::{FRAC_PI_4, SQRT_2};
    let (x0, y0, z0) = (
        4.591_666_666_666_667,
        2.358_909_520_470_864_3,
        0.127_581_430_824_450_36,
    );
    let ulp = |v: f64, k: i64| {
        let bits = v.to_bits().cast_signed() + k;
        f64::from_bits(bits.cast_unsigned())
    };
    // (case, expected, size, turn about z, corner).
    let mut cases: Vec<(String, Reading, f64, f64, [f64; 3])> = vec![(
        "review placement".into(),
        Reading::Valid,
        0.5,
        0.0,
        [x0, y0, z0],
    )];
    for k in [-3, -1, 1, 3] {
        cases.push((
            format!("y {k} ulps"),
            Reading::Valid,
            0.5,
            0.0,
            [x0, ulp(y0, k), z0],
        ));
        cases.push((
            format!("x {k} ulps"),
            Reading::Valid,
            0.5,
            0.0,
            [ulp(x0, k), y0, ulp(z0, -k)],
        ));
    }
    for (i, step) in [1e-9, 1e-6, 1e-3, 0.0625, 0.37].iter().enumerate() {
        cases.push((
            format!("stepped {i}"),
            Reading::Valid,
            0.5,
            0.0,
            [x0 + step, y0 - step / 2.0, z0 + step / 3.0],
        ));
    }
    cases.extend([
        (
            "clear by the wall".into(),
            Reading::Valid,
            0.5,
            0.0,
            [7.49, 5.0, 4.0],
        ),
        (
            "clear high in the slot".into(),
            Reading::Valid,
            0.5,
            0.0,
            [2.01, 9.0, 9.0],
        ),
        (
            "into the slot wall".into(),
            Reading::Disconnected,
            0.5,
            0.0,
            [7.6, 5.0, 4.0],
        ),
        (
            "into the slot floor".into(),
            Reading::Disconnected,
            0.5,
            0.0,
            [4.0, 1.9, 4.0],
        ),
        (
            "buried in an arm".into(),
            Reading::Disconnected,
            0.5,
            0.0,
            [8.75, 5.0, 4.0],
        ),
        (
            "buried flush in an arm".into(),
            Reading::Disconnected,
            0.5,
            0.0,
            [9.5, 5.0, 4.0],
        ),
        (
            "flush on the slot floor".into(),
            Reading::InternalWall,
            0.5,
            0.0,
            [4.0, 2.0, 4.0],
        ),
        (
            "on an edge by the wall".into(),
            Reading::Valid,
            0.5,
            FRAC_PI_4,
            [8.0 - 0.25 - 0.25 * SQRT_2, 5.0, 4.0],
        ),
    ]);
    let mut wrong = Vec::new();
    let mut read = 0;
    for (name, place) in [
        ("origin", Mat4::identity()),
        ("off", Mat4::translation(3.0, -7.0, 2.0)),
    ] {
        for turned in [false, true] {
            let frame: Vec<Mat4> = if turned {
                vec![Mat4::rotation_y(FRAC_PI_4), Mat4::rotation_x(0.5), place]
            } else {
                vec![place]
            };
            for (case, expected, size, turn, at) in &cases {
                for reversed in [false, true] {
                    let mut topo = Topology::new();
                    let block = u_block(&mut topo);
                    let cube = crate::primitives::make_box(&mut topo, *size, *size, *size).unwrap();
                    let mut steps = Vec::new();
                    if *turn != 0.0 {
                        // Turn about the cube's own vertical axis, so the
                        // corner `at` stays where the unturned cube's is.
                        steps.push(Mat4::translation(-size / 2.0, -size / 2.0, 0.0));
                        steps.push(Mat4::rotation_z(*turn));
                        steps.push(Mat4::translation(size / 2.0, size / 2.0, 0.0));
                    }
                    steps.push(Mat4::translation(at[0], at[1], at[2]));
                    for step in &steps {
                        crate::transform::transform_solid(&mut topo, cube, step).unwrap();
                    }
                    for step in &frame {
                        crate::transform::transform_solid(&mut topo, block, step).unwrap();
                        crate::transform::transform_solid(&mut topo, cube, step).unwrap();
                    }
                    let mut lumps = vec![block, cube];
                    if reversed {
                        lumps.reverse();
                    }
                    read += 1;
                    match read_union(&mut topo, &lumps) {
                        Ok(reading) if reading == *expected => {}
                        other => wrong.push(format!(
                            "{name}, turned {turned}, reversed {reversed}, {case}: \
                             {other:?}, expected {expected:?}"
                        )),
                    }
                }
            }
        }
    }
    assert_eq!(read, 8 * cases.len());
    assert!(
        wrong.is_empty(),
        "{} rows read wrong: {wrong:#?}",
        wrong.len()
    );
}

/// #2375 review (round 8): the sphere less a lidded box
/// (`regress_sphere_lidded_box_collar`: radius `1`, walls at `±0.9`, the lid
/// `t` of the way from the walls' arc apex to the pole) leaves the lid's cap
/// and four wall caps, clear of one another; at `t = 0.25` 57988ac5 reported
/// it disconnected. The face probe at the middle of a wall cap's disc,
/// `(−0.9, 0.1382, 0.3213)`, cast a ray passing `0.0055` inside the lid
/// cap's rim, where its sphere band and disc are meshed apart, and read an
/// odd count. The probe lies outside the lid cap's mesh box and is no longer
/// cast; inside a mesh's box the answer is the parity two rays agree on.
/// Each cut validates, for lids at `t` from `0.1` to `0.9` and walls at
/// `0.75` and `0.9` of the radius.
#[test]
fn overlap_veto_reads_lidded_box_cut_caps() {
    use remus_math::mat::Mat4;
    let mut wrong = Vec::new();
    for frac in [0.75_f64, 0.9] {
        for t in [0.1_f64, 0.25, 0.5, 0.75, 0.9] {
            let (r, a) = (1.0_f64, frac);
            let rho = a.mul_add(-a, r * r).sqrt();
            let c = t.mul_add(r - rho, rho);
            let mut topo = Topology::new();
            let sphere = crate::primitives::make_sphere(&mut topo, r, 64).unwrap();
            let b = crate::primitives::make_box(&mut topo, 2.0 * a, 2.0 * a, r + 5.0 + c).unwrap();
            crate::transform::transform_solid(&mut topo, b, &Mat4::translation(-a, -a, -r - 5.0))
                .unwrap();
            let cut = crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, sphere, b)
                .unwrap();
            let issues = validate_solid(&topo, cut).unwrap().issues;
            if issues.iter().any(|i| i.severity == Severity::Error) {
                wrong.push(format!("a {a}, t {t}: {issues:?}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

#[test]
fn betti_periodic_edges_empty_and_cavity() {
    use crate::primitives::{make_box, make_sphere, make_torus};
    use crate::transform::transform_solid;
    use remus_math::mat::Mat4;
    let mut t = Topology::new();
    let empty = t.add_empty_solid();
    let ball = make_sphere(&mut t, 1., 8).unwrap();
    let ring = make_torus(&mut t, 4., 1., 8).unwrap();
    let body = make_box(&mut t, 12., 12., 12.).unwrap();
    assert_eq!(solid_betti_numbers(&t, empty).unwrap(), [0, 0, 0]);
    assert_eq!(solid_betti_numbers(&t, ball).unwrap(), [1, 0, 0]);
    assert_eq!(solid_betti_numbers(&t, ring).unwrap(), [1, 1, 0]);
    assert_eq!(solid_betti_numbers(&t, body).unwrap(), [1, 0, 0]);
    transform_solid(&mut t, ring, &Mat4::translation(6., 6., 6.)).unwrap();
    let cavity = t.solid(ring).unwrap().outer_shell();
    for fid in t.shell(cavity).unwrap().faces().to_vec() {
        let face = t.face_mut(fid).unwrap();
        face.set_reversed(!face.is_reversed());
    }
    t.solid_mut(body).unwrap().add_inner_shell(cavity);
    // A toroidal void contributes both one tunnel and one void.
    assert_eq!(solid_betti_numbers(&t, body).unwrap(), [1, 1, 1]);
}

#[test]
fn betti_disjoint_components_and_isolated_vertex_contacts() {
    use crate::primitives::make_box;
    use crate::transform::transform_solid;
    use remus_math::mat::Mat4;
    use remus_topology::{shell::Shell, solid::Solid};
    let read = |origins: &[[f64; 3]]| {
        let mut t = Topology::new();
        let mut faces = Vec::new();
        for &[x, y, z] in origins {
            let cube = make_box(&mut t, 1., 1., 1.).unwrap();
            transform_solid(&mut t, cube, &Mat4::translation(x, y, z)).unwrap();
            faces.extend(explorer::solid_faces(&t, cube).unwrap());
        }
        let sh = t.add_shell(Shell::new(faces).unwrap());
        let id = t.add_solid(Solid::new(sh, vec![]));
        solid_betti_numbers(&t, id)
    };
    let a = [0.; 3];
    let b = [1.; 3];
    let c = [2., 0., 0.];
    let d = [1., -1., -1.];
    assert_eq!(read(&[a, c]).unwrap(), [2, 0, 0]);
    assert_eq!(read(&[a, b]).unwrap(), [1, 0, 0]);
    assert_eq!(read(&[a, [1., 1., 1.0_f64.next_up()]]).unwrap(), [2, 0, 0]);
    assert_eq!(read(&[a, b, c, d]).unwrap(), [1, 1, 0]);
    assert_eq!(read(&[c, d, b, a]).unwrap(), [1, 1, 0]);
    assert_eq!(read(&[a, [1., 1., 0.]]).unwrap(), [1, 0, 0]);
    // A third piece might meet the segment. Never reduce it to a point.
    assert!(matches!(
        read(&[a, [1., 1., 0.], b]),
        Err(crate::OperationsError::Unsupported { .. })
    ));
}

fn assembled(t: &mut Topology, a: SolidId, b: SolidId) -> SolidId {
    use remus_topology::{shell::Shell, solid::Solid};
    let mut faces = explorer::solid_faces(t, a).unwrap();
    faces.extend(explorer::solid_faces(t, b).unwrap());
    let shell = t.add_shell(Shell::new(faces).unwrap());
    t.add_solid(Solid::new(shell, vec![]))
}

fn placed(t: &mut Topology, body: SolidId, [x, y, z]: [f64; 3]) {
    crate::transform::transform_solid(t, body, &remus_math::mat::Mat4::translation(x, y, z))
        .unwrap();
}

fn unsupported(t: &Topology, body: SolidId) {
    assert!(matches!(
        solid_betti_numbers(t, body),
        Err(crate::OperationsError::Unsupported { .. })
    ));
}

#[test]
fn betti_complete_cuboids_only_join_along_their_actual_common_segment() {
    use crate::primitives::make_box;
    for s in [0.125, 1., 128.] {
        for offset in [0., 8192.] {
            for (dy, joins) in [(2., true), (1., false)] {
                let mut t = Topology::new();
                let a = make_box(&mut t, s, 2. * s, 3. * s).unwrap();
                let b = make_box(&mut t, 2. * s, s, 2. * s).unwrap();
                placed(&mut t, a, [offset; 3]);
                placed(&mut t, b, [offset + s, offset + dy * s, offset + 2. * s]);
                let body = assembled(&mut t, b, a);
                if !joins {
                    unsupported(&t, body); // unsewn face contact
                    continue;
                }
                assert_eq!(solid_betti_numbers(&t, body).unwrap(), [1, 0, 0]);
                // Same vertices and incidence, but a supporting plane is wrong.
                let id = explorer::solid_faces(&t, a).unwrap()[0];
                t.face_mut(id).unwrap().set_surface(FaceSurface::Plane {
                    normal: Vec3::new(0., 0., -1.),
                    d: -offset - s,
                });
                unsupported(&t, body);
            }
        }
    }
}

#[test]
fn betti_ball_pairs_require_separation_or_exact_external_tangency() {
    use crate::primitives::make_sphere;
    for s in [0.125, 1., 128.] {
        for (x, y, want) in [
            (0., 3., Some(1)),
            (2.5, 2.5, Some(2)),
            (0., 2.75, None),
            (0., 0.5, None),
        ] {
            let mut t = Topology::new();
            let a = make_sphere(&mut t, s, 8).unwrap();
            let b = make_sphere(&mut t, 2. * s, 8).unwrap();
            placed(&mut t, a, [-64. * s; 3]);
            placed(&mut t, b, [(x - 64.) * s, (y - 64.) * s, -64. * s]);
            let body = assembled(&mut t, b, a);
            if let Some(pieces) = want {
                assert_eq!(solid_betti_numbers(&t, body).unwrap(), [pieces, 0, 0]);
            } else {
                unsupported(&t, body);
            }
        }
    }
    // Both exact sums round to 2, one from above and one from below.
    for r in [1.0_f64.next_down(), 1.0_f64.next_up()] {
        let mut t = Topology::new();
        let a = make_sphere(&mut t, 1., 8).unwrap();
        let b = make_sphere(&mut t, r, 8).unwrap();
        placed(&mut t, b, [2., 0., 0.]);
        let body = assembled(&mut t, a, b);
        unsupported(&t, body);
    }
}

#[test]
fn betti_ball_in_a_ring_keeps_the_tunnel() {
    use crate::primitives::{make_sphere, make_torus};
    for offset in [0., 1024.] {
        for x in [2., 4., 5.] {
            let mut t = Topology::new();
            let ring = make_torus(&mut t, 6., 1., 8).unwrap();
            let ball = make_sphere(&mut t, 1., 8).unwrap();
            placed(&mut t, ring, [offset; 3]);
            placed(&mut t, ball, [offset + x, offset, offset]);
            let body = assembled(&mut t, ring, ball);
            if x < 4. {
                assert_eq!(solid_betti_numbers(&t, body).unwrap(), [2, 1, 0]);
            } else {
                unsupported(&t, body); // tangent or crossing the tube
            }
        }
    }
}

#[test]
fn betti_island_needs_a_complete_void_and_strict_clearance() {
    use crate::primitives::{make_box, make_sphere};
    for (radius, x) in [(4., 6.), (4., 8.), (4., 9.), (5., 6.)] {
        let mut t = Topology::new();
        let wall = make_box(&mut t, 10., 10., 10.).unwrap();
        let ball = make_sphere(&mut t, 1., 8).unwrap();
        placed(&mut t, ball, [x, 5., 5.]);
        let body = assembled(&mut t, wall, ball);
        unsupported(&t, body); // nested material
        let hollow = make_sphere(&mut t, radius, 8).unwrap();
        placed(&mut t, hollow, [5.; 3]);
        let cavity = t.solid(hollow).unwrap().outer_shell();
        t.solid_mut(body).unwrap().add_inner_shell(cavity);
        unsupported(&t, body); // outer orientation
        for fid in t.shell(cavity).unwrap().faces().to_vec() {
            t.face_mut(fid).unwrap().set_reversed(true);
        }
        if radius < 5. && x < 8. {
            assert_eq!(solid_betti_numbers(&t, body).unwrap(), [2, 0, 1]);
            let face = t.face(t.shell(cavity).unwrap().faces()[0]).unwrap();
            let edge = t.wire(face.outer_wire()).unwrap().edges()[0].edge();
            t.edge_mut(edge).unwrap().set_trim(Some((0., 0.1)));
        }
        unsupported(&t, body);
    }
}

#[test]
fn betti_rejects_reversed_and_repeated_faces() {
    let mut t = Topology::new();
    let body = crate::primitives::make_box(&mut t, 1., 2., 3.).unwrap();
    let shell = t.solid(body).unwrap().outer_shell();
    let f = t.shell(shell).unwrap().faces()[0];
    let rev = t.face(f).unwrap().is_reversed();
    t.face_mut(f).unwrap().set_reversed(!rev);
    assert!(matches!(
        solid_betti_numbers(&t, body),
        Err(crate::OperationsError::Unsupported { .. })
    ));
    t.face_mut(f).unwrap().set_reversed(rev);
    t.shell_mut(shell).unwrap().faces_mut()[1] = f;
    assert!(matches!(
        solid_betti_numbers(&t, body),
        Err(crate::OperationsError::Unsupported { .. })
    ));
}

/// The overlap veto reads a full-turn band only on its certified grid, at the
/// first reading too: a mesh no bound holds to the deflection (the trim
/// triangulation, or the depth-capped quadtree past it) can sag clear of a
/// rod reaching into the band. With the grid declined, a 16-turn coil and a
/// radius-0.2 rod reaching 0.1 into its crest, and the same rod 1.5 clear of
/// it (read clear at the first reading with the grid), both read as crossing
/// at that reading: the veto fails closed. `tessellate_within_trim`, which
/// other callers read, still meshes the band.
#[test]
fn coil_band_without_its_certified_grid_fails_closed() {
    use super::{
        SURFACE_CROSSING_BUDGET, SurfaceCrossingWork, component_surfaces_cross_within,
        face_triangles,
    };
    use crate::tessellate::certified_grid::FORCE_DECLINE;
    use remus_math::curves::Circle3D;
    use remus_math::mat::Mat4;
    use remus_math::vec::Vec3;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::Face;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};
    use std::f64::consts::TAU;

    /// Lifts the forced decline on any exit.
    struct Forced;
    impl Drop for Forced {
        fn drop(&mut self) {
            FORCE_DECLINE.set(false);
        }
    }

    /// The coil's faces and the rod's, the rod's wall `gap` outside the
    /// coil's outer crest (radius 6) at 11.25° about its axis.
    fn coil_and_rod(t: &mut Topology, gap: f64) -> [Vec<FaceId>; 2] {
        let (x, y) = (Vec3::new(1., 0., 0.), Vec3::new(0., 0., 1.));
        let c = Circle3D::with_axes(Point3::new(5., 0., 1.), x.cross(y), 1., x, y).unwrap();
        let v = t.add_vertex(Vertex::new(Point3::new(6., 0., 1.), 1e-7));
        let mut edge = Edge::with_tolerance(v, v, EdgeCurve::Circle(c), Some(1e-7));
        edge.set_trim(Some((0., TAU)));
        let e = t.add_edge(edge);
        let w = t.add_wire(Wire::new(vec![OrientedEdge::new(e, true)], true).unwrap());
        let (normal, d) = remus_topology::builder::wire_plane(t, w).unwrap();
        let face = t.add_face(Face::new(w, vec![], FaceSurface::Plane { normal, d }));
        let coil =
            crate::helix::radial_screw(t, face, Point3::new(0., 0., 0.), y, x, 2.5, 16., 1e-7)
                .unwrap();
        let rod = crate::primitives::make_cylinder(t, 0.2, 44.).unwrap();
        let (r, angle) = (6.2 + gap, TAU / 32.);
        let m = Mat4([
            [1., 0., 0., r * angle.cos()],
            [0., 1., 0., r * angle.sin()],
            [0., 0., 1., -1.],
            [0., 0., 0., 1.],
        ]);
        crate::transform::transform_solid(t, rod, &m).unwrap();
        [coil, rod].map(|s| remus_topology::explorer::solid_faces(t, s).unwrap())
    }
    let read = |t: &Topology, faces: &[Vec<FaceId>; 2]| {
        let boxes = [0, 1].map(|i| crate::measure::face_set_bounding_box(t, &faces[i]).unwrap());
        let mut work = SurfaceCrossingWork::default();
        let crossed = component_surfaces_cross_within(
            t,
            [&faces[0], &faces[1]],
            [&boxes[0], &boxes[1]],
            SURFACE_CROSSING_BUDGET,
            &mut work,
            &mut |face, deflection, allowance| face_triangles(t, None, face, deflection, allowance),
        )
        .unwrap();
        (crossed, work.level)
    };
    for (gap, crossing) in [(1.5, false), (-0.1, true)] {
        let mut t = Topology::new();
        let faces = coil_and_rod(&mut t, gap);
        let band = faces[0]
            .iter()
            .copied()
            .find(|&f| matches!(t.face(f).unwrap().surface(), FaceSurface::Nurbs(_)))
            .unwrap();
        assert_eq!(read(&t, &faces).0, crossing, "{gap}");
        let _forced = Forced;
        FORCE_DECLINE.set(true);
        assert!(face_triangles(&t, None, band, 0.2, None).unwrap().is_none());
        let other = crate::tessellate::tessellate_within_trim(&t, None, band, 0.2).unwrap();
        assert!(!other.indices.is_empty());
        assert_eq!(read(&t, &faces), (true, 0), "{gap}");
    }
}

#[test]
fn betti_cylinder_generators_need_exact_support_and_common_height() {
    use crate::primitives::{make_box, make_cylinder};
    for s in [0.125, 1., 128.] {
        for offset in [0., 1024. * s] {
            for block in [true, false] {
                // The cross sections are a radius-two disk or a rectangle
                // ending at x=2, and a unit disk. The contact is over [1,5].
                for (x, y, z, joins) in [
                    (3., 0., 1., true),
                    (-3., 0., 1., true),
                    (3., 0., 6., false), // only one end point
                    (3., 0., 7., false),
                    (3., 3., 1., false), // misses the support in the other direction
                    (2.875, 0., 1., false),
                    (0., 0., 1., false),
                ] {
                    let mut t = Topology::new();
                    let a = if block {
                        let a = make_box(&mut t, 4. * s, 4. * s, 6. * s).unwrap();
                        placed(&mut t, a, [offset - 2. * s, offset - 2. * s, offset]);
                        a
                    } else {
                        let a = make_cylinder(&mut t, 2. * s, 6. * s).unwrap();
                        placed(&mut t, a, [offset; 3]);
                        a
                    };
                    let b = make_cylinder(&mut t, s, 4. * s).unwrap();
                    placed(&mut t, b, [offset + x * s, offset + y * s, offset + z * s]);
                    for (first, second) in [(a, b), (b, a)] {
                        let body = assembled(&mut t, first, second);
                        if joins {
                            assert_eq!(solid_betti_numbers(&t, body).unwrap(), [1, 0, 0]);
                        } else {
                            unsupported(&t, body);
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn betti_cylinder_rejects_rounded_tangencies_and_bad_rims() {
    use crate::primitives::{make_box, make_cylinder};
    for block in [true, false] {
        // Both candidate sums 2 + r round to 3. Put the radial
        // seam on the other axis so its vertex is represented exactly.
        for r in [1.0_f64.next_down(), 1., 1.0_f64.next_up()] {
            let mut t = Topology::new();
            let a = if block {
                let a = make_box(&mut t, 4., 4., 6.).unwrap();
                placed(&mut t, a, [-2., -2., 0.]);
                a
            } else {
                make_cylinder(&mut t, 2., 6.).unwrap()
            };
            let b = make_cylinder(&mut t, r, 4.).unwrap();
            placed(&mut t, b, [0., 3., 1.]);
            let ab = assembled(&mut t, a, b);
            let ba = assembled(&mut t, b, a);
            if r.to_bits() == 1.0_f64.to_bits() {
                for body in [ab, ba] {
                    assert_eq!(solid_betti_numbers(&t, body).unwrap(), [1, 0, 0]);
                }
                let face = explorer::solid_faces(&t, b).unwrap()[0];
                let wire = t.face(face).unwrap().outer_wire();
                let rim = t.wire(wire).unwrap().edges()[0].edge();
                t.edge_mut(rim)
                    .unwrap()
                    .set_trim(Some((0., std::f64::consts::PI)));
            }
            for body in [ab, ba] {
                unsupported(&t, body);
            }
        }
    }
}

#[test]
fn betti_cylinder_on_a_split_supporting_side() {
    use crate::boolean::{BooleanOp, boolean_with_context};
    use crate::primitives::{make_box, make_cylinder};
    use remus_math::context::{FallbackPolicy, OperationContext};
    for reverse in [false, true] {
        let mut t = Topology::new();
        let a = make_box(&mut t, 2., 4., 6.).unwrap();
        let b = make_cylinder(&mut t, 1., 4.).unwrap();
        placed(&mut t, b, [3., 2., 1.]);
        let (a, b) = if reverse { (b, a) } else { (a, b) };
        let mut ctx = OperationContext::new().with_touching_results(true);
        ctx.fallback = FallbackPolicy::ExactOnly;
        let union = boolean_with_context(&mut t, BooleanOp::Fuse, a, b, &ctx)
            .unwrap()
            .solid;
        // The generator (2, 2, z), 1 <= z <= 5, lies in the x=2 side.
        assert_eq!(solid_betti_numbers(&t, union).unwrap(), [1, 0, 0]);
        let panels: Vec<_> = explorer::solid_faces(&t, union)
            .unwrap()
            .into_iter()
            .filter(|&id| {
                matches!(
                    t.face(id).unwrap().surface(),
                    FaceSurface::Plane { normal, .. } if *normal == Vec3::new(1., 0., 0.)
                )
            })
            .collect();
        assert!(panels.len() > 1);
        // The same vertices and boundary, but one panel no longer
        // lies on the supporting plane.
        t.face_mut(panels[0])
            .unwrap()
            .set_surface(FaceSurface::Plane {
                normal: Vec3::new(1., 0., 0.),
                d: 2.0_f64.next_up(),
            });
        unsupported(&t, union);
    }
}

#[test]
fn betti_parallel_cylinders_with_a_subdivided_seam() {
    use crate::boolean::{BooleanOp, boolean_with_context};
    use crate::primitives::make_cylinder;
    use remus_math::context::{FallbackPolicy, OperationContext};
    for reverse in [false, true] {
        let mut t = Topology::new();
        let a = make_cylinder(&mut t, 2., 6.).unwrap();
        let b = make_cylinder(&mut t, 1., 4.).unwrap();
        placed(&mut t, b, [3., 0., 1.]);
        let (a, b) = if reverse { (b, a) } else { (a, b) };
        let mut ctx = OperationContext::new().with_touching_results(true);
        ctx.fallback = FallbackPolicy::ExactOnly;
        let union = boolean_with_context(&mut t, BooleanOp::Fuse, a, b, &ctx)
            .unwrap()
            .solid;
        assert_eq!(solid_betti_numbers(&t, union).unwrap(), [1, 0, 0]);
        let seam = explorer::solid_faces(&t, union)
            .unwrap()
            .into_iter()
            .map(|id| t.wire(t.face(id).unwrap().outer_wire()).unwrap())
            .find(|wire| wire.edges().len() > 4)
            .unwrap()
            .edges()[1];
        let v = seam.oriented_end(t.edge(seam.edge()).unwrap());
        // The ends still match both rims, but the seam bends off the wall.
        t.vertex_mut(v)
            .unwrap()
            .set_point(Point3::new(2., 0.125, 1.));
        unsupported(&t, union);
    }
}

#[test]
fn betti_cylinder_certificate_does_not_assign_voids_or_combine_contacts() {
    use crate::primitives::{make_box, make_cylinder, make_sphere};
    let mut t = Topology::new();
    let wall = make_box(&mut t, 4., 4., 4.).unwrap();
    let rod = make_cylinder(&mut t, 1., 2.).unwrap();
    placed(&mut t, rod, [5., 2., 1.]);
    let void = make_sphere(&mut t, 1., 8).unwrap();
    placed(&mut t, void, [2.; 3]);
    let cavity = t.solid(void).unwrap().outer_shell();
    for id in t.shell(cavity).unwrap().faces().to_vec() {
        t.face_mut(id).unwrap().set_reversed(true);
    }
    let other = make_cylinder(&mut t, 1., 2.).unwrap();
    placed(&mut t, other, [-1., 2., 1.]);
    for (a, b) in [(wall, rod), (rod, wall)] {
        let body = assembled(&mut t, a, b);
        assert_eq!(solid_betti_numbers(&t, body).unwrap(), [1, 0, 0]);
        let three = assembled(&mut t, body, other);
        unsupported(&t, three);
        t.solid_mut(body).unwrap().add_inner_shell(cavity);
        unsupported(&t, body);
    }
}

#[test]
fn betti_cylinder_on_two_subdivided_box_sides() {
    use crate::boolean::{BooleanOp, boolean_with_context};
    use crate::primitives::{make_box, make_cylinder};
    use remus_math::context::{FallbackPolicy, OperationContext};

    let mut ctx = OperationContext::new().with_touching_results(true);
    ctx.fallback = FallbackPolicy::ExactOnly;
    // The disk also reaches the plane y=2. Both sides split, but the
    // entire intersection is still (2, y, z) for 1 <= z <= 5.
    for (y, radius, turn) in [
        (1., 1., false),
        (0.5, 1.5, false),
        (2., 1., false),
        (1., 1., true),
    ] {
        for reverse in [false, true] {
            let mut t = Topology::new();
            let a = make_box(&mut t, 4., 4., 6.).unwrap();
            placed(&mut t, a, [-2., -2., 0.]);
            let b = make_cylinder(&mut t, radius, 4.).unwrap();
            if turn {
                // Put the seam at the contact, subdividing the cap cuts.
                let half_turn = remus_math::mat::Mat4([
                    [-1., 0., 0., 0.],
                    [0., -1., 0., 0.],
                    [0., 0., 1., 0.],
                    [0., 0., 0., 1.],
                ]);
                crate::transform::transform_solid(&mut t, b, &half_turn).unwrap();
            }
            placed(&mut t, b, [2. + radius, y, 1.]);
            let (a, b) = if reverse { (b, a) } else { (a, b) };
            let union = boolean_with_context(&mut t, BooleanOp::Fuse, a, b, &ctx)
                .unwrap()
                .solid;
            assert!(validate_solid(&t, union).unwrap().is_valid());
            let faces = explorer::solid_faces(&t, union).unwrap();
            for axis in [Vec3::new(1., 0., 0.), Vec3::new(0., 1., 0.)] {
                let panels = faces.iter().filter(|&&id| {
                    matches!(t.face(id).unwrap().surface(), FaceSurface::Plane { normal, .. } if *normal == axis)
                });
                assert!(panels.count() > 1);
            }
            assert_eq!(solid_betti_numbers(&t, union).unwrap(), [1, 0, 0]);

            // Keep the actual divided box but move the cylinder one
            // spacing clear or into it. Neither is a contact certificate.
            let panels = faces
                .into_iter()
                .filter(|&id| {
                    let face = t.face(id).unwrap();
                    matches!(face.surface(), FaceSurface::Plane { .. })
                        && t.wire(face.outer_wire()).unwrap().edges().len() >= 3
                })
                .collect();
            let shell = t.add_shell(remus_topology::shell::Shell::new(panels).unwrap());
            let block = t.add_solid(remus_topology::solid::Solid::new(shell, vec![]));
            for x in [(2. + radius).next_down(), (2. + radius).next_up()] {
                let rod = make_cylinder(&mut t, radius, 4.).unwrap();
                placed(&mut t, rod, [x, y, 1.]);
                let body = if reverse {
                    assembled(&mut t, rod, block)
                } else {
                    assembled(&mut t, block, rod)
                };
                unsupported(&t, body);
            }

            // Change only a cut on the neighbouring side. Sliding the
            // endpoint is harmless until the two cuts coincide or cross.
            let cut_point = if turn {
                Point3::new(2., -2., 1.)
            } else {
                Point3::new(-2., 2., 1.)
            };
            let cut = explorer::solid_vertices(&t, union)
                .unwrap()
                .into_iter()
                .find(|&id| t.vertex(id).unwrap().point() == cut_point)
                .unwrap();
            t.vertex_mut(cut).unwrap().set_point(Point3::new(
                cut_point.x(),
                cut_point.y(),
                1.0_f64.next_up(),
            ));
            assert_eq!(solid_betti_numbers(&t, union).unwrap(), [1, 0, 0]);
            for z in [5., 5.0_f64.next_up()] {
                t.vertex_mut(cut)
                    .unwrap()
                    .set_point(Point3::new(cut_point.x(), cut_point.y(), z));
                unsupported(&t, union);
            }
        }
    }
}
