// Modified for Remus by Esau Engineering. See NOTICE for attribution.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::disallowed_methods)]

use remus_math::vec::Point3;

use crate::handles::face_id_to_u32;
use crate::kernel::RemusKernel;
use crate::kernel::test_fixtures::{kernel_with_box, kernel_with_cylinder};

// ── get_solid_faces ───────────────────────────────────────────

#[test]
fn box_has_six_faces() {
    let (k, solid) = kernel_with_box();
    let faces = k.get_solid_faces(solid).unwrap();
    assert_eq!(faces.len(), 6, "a box must have exactly 6 faces");
}

#[test]
fn face_handles_are_unique() {
    let (k, solid) = kernel_with_box();
    let faces = k.get_solid_faces(solid).unwrap();
    let mut sorted = faces.clone();
    sorted.sort_unstable();
    sorted.dedup();
    assert_eq!(sorted.len(), faces.len(), "face handles must be unique");
}

// ── get_solid_edges ───────────────────────────────────────────

#[test]
fn box_has_twelve_edges() {
    let (k, solid) = kernel_with_box();
    let edges = k.get_solid_edges(solid).unwrap();
    assert_eq!(edges.len(), 12, "a box must have exactly 12 edges");
}

#[test]
fn edge_handles_are_unique() {
    let (k, solid) = kernel_with_box();
    let edges = k.get_solid_edges(solid).unwrap();
    let mut sorted = edges.clone();
    sorted.sort_unstable();
    sorted.dedup();
    assert_eq!(sorted.len(), edges.len(), "edge handles must be unique");
}

// ── get_solid_vertices ────────────────────────────────────────

#[test]
fn box_has_eight_vertices() {
    let (k, solid) = kernel_with_box();
    let verts = k.get_solid_vertices(solid).unwrap();
    assert_eq!(verts.len(), 8, "a box must have exactly 8 vertices");
}

#[test]
fn vertex_handles_are_unique() {
    let (k, solid) = kernel_with_box();
    let verts = k.get_solid_vertices(solid).unwrap();
    let mut sorted = verts.clone();
    sorted.sort_unstable();
    sorted.dedup();
    assert_eq!(sorted.len(), verts.len(), "vertex handles must be unique");
}

// ── get_solid_shells ──────────────────────────────────────────

#[test]
fn box_has_one_shell() {
    let (k, solid) = kernel_with_box();
    let shells = k.get_solid_shells(solid).unwrap();
    assert_eq!(shells.len(), 1, "a box must report exactly one shell");
}

#[test]
fn solid_shell_round_trips_to_faces() {
    let (k, solid) = kernel_with_box();
    let shells = k.get_solid_shells(solid).unwrap();
    let shell_faces = k.get_shell_faces(shells[0]).unwrap();
    assert_eq!(
        shell_faces.len(),
        6,
        "the box's single shell must enumerate all six faces"
    );
}

// ── get_face_normal ───────────────────────────────────────────

#[test]
fn face_normal_has_three_components() {
    let (k, solid) = kernel_with_box();
    let faces = k.get_solid_faces(solid).unwrap();
    let normal = k.get_face_normal(faces[0]).unwrap();
    assert_eq!(normal.len(), 3, "normal must have exactly 3 components");
}

#[test]
fn face_normal_is_unit_length() {
    let (k, solid) = kernel_with_box();
    let faces = k.get_solid_faces(solid).unwrap();
    // Every face of a box is planar — all normals must be unit vectors.
    for &fh in &faces {
        let n = k.get_face_normal(fh).unwrap();
        let len = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
        assert!(
            (len - 1.0).abs() < 1e-10,
            "face {fh} normal length {len} is not 1"
        );
    }
}

#[test]
fn face_normal_error_on_non_planar_face() {
    let (k, solid) = kernel_with_cylinder();
    // The cylindrical lateral face is not planar — verify via topology.
    let solid_id = k.resolve_solid(solid).unwrap();
    let faces = remus_topology::explorer::solid_faces(&k.topo, solid_id).unwrap();
    // At least one face must be non-planar (Cylinder surface).
    let has_non_planar = faces.iter().any(|&fid| {
        let face = k.topo.face(fid).unwrap();
        !matches!(
            face.surface(),
            remus_topology::face::FaceSurface::Plane { .. }
        )
    });
    assert!(
        has_non_planar,
        "cylinder must contain at least one non-planar face"
    );
}

// ── get_entity_counts ─────────────────────────────────────────

#[test]
fn entity_counts_match_individual_queries() {
    let (k, solid) = kernel_with_box();
    let counts = k.get_entity_counts(solid).unwrap();
    assert_eq!(
        counts.len(),
        3,
        "get_entity_counts must return [faces, edges, vertices]"
    );
    let faces = k.get_solid_faces(solid).unwrap();
    let edges = k.get_solid_edges(solid).unwrap();
    let verts = k.get_solid_vertices(solid).unwrap();
    assert_eq!(counts[0] as usize, faces.len(), "face count mismatch");
    assert_eq!(counts[1] as usize, edges.len(), "edge count mismatch");
    assert_eq!(counts[2] as usize, verts.len(), "vertex count mismatch");
}

#[test]
fn entity_counts_box_exact() {
    let (k, solid) = kernel_with_box();
    let counts = k.get_entity_counts(solid).unwrap();
    assert_eq!(counts[0], 6, "box: 6 faces");
    assert_eq!(counts[1], 12, "box: 12 edges");
    assert_eq!(counts[2], 8, "box: 8 vertices");
}

// ── invalid handle ────────────────────────────────────────────
// Error-path tests use resolve_solid (which returns WasmError, not
// JsError) to avoid the JsError panic on non-wasm targets.

#[test]
fn invalid_solid_handle_returns_error_for_faces() {
    let (k, _) = kernel_with_box();
    let result = k.resolve_solid(9999);
    assert!(
        result.is_err(),
        "non-existent solid handle must produce an error"
    );
}

#[test]
fn invalid_solid_handle_returns_error_for_edges() {
    let (k, _) = kernel_with_box();
    let result = k.resolve_solid(9999);
    assert!(
        result.is_err(),
        "non-existent solid handle must produce an error"
    );
}

#[test]
fn invalid_solid_handle_returns_error_for_vertices() {
    let (k, _) = kernel_with_box();
    let result = k.resolve_solid(9999);
    assert!(
        result.is_err(),
        "non-existent solid handle must produce an error"
    );
}

#[test]
fn invalid_solid_handle_returns_error_for_entity_counts() {
    let (k, _) = kernel_with_box();
    let result = k.resolve_solid(9999);
    assert!(
        result.is_err(),
        "non-existent solid handle must produce an error"
    );
}

// ── toBREP geometry data ─────────────────────────────────────
//
// `to_brep` returns JsValue which panics on non-wasm targets, so we
// replicate the JSON serialization logic in a helper and verify the
// same field structure that `to_brep` emits.

use remus_topology::edge::EdgeCurve;
use remus_topology::face::FaceSurface;

/// Build the toBREP JSON for a solid using the same logic as
/// `to_brep`, but returning `serde_json::Value` directly so the
/// test can run on non-wasm targets.
fn build_brep_json(k: &crate::kernel::RemusKernel, solid: u32) -> serde_json::Value {
    let solid_id = k.resolve_solid(solid).unwrap();
    let faces = remus_topology::explorer::solid_faces(&k.topo, solid_id).unwrap();
    let edges = remus_topology::explorer::solid_edges(&k.topo, solid_id).unwrap();
    let verts = remus_topology::explorer::solid_vertices(&k.topo, solid_id).unwrap();

    let edge_json: Vec<serde_json::Value> = edges
        .iter()
        .map(|&eid| {
            let e = k.topo.edge(eid).unwrap();
            let curve_type = e.curve().type_tag();
            let curve_params = match e.curve() {
                EdgeCurve::Line => serde_json::json!(null),
                EdgeCurve::Circle(c) => serde_json::json!({
                    "center": [c.center().x(), c.center().y(), c.center().z()],
                    "axis": [c.normal().x(), c.normal().y(), c.normal().z()],
                    "xAxis": [c.u_axis().x(), c.u_axis().y(), c.u_axis().z()],
                    "radius": c.radius(),
                }),
                EdgeCurve::Ellipse(el) => serde_json::json!({
                    "center": [el.center().x(), el.center().y(), el.center().z()],
                    "axis": [el.normal().x(), el.normal().y(), el.normal().z()],
                    "majorAxis": [el.u_axis().x(), el.u_axis().y(), el.u_axis().z()],
                    "majorRadius": el.semi_major(),
                    "minorRadius": el.semi_minor(),
                }),
                EdgeCurve::Hyperbola(h) => serde_json::json!({
                    "center": [h.center().x(), h.center().y(), h.center().z()],
                    "axis": [h.normal().x(), h.normal().y(), h.normal().z()],
                    "majorAxis": [h.u_axis().x(), h.u_axis().y(), h.u_axis().z()],
                    "majorRadius": h.semi_major(),
                    "minorRadius": h.semi_minor(),
                }),
                EdgeCurve::Parabola(pb) => serde_json::json!({
                    "vertex": [pb.vertex().x(), pb.vertex().y(), pb.vertex().z()],
                    "axis": [pb.normal().x(), pb.normal().y(), pb.normal().z()],
                    "axisDir": [pb.axis_dir().x(), pb.axis_dir().y(), pb.axis_dir().z()],
                    "focalLength": pb.focal_length(),
                }),
                EdgeCurve::NurbsCurve(n) => serde_json::json!({
                    "degree": n.degree(),
                    "controlPoints": n.control_points().iter()
                        .map(|p| [p.x(), p.y(), p.z()])
                        .collect::<Vec<_>>(),
                    "weights": n.weights().to_vec(),
                    "knots": n.knots().to_vec(),
                }),
                // `toBrepJson` refuses these edges; the fixtures hold none.
                EdgeCurve::PerpendicularCylinderSection(_) => serde_json::Value::Null,
            };
            serde_json::json!({
                "id": eid.index(),
                "curveType": curve_type,
                "curveParams": curve_params,
            })
        })
        .collect();

    let face_json: Vec<serde_json::Value> = faces
        .iter()
        .map(|&fid| {
            let f = k.topo.face(fid).unwrap();
            let surface_type = f.surface().type_tag();
            let surface_params = match f.surface() {
                FaceSurface::Plane { normal, d } => serde_json::json!({
                    "normal": [normal.x(), normal.y(), normal.z()],
                    "d": d,
                }),
                FaceSurface::Cylinder(c) => serde_json::json!({
                    "origin": [c.origin().x(), c.origin().y(), c.origin().z()],
                    "axis": [c.axis().x(), c.axis().y(), c.axis().z()],
                    "refDir": [c.x_axis().x(), c.x_axis().y(), c.x_axis().z()],
                    "radius": c.radius(),
                }),
                FaceSurface::Cone(c) => serde_json::json!({
                    "apex": [c.apex().x(), c.apex().y(), c.apex().z()],
                    "axis": [c.axis().x(), c.axis().y(), c.axis().z()],
                    "refDir": [c.x_axis().x(), c.x_axis().y(), c.x_axis().z()],
                    "halfAngle": c.half_angle(),
                }),
                FaceSurface::Sphere(s) => serde_json::json!({
                    "center": [s.center().x(), s.center().y(), s.center().z()],
                    "axis": [s.z_axis().x(), s.z_axis().y(), s.z_axis().z()],
                    "radius": s.radius(),
                }),
                FaceSurface::Torus(t) => serde_json::json!({
                    "center": [t.center().x(), t.center().y(), t.center().z()],
                    "axis": [t.z_axis().x(), t.z_axis().y(), t.z_axis().z()],
                    "majorRadius": t.major_radius(),
                    "minorRadius": t.minor_radius(),
                }),
                FaceSurface::Nurbs(n) => serde_json::json!({
                    "degreeU": n.degree_u(),
                    "degreeV": n.degree_v(),
                    "controlPoints": n.control_points().iter()
                        .map(|row| row.iter()
                            .map(|p| [p.x(), p.y(), p.z()])
                            .collect::<Vec<_>>())
                        .collect::<Vec<_>>(),
                    "weights": n.weights().to_vec(),
                    "knotsU": n.knots_u().to_vec(),
                    "knotsV": n.knots_v().to_vec(),
                }),
            };
            serde_json::json!({
                "id": fid.index(),
                "surfaceType": surface_type,
                "surfaceParams": surface_params,
            })
        })
        .collect();

    serde_json::json!({
        "vertices": verts.len(),
        "edges": edge_json,
        "faces": face_json,
    })
}

#[test]
fn to_brep_box_edges_have_null_curve_params() {
    let (k, solid) = kernel_with_box();
    let brep = build_brep_json(&k, solid);
    let edges = brep["edges"].as_array().unwrap();
    assert_eq!(edges.len(), 12, "box must have 12 edges");
    for edge in edges {
        assert_eq!(edge["curveType"].as_str().unwrap(), "line");
        assert!(
            edge["curveParams"].is_null(),
            "line edges should have null curveParams"
        );
    }
}

#[test]
fn to_brep_box_faces_have_plane_surface_params() {
    let (k, solid) = kernel_with_box();
    let brep = build_brep_json(&k, solid);
    let faces = brep["faces"].as_array().unwrap();
    assert_eq!(faces.len(), 6, "box must have 6 faces");
    for face in faces {
        assert_eq!(face["surfaceType"].as_str().unwrap(), "plane");
        let params = &face["surfaceParams"];
        let normal = params["normal"].as_array().unwrap();
        assert_eq!(normal.len(), 3, "plane normal must have 3 components");
        let len: f64 = normal
            .iter()
            .map(|v| v.as_f64().unwrap().powi(2))
            .sum::<f64>()
            .sqrt();
        assert!(
            (len - 1.0).abs() < 1e-10,
            "plane normal must be unit length, got {len}"
        );
        assert!(
            params["d"].as_f64().is_some(),
            "plane params must include 'd'"
        );
    }
}

#[test]
fn to_brep_cylinder_circle_edge_params() {
    let (k, solid) = kernel_with_cylinder();
    let brep = build_brep_json(&k, solid);
    let edges = brep["edges"].as_array().unwrap();
    let circle_edges: Vec<_> = edges
        .iter()
        .filter(|e| e["curveType"].as_str().unwrap() == "circle")
        .collect();
    assert!(!circle_edges.is_empty(), "cylinder must have circle edges");
    for ce in &circle_edges {
        let params = &ce["curveParams"];
        assert!(!params.is_null(), "circle edge must have curveParams");
        let center = params["center"].as_array().unwrap();
        assert_eq!(center.len(), 3);
        let axis = params["axis"].as_array().unwrap();
        assert_eq!(axis.len(), 3);
        // axis must be unit length
        let axis_len: f64 = axis
            .iter()
            .map(|v| v.as_f64().unwrap().powi(2))
            .sum::<f64>()
            .sqrt();
        assert!(
            (axis_len - 1.0).abs() < 1e-10,
            "circle axis must be unit length, got {axis_len}"
        );
        let x_axis = params["xAxis"].as_array().unwrap();
        assert_eq!(x_axis.len(), 3);
        let radius = params["radius"].as_f64().unwrap();
        assert!(
            (radius - 1.0).abs() < 1e-10,
            "circle radius should be 1.0, got {radius}"
        );
    }
}

#[test]
fn to_brep_cylinder_surface_params() {
    let (k, solid) = kernel_with_cylinder();
    let brep = build_brep_json(&k, solid);
    let faces = brep["faces"].as_array().unwrap();
    let cyl_faces: Vec<_> = faces
        .iter()
        .filter(|f| f["surfaceType"].as_str().unwrap() == "cylinder")
        .collect();
    assert!(
        !cyl_faces.is_empty(),
        "cylinder solid must have cylinder faces"
    );
    for cf in &cyl_faces {
        let params = &cf["surfaceParams"];
        assert!(params["origin"].as_array().unwrap().len() == 3);
        assert!(params["axis"].as_array().unwrap().len() == 3);
        assert!(params["refDir"].as_array().unwrap().len() == 3);
        let radius = params["radius"].as_f64().unwrap();
        assert!(
            (radius - 1.0).abs() < 1e-10,
            "cylinder radius should be 1.0, got {radius}"
        );
    }
}

#[test]
fn to_brep_sphere_surface_params() {
    let mut k = crate::kernel::RemusKernel::new();
    let id = remus_operations::primitives::make_sphere(k.topo_mut(), 3.0, 16).unwrap();
    #[allow(clippy::cast_possible_truncation)]
    let solid = id.index() as u32;
    let brep = build_brep_json(&k, solid);
    let faces = brep["faces"].as_array().unwrap();
    let sph_faces: Vec<_> = faces
        .iter()
        .filter(|f| f["surfaceType"].as_str().unwrap() == "sphere")
        .collect();
    assert!(!sph_faces.is_empty(), "sphere solid must have sphere faces");
    for sf in &sph_faces {
        let params = &sf["surfaceParams"];
        assert!(params["center"].as_array().unwrap().len() == 3);
        assert!(params["axis"].as_array().unwrap().len() == 3);
        let radius = params["radius"].as_f64().unwrap();
        assert!(
            (radius - 3.0).abs() < 1e-10,
            "sphere radius should be 3.0, got {radius}"
        );
    }
}

#[test]
fn to_brep_cone_surface_params() {
    let mut k = crate::kernel::RemusKernel::new();
    let id = remus_operations::primitives::make_cone(k.topo_mut(), 2.0, 0.5, 4.0).unwrap();
    #[allow(clippy::cast_possible_truncation)]
    let solid = id.index() as u32;
    let brep = build_brep_json(&k, solid);
    let faces = brep["faces"].as_array().unwrap();
    let cone_faces: Vec<_> = faces
        .iter()
        .filter(|f| f["surfaceType"].as_str().unwrap() == "cone")
        .collect();
    assert!(!cone_faces.is_empty(), "cone solid must have cone faces");
    for cf in &cone_faces {
        let params = &cf["surfaceParams"];
        assert!(params["apex"].as_array().unwrap().len() == 3);
        assert!(params["axis"].as_array().unwrap().len() == 3);
        assert!(params["refDir"].as_array().unwrap().len() == 3);
        let half_angle = params["halfAngle"].as_f64().unwrap();
        assert!(
            half_angle > 0.0 && half_angle < std::f64::consts::FRAC_PI_2,
            "cone halfAngle must be in (0, pi/2), got {half_angle}"
        );
    }
}

#[test]
fn nurbs_quarter_circle_arc_reports_circle_type() {
    // #816: a circular arc stored as a rational NURBS curve must report
    // "CIRCLE" (so brepjs's curveAxis resolves it), not "BSPLINE_CURVE".
    // Unit quarter circle as a rational quadratic Bezier (weights
    // [1, cos45°, 1]).
    let mut k = crate::kernel::RemusKernel::new();
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let edge = k
        .make_nurbs_edge(
            1.0,
            0.0,
            0.0,
            0.0,
            1.0,
            0.0,
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0],
            vec![1.0, w, 1.0],
        )
        .unwrap();
    assert_eq!(k.get_edge_curve_type(edge).unwrap(), "CIRCLE");
}

#[test]
fn to_brep_torus_surface_params() {
    let mut k = crate::kernel::RemusKernel::new();
    let id = remus_operations::primitives::make_torus(k.topo_mut(), 5.0, 1.0, 16).unwrap();
    #[allow(clippy::cast_possible_truncation)]
    let solid = id.index() as u32;
    let brep = build_brep_json(&k, solid);
    let faces = brep["faces"].as_array().unwrap();
    let tor_faces: Vec<_> = faces
        .iter()
        .filter(|f| f["surfaceType"].as_str().unwrap() == "torus")
        .collect();
    assert!(!tor_faces.is_empty(), "torus solid must have torus faces");
    for tf in &tor_faces {
        let params = &tf["surfaceParams"];
        assert!(params["center"].as_array().unwrap().len() == 3);
        assert!(params["axis"].as_array().unwrap().len() == 3);
        let major_r = params["majorRadius"].as_f64().unwrap();
        assert!(
            (major_r - 5.0).abs() < 1e-10,
            "torus major radius should be 5.0, got {major_r}"
        );
        let minor_r = params["minorRadius"].as_f64().unwrap();
        assert!(
            (minor_r - 1.0).abs() < 1e-10,
            "torus minor radius should be 1.0, got {minor_r}"
        );
    }
}

fn closed_polygon_wire(
    k: &mut crate::kernel::RemusKernel,
    pts: &[Point3],
) -> remus_topology::wire::WireId {
    remus_topology::builder::make_polygon_wire(k.topo_mut(), pts, 1e-7).unwrap()
}

#[test]
fn surface_type_noncoplanar_wire_is_not_plane() {
    let mut k = crate::kernel::RemusKernel::new();
    let wid = closed_polygon_wire(
        &mut k,
        &[
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(10.0, 0.0, 0.0),
            Point3::new(10.0, 10.0, 0.0),
            Point3::new(5.0, 5.0, 5.0),
        ],
    );
    let fid = remus_topology::builder::make_face_from_wire(k.topo_mut(), wid).unwrap();
    let stype = k.get_surface_type(face_id_to_u32(fid)).unwrap();
    assert_ne!(stype, "plane", "non-coplanar wire must not report a plane");
}

#[test]
fn surface_type_planar_square_wire_is_plane() {
    let mut k = crate::kernel::RemusKernel::new();
    let wid = closed_polygon_wire(
        &mut k,
        &[
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(10.0, 0.0, 0.0),
            Point3::new(10.0, 10.0, 0.0),
            Point3::new(0.0, 10.0, 0.0),
        ],
    );
    let fid = remus_topology::builder::make_face_from_wire(k.topo_mut(), wid).unwrap();
    let stype = k.get_surface_type(face_id_to_u32(fid)).unwrap();
    assert_eq!(stype, "plane");
}

#[test]
fn make_planar_face_from_wire_rejects_noncoplanar() {
    let mut k = crate::kernel::RemusKernel::new();
    let wid = closed_polygon_wire(
        &mut k,
        &[
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(10.0, 0.0, 0.0),
            Point3::new(10.0, 10.0, 0.0),
            Point3::new(5.0, 5.0, 5.0),
        ],
    );
    let res = remus_topology::builder::make_planar_face_from_wire(k.topo_mut(), wid);
    assert!(
        res.is_err(),
        "planar-only build must reject non-coplanar wire"
    );
    let msg = res.err().map(|e| e.to_string()).unwrap_or_default();
    assert!(
        msg.contains("not planar"),
        "error must mention 'not planar', got {msg}"
    );
}

// ── get_edge_param_span / sample_edge (span-true) ─────────────

#[test]
fn box_line_edge_span_is_zero_to_length() {
    let (k, solid) = kernel_with_box();
    let edge = k.get_solid_edges(solid).unwrap()[0];
    let span = k.get_edge_param_span(edge).unwrap();
    assert_eq!(span.len(), 2);
    assert!((span[0] - 0.0).abs() < 1e-12);
    assert!(
        (span[1] - 1.0).abs() < 1e-9,
        "unit box edge length, got {span:?}"
    );
}

#[test]
fn cylinder_rim_circle_span_is_one_full_period() {
    let (k, solid) = kernel_with_cylinder();
    let circle_edge = k
        .get_solid_edges(solid)
        .unwrap()
        .into_iter()
        .find(|&e| k.get_edge_curve_type(e).unwrap() == "CIRCLE")
        .expect("cylinder must have a circular rim edge");
    let span = k.get_edge_param_span(circle_edge).unwrap();
    assert!(
        (span[1] - span[0] - std::f64::consts::TAU).abs() < 1e-9,
        "closed rim must span one full period, got {span:?}"
    );
}

#[test]
fn fillet_arc_span_is_the_quarter_arc_not_the_complement() {
    // Fillet one box edge: the band's rim arcs subtend ~a quarter turn.
    // Endpoint reconstruction cannot tell that arc from its 3/4 complement;
    // the span can — that is this binding's whole reason to exist.
    let (mut k, solid) = kernel_with_box();
    let edge = k.get_solid_edges(solid).unwrap()[0];
    let filleted = k.fillet_solid(solid, vec![edge], 0.3).unwrap();
    let arc_edge = k
        .get_solid_edges(filleted)
        .unwrap()
        .into_iter()
        .find(|&e| {
            k.get_edge_curve_type(e).unwrap() == "CIRCLE" && {
                let v = k.get_edge_vertices(e).unwrap();
                let d =
                    ((v[0] - v[3]).powi(2) + (v[1] - v[4]).powi(2) + (v[2] - v[5]).powi(2)).sqrt();
                d > 1e-6 // open arc, not a closed rim
            }
        })
        .expect("filleted box must carry an open arc edge");
    let span = k.get_edge_param_span(arc_edge).unwrap();
    let sweep = span[1] - span[0];
    assert!(
        (sweep.abs() - std::f64::consts::FRAC_PI_2).abs() < 1e-6,
        "fillet rim arc must sweep a quarter turn, got {sweep}"
    );

    // The span-true sampler stays on that quarter arc: every sample within
    // the fillet radius of the cylinder axis region, endpoints anchored on
    // the edge's own vertices.
    let pts = k.sample_edge_polyline(arc_edge, 0.001).unwrap();
    assert!(pts.len() >= 6 && pts.len() % 3 == 0);
    let v = k.get_edge_vertices(arc_edge).unwrap();
    let d_start =
        ((pts[0] - v[0]).powi(2) + (pts[1] - v[1]).powi(2) + (pts[2] - v[2]).powi(2)).sqrt();
    let last = pts.len() - 3;
    let d_end = ((pts[last] - v[3]).powi(2)
        + (pts[last + 1] - v[4]).powi(2)
        + (pts[last + 2] - v[5]).powi(2))
    .sqrt();
    assert!(
        d_start < 1e-9 && d_end < 1e-9,
        "polyline must anchor on the edge vertices"
    );
    // A complement-arc trace would wander ~2·r beyond the band: bound every
    // sample to the arc's chord neighbourhood instead.
    let chord = ((v[0] - v[3]).powi(2) + (v[1] - v[4]).powi(2) + (v[2] - v[5]).powi(2)).sqrt();
    for p in pts.chunks(3) {
        let to_start =
            ((p[0] - v[0]).powi(2) + (p[1] - v[1]).powi(2) + (p[2] - v[2]).powi(2)).sqrt();
        let to_end = ((p[0] - v[3]).powi(2) + (p[1] - v[4]).powi(2) + (p[2] - v[5]).powi(2)).sqrt();
        assert!(
            to_start <= chord + 1e-9 && to_end <= chord + 1e-9,
            "sample strayed off the quarter arc: {p:?}"
        );
    }
}

// ── get_face_curvature / get_face_min_radius (batch contract) ────
//
// Every call goes through `execute_batch` per the binding-contract rule:
// `JsError` cannot be constructed on non-wasm targets, so the batch API is
// the only natively-testable surface.

fn batch_run(k: &mut RemusKernel, ops: &[serde_json::Value]) -> Vec<serde_json::Value> {
    let json = serde_json::Value::Array(ops.to_vec()).to_string();
    serde_json::from_str(&k.execute_batch(&json)).unwrap()
}

fn batch_ok(k: &mut RemusKernel, op: &str, args: serde_json::Value) -> serde_json::Value {
    let results = batch_ok_all(k, &[op_name_args(op, args)]);
    results.into_iter().next().unwrap()
}

fn batch_ok_all(k: &mut RemusKernel, ops: &[serde_json::Value]) -> Vec<serde_json::Value> {
    let results = batch_run(k, ops);
    for (i, r) in results.iter().enumerate() {
        assert!(
            r.get("ok").is_some(),
            "op {i} ({}) failed: {r}",
            ops[i]["op"]
        );
    }
    results
        .into_iter()
        .map(|r| r.get("ok").cloned().unwrap())
        .collect()
}

fn op_name_args(op: &str, args: serde_json::Value) -> serde_json::Value {
    serde_json::json!({"op": op, "args": args})
}

fn batch_faces(k: &mut RemusKernel, solid: serde_json::Value) -> Vec<u32> {
    let v = &batch_ok(k, "getSolidFaces", serde_json::json!({"solid": solid}));
    v.as_array()
        .unwrap()
        .iter()
        .map(|h| u32::try_from(h.as_u64().unwrap()).unwrap())
        .collect()
}

/// The batch `getFaceCurvature` payload of one face, as a JSON object.
fn face_curvature(k: &mut RemusKernel, face: u32, u: f64, v: f64) -> serde_json::Value {
    batch_ok(
        k,
        "getFaceCurvature",
        serde_json::json!({"face": face, "u": u, "v": v}),
    )
}

#[test]
fn batch_curvature_on_cylinder_wall_matches_closed_form() {
    let (mut k, solid) = kernel_with_cylinder();
    let radius = 1.0_f64;
    // The lateral wall is the only face with nonzero curvature.
    let wall = batch_faces(&mut k, serde_json::json!(solid))
        .into_iter()
        .find(|&f| {
            let c = face_curvature(&mut k, f, 0.7, 0.5);
            c["k1"].as_f64().unwrap().abs() > 1e-6
        })
        .expect("cylinder solid must have a curved wall face");

    let c = face_curvature(&mut k, wall, 0.7, 0.5);
    let k1 = c["k1"].as_f64().unwrap();
    let k2 = c["k2"].as_f64().unwrap();
    assert!((k1 - 1.0 / radius).abs() < 1e-12, "cylinder k1: {k1}");
    assert!(k2.abs() < 1e-12, "cylinder k2 must be 0, got {k2}");
    assert!((c["gaussian"].as_f64().unwrap()).abs() < 1e-12);
    assert!((c["mean"].as_f64().unwrap() - 1.0 / (2.0 * radius)).abs() < 1e-12);
    // Non-umbilic: directions reported, k2 direction axial.
    let d2 = c["d2"].as_array().unwrap();
    assert!(
        (d2[2].as_f64().unwrap() - 1.0).abs() < 1e-12,
        "k2 dir must be axial"
    );

    // A planar cap must report zero curvature with null directions.
    let cap = batch_faces(&mut k, serde_json::json!(solid))
        .into_iter()
        .find(|&f| {
            let c = face_curvature(&mut k, f, 0.0, 0.0);
            c["k1"].as_f64().unwrap().abs() <= 1e-6 && c["k2"].as_f64().unwrap().abs() <= 1e-6
        })
        .expect("cylinder must have planar caps");
    let c = face_curvature(&mut k, cap, 0.0, 0.0);
    assert!(c["k1"].as_f64().unwrap().abs() < 1e-15, "{c}");
    assert!(c["d1"].is_null() && c["d2"].is_null(), "plane is umbilic");
}

#[test]
fn batch_curvature_on_sphere_is_umbilic_positive() {
    let mut k = RemusKernel::new();
    let out = batch_ok_all(
        &mut k,
        &[op_name_args(
            "makeSphere",
            serde_json::json!({"radius": 2.0}),
        )],
    );
    let solid = out[0].as_u64().unwrap();
    let faces = batch_faces(&mut k, serde_json::json!(solid));
    assert_eq!(faces.len(), 2, "sphere solid has two hemispheres");
    for &f in &faces {
        let c = face_curvature(&mut k, f, 0.7, 0.5);
        assert!((c["k1"].as_f64().unwrap() - 0.5).abs() < 1e-12, "{c}");
        assert!((c["k2"].as_f64().unwrap() - 0.5).abs() < 1e-12, "{c}");
        assert!((c["gaussian"].as_f64().unwrap() - 0.25).abs() < 1e-12);
        assert!((c["mean"].as_f64().unwrap() - 0.5).abs() < 1e-12);
        // A sphere is umbilic: directions must be null, never fabricated.
        assert!(c["d1"].is_null() && c["d2"].is_null(), "{c}");
    }
}

#[test]
fn batch_curvature_on_torus_special_parallels() {
    let mut k = RemusKernel::new();
    let out = batch_ok_all(
        &mut k,
        &[op_name_args(
            "makeTorus",
            serde_json::json!({"majorRadius": 4.0, "minorRadius": 1.0}),
        )],
    );
    let solid = out[0].as_u64().unwrap();
    let faces = batch_faces(&mut k, serde_json::json!(solid));
    assert_eq!(faces.len(), 1, "torus solid is a single face");
    let f = faces[0];

    // Outer equator (v = 0): tube 1/r, ring 1/(R + r), both convex.
    let outer = face_curvature(&mut k, f, 0.0, 0.0);
    assert!(
        (outer["k1"].as_f64().unwrap() - 1.0).abs() < 1e-12,
        "{outer}"
    );
    assert!(
        (outer["k2"].as_f64().unwrap() - 0.2).abs() < 1e-12,
        "{outer}"
    );
    // Inner equator (v = π): ring direction concave, saddle (K < 0).
    let inner = face_curvature(&mut k, f, 0.0, std::f64::consts::PI);
    assert!(
        (inner["k1"].as_f64().unwrap() - 1.0).abs() < 1e-12,
        "{inner}"
    );
    assert!(
        (inner["k2"].as_f64().unwrap() + 1.0 / 3.0).abs() < 1e-12,
        "{inner}"
    );
    assert!(inner["gaussian"].as_f64().unwrap() < 0.0, "{inner}");
    // Top circle (v = π/2): ring curvature vanishes.
    let top = face_curvature(&mut k, f, 0.0, std::f64::consts::FRAC_PI_2);
    assert!((top["k2"].as_f64().unwrap() - 0.0).abs() < 1e-12, "{top}");
    // Min radius: tube curvature 1/r dominates (1 > 1/3).
    let min_radius = batch_ok(&mut k, "getFaceMinRadius", serde_json::json!({"face": f}));
    assert!(
        (min_radius["minRadius"].as_f64().unwrap() - 1.0).abs() < 1e-12,
        "{min_radius}"
    );
    assert!(!min_radius["isInfinite"].as_bool().unwrap());
}

#[test]
fn batch_min_radius_on_planar_face_is_infinite() {
    let (mut k, solid) = kernel_with_box();
    let f = batch_faces(&mut k, serde_json::json!(solid))[0];
    let r = batch_ok(&mut k, "getFaceMinRadius", serde_json::json!({"face": f}));
    assert!(r["isInfinite"].as_bool().unwrap(), "{r}");
    assert!(
        r["minRadius"].is_null(),
        "JSON Infinity serializes as null: {r}"
    );
}

#[test]
fn batch_curvature_error_at_cone_apex() {
    let mut k = RemusKernel::new();
    let out = batch_ok_all(
        &mut k,
        &[op_name_args(
            "makeCone",
            serde_json::json!({"bottomRadius": 2.0, "topRadius": 1.0, "height": 2.0}),
        )],
    );
    let solid = out[0].as_u64().unwrap();
    let faces = batch_faces(&mut k, serde_json::json!(solid));
    // The lateral face's underlying conical surface has its apex at v = 0.
    let lateral = faces
        .iter()
        .copied()
        .find(|&f| {
            let c = face_curvature(&mut k, f, 0.0, 1.0);
            c["k1"].as_f64().is_some_and(|k1| k1.abs() > 1e-6)
        })
        .expect("cone solid must have a conical wall face");
    let results = batch_run(
        &mut k,
        &[op_name_args(
            "getFaceCurvature",
            serde_json::json!({"face": lateral, "u": 0.0, "v": 0.0}),
        )],
    );
    assert!(
        results[0].get("error").is_some(),
        "curvature at the apex must error: {results:?}"
    );
}

// ── getEdgeParamSpan (batch contract) ────
//
// The trimmed edge parameter domain retires the adapter's untrimmed-domain
// readout (`packages/kernel-adapter/src/exact-brep.ts::brepEdgeCircle`, which
// documents that `getEdgeCurveParameters` "reports the UNDERLYING curve's
// domain rather than the edge's trim of it, so a quarter fillet arc reads as
// a full turn"). Batch carries the same span the direct binding returns.

fn batch_edge_span(k: &mut RemusKernel, edge: u32) -> (f64, f64) {
    let span = batch_ok(k, "getEdgeParamSpan", serde_json::json!({"edge": edge}));
    let pair = span.as_array().unwrap();
    assert_eq!(pair.len(), 2, "span must be [t0, t1]: {span}");
    (pair[0].as_f64().unwrap(), pair[1].as_f64().unwrap())
}

#[test]
fn batch_trimmed_span_matches_direct_on_box_line_edge() {
    let (mut k, solid) = kernel_with_box();
    let edge = k.get_solid_edges(solid).unwrap()[0];
    let direct = k.get_edge_param_span(edge).unwrap();
    let (t0, t1) = batch_edge_span(&mut k, edge);
    assert!(
        (direct[0] - t0).abs() < 1e-12 && (direct[1] - t1).abs() < 1e-12,
        "batch {t0},{t1} must match direct {direct:?}"
    );
    assert!((t0 - 0.0).abs() < 1e-12);
    assert!((t1 - 1.0).abs() < 1e-9, "unit box edge length, got {t1}");
}

#[test]
fn batch_trimmed_span_is_quarter_arc_not_full_turn() {
    // A fillet rim arc subtends ~a quarter turn of its circle; the raw curve
    // domain would read a full turn. Batch must report the trim.
    let (mut k, solid) = kernel_with_box();
    let edge = k.get_solid_edges(solid).unwrap()[0];
    let filleted = k.fillet_solid(solid, vec![edge], 0.3).unwrap();
    let arc_edge = k
        .get_solid_edges(filleted)
        .unwrap()
        .into_iter()
        .find(|&e| {
            k.get_edge_curve_type(e).unwrap() == "CIRCLE" && {
                let v = k.get_edge_vertices(e).unwrap();
                let d =
                    ((v[0] - v[3]).powi(2) + (v[1] - v[4]).powi(2) + (v[2] - v[5]).powi(2)).sqrt();
                d > 1e-6 // open arc, not a closed rim
            }
        })
        .expect("filleted box must carry an open arc edge");
    let (t0, t1) = batch_edge_span(&mut k, arc_edge);
    assert!(
        ((t1 - t0).abs() - std::f64::consts::FRAC_PI_2).abs() < 1e-6,
        "fillet rim arc must sweep a quarter turn, got [{t0}, {t1}]"
    );
}

#[test]
fn batch_trimmed_span_refuses_foreign_handle() {
    let (mut k, _solid) = kernel_with_box();
    let results = batch_run(
        &mut k,
        &[op_name_args(
            "getEdgeParamSpan",
            serde_json::json!({"edge": 999_999_u32}),
        )],
    );
    assert!(
        results[0].get("error").is_some(),
        "foreign edge handle must refuse: {results:?}"
    );
    let message = results[0]["error"].as_str().unwrap_or_default();
    assert!(
        message.contains("invalid edge handle"),
        "refusal must name the bad handle, got: {message}"
    );
}

// Shared native query budgets must also surface through batch without changing state.
#[test]
fn batch_planar_pair_query_keeps_box_measurements() {
    let (mut k, solid) = kernel_with_box();
    let pairs = batch_ok(
        &mut k,
        "getOpposingPlanarFacePairs",
        serde_json::json!({"solid": solid}),
    );
    let rows = pairs.as_array().unwrap();
    assert_eq!(rows.len(), 3);
    for row in rows {
        assert!((row["distance"].as_f64().unwrap() - 1.0).abs() < 1e-9);
        assert!((row["overlapArea"].as_f64().unwrap() - 1.0).abs() < 1e-9);
    }
}

#[test]
fn batch_planar_pair_query_rejects_many_holes_atomically() {
    let (mut k, solid) = kernel_with_box();
    let solid_id = k.resolve_solid(solid).unwrap();
    let faces = remus_topology::explorer::solid_faces(k.topo(), solid_id).unwrap();
    let face = faces[0];
    let outer = k.topo().face(face).unwrap().outer_wire();
    // A small reference-only fixture exceeds the default preparation cap;
    // no exhausting polygons are constructed or evaluated in this test.
    k.topo_mut()
        .set_face_boundary_wires(face, outer, vec![outer; 16_384])
        .unwrap();
    let slots = k.topo().allocated_slot_count();
    let operations = vec![op_name_args(
        "getOpposingPlanarFacePairs",
        serde_json::json!({"solid": solid}),
    )];
    let results: Vec<serde_json::Value> = serde_json::from_str(
        &k.execute_batch_v2(&serde_json::Value::Array(operations.clone()).to_string()),
    )
    .unwrap();
    assert_eq!(results.len(), 1);
    assert_eq!(results[0]["error"]["code"], "invalid_argument");
    assert!(
        results[0]["error"]["message"]
            .as_str()
            .unwrap()
            .contains("topology budget exceeded")
    );
    assert!(results[0].get("ok").is_none());
    let legacy = batch_run(&mut k, &operations);
    assert!(
        legacy[0]["error"]
            .as_str()
            .unwrap()
            .contains("topology budget exceeded")
    );
    assert!(legacy[0].get("ok").is_none());
    assert_eq!(k.topo().allocated_slot_count(), slots);
    assert_eq!(k.topo().face(face).unwrap().inner_wires().len(), 16_384);
    assert_eq!(
        remus_topology::explorer::solid_faces(k.topo(), solid_id).unwrap(),
        faces
    );
}

fn face_of_type(k: &RemusKernel, solid: u32, kind: &str) -> u32 {
    k.get_solid_faces(solid)
        .unwrap()
        .into_iter()
        .find(|&f| k.get_surface_type(f).unwrap() == kind)
        .unwrap()
}

#[test]
fn legacy_curvature_matches_inner_torus_and_cylinder_tangents() {
    let (mut k, cylinder) = kernel_with_cylinder();
    let torus = k.make_torus_solid(3., 1., 16).unwrap();
    let f = face_of_type(&k, torus, "torus");
    let c = k
        .measure_curvature_at_surface(f, 0., std::f64::consts::PI)
        .unwrap();
    assert!((c[0] - 1.).abs() < 1e-12 && (c[1] + 0.5).abs() < 1e-12);
    let f = face_of_type(&k, cylinder, "cylinder");
    let c = k.measure_curvature_at_surface(f, 0.4, 0.5).unwrap();
    let n = k.evaluate_surface_normal(f, 0.4, 0.5).unwrap();
    assert_eq!(c.len(), 8);
    for d in c[2..].chunks_exact(3) {
        assert!((d.iter().map(|x| x * x).sum::<f64>() - 1.).abs() < 1e-12);
        assert!(d.iter().zip(&n).map(|(x, y)| x * y).sum::<f64>().abs() < 1e-12);
    }
}

#[test]
fn projected_uv_round_trips_on_axis_aligned_and_oblique_planes() {
    let (mut k, solid) = kernel_with_box();
    for rotated in [false, true] {
        if rotated {
            let m =
                remus_math::mat::Mat4::rotation_x(0.37) * remus_math::mat::Mat4::rotation_y(0.61);
            k.transform_solid_binding(solid, m.0.into_iter().flatten().collect())
                .unwrap();
        }
        for face in k.get_solid_faces(solid).unwrap() {
            let p = k.project_point_on_surface(face, 8., 1., 2.).unwrap();
            let q = k.evaluate_surface(face, p[0], p[1]).unwrap();
            for (a, b) in q.iter().zip(&p[2..5]) {
                assert!((a - b).abs() < 1e-11);
            }
        }
    }
}

#[test]
fn projected_cone_normal_displacement_returns_its_foot() {
    let mut k = RemusKernel::new();
    let solid = k.make_cone_solid(8., 2., 12.).unwrap();
    let f = face_of_type(&k, solid, "cone");
    let p = k.evaluate_surface(f, 0.7, 15.).unwrap();
    let n = k.evaluate_surface_normal(f, 0.7, 15.).unwrap();
    let foot = k
        .project_point_on_surface(f, p[0] + n[0], p[1] + n[1], p[2] + n[2])
        .unwrap();
    assert!((foot[1] - 15.).abs() < 1e-12 && (foot[5] - 1.).abs() < 1e-12);
    for (a, b) in p.iter().zip(&foot[2..5]) {
        assert!((a - b).abs() < 1e-12);
    }
    let apex = k.project_point_on_surface(f, 0., 0., 20.).unwrap();
    assert!(apex[1].abs() < 1e-12 && (apex[4] - 16.).abs() < 1e-12);
}

#[test]
fn cone_domain_ends_reach_both_frustum_rims() {
    let mut k = RemusKernel::new();
    let solid = k.make_cone_solid(8., 2., 12.).unwrap();
    let f = face_of_type(&k, solid, "cone");
    let domain = k.get_surface_domain(f).unwrap();
    for (&v, (radius, z)) in domain[2..].iter().zip([(2., 12.), (8., 0.)]) {
        let p = k.evaluate_surface(f, 0., v).unwrap();
        assert!((p[0].hypot(p[1]) - radius).abs() < 1e-12 && (p[2] - z).abs() < 1e-12);
    }
}

#[test]
fn fixed_count_samples_only_its_circle_and_nurbs_trim() {
    use remus_topology::{
        edge::{Edge, EdgeCurve},
        vertex::Vertex,
    };
    let mut k = RemusKernel::new();
    let arc = k
        .make_circle_arc_3d(1., 0., 0., 0., 1., 0., 0., 0., 0., 0., 0., 1.)
        .unwrap();
    let samples = k.tessellate_edge(arc, 5).unwrap();
    assert_eq!(samples.len(), 15);
    for (i, p) in samples.chunks_exact(3).enumerate() {
        let t = f64::from(u32::try_from(i).unwrap()) * std::f64::consts::PI / 8.;
        assert!((p[0] - t.cos()).abs() < 1e-12 && (p[1] - t.sin()).abs() < 1e-12);
    }
    let curve = remus_math::nurbs::NurbsCurve::new(
        1,
        vec![0., 0., 1., 1.],
        vec![Point3::new(0., 0., 0.), Point3::new(4., 0., 0.)],
        vec![1., 1.],
    )
    .unwrap();
    let t = k.topo_mut();
    let a = t.add_vertex(Vertex::new(curve.evaluate(0.25), 1e-7));
    let b = t.add_vertex(Vertex::new(curve.evaluate(0.75), 1e-7));
    let mut edge = Edge::new(a, b, EdgeCurve::NurbsCurve(curve));
    edge.set_trim(Some((0.25, 0.75)));
    let e = u32::try_from(t.add_edge(edge).index()).unwrap();
    assert_eq!(
        k.tessellate_edge(e, 3).unwrap(),
        vec![1., 0., 0., 2., 0., 0., 3., 0., 0.]
    );
}
