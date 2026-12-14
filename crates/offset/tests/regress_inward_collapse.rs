//! #2292. Rebuilt faces can all wind correctly after opposite sides cross.
//! Exercise the native default directly, without the operations preflight.
#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::f64::consts::PI;

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_offset::{
    OffsetError, OffsetOptions, RefusalKind, offset_solid, offset_solid_with_face_map,
};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cone, make_cylinder};
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::{Topology, solid::SolidId};

fn placements() -> impl Iterator<Item = (f64, Mat4)> {
    [1e-3, 1e-2, 1.0, 1e3].into_iter().flat_map(|s| {
        let moved = Mat4::translation(300.0 * s, 100.0 * s, -400.0 * s);
        [
            (s, Mat4::identity()),
            (s, moved * Mat4::rotation_x(0.7) * Mat4::rotation_z(-1.1)),
        ]
    })
}

/// Both routes must refuse before allocating even a retired handle, without
/// changing any source geometry, liveness, attributes or journal state.
fn refuse(topo: &mut Topology, solid: SolidId, d: f64, slab: bool) {
    refuse_with(topo, solid, d, slab, &OffsetOptions::default());
}

fn run(
    topo: &mut Topology,
    solid: SolidId,
    d: f64,
    options: OffsetOptions,
    mapped: bool,
) -> Result<SolidId, OffsetError> {
    if mapped {
        offset_solid_with_face_map(topo, solid, d, options).map(|r| r.solid)
    } else {
        offset_solid(topo, solid, d, options)
    }
}

fn refuse_with(topo: &mut Topology, solid: SolidId, d: f64, slab: bool, options: &OffsetOptions) {
    let before = format!("{:?}", topo.to_image());
    for mapped in [false, true] {
        let result = run(topo, solid, d, options.clone(), mapped);
        let err = result.expect_err("inward collapse must refuse");
        let typed = if slab {
            matches!(err, OffsetError::CollapsedSolid)
        } else {
            matches!(err, OffsetError::TopologyChange { edge: Some(_), .. })
        };
        assert!(typed, "d={d}, mapped={mapped}: {err:?}");
        assert_eq!(err.refusal_kind(), RefusalKind::Limit);
        assert_eq!(format!("{:?}", topo.to_image()), before);
    }
}

fn check_material(
    topo: &Topology,
    result: SolidId,
    scale: f64,
    placement: Mat4,
    volume: f64,
    inside: [f64; 3],
    outside: &[[f64; 3]],
) {
    let report = validate_solid(topo, result).unwrap();
    assert!(report.is_valid(), "{report:?}");
    let expected = volume * scale.powi(3);
    let got = solid_volume(topo, result, 1e-5 * scale).unwrap();
    assert!(
        (got - expected).abs() < 1e-8 * expected,
        "{got} vs {expected}"
    );
    let mesh = tessellate_solid(topo, result, 1e-3 * scale).unwrap();
    assert!(!mesh.indices.is_empty());
    assert_eq!(boundary_edge_count(&mesh), 0);
    assert_eq!(non_manifold_edge_count(&mesh), 0);

    let probe = |[x, y, z]: [f64; 3]| {
        let p = placement.mul_point(Point3::new(x * scale, y * scale, z * scale));
        classify_point(topo, result, p, &ClassifyOptions::default()).unwrap()
    };
    assert_eq!(probe(inside), PointClassification::Inside);
    for &p in outside {
        assert_eq!(probe(p), PointClassification::Outside, "{p:?} at {scale}");
    }
}

#[test]
fn caps_must_stay_in_order() {
    for (s, placement) in placements() {
        for (bottom, top, height, past) in [
            (10.0_f64, 10.0_f64, 10.0, &[5.5, 6.0, 9.0][..]),
            (5.0, 3.0, 2.0, &[1.5][..]),
        ] {
            let mut topo = Topology::new();
            let solid = if (bottom - top).abs() < f64::EPSILON {
                make_cylinder(&mut topo, bottom * s, height * s).unwrap()
            } else {
                make_cone(&mut topo, bottom * s, top * s, height * s).unwrap()
            };
            transform_solid(&mut topo, solid, &placement).unwrap();
            let mid = height / 2.0;
            refuse(&mut topo, solid, -mid * s, true);
            for &d in past {
                refuse(&mut topo, solid, -d * s, true);
            }
            // The wall contracts by d / cos(angle) at a fixed height.
            // The two caps cut it at mid ± 0.01.
            let d = mid - 0.01;
            let result = offset_solid(&mut topo, solid, -d * s, OffsetOptions::default()).unwrap();
            let slope = (bottom - top) / height;
            let r = bottom.midpoint(top) - d * slope.hypot(1.0);
            let (a, b) = (r + 0.01 * slope, r - 0.01 * slope);
            let volume = PI * 0.02 * (a * a + a * b + b * b) / 3.0;
            check_material(
                &topo,
                result,
                s,
                placement,
                volume,
                [r - 0.02, 0.0, mid],
                &[
                    [r + 0.02, 0.0, mid],
                    [0.0, 0.0, mid - 0.02],
                    [0.0, 0.0, mid + 0.02],
                ],
            );
        }
    }
}

#[test]
fn boxes_can_collapse_along_one_two_or_three_axes() {
    for (s, placement) in placements() {
        for (y, z) in [(3.0, 3.0), (1.0, 3.0), (1.0, 1.0)] {
            let mut topo = Topology::new();
            let solid = make_box(&mut topo, s, y * s, z * s).unwrap();
            transform_solid(&mut topo, solid, &placement).unwrap();
            for d in [0.5, 0.51, 0.9] {
                refuse(&mut topo, solid, -d * s, true);
            }
            let result =
                offset_solid(&mut topo, solid, -0.49 * s, OffsetOptions::default()).unwrap();
            check_material(
                &topo,
                result,
                s,
                placement,
                0.02 * (y - 0.98) * (z - 0.98),
                [0.5, y / 2.0, z / 2.0],
                &[[0.48, y / 2.0, z / 2.0], [0.52, y / 2.0, z / 2.0]],
            );
        }
    }
}

/// A source-relative allowance of 1e-12 would refuse this 2^-15 slab,
/// even though its thickness exceeds 300 linear tolerances (#2291).
#[test]
fn a_large_box_can_leave_a_thin_slab_with_detection_off() {
    let mut topo = Topology::new();
    let width = 2f64.powi(26);
    let side = width + 1.0;
    let solid = make_box(&mut topo, width, side, side).unwrap();
    let placement = Mat4::translation(-width / 2.0, -side / 2.0, -side / 2.0);
    transform_solid(&mut topo, solid, &placement).unwrap();
    let thin = 2f64.powi(-15);
    let result = offset_solid(
        &mut topo,
        solid,
        (thin - width) / 2.0,
        OffsetOptions::default(),
    )
    .unwrap();
    let wide = 1.0 + thin;
    let bounds = remus_operations::measure::solid_bounding_box(&topo, result).unwrap();
    let span = bounds.max - bounds.min;
    assert!((span - Vec3::new(thin, wide, wide)).length() < 1e-9);
    check_material(
        &topo,
        result,
        1.0,
        Mat4::identity(),
        thin * wide * wide,
        [0.0, 0.0, 0.0],
        &[[-thin, 0.0, 0.0], [thin, 0.0, 0.0]],
    );
}

fn prism(topo: &mut Topology, scale: f64, profile: &[[f64; 2]]) -> SolidId {
    let points: Vec<_> = profile
        .iter()
        .map(|p| Point3::new(p[0] * scale, p[1] * scale, 0.0))
        .collect();
    let face =
        remus_topology::builder::make_planar_face(topo, &points, 1e-7 * scale.min(1.0)).unwrap();
    remus_operations::extrude::extrude(topo, face, Vec3::new(0.0, 0.0, 1.0), 3.0 * scale).unwrap()
}

#[test]
fn triangular_prism_empties_before_its_slab_closes() {
    for (s, placement) in placements() {
        let mut topo = Topology::new();
        let r = 3f64.sqrt() / 6.0;
        let solid = prism(&mut topo, s, &[[0.0, 0.0], [1.0, 0.0], [0.5, 3.0 * r]]);
        transform_solid(&mut topo, solid, &placement).unwrap();
        for d in [r, 0.3, 0.4] {
            refuse(&mut topo, solid, -d * s, false);
        }
        let d = r - 0.01;
        let result = offset_solid(&mut topo, solid, -d * s, OffsetOptions::default()).unwrap();
        // A similar triangle with inradius 0.01.
        check_material(
            &topo,
            result,
            s,
            placement,
            3.0 * 3f64.sqrt() * 0.01_f64.powi(2) * (3.0 - 2.0 * d),
            [0.5, r, 1.5],
            &[[0.5, r - 0.02, 1.5], [0.5, r + 0.03, 1.5]],
        );
    }
}

#[test]
fn a_vanishing_chamfer_changes_topology_without_emptying_the_body() {
    for (s, placement) in placements() {
        let mut topo = Topology::new();
        let solid = prism(
            &mut topo,
            s,
            &[[0.0, 0.0], [3.0, 0.0], [3.0, 2.75], [2.75, 3.0], [0.0, 3.0]],
        );
        transform_solid(&mut topo, solid, &placement).unwrap();
        // x+y = 5.75 - sqrt(2)*d reaches x=y=3-d.
        for d in [0.25 / (2.0 - 2f64.sqrt()), 0.45, 0.6] {
            refuse(&mut topo, solid, -d * s, false);
        }
    }
}

fn bipyramid(topo: &mut Topology) -> SolidId {
    use remus_topology::{
        edge::{Edge, EdgeCurve},
        shell::Shell,
        solid::Solid,
        vertex::Vertex,
        wire::{OrientedEdge, Wire},
    };
    let h = 3f64.sqrt() / 2.0;
    let vertices = [
        [1.0, 0.0, 0.0],
        [-0.5, h, 0.0],
        [-0.5, -h, 0.0],
        [0.0, 0.0, 1.0],
        [0.0, 0.0, -1.0],
    ]
    .map(|[x, y, z]| topo.add_vertex(Vertex::new(Point3::new(x, y, z), 1e-7)));
    let mut edges = std::collections::BTreeMap::new();
    let mut faces = Vec::new();
    for [i, j, k] in [
        [0, 1, 3],
        [1, 2, 3],
        [2, 0, 3],
        [1, 0, 4],
        [2, 1, 4],
        [0, 2, 4],
    ] {
        let wire = [(i, j), (j, k), (k, i)]
            .into_iter()
            .map(|(a, b): (usize, usize)| {
                let pair = (a.min(b), a.max(b));
                let id = edges.entry(pair).or_insert_with(|| {
                    topo.add_edge(Edge::new(
                        vertices[pair.0],
                        vertices[pair.1],
                        EdgeCurve::Line,
                    ))
                });
                OrientedEdge::new(*id, a < b)
            })
            .collect();
        let wire = topo.add_wire(Wire::new(wire, true).unwrap());
        faces.push(remus_topology::builder::make_planar_face_from_wire(topo, wire).unwrap());
    }
    let shell = topo.add_shell(Shell::new(faces).unwrap());
    topo.add_solid(Solid::new(shell, vec![]))
}

fn oblique(topo: &mut Topology) -> SolidId {
    use remus_topology::{edge::EdgeCurve, face::FaceSurface};
    let solid = make_cylinder(topo, 3.0, 2.0 * 2f64.sqrt()).unwrap();
    let n = Vec3::new(0.0, 1.0, 1.0).normalize().unwrap();
    for face in remus_topology::explorer::solid_faces(topo, solid).unwrap() {
        let FaceSurface::Plane { normal, .. } = topo.face(face).unwrap().surface() else {
            continue;
        };
        let sign = normal.z().signum();
        let d = 101.0 + sign;
        let center = Point3::new(0.0, 0.0, d * 2f64.sqrt());
        topo.face_mut(face)
            .unwrap()
            .set_surface(FaceSurface::Plane {
                normal: n * sign,
                d: d * sign,
            });
        let edge = remus_topology::explorer::face_edges(topo, face).unwrap()[0];
        let rim = remus_math::curves::Ellipse3D::new_with_ref(
            center,
            n,
            3.0 * 2f64.sqrt(),
            3.0,
            Vec3::new(0.0, 1.0, -1.0),
        )
        .unwrap();
        let start = topo.edge(edge).unwrap().start();
        let p = center + Vec3::new(3.0, 0.0, 0.0);
        topo.vertex_mut(start).unwrap().set_point(p);
        let u = rim.project(p);
        let e = topo.edge_mut(edge).unwrap();
        e.set_curve(EdgeCurve::Ellipse(rim));
        e.set_trim(Some((u, u + 2.0 * PI)));
    }
    solid
}

fn tolerant_triangle(topo: &mut Topology) -> SolidId {
    let r = 3f64.sqrt() / 6.0;
    let solid = prism(topo, 1.0, &[[0.0, 0.0], [1.0, 0.0], [0.5, 3.0 * r]]);
    for v in remus_topology::explorer::solid_vertices(topo, solid).unwrap() {
        let v = topo.vertex_mut(v).unwrap();
        let p = v.point();
        let center = Point3::new(0.5, r, p.z());
        v.set_point(p + (center - p) * 0.001);
        v.set_tolerance(0.001).unwrap();
    }
    solid
}

fn shallow(topo: &mut Topology) -> SolidId {
    let points = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1000.0, 0.0, 0.0),
        Point3::new(500.0, 4.0, 0.0),
    ];
    let face = remus_topology::builder::make_planar_face(topo, &points, 1e-7).unwrap();
    remus_operations::extrude::extrude(topo, face, Vec3::new(0.0, 0.0, 1.0), 10.0).unwrap()
}

/// The small end reaches the offset apex before either the other rim or
/// the slab closes. The opposite nappe must never supply its replacement.
#[test]
fn a_frustum_loses_its_small_cap_first() {
    let slope = 0.15_f64;
    let shift = 1.0_f64.hypot(slope);
    let first = 0.5 / (shift - slope);
    let last = 2.0 / (shift + slope);
    for (s, placement) in placements() {
        let mut topo = Topology::new();
        let solid = make_cone(&mut topo, 2.0 * s, 0.5 * s, 10.0 * s).unwrap();
        transform_solid(&mut topo, solid, &placement).unwrap();
        for d in [first, 0.6, last, 2.0] {
            refuse(&mut topo, solid, -d * s, false);
        }
        let d = 0.5;
        let a = 2.0 - d * (shift + slope);
        let b = 0.5 - d * (shift - slope);
        let volume = PI * (10.0 - 2.0 * d) * (a * a + a * b + b * b) / 3.0;
        for mapped in [false, true] {
            let result = run(&mut topo, solid, -d * s, OffsetOptions::default(), mapped).unwrap();
            check_material(
                &topo,
                result,
                s,
                placement,
                volume,
                [0.0, 0.0, 9.4],
                &[[0.0, 0.0, 9.6], [0.2, 0.0, 9.4]],
            );
        }
    }
}

/// z = sqrt(2) * station - y. A ruling spans sqrt(2) times the
/// perpendicular cap spacing, independently of its azimuth.
#[test]
fn oblique_elliptic_caps_cannot_cross() {
    let mut topo = Topology::new();
    let solid = oblique(&mut topo);
    assert!(validate_solid(&topo, solid).unwrap().is_valid());
    for d in [1.0, 1.2] {
        refuse(&mut topo, solid, -d, true);
    }
    let mid = 101.0 * 2f64.sqrt();
    for mapped in [false, true] {
        let result = run(&mut topo, solid, -0.95, OffsetOptions::default(), mapped).unwrap();
        check_material(
            &topo,
            result,
            1.0,
            Mat4::identity(),
            PI * 2.05_f64.powi(2) * 0.1 * 2f64.sqrt(),
            [0.0, 1.0, mid - 1.0],
            &[
                [0.0, 1.0, mid - 1.1],
                [0.0, 1.0, mid - 0.9],
                [2.1, 0.0, mid],
            ],
        );
    }
}

#[test]
fn tolerant_vertices_do_not_shorten_the_plane_intersections() {
    let mut topo = Topology::new();
    let solid = tolerant_triangle(&mut topo);
    assert!(validate_solid(&topo, solid).unwrap().is_valid());
    let r = 3f64.sqrt() / 6.0;
    refuse(&mut topo, solid, -r, false);
    let left = 0.0002;
    let d = r - left;
    for mapped in [false, true] {
        let result = run(&mut topo, solid, -d, OffsetOptions::default(), mapped).unwrap();
        check_material(
            &topo,
            result,
            1.0,
            Mat4::identity(),
            3.0 * 3f64.sqrt() * left * left * (3.0 - 2.0 * d),
            [0.5, r, 1.5],
            &[[0.5, r - 2.0 * left, 1.5], [0.5, r + 3.0 * left, 1.5]],
        );
    }
}

#[test]
fn caller_angular_tolerance_cannot_hide_a_shallow_corner() {
    let mut topo = Topology::new();
    let solid = shallow(&mut topo);
    let mut options = OffsetOptions::default();
    options.tolerance.angular = 0.01;
    // Inradius = area / semiperimeter, just below 1.99998.
    let r = 2000.0 / (500.0 + 500f64.hypot(4.0));
    for d in [r, 1.99998] {
        refuse_with(&mut topo, solid, -d, false, &options);
    }
    let d = 1.99;
    for mapped in [false, true] {
        let result = run(&mut topo, solid, -d, options.clone(), mapped).unwrap();
        check_material(
            &topo,
            result,
            1.0,
            Mat4::identity(),
            2000.0 * (1.0 - d / r).powi(2) * (10.0 - 2.0 * d),
            [500.0, r, 5.0],
            &[[500.0, r - 0.02, 5.0], [500.0, r + 0.02, 5.0]],
        );
    }
}

#[test]
fn a_bipyramid_collapses_at_its_insphere_despite_four_face_corners() {
    let mut topo = Topology::new();
    let solid = bipyramid(&mut topo);
    assert!(validate_solid(&topo, solid).unwrap().is_valid());
    let r = 1.0 / 5f64.sqrt();
    for d in [r, 0.55] {
        refuse(&mut topo, solid, -d, false);
    }
    // All six planes are tangent to the insphere, so the offset is similar.
    let factor = 1.0 - 0.4 / r;
    for mapped in [false, true] {
        let result = run(&mut topo, solid, -0.4, OffsetOptions::default(), mapped).unwrap();
        check_material(
            &topo,
            result,
            1.0,
            Mat4::identity(),
            3f64.sqrt() / 2.0 * factor.powi(3),
            [0.0, 0.0, 0.0],
            &[[0.0, 0.0, 0.12], [0.0, 0.0, -0.12], [-0.06, 0.0, 0.0]],
        );
    }
}

#[test]
fn cylinder_radius_refusal_precedes_slab_collapse() {
    let mut topo = Topology::new();
    let solid = make_cylinder(&mut topo, 1.0, 2.0).unwrap();
    let before = format!("{:?}", topo.to_image());
    for mapped in [false, true] {
        let error = run(&mut topo, solid, -1.5, OffsetOptions::default(), mapped).unwrap_err();
        assert!(
            matches!(
                error, OffsetError::InvalidInput { ref reason } if reason.contains("cylinder offset collapses")
            ),
            "{error:?}"
        );
        assert_eq!(format!("{:?}", topo.to_image()), before);
    }
}

#[test]
fn tolerant_vertices_do_not_narrow_the_cap_spacing() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 1.0, 3.0, 3.0).unwrap();
    for v in remus_topology::explorer::solid_vertices(&topo, solid).unwrap() {
        let v = topo.vertex_mut(v).unwrap();
        let p = v.point();
        v.set_point(p + Vec3::new((0.5 - p.x()) * 0.001, 0.0, 0.0));
        v.set_tolerance(0.001).unwrap();
    }
    assert!(validate_solid(&topo, solid).unwrap().is_valid());
    refuse(&mut topo, solid, -0.5, true);
    for mapped in [false, true] {
        let result = run(&mut topo, solid, -0.4998, OffsetOptions::default(), mapped).unwrap();
        check_material(
            &topo,
            result,
            1.0,
            Mat4::identity(),
            0.0004 * 2.0004_f64.powi(2),
            [0.5, 1.5, 1.5],
            &[[0.4997, 1.5, 1.5], [0.5003, 1.5, 1.5]],
        );
    }
}

fn tilted_cap(topo: &mut Topology, slope: f64, dz: f64) -> SolidId {
    use remus_topology::{edge::EdgeCurve, face::FaceSurface};
    let solid = make_cylinder(topo, 3.0, 2.0).unwrap();
    for face in remus_topology::explorer::solid_faces(topo, solid).unwrap() {
        let FaceSurface::Plane { normal, .. } = topo.face(face).unwrap().surface() else {
            continue;
        };
        if normal.z() <= 0.0 {
            continue;
        }
        let factor = slope.hypot(1.0);
        let normal = Vec3::new(-slope, 0.0, 1.0) * (1.0 / factor);
        topo.face_mut(face)
            .unwrap()
            .set_surface(FaceSurface::Plane {
                normal,
                d: 2.0 / factor,
            });
        let edge = remus_topology::explorer::face_edges(topo, face).unwrap()[0];
        let rim = remus_math::curves::Ellipse3D::new_with_ref(
            Point3::new(0.0, 0.0, 2.0 + dz),
            normal,
            3.0 * factor,
            3.0,
            Vec3::new(1.0, 0.0, slope),
        )
        .unwrap();
        let start = topo.edge(edge).unwrap().start();
        let v = topo.vertex_mut(start).unwrap();
        v.set_point(Point3::new(3.0, 0.0, 2.0 + dz + 3.0 * slope));
        v.set_tolerance(0.001).unwrap();
        let e = topo.edge_mut(edge).unwrap();
        e.set_curve(EdgeCurve::Ellipse(rim));
        e.set_trim(Some((0.0, 2.0 * PI)));
        e.set_tolerance(Some(0.001)).unwrap();
    }
    solid
}

/// The top carrier is z = 2 + slope*x. The stored rim can be slightly
/// above or below that plane, still within its modelling tolerance.
#[test]
fn tilted_cap_spacing_uses_the_carriers_even_with_a_tolerant_rim() {
    let slope = 0.0001_f64;
    let factor = slope.hypot(1.0);
    for dz in [-0.0009, 0.0, 0.0009] {
        let mut topo = Topology::new();
        let solid = tilted_cap(&mut topo, slope, dz);
        assert!(validate_solid(&topo, solid).unwrap().is_valid());
        let shell = topo.solid(solid).unwrap().outer_shell();
        let slab = remus_offset::shell_slab_thickness(&topo, shell)
            .unwrap()
            .unwrap();
        // The narrower of the two face-normal widths is along the tilt.
        assert!(slab >= (2.0 + 3.0 * slope) / factor - 1e-14, "{slab}");

        // At radius 3 - d, the two cap heights differ by
        // 2 - (1 + factor)*d ± slope*(3 - d). The first contact loses
        // a complete rim. At the last contact no volume remains.
        let first = (2.0 - 3.0 * slope) / (1.0 + factor - slope);
        let last = (2.0 + 3.0 * slope) / (1.0 + factor + slope);
        for d in [first, 0.99991, 1.0] {
            refuse(&mut topo, solid, -d, false);
        }
        for d in [last, 1.00011, 1.0002, 1.001] {
            refuse(&mut topo, solid, -d, true);
        }

        let d = 0.9998;
        let radius = 3.0 - d;
        let height = 2.0 - (1.0 + factor) * d;
        assert!(height - slope * radius > 0.00019);
        // The linear part integrates to zero on the centered disk.
        for mapped in [false, true] {
            let result = run(&mut topo, solid, -d, OffsetOptions::default(), mapped).unwrap();
            check_material(
                &topo,
                result,
                1.0,
                Mat4::identity(),
                PI * radius * radius * height,
                [-1.5, 0.0, d + 0.0001],
                &[
                    [-1.5, 0.0, d + 0.0003],
                    [0.0, 0.0, d - 0.0001],
                    [2.1, 0.0, d + 0.0001],
                ],
            );
        }
    }
}

fn tilted_cavity(topo: &mut Topology, slope: f64, dz: f64) -> SolidId {
    let outer = make_box(topo, 20.0, 20.0, 20.0).unwrap();
    transform_solid(topo, outer, &Mat4::translation(-10.0, -10.0, -10.0)).unwrap();
    let hole = tilted_cap(topo, slope, dz);
    let shell = topo.solid(hole).unwrap().outer_shell();
    for face in remus_topology::explorer::solid_faces(topo, hole).unwrap() {
        let face = topo.face_mut(face).unwrap();
        face.set_reversed(!face.is_reversed());
    }
    topo.solid_mut(outer).unwrap().add_inner_shell(shell);
    outer
}

/// The same disk shrinks when a positive offset grows material around it.
/// A cavity cannot keep both whole rims after the first local contact.
#[test]
fn tilted_cavity_predicts_and_refuses_cap_contact_before_reconstruction() {
    use remus_offset::{ShellInterferenceKind, predict_shell_interference};

    let slope = 0.0001_f64;
    let factor = slope.hypot(1.0);
    let first = (2.0 - 3.0 * slope) / (1.0 + factor - slope);
    let last = (2.0 + 3.0 * slope) / (1.0 + factor + slope);
    let linear = OffsetOptions::default().tolerance.linear;
    for dz in [-0.0009, 0.0, 0.0009] {
        let mut topo = Topology::new();
        let solid = tilted_cavity(&mut topo, slope, dz);
        assert!(validate_solid(&topo, solid).unwrap().is_valid());
        let cavity = topo.solid(solid).unwrap().inner_shells()[0];
        let before = format!("{:?}", topo.to_image());
        // First contact, partial crossing, last contact and full collapse.
        for d in [first, 0.99991, 1.0, last, 1.00011] {
            let predicted = predict_shell_interference(&topo, solid, d, linear)
                .unwrap()
                .expect("the two cap rims cannot both survive");
            assert_eq!(predicted.kind, ShellInterferenceKind::CavityCollapse);
            assert_eq!(predicted.shell, cavity.index());
            assert_eq!(predicted.other_shell, None);
            let available = 2.0 - slope * (3.0 - d);
            assert!((predicted.available.unwrap() - available).abs() < 1e-12);
            assert!((predicted.required - (1.0 + factor) * d).abs() < 1e-12);
            for mapped in [false, true] {
                let err = run(&mut topo, solid, d, OffsetOptions::default(), mapped).unwrap_err();
                assert_eq!(err.refusal_kind(), RefusalKind::Limit);
                assert!(
                    matches!(err, OffsetError::ShellInterference(found) if found == predicted),
                    "{err:?}"
                );
                assert_eq!(format!("{:?}", topo.to_image()), before);
            }
        }

        let d = 0.9998;
        assert_eq!(
            predict_shell_interference(&topo, solid, d, linear).unwrap(),
            None
        );
        let height = 2.0 - (1.0 + factor) * d;
        let void = PI * (3.0 - d).powi(2) * height;
        for mapped in [false, true] {
            let result = run(&mut topo, solid, d, OffsetOptions::default(), mapped).unwrap();
            let shells = topo.solid(result).unwrap().inner_shells();
            assert_eq!(shells.len(), 1);
            // Measure the small void directly from its carriers. Taking
            // the difference of two large integrated volumes would hide
            // errors at the scale of the cavity.
            let mut cap_heights = Vec::new();
            let mut radius = None;
            for &id in topo.shell(shells[0]).unwrap().faces() {
                use remus_topology::face::FaceSurface;
                let surface = topo.face(id).unwrap().surface();
                if let FaceSurface::Plane { normal, d } = surface {
                    cap_heights.push(d / normal.z());
                } else if let FaceSurface::Cylinder(wall) = surface {
                    radius = Some(wall.radius());
                }
            }
            assert_eq!(cap_heights.len(), 2);
            let removed = PI * radius.unwrap().powi(2) * (cap_heights[0] - cap_heights[1]).abs();
            assert!((removed - void).abs() < 1e-8 * void, "{removed} vs {void}");
            check_material(
                &topo,
                result,
                1.0,
                Mat4::identity(),
                (20.0 + 2.0 * d).powi(3) - void,
                [-1.5, 0.0, d + 0.0003],
                &[[-1.5, 0.0, d + 0.0001], [1.5, 0.0, d + 0.0003]],
            );
        }
    }
}
