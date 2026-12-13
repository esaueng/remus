//! Small through-tools must retain their material in long bodies.
#![allow(clippy::unwrap_used)]
use remus_math::{
    context::{FallbackPolicy, OperationContext},
    mat::Mat4,
    vec::Point3,
};
use remus_operations::{
    boolean::{BooleanOp, boolean_with_context},
    classify::{PointClassification, classify_point},
    primitives::make_box,
    transform::transform_solid,
};
use remus_topology::Topology;

#[test]
fn anisotropic_through_tool_preserves_local_material() {
    check_anisotropic_material(false);
}

#[test]
fn anisotropic_world_volume_resolves_small_feature_scale() {
    check_anisotropic_material(true);
}

fn check_anisotropic_material(strict_world_volume: bool) {
    let mut failures = Vec::new();
    for length in [1.0, 1e3, 1e6] {
        for width in [0.1, 0.001] {
            for placed in [false, true] {
                for op in [BooleanOp::Fuse, BooleanOp::Cut, BooleanOp::Intersect] {
                    let mut topo = Topology::new();
                    let blank = make_box(&mut topo, length, 1.0, 1.0).unwrap();
                    let tool = make_box(&mut topo, width, 0.4, 2.0).unwrap();
                    transform_solid(&mut topo, tool, &Mat4::translation(width, 0.3, -0.5)).unwrap();
                    let placement = if placed {
                        Mat4::translation(17.0, -23.0, 31.0) * Mat4::rotation_y(0.37)
                    } else {
                        Mat4::identity()
                    };
                    for solid in [blank, tool] {
                        transform_solid(&mut topo, solid, &placement).unwrap();
                    }
                    let label = format!("{op:?} length={length:e} width={width:e} placed={placed}");
                    let result = boolean_with_context(
                        &mut topo,
                        op,
                        blank,
                        tool,
                        &OperationContext::new().with_fallback(FallbackPolicy::ExactOnly),
                    );
                    let Ok(result) = result else {
                        failures.push(format!("{label}: {result:?}"));
                        continue;
                    };
                    let overlap = width * 0.4;
                    let expected = match op {
                        BooleanOp::Fuse => length + overlap,
                        BooleanOp::Cut => length - overlap,
                        BooleanOp::Intersect => overlap,
                    };
                    let volume =
                        remus_operations::measure::solid_volume(&topo, result.solid, 0.001)
                            .unwrap();
                    let volume_ok = if strict_world_volume || !placed {
                        (volume - expected).abs() / overlap <= 1e-5
                    } else {
                        (volume - expected).abs() <= (expected * 1e-9).max(overlap * 1e-5)
                    };
                    if !volume_ok {
                        failures.push(format!("{label}: volume={volume} expected={expected}"));
                    }
                    for (z, expected_inside) in [
                        (-0.25, matches!(op, BooleanOp::Fuse)),
                        (0.5, !matches!(op, BooleanOp::Cut)),
                        (1.25, matches!(op, BooleanOp::Fuse)),
                    ] {
                        let actual = classify_point(
                            &topo,
                            result.solid,
                            placement.mul_point(Point3::new(1.5 * width, 0.5, z)),
                            0.001,
                            1e-7,
                        )
                        .unwrap();
                        let expected = if expected_inside {
                            PointClassification::Inside
                        } else {
                            PointClassification::Outside
                        };
                        if actual != expected {
                            failures.push(format!("{label}: z={z}: {actual:?} vs {expected:?}"));
                        }
                    }
                    let crop = make_box(&mut topo, 3.0 * width, 1.0, 2.0).unwrap();
                    transform_solid(
                        &mut topo,
                        crop,
                        &(placement * Mat4::translation(0.0, 0.0, -0.5)),
                    )
                    .unwrap();
                    let local = boolean_with_context(
                        &mut topo,
                        BooleanOp::Intersect,
                        result.solid,
                        crop,
                        &OperationContext::new().with_fallback(FallbackPolicy::ExactOnly),
                    );
                    match local {
                        Ok(local) => {
                            let expected_local = match op {
                                BooleanOp::Fuse => 3.0 * width + overlap,
                                BooleanOp::Cut => 3.0 * width - overlap,
                                BooleanOp::Intersect => overlap,
                            };
                            let actual =
                                remus_operations::measure::solid_volume(&topo, local.solid, 0.001)
                                    .unwrap();
                            if (actual - expected_local).abs() / overlap > 1e-5 {
                                failures.push(format!(
                                    "{label}: local volume={actual} expected={expected_local}"
                                ));
                            }
                        }
                        Err(error) => {
                            failures.push(format!("{label}: local material query: {error}"));
                        }
                    }
                    let mesh =
                        remus_operations::tessellate::tessellate_solid(&topo, result.solid, 0.001)
                            .unwrap();
                    let quality = remus_operations::tessellate::welded_mesh_quality(&mesh);
                    if !quality.is_watertight() {
                        failures.push(format!("{label}: mesh {quality:?}"));
                    }
                    let report =
                        remus_operations::validate::validate_solid(&topo, result.solid).unwrap();
                    if !report.is_valid() {
                        failures.push(format!("{label}: {report:?}"));
                    }
                }
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// Isolate measurement from clipping. Check each principal long axis and
/// compare with the dimensions as authored, before any vertex was rounded.
#[test]
fn slender_box_volume_under_independent_rigid_placements() {
    for s in [1e-3, 1.0, 1e3] {
        let shift = Mat4::translation(3.0 * s, -7.0 * s, 5.0 * s);
        let rotation = Mat4::rotation_z(-0.71) * Mat4::rotation_x(0.48) * Mat4::rotation_y(0.29);
        for placement in [Mat4::identity(), shift, rotation, shift * rotation] {
            for [x, y, z] in [[1e6, 1.25, 0.75], [0.75, 1e6, 1.25], [1.25, 0.75, 1e6]] {
                let mut topo = Topology::new();
                let blank = make_box(&mut topo, x * s, y * s, z * s).unwrap();
                transform_solid(&mut topo, blank, &placement).unwrap();
                let actual =
                    remus_operations::measure::solid_volume(&topo, blank, 0.001 * s).unwrap();
                let expected = x * y * z * s.powi(3);
                // Same absolute budget as a 0.001 × 0.4 through-feature.
                assert!(
                    (actual - expected).abs() <= 1e-5 * 0.0004 * s.powi(3),
                    "dims={x},{y},{z} scale={s} placement={placement:?}: {actual} vs {expected}"
                );
            }
        }
    }
}

/// Place an already-cut or fused solid so that the rotated clipping path
/// cannot supply the answer. The two tool protrusions together equal the
/// overlap, and changing the display deflection must preserve that delta.
#[test]
fn placed_feature_volume_tracks_the_cube_of_scale() {
    for (op, sign) in [(BooleanOp::Fuse, 1.0), (BooleanOp::Cut, -1.0)] {
        let mut topo = Topology::new();
        let blank = make_box(&mut topo, 5e5, 2.0, 0.625).unwrap();
        let tool = make_box(&mut topo, 0.002, 0.5, 1.25).unwrap();
        transform_solid(&mut topo, tool, &Mat4::translation(0.183, 0.75, -0.3125)).unwrap();
        let result = boolean_with_context(
            &mut topo,
            op,
            blank,
            tool,
            &OperationContext::new().with_fallback(FallbackPolicy::ExactOnly),
        )
        .unwrap();
        let overlap = 0.002 * 0.5 * 0.625;
        for s in [1e-3, 1.0, 1e3] {
            let mut placed = topo.clone();
            let placement = Mat4::translation(-5.0 * s, 2.0 * s, 3.0 * s)
                * Mat4::rotation_y(-0.64)
                * Mat4::rotation_z(0.8)
                * Mat4::scale(s, s, s);
            transform_solid(&mut placed, result.solid, &placement).unwrap();
            let expected = (5e5 * 2.0 * 0.625 + sign * overlap) * s.powi(3);
            for deflection in [1e-4 * s, 0.1 * s] {
                let volume =
                    remus_operations::measure::solid_volume(&placed, result.solid, deflection)
                        .unwrap();
                assert!(
                    (volume - expected).abs() <= 1e-5 * overlap * s.powi(3),
                    "{op:?} scale={s} deflection={deflection}: {volume} vs {expected}"
                );
            }
        }
    }
}

#[test]
fn ruling_in_coordinate_plane_keeps_small_feature_precision() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 1e6, 1.25, 0.75).unwrap();
    let rotation = Mat4::rotation_z(0.71) * Mat4::rotation_x(0.48);
    transform_solid(&mut topo, solid, &rotation).unwrap();
    let actual = remus_operations::measure::solid_volume(&topo, solid, 0.001).unwrap();
    assert!((actual - 937_500.0).abs() <= 4e-9, "{actual}");
}

#[test]
fn translated_vertex_taper_is_still_resolved() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 1e6, 1.0, 1.0).unwrap();
    transform_solid(&mut topo, solid, &Mat4::translation(0.0, 1024.0, 0.0)).unwrap();
    let delta = 2.0_f64.powi(-40);
    for id in remus_topology::explorer::solid_vertices(&topo, solid).unwrap() {
        let vertex = topo.vertex_mut(id).unwrap();
        let p = vertex.point();
        if p.x() > 0.0 && p.y() > 1024.0 {
            vertex.set_point(p + remus_math::vec::Vec3::new(0.0, delta, 0.0));
        }
    }
    let actual = remus_operations::measure::solid_volume(&topo, solid, 0.001).unwrap();
    assert!(
        (actual - 1e6 * (1.0 + delta / 2.0)).abs() <= 1e-9,
        "{actual}"
    );
}

#[test]
fn constant_coordinate_on_only_one_side_preserves_taper() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 1e6, 1.0, 1.0).unwrap();
    transform_solid(&mut topo, solid, &Mat4::rotation_z(5e-16)).unwrap();
    for id in remus_topology::explorer::solid_vertices(&topo, solid).unwrap() {
        let vertex = topo.vertex_mut(id).unwrap();
        let p = vertex.point();
        if p.x() > 0.5e6 && p.y() > 0.5 {
            vertex.set_point(Point3::new(p.x(), 1.0, p.z()));
        }
    }
    let actual = remus_operations::measure::solid_volume(&topo, solid, 0.001).unwrap();
    // The lower edge rises by 5e-10 while the upper edge stays level.
    let expected = 1e6 * (1.0 - 5e-10 / 2.0);
    assert!((actual - expected).abs() <= 1e-9, "{actual}");
}

#[test]
fn translated_small_axial_component_keeps_small_feature_precision() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 1e6, 1.25, 0.75).unwrap();
    let placement =
        Mat4::translation(0.0, 0.0, 3.0) * Mat4::rotation_z(0.71) * Mat4::rotation_y(1e-8);
    transform_solid(&mut topo, solid, &placement).unwrap();
    let actual = remus_operations::measure::solid_volume(&topo, solid, 0.001).unwrap();
    assert!((actual - 937_500.0).abs() <= 4e-9, "{actual}");
}

#[test]
fn one_spacing_taper_on_translated_sloping_rulings() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 1e6, 1.0, 1.0).unwrap();
    let delta = 1024.0_f64.next_up() - 1024.0;
    let placement = Mat4::translation(0.0, 1024.0, 0.0) * Mat4::rotation_z(4.0 * delta / 1e6);
    transform_solid(&mut topo, solid, &placement).unwrap();
    for id in remus_topology::explorer::solid_vertices(&topo, solid).unwrap() {
        let vertex = topo.vertex_mut(id).unwrap();
        let p = vertex.point();
        if p.x() > 0.5e6 && p.y() > 1024.5 {
            vertex.set_point(Point3::new(p.x(), p.y().next_up(), p.z()));
        }
    }
    let actual = remus_operations::measure::solid_volume(&topo, solid, 0.001).unwrap();
    let expected = 1e6 * (1.0 + delta / 2.0);
    assert!((actual - expected).abs() <= 1e-9, "{actual}");
}

#[test]
fn coherent_opposite_rounding_ties_preserve_rigid_volume() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 1_000_002.0, 1.0, 0.75).unwrap();
    transform_solid(&mut topo, solid, &Mat4::translation(1.0, 0.0, 0.0)).unwrap();
    let delta = 1024.0_f64.next_up() - 1024.0;
    let placement = Mat4::translation(0.0, 1024.0, 0.0)
        * Mat4::rotation_y(0.43)
        * Mat4::rotation_z(delta / 2.0);
    transform_solid(&mut topo, solid, &placement).unwrap();
    let actual = remus_operations::measure::solid_volume(&topo, solid, 0.001).unwrap();
    assert!((actual - 750_001.5).abs() <= 4e-9, "{actual}");
}

#[test]
fn common_shift_changes_oblique_cap_volume() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 1e6, 1.0 / 128.0, 64.0).unwrap();
    let delta = 1024.0_f64.next_up() - 1024.0;
    let shear = 262_144.0;
    let placement = Mat4([
        [1.0, shear, 0.0, 0.0],
        [4.0 * delta / 1e6, 1.0, 0.0, 1024.0],
        [0.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ]);
    transform_solid(&mut topo, solid, &placement).unwrap();
    for id in remus_topology::explorer::solid_vertices(&topo, solid).unwrap() {
        let vertex = topo.vertex_mut(id).unwrap();
        let p = vertex.point();
        if p.x() > 0.5e6 {
            vertex.set_point(Point3::new(p.x(), p.y().next_up(), p.z()));
        }
    }
    // The determinant uses the five-spacing rise of the stored edges.
    let expected = (1e6 - shear * (5.0 * delta)) * (64.0 / 128.0);
    let actual = remus_operations::measure::solid_volume(&topo, solid, 0.001).unwrap();
    assert!((actual - expected).abs() <= 1e-9, "{actual} vs {expected}");
}

#[test]
fn shift_along_oblique_cap_keeps_rigid_precision() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 4_000_002.0, 1.0, 0.5).unwrap();
    let delta = 1024.0_f64.next_up() - 1024.0;
    let mut x_shear = Mat4::translation(1.0, 0.0, 0.0);
    x_shear.0[0][2] = 8.0;
    let mut y_shear = Mat4::identity();
    y_shear.0[1][0] = delta / 2.0;
    transform_solid(&mut topo, solid, &x_shear).unwrap();
    let placement = Mat4::translation(0.0, 1024.0, 0.0) * Mat4::rotation_y(0.71) * y_shear;
    transform_solid(&mut topo, solid, &placement).unwrap();
    // Both shears have unit determinant. The cap contains the Y axis direction.
    let actual = remus_operations::measure::solid_volume(&topo, solid, 0.001).unwrap();
    assert!((actual - 2_000_001.0).abs() <= 4e-9, "{actual}");
}

#[test]
fn oblique_cap_shift_with_axial_component_keeps_determinant() {
    check_axial_shift(16.0, 13);
}

#[test]
fn thin_prism_shift_keeps_determinant() {
    check_axial_shift(0.1, 13);
}

#[test]
fn smaller_prism_shift_keeps_determinant() {
    check_axial_shift(16.0, 12);
}

fn check_axial_shift(width: f64, steps: usize) {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 1_048_576.0, width, 16.0).unwrap();
    let placement = Mat4([
        [0.54, -1.0, 0.0, 0.0],
        [1.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ]);
    transform_solid(&mut topo, solid, &placement).unwrap();
    for id in remus_topology::explorer::solid_vertices(&topo, solid).unwrap() {
        let vertex = topo.vertex_mut(id).unwrap();
        let p = vertex.point();
        if p.y() > 0.0 {
            let x = (0..steps).fold(p.x(), |x, _| x.next_up());
            vertex.set_point(Point3::new(x, p.y(), p.z()));
        }
    }
    // X is in the cap plane, but its projection along the ruling is not.
    // The cap area and its Y separation are unchanged by the X shift.
    let actual = remus_operations::measure::solid_volume(&topo, solid, 0.001).unwrap();
    let expected = 1_048_576.0 * width * 16.0;
    assert!((actual - expected).abs() <= 1e-9, "{actual}");
}

#[test]
fn unequal_oblique_cap_edges_preserve_area() {
    // Unit X sweep, with a transverse map of determinant -2.
    // Crossing the almost parallel cap diagonals loses the short edge.
    for (width, height) in [(4096.0, 1.0 / 32768.0), (1.0 / 32768.0, 4096.0)] {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 4_194_304.0, width, height).unwrap();
        let placement = Mat4([
            [1.0, 0.0, 1.0, 0.0],
            [0.0, 1.0, 1.0, 0.0],
            [0.0, 1.0, -1.0, 0.0],
            [0.0, 0.0, 0.0, 1.0],
        ]);
        transform_solid(&mut topo, solid, &placement).unwrap();
        let actual = remus_operations::measure::solid_volume(&topo, solid, 0.001).unwrap();
        assert!(
            (actual - 1_048_576.0).abs() <= 1e-9,
            "{width} x {height}: {actual}"
        );
    }
}

#[test]
fn oblique_cap_area_components_cancel_in_sweep() {
    let mut topo = Topology::new();
    let length = 2.0_f64.powi(35);
    let solid = make_box(&mut topo, length, 1.0, 1.0).unwrap();
    let shear = 2.0_f64.powi(25);
    let delta = 5.0 * 2.0_f64.powi(-28);
    let placement = Mat4([
        [1.0, shear, -3.0, 0.0],
        [1.0, shear + 2.0, -5.0, 0.0],
        [0.0, 1.0 + delta, 1.0 - 2.0 * delta, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ]);
    transform_solid(&mut topo, solid, &placement).unwrap();
    // Subtracting the first row from the second eliminates the shear.
    let expected = length * (4.0 - 2.0 * delta);
    let actual = remus_operations::measure::solid_volume(&topo, solid, 0.001).unwrap();
    assert!((actual - expected).abs() <= 1e-9, "{actual} vs {expected}");
}
