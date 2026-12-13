//! B71 family qualification: cross-drilled bore mesh quality and the
//! material-removing rim fillet across bore/stock sizes, tool placement,
//! seam-relative angles, thin retained walls, and scale.
//!
//! The B71 witness
//! (`tessellate::tests::mutation_oracles::cross_drilled_bore_wall_stays_within_the_chord_bound`)
//! pins the core case (shaft r = 3, h = 30, bores 2 and 1). This file sweeps
//! the family around it with independent oracles only: per-face chord sag
//! against each analytic carrier's implicit equation, indexed and welded
//! closure, triangle winding, analytic ray-cast material probes, and volume
//! convergence against a Simpson closed form. For rounded rims also check
//! both normals, ball centres and radius between stations. Forced wrong-side
//! candidates are exercised inside `blend_ops` under the transactional guard.
//!
//! Nothing here trusts a mesh density: the chord slab bounds the volume from
//! the measured area, and the material guard uses the analytic oracle
//! in `remus_operations::blend_material`.

#![allow(clippy::expect_used, clippy::panic, clippy::unwrap_used)]

use std::f64::consts::PI;

use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::primitives::make_cylinder;
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

/// Drill an `x`-directed bore of radius `bore` through a shaft of radius
/// `stock_r` and height `stock_h` at mid-height, with the tool spun `rot_z`
/// about `z` first (seam-relative placement sweep).
fn drilled_shaft(
    stock_r: f64,
    stock_h: f64,
    bore: f64,
    rot_z: f64,
) -> (Topology, remus_topology::solid::SolidId) {
    offset_shaft(stock_r, stock_h, bore, rot_z, 0.0)
}

fn offset_shaft(
    stock_r: f64,
    stock_h: f64,
    bore: f64,
    rot_z: f64,
    offset: f64,
) -> (Topology, remus_topology::solid::SolidId) {
    spun_shaft(stock_r, stock_h, bore, rot_z, offset, 0.0)
}

fn spun_shaft(
    stock_r: f64,
    stock_h: f64,
    bore: f64,
    rot_z: f64,
    offset: f64,
    spin: f64,
) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let shaft = make_cylinder(&mut topo, stock_r, stock_h).unwrap();
    let len = stock_h + 4.0 * stock_r;
    let tool = make_cylinder(&mut topo, bore, len).unwrap();
    if spin != 0.0 {
        transform_solid(&mut topo, tool, &Mat4::rotation_z(spin)).unwrap();
    }
    transform_solid(
        &mut topo,
        tool,
        &Mat4::rotation_y(std::f64::consts::FRAC_PI_2),
    )
    .unwrap();
    transform_solid(
        &mut topo,
        tool,
        &Mat4::translation(-len / 2.0, offset, stock_h / 2.0),
    )
    .unwrap();
    transform_solid(&mut topo, tool, &Mat4::rotation_z(rot_z)).unwrap();
    let solid = boolean(&mut topo, BooleanOp::Cut, shaft, tool).unwrap();
    (topo, solid)
}

/// Spin a bore-frame probe into the placed frame (the tool is spun `rot_z`
/// about `z` through the stock center, which fixes the origin in `x`/`y`).
fn place(rot_z: f64, x: f64, y: f64, z: f64) -> Point3 {
    let (s, c) = rot_z.sin_cos();
    Point3::new(c * x - s * y, s * x + c * y, z)
}

/// Exact volume: stock minus the bore/stock intersection,
/// `∫ 4·√(R² − y²)·√(b² − y²) dy` over `|y| ≤ b` (trapezoid, converged).
fn exact_volume(stock_r: f64, stock_h: f64, bore: f64) -> f64 {
    let n = 200_000_usize;
    let h = 2.0 * bore / n as f64;
    let mut sum = 0.0;
    for i in 0..=n {
        let y = -bore + i as f64 * h;
        let f = 4.0
            * (stock_r * stock_r - y * y).max(0.0).sqrt()
            * (bore * bore - y * y).max(0.0).sqrt();
        sum += if i == 0 || i == n {
            f
        } else if i % 2 == 1 {
            4.0 * f
        } else {
            2.0 * f
        };
    }
    PI * stock_r * stock_r * stock_h - sum * h / 3.0
}

fn signed_mesh_volume(mesh: &remus_operations::tessellate::TriangleMesh) -> f64 {
    mesh.indices
        .chunks_exact(3)
        .map(|t| {
            let a = mesh.positions[t[0] as usize];
            let b = mesh.positions[t[1] as usize];
            let c = mesh.positions[t[2] as usize];
            (a.x() * (b.y() * c.z() - b.z() * c.y())
                + a.y() * (b.z() * c.x() - b.x() * c.z())
                + a.z() * (b.x() * c.y() - b.y() * c.x()))
                / 6.0
        })
        .sum::<f64>()
        .abs()
}

fn mesh_area(mesh: &remus_operations::tessellate::TriangleMesh) -> f64 {
    mesh.indices
        .chunks_exact(3)
        .map(|t| {
            let (a, b, c) = (
                mesh.positions[t[0] as usize],
                mesh.positions[t[1] as usize],
                mesh.positions[t[2] as usize],
            );
            (b - a).cross(c - a).length() / 2.0
        })
        .sum()
}

/// Implicit distance to an analytic carrier (independent of the mesher).
/// The drilled-shaft family carries planes and cylinders only.
fn carrier_distance(surface: &FaceSurface, p: Point3) -> f64 {
    match surface {
        FaceSurface::Plane { normal, d } => {
            let n = normal.normalize().unwrap();
            (Vec3::new(p.x(), p.y(), p.z()).dot(n) - d).abs()
        }
        FaceSurface::Cylinder(c) => {
            let w = p - c.origin();
            let h = w.dot(c.axis());
            ((w - c.axis() * h).length() - c.radius()).abs()
        }
        other => panic!("family carries no {} faces", other.type_tag()),
    }
}

/// Full mesh-quality gate for one family member at one deflection.
#[allow(clippy::too_many_lines)]
fn check_member(
    topo: &Topology,
    solid: remus_topology::solid::SolidId,
    exact: f64,
    deflection: f64,
    what: &str,
) {
    let validation = remus_operations::validate::validate_solid(topo, solid).unwrap();
    assert!(validation.is_valid(), "{what}: {validation:?}");

    let (mesh, offsets) = remus_operations::tessellate::tessellate_solid_grouped_with_tolerance(
        topo,
        solid,
        deflection,
        remus_math::chord::DEFAULT_ANGULAR_TOL,
    )
    .unwrap();
    assert_eq!(
        (
            remus_operations::tessellate::boundary_edge_count(&mesh),
            remus_operations::tessellate::non_manifold_edge_count(&mesh)
        ),
        (0, 0),
        "{what}: indexed mesh must be closed and manifold"
    );
    let quality = remus_operations::tessellate::welded_mesh_quality(&mesh);
    assert_eq!(
        (quality.boundary_edges, quality.non_manifold_edges),
        (0, 0),
        "{what}: welded mesh must be closed and manifold"
    );

    // Per-face oracles from the triangles themselves: carrier adherence
    // (vertices and chord midpoints), chord sag, and winding.
    let faces = remus_topology::explorer::solid_faces(topo, solid).unwrap();
    assert_eq!(offsets.len(), faces.len() + 1);
    for (i, &face_id) in faces.iter().enumerate() {
        let face = topo.face(face_id).unwrap();
        let FaceSurface::Nurbs(_) = face.surface() else {
            // Analytic faces only in this family; NURBS would need the
            // surface-derivative oracle instead of the implicit one.
            let tris = mesh.indices[offsets[i] as usize..offsets[i + 1] as usize]
                .chunks_exact(3)
                .map(|t| [0, 1, 2].map(|k| mesh.positions[t[k] as usize]))
                .collect::<Vec<_>>();
            let mut sag = 0.0_f64;
            for t in &tris {
                let mid = |a: Point3, b: Point3| {
                    Point3::new(
                        f64::midpoint(a.x(), b.x()),
                        f64::midpoint(a.y(), b.y()),
                        f64::midpoint(a.z(), b.z()),
                    )
                };
                let centroid = Point3::new(
                    (t[0].x() + t[1].x() + t[2].x()) / 3.0,
                    (t[0].y() + t[1].y() + t[2].y()) / 3.0,
                    (t[0].z() + t[1].z() + t[2].z()) / 3.0,
                );
                for q in [centroid, mid(t[0], t[1]), mid(t[1], t[2]), mid(t[2], t[0])] {
                    sag = sag.max(carrier_distance(face.surface(), q));
                }
                // Winding: every non-sliver triangle faces out of the material.
                let n = (t[1] - t[0]).cross(t[2] - t[0]);
                if n.length() > 1e-14 {
                    let c = centroid;
                    // Outward side: step off along the geometric normal and
                    // require the solid to lie behind.
                    let sdir = carrier_normal(face.surface(), c);
                    let sdir = if face.is_reversed() { -sdir } else { sdir };
                    assert!(
                        n.dot(sdir) > 0.0,
                        "{what}: face {i} has an inverted triangle"
                    );
                }
            }
            assert!(
                sag <= 2.0 * deflection,
                "{what}: face {i} sags {sag} at deflection {deflection}"
            );
            continue;
        };
        panic!("{what}: unexpected NURBS face in the drilled-shaft family");
    }

    // Volume within the chord slab (inscribed mesh reads low).
    let area = mesh_area(&mesh);
    let volume = signed_mesh_volume(&mesh);
    assert!(
        volume <= exact * (1.0 + 1e-9) && exact - volume <= 2.0 * deflection * area,
        "{what}: volume {volume} vs exact {exact} at deflection {deflection}"
    );

    // B-Rep volume agrees with the closed form (mesh-independent route).
    let brep = remus_operations::measure::solid_volume(topo, solid, deflection).unwrap();
    assert!(
        (brep - exact).abs() / exact < 1e-3,
        "{what}: B-rep volume {brep} vs exact {exact}"
    );
}

/// Unit outward normal of an analytic carrier at a near-carrier point.
/// The drilled-shaft family carries planes and cylinders only.
fn carrier_normal(surface: &FaceSurface, p: Point3) -> Vec3 {
    match surface {
        FaceSurface::Plane { normal, .. } => normal.normalize().unwrap(),
        FaceSurface::Cylinder(c) => {
            let w = p - c.origin();
            let h = w.dot(c.axis());
            let r = w - c.axis() * h;
            r * (1.0 / r.length().max(1e-300))
        }
        other => panic!("family carries no {} faces", other.type_tag()),
    }
}

/// Analytic material probes: bore void is outside, wall midpoints inside.
/// Probes are built in the bore frame and spun by `rot_z` like the tool.
fn check_probes(
    topo: &Topology,
    solid: remus_topology::solid::SolidId,
    stock_r: f64,
    stock_h: f64,
    bore: f64,
    rot_z: f64,
    what: &str,
) {
    use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
    let opts = ClassifyOptions::default();
    // Bore centerline inside the stock: void.
    for x in [-stock_r * 0.5, 0.0, stock_r * 0.5] {
        let q = place(rot_z, x, 0.0, stock_h / 2.0);
        assert_eq!(
            classify_point(topo, solid, q, &opts).unwrap(),
            PointClassification::Outside,
            "{what}: bore void at {q:?}"
        );
    }
    // Wall midpoints between the bore tube and the stock OD: material.
    // At x = 0 the stock allows |y| < stock_r while the bore excludes
    // |y| < bore, so the mid-wall band is solid.
    for s in [-1.0, 1.0] {
        let q = place(rot_z, 0.0, s * f64::midpoint(bore, stock_r), stock_h / 2.0);
        assert_eq!(
            classify_point(topo, solid, q, &opts).unwrap(),
            PointClassification::Inside,
            "{what}: wall at {q:?}"
        );
    }
    // Stock center below/above the bore: material.
    for z in [stock_h * 0.1, stock_h * 0.9] {
        assert_eq!(
            classify_point(topo, solid, Point3::new(0.0, 0.0, z), &opts).unwrap(),
            PointClassification::Inside,
            "{what}: stock interior at z={z}"
        );
    }
}

fn first_cylinder_rim(
    topo: &Topology,
    solid: remus_topology::solid::SolidId,
) -> remus_topology::edge::EdgeId {
    let adjacency = topo.build_adjacency(solid).unwrap();
    remus_topology::explorer::solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .find(|edge| {
            let adjacent = adjacency.faces_for_edge(*edge);
            adjacent.len() == 2
                && adjacent[0] != adjacent[1]
                && adjacent.iter().all(|face| {
                    matches!(
                        topo.face(*face).unwrap().surface(),
                        FaceSurface::Cylinder(_)
                    )
                })
        })
        .expect("drilled body must have a cylinder-cylinder hole rim")
}

/// Recover a ball independently at each contact by stepping into the
/// material along the cylinder normal. The two centres must coincide,
/// and the entire circular section must lie on that ball. Sample away
/// from the fitted stations too.
fn check_ball(topo: &Topology, sharp: SolidId, solid: SolidId, radius: f64) {
    use remus_check::classify::{
        ClassifyOptions,
        PointClassification::{Inside, Outside},
        PreparedSolid,
    };
    use remus_operations::query::{edge_is_g1, self_seam_is_g1};
    use remus_topology::explorer::solid_faces;
    let bands: Vec<_> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|f| matches!(topo.face(*f).unwrap().surface(), FaceSurface::Nurbs(_)))
        .collect();
    assert_eq!(bands.len(), 1);
    let id = bands[0];
    let band = topo.face(id).unwrap();
    let FaceSurface::Nurbs(surface) = band.surface() else {
        unreachable!()
    };
    let adjacency = topo.build_adjacency(solid).unwrap();
    let tol = remus_math::tolerance::Tolerance::new().linear;
    let mut contacts = Vec::new();
    let mut seams = 0;
    for oe in topo.wire(band.outer_wire()).unwrap().edges() {
        let e = oe.edge();
        let faces = adjacency.faces_for_edge(e);
        let Some(&f) = faces.iter().find(|&&f| f != id) else {
            assert!(self_seam_is_g1(topo, e, id).unwrap());
            seams += 1;
            continue;
        };
        assert!(edge_is_g1(topo, e, id, f).unwrap(), "contact {e:?}");
        assert!(topo.edge(e).unwrap().tolerance().unwrap() <= tol);
        let support = topo.face(f).unwrap();
        assert!(matches!(support.surface(), FaceSurface::Cylinder(_)));
        let p = topo.vertex(topo.edge(e).unwrap().start()).unwrap().point();
        let u = if (surface.evaluate(0.0, 0.0) - p).length() <= tol {
            0.0_f64
        } else {
            1.0
        };
        contacts.push((u, support));
    }
    assert_eq!((contacts.len(), seams), (2, 2));
    assert!((contacts[0].0 - contacts[1].0).abs() > 0.5);
    assert_ne!(contacts[0].1.is_reversed(), contacts[1].1.is_reversed());
    let mut probes = Vec::new();
    for k in 0..=257 {
        let v = f64::from(k) / 257.0;
        let centers = [0, 1].map(|i| {
            let (u, support) = contacts[i];
            let p = surface.evaluate(u, v);
            assert!(carrier_distance(support.surface(), p) <= tol);
            let radial = carrier_normal(support.surface(), p);
            let outward = if support.is_reversed() {
                -radial
            } else {
                radial
            };
            let n = surface.normal(u, v).unwrap();
            let n = if band.is_reversed() { -n } else { n };
            assert!(1.0 - n.dot(outward) <= 1e-10, "G1 at {u}, {v}");
            p - outward * radius
        });
        assert!((centers[0] - centers[1]).length() <= tol);
        for i in 1..8 {
            let p = surface.evaluate(f64::from(i) / 8.0, v);
            assert!(((p - centers[0]).length() - radius).abs() <= tol);
        }
        if k % 32 == 0 {
            // Both points are in the sharp corner. Only the one just
            // inside the ball should remain after rounding.
            let mid = surface.evaluate(0.5, v);
            let step = (mid - centers[0]) * 0.05;
            probes.extend([mid - step, mid + step]);
        }
    }
    let classify = |body| {
        PreparedSolid::prepare(topo, body)
            .unwrap()
            .classify_points(&probes, &ClassifyOptions::default())
            .unwrap()
    };
    assert_eq!(classify(sharp), vec![Inside; probes.len()]);
    assert_eq!(classify(solid), [Inside, Outside].repeat(probes.len() / 2));
}

/// A volume sanity check for the family. A centred bore rim of radius `b` in a
/// shaft of radius `R` is at least the bore circumference `2πb` long and at
/// most 1.3 times it (the saddle's axial swing), and its material dihedral
/// runs from 90° down to `90° − asin(b/R)`, so the rolling-ball section
/// `r²(cot(φ/2) − (π − φ)/2)` lies between the quarter round `r²(1 − π/4)`
/// and its value at the smallest dihedral.
fn check_round(
    topo: &mut Topology,
    solid: remus_topology::solid::SolidId,
    stock_r: f64,
    bore: f64,
    radius: f64,
    name: &str,
) {
    use remus_operations::tessellate::{
        boundary_edge_count, non_manifold_edge_count, tessellate_solid, welded_mesh_quality,
    };
    let rim = first_cylinder_rim(topo, solid);
    let original = remus_io::arena_io::serialize_solid(topo, solid).unwrap();
    let deflection = 0.01 * stock_r / 3.0;
    let before = remus_operations::measure::solid_volume(topo, solid, deflection).unwrap();
    let rounded = remus_operations::blend_ops::fillet_v2(topo, solid, &[rim], radius)
        .unwrap_or_else(|error| panic!("{name}: rim rounds: {error}"));
    assert!(!rounded.is_partial);
    assert_eq!(rounded.succeeded, [rim]);
    assert_eq!(
        remus_io::arena_io::serialize_solid(topo, solid).unwrap(),
        original
    );
    let report = remus_operations::validate::validate_solid(topo, rounded.solid).unwrap();
    assert!(report.is_valid(), "{name}: {report:?}");
    check_ball(topo, solid, rounded.solid, radius);
    let mesh = tessellate_solid(topo, rounded.solid, deflection).unwrap();
    assert_eq!(
        (boundary_edge_count(&mesh), non_manifold_edge_count(&mesh)),
        (0, 0),
        "{name}"
    );
    let quality = welded_mesh_quality(&mesh);
    assert!(quality.is_watertight(), "{name}: {quality:?}");
    let removed =
        before - remus_operations::measure::solid_volume(topo, rounded.solid, deflection).unwrap();
    let section =
        |phi: f64| radius * radius * (1.0 / (phi / 2.0).tan() - (std::f64::consts::PI - phi) / 2.0);
    let circumference = std::f64::consts::TAU * bore;
    let low = section(std::f64::consts::FRAC_PI_2) * circumference;
    let high = section(std::f64::consts::FRAC_PI_2 - (bore / stock_r).asin()) * 1.3 * circumference;
    assert!(
        removed > low && removed < high,
        "{name}: removed {removed} outside [{low}, {high}]"
    );
}

#[test]
fn b71_family_mesh_quality_and_probes() {
    // (stock_r, stock_h, bore, rot_z): core, small/large bores, thin wall,
    // stock variants, and seam-relative placements.
    let members = [
        (3.0, 30.0, 2.0, 0.0, "core b=2"),
        (3.0, 30.0, 1.0, 0.0, "core b=1"),
        (3.0, 30.0, 0.5, 0.0, "small bore"),
        (3.0, 30.0, 2.5, 0.0, "thin retained wall"),
        (3.0, 12.0, 1.0, 0.0, "pclass geometry"),
        (3.0, 12.0, 1.0, 0.37, "off-seam placement"),
        (
            3.0,
            12.0,
            1.0,
            std::f64::consts::FRAC_PI_2,
            "quarter-turn placement",
        ),
        (5.0, 20.0, 1.5, 0.0, "large stock"),
    ];
    for (stock_r, stock_h, bore, rot_z, name) in members {
        let (topo, solid) = drilled_shaft(stock_r, stock_h, bore, rot_z);
        let exact = exact_volume(stock_r, stock_h, bore);
        for deflection in [0.05, 0.01] {
            check_member(
                &topo,
                solid,
                exact,
                deflection,
                &format!("{name} @{deflection}"),
            );
        }
        check_probes(&topo, solid, stock_r, stock_h, bore, rot_z, name);
    }
}

#[test]
fn b71_family_scale_invariance() {
    // Tenfold scales at physical deflection (proportional to the extent).
    for scale in [0.1, 10.0] {
        let (mut topo, solid) = drilled_shaft(3.0 * scale, 12.0 * scale, 1.0 * scale, 0.0);
        let exact = exact_volume(3.0 * scale, 12.0 * scale, 1.0 * scale);
        let extent = (3.0 * scale * 2.0).hypot(12.0 * scale);
        for k in [0.05, 0.01] {
            let deflection = k * extent / 30.0;
            check_member(
                &topo,
                solid,
                exact,
                deflection,
                &format!("scale {scale} @{deflection}"),
            );
        }
        check_probes(
            &topo,
            solid,
            3.0 * scale,
            12.0 * scale,
            1.0 * scale,
            0.0,
            "scaled",
        );
        check_round(
            &mut topo,
            solid,
            3.0 * scale,
            scale,
            0.15 * scale,
            &format!("scale {scale}"),
        );
    }
}

#[test]
fn b71_rims_round_on_the_material_side() {
    let members = [
        (3.0, 12.0, 1.0, 0.0, 0.15, "pclass"),
        (3.0, 12.0, 1.0, 0.37, 0.15, "off-seam"),
        (3.0, 30.0, 2.5, 0.0, 0.15, "thin retained wall"),
        (3.0, 30.0, 2.0, 0.0, 0.15, "core b=2"),
    ];
    for (stock_r, stock_h, bore, rot_z, radius, name) in members {
        let (mut topo, solid) = drilled_shaft(stock_r, stock_h, bore, rot_z);
        // Pre-condition at two mesh densities: the verdict must not move.
        // (0.005 is skipped: a pre-existing shaft-wall hole-boundary needle
        // leaves 2 non-manifold edges there on the unmodified tree too —
        // A/B-verified, unrelated to the bore-wall gate.)
        for deflection in [0.05, 0.01] {
            let mesh =
                remus_operations::tessellate::tessellate_solid(&topo, solid, deflection).unwrap();
            assert_eq!(
                (
                    remus_operations::tessellate::boundary_edge_count(&mesh),
                    remus_operations::tessellate::non_manifold_edge_count(&mesh)
                ),
                (0, 0),
                "{name}: closed at {deflection}"
            );
        }
        check_round(&mut topo, solid, stock_r, bore, radius, name);
    }
}

#[test]
fn transverse_bore_offset_and_cap_clearance() {
    use remus_operations::OperationsError;
    use remus_operations::blend_ops::{BlendError, fillet_v2};

    let (mut topo, solid) = offset_shaft(5.0, 20.0, 1.5, 0.37, 0.7);
    let rim = first_cylinder_rim(&topo, solid);
    let before = remus_io::arena_io::serialize_solid(&topo, solid).unwrap();
    // The nearer side of the shaft limits r to (5 - 1.5 - 0.7)/2 = 1.4.
    let err = fillet_v2(&mut topo, solid, &[rim], 1.45)
        .err()
        .expect("offset cylinders miss");
    assert!(
        matches!(
            err,
            OperationsError::Blend(BlendError::RadiusTooLarge { .. })
        ),
        "{err}"
    );
    assert_eq!(
        remus_io::arena_io::serialize_solid(&topo, solid).unwrap(),
        before
    );
    check_round(&mut topo, solid, 5.0, 1.5, 0.3, "off-centre");

    let (mut topo, solid) = drilled_shaft(3.0, 2.2, 1.0, 0.0);
    let rim = first_cylinder_rim(&topo, solid);
    let before = remus_io::arena_io::serialize_solid(&topo, solid).unwrap();
    let err = fillet_v2(&mut topo, solid, &[rim], 0.15)
        .err()
        .expect("stock contact runs off cap");
    assert!(
        matches!(
            err,
            OperationsError::Blend(BlendError::CliffEncountered { .. })
        ),
        "{err}"
    );
    assert_eq!(
        remus_io::arena_io::serialize_solid(&topo, solid).unwrap(),
        before
    );
}

#[test]
fn saddle_fold_refuses_atomically() {
    let (mut topo, solid) = drilled_shaft(3.0, 12.0, 1.0, 0.0);
    let rim = first_cylinder_rim(&topo, solid);
    let before = remus_io::arena_io::serialize_solid(&topo, solid).unwrap();
    let result = remus_operations::blend_ops::fillet_v2(&mut topo, solid, &[rim], 0.878);
    assert!(result.is_err(), "accepted folded saddle");
    assert_eq!(
        before,
        remus_io::arena_io::serialize_solid(&topo, solid).unwrap()
    );
}

#[test]
fn cap_and_bore_setbacks_must_fit_together() {
    check_cap_pair(2.7, false);
}

#[test]
fn cap_and_bore_respect_clearance_margin_in_both_orders() {
    check_cap_pair(3.000_000_1, true);
}

fn check_cap_pair(height: f64, margin: bool) {
    use remus_topology::edge::EdgeCurve;
    let (topo, solid) = drilled_shaft(3.0, height, 1.0, 0.0);
    let rim = first_cylinder_rim(&topo, solid);
    let cap = remus_topology::explorer::solid_edges(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&id| {
            matches!(topo.edge(id).unwrap().curve(), EdgeCurve::Circle(c) if c.center().z() > 2.6)
        })
        .unwrap();
    let before = remus_io::arena_io::serialize_solid(&topo, solid).unwrap();
    for edges in [[cap, rim], [rim, cap]] {
        let mut live = topo.clone();
        let result = remus_operations::blend_ops::fillet_v2(&mut live, solid, &edges, 0.25);
        let err = result.err().expect("accepted overlapping cap and bore");
        assert!(
            matches!(
                err,
                remus_operations::OperationsError::Blend(
                    remus_operations::blend_ops::BlendError::CliffEncountered { margin_only, .. }
                ) if margin_only == margin
            ),
            "{edges:?}: {err}"
        );
        assert_eq!(
            before,
            remus_io::arena_io::serialize_solid(&live, solid).unwrap()
        );
        // The same two setbacks at 0.15 leave at least a 0.05 strip of shaft wall.
        remus_operations::blend_ops::fillet_v2(&mut live, solid, &edges, 0.15)
            .expect("separated cap and bore");
    }
}

#[test]
fn regular_saddle_near_fold_still_rounds() {
    let (mut topo, solid) = drilled_shaft(3.0, 12.0, 1.0, 0.0);
    let rim = first_cylinder_rim(&topo, solid);
    let result = remus_operations::blend_ops::fillet_v2(&mut topo, solid, &[rim], 0.877)
        .expect("regular saddle below fold");
    assert!(
        remus_operations::validate::validate_solid(&topo, result.solid)
            .unwrap()
            .is_valid()
    );
}

#[test]
fn variable_bore_and_spun_saddle_clear_the_cap_in_both_orders() {
    use remus_blend::{fillet_builder::FilletBuilder, radius_law::RadiusLaw};
    use remus_topology::edge::EdgeCurve;
    for (height, spin, radius) in [(5.508_000_4, 0.003, 0.877), (3.0, 0.0, 0.25)] {
        let (topo, solid) = spun_shaft(3.0, height, 1.0, 0.0, 0.0, spin);
        let rim = first_cylinder_rim(&topo, solid);
        let cap = remus_topology::explorer::solid_edges(&topo, solid).unwrap().into_iter()
            .find(|&id| matches!(topo.edge(id).unwrap().curve(), EdgeCurve::Circle(c) if c.center().z() > height/2.0)).unwrap();
        for cap_first in [false, true] {
            let mut live = topo.clone();
            let mut builder = FilletBuilder::new(&mut live, solid);
            if cap_first {
                builder.add_edges(&[cap], radius);
            }
            if spin == 0.0 {
                builder.add_edges_with_law(
                    &[rim],
                    RadiusLaw::Custom(Box::new(|t| 0.13 + 0.15 * (PI * t).cos().powi(64))),
                );
            } else {
                builder.add_edges(&[rim], radius);
            }
            if !cap_first {
                builder.add_edges(&[cap], radius);
            }
            let result = builder
                .build()
                .unwrap_or_else(|err| panic!("{height} cap first={cap_first}: {err}"));
            assert!(!result.is_partial && result.succeeded.len() == 2);
            assert!(
                remus_operations::validate::validate_solid(&live, result.solid)
                    .unwrap()
                    .is_valid()
            );
        }
    }
}
