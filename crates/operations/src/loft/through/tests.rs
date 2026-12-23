#![allow(clippy::unwrap_used, clippy::expect_used)]

use super::*;
use remus_math::vec::Point3;
use remus_topology::explorer::solid_faces;
use remus_topology::vertex::Vertex;
use std::f64::consts::PI;

const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

fn ring(topo: &mut Topology, c: &Circle3D, cuts: &[f64], reverse: bool) -> WireId {
    let vertices: Vec<_> = cuts
        .iter()
        .map(|&t| topo.add_vertex(Vertex::new(c.evaluate(t), Tolerance::new().linear)))
        .collect();
    let mut edges = Vec::new();
    for (i, &a) in cuts.iter().enumerate() {
        let b = cuts.get(i + 1).copied().unwrap_or(cuts[0] + TAU);
        let mut edge = Edge::new(
            vertices[i],
            vertices[(i + 1) % cuts.len()],
            EdgeCurve::Circle(c.clone()),
        );
        edge.set_trim(Some((a, b)));
        edges.push(OrientedEdge::new(topo.add_edge(edge), !reverse));
    }
    if reverse {
        edges.reverse();
    }
    topo.add_wire(Wire::new(edges, true).unwrap())
}

fn profile(
    topo: &mut Topology,
    center: Point3,
    axis: Vec3,
    radius: f64,
    cuts: &[f64],
    holes: &[(f64, f64)],
) -> FaceId {
    let circle = Circle3D::new(center, axis, radius).unwrap();
    let outer = ring(topo, &circle, cuts, cuts.len() > 1);
    let holes = holes
        .iter()
        .map(|&(x, r)| {
            let hole = Circle3D::new(center + Vec3::new(x, 0.0, 0.0), axis, r).unwrap();
            ring(topo, &hole, cuts, true)
        })
        .collect();
    let plane = FaceSurface::Plane {
        normal: axis,
        d: dot_normal_point(axis, center),
    };
    topo.add_face(Face::new(outer, holes, plane))
}

// Integral of the squared radius. For s = 3t² - 2t³, ∫s = 1/2 and ∫s² = 13/35.
fn volume(a: f64, b: f64, height: f64) -> f64 {
    PI * height * (a * b + (b - a).powi(2) * 13.0 / 35.0)
}

fn check(topo: &Topology, solid: SolidId, expected: f64) {
    let report = crate::validate::validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{report:?}");
    let shell = topo
        .shell(topo.solid(solid).unwrap().outer_shell())
        .unwrap();
    remus_topology::validation::validate_shell_closed(shell, topo).unwrap();
    remus_topology::validation::validate_shell_manifold(shell, topo).unwrap();
    for &face in shell.faces() {
        if matches!(topo.face(face).unwrap().surface(), FaceSurface::Nurbs(_)) {
            assert!(
                remus_check::properties::face_integrator::nurbs_face_is_full_turn_band(topo, face)
                    .unwrap()
            );
        }
    }
    for measured in [
        crate::measure::mass_properties(topo, solid).unwrap().mass,
        crate::measure::solid_volume(topo, solid, 1e-3).unwrap(),
    ] {
        assert!(
            (measured - expected).abs() < expected * 1e-9,
            "{measured} vs {expected}"
        );
    }
    let mesh = crate::tessellate::tessellate_solid(topo, solid, 0.02).unwrap();
    assert!(crate::tessellate::is_watertight(&mesh));
    assert_eq!(crate::tessellate::non_manifold_edge_count(&mesh), 0);
}

fn bands(topo: &Topology, solid: SolidId) -> Vec<&NurbsSurface> {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter_map(|id| match topo.face(id).unwrap().surface() {
            FaceSurface::Nurbs(s) => Some(s),
            _ => None,
        })
        .collect()
}

#[test]
fn tall_band_uses_unit_projection_even_when_the_cap_normal_rounds_high() {
    let mut topo = Topology::new();
    let h = 2.0_f64.powi(28);
    let n = Z * (1. + f64::EPSILON);
    let faces = [0., h].map(|z| profile(&mut topo, Point3::new(0., 0., z), n, 2., &[0.], &[]));
    let solid = loft_through(&mut topo, &faces).unwrap();
    let center = Point3::new(0., 0., h * 0.5);
    for dir in [n, -n, Z] {
        let area = crate::section::solid_section_area(&topo, solid, center, dir).unwrap();
        assert!((area - 4. * PI).abs() < 1e-9);
        let arcs = crate::section::solid_section_curves(&topo, solid, center, dir, 0.002).unwrap();
        assert_eq!(arcs.len(), 1);
        assert!(
            arcs[0]
                .iter()
                .all(|p| p.z().to_bits() == center.z().to_bits())
        );
    }
    let far = Point3::new(0., 0., h * 4.);
    // The shell range proves an exterior miss before evaluating stations.
    assert_eq!(
        crate::section::solid_section_area(&topo, solid, far, n)
            .unwrap()
            .to_bits(),
        0.0_f64.to_bits()
    );
}

#[test]
fn the_supplied_unit_direction_recuts_the_middle_profile() {
    let mut topo = Topology::new();
    let n = Vec3::new(1., 2., 5.).normalize().unwrap();
    // A second normalization changes the direction in stored arithmetic.
    assert_ne!(n, n.normalize().unwrap());
    let p = Point3::new(7., -3., 2.);
    let faces = [(-2., 2.), (0.5, 3.), (4., 1.)]
        .map(|(h, r)| profile(&mut topo, p + n * h, n, r, &[0.], &[]));
    let solid = loft_through(&mut topo, &faces).unwrap();
    check(&topo, solid, volume(2., 3., 2.5) + volume(3., 1., 3.5));
    for dir in [n, -n] {
        let area = crate::section::solid_section_area(&topo, solid, p + n * 0.5, dir).unwrap();
        assert!((area - 9. * PI).abs() < 1e-9);
        let arcs =
            crate::section::solid_section_curves(&topo, solid, p + n * 0.5, dir, 0.001).unwrap();
        assert_eq!(arcs.len(), 1);
        for &q in &arcs[0] {
            let v = q - (p + n * 0.5);
            assert!(v.dot(n).abs() < 1e-10 && (v.length() - 3.).abs() < 1e-10);
        }
    }
}

#[test]
fn tilted_sections_interpolate_without_creases_or_twist() {
    let mut topo = Topology::new();
    let axis = Vec3::new(1.0, 2.0, -2.0).normalize().unwrap();
    let across = Vec3::new(2.0, -1.0, 0.0);
    let p = Point3::new(7.0, -5.0, 2.0);
    let centers = [p, p + axis * 3.0 + across, p + axis * 11.0 - across];
    let radii = [2.0, 4.0, 1.5];
    let sections = [
        profile(&mut topo, centers[0], axis, radii[0], &[1.1], &[]),
        profile(&mut topo, centers[1], axis, radii[1], &[0.7, 1.3, 5.6], &[]),
        profile(&mut topo, centers[2], axis, radii[2], &[-0.2, 3.0], &[]),
    ];
    let solid = loft_through(&mut topo, &sections).unwrap();
    let walls = bands(&topo, solid);
    assert_eq!(walls.len(), 2);
    for j in 0..=32 {
        let v = f64::from(j) / 32.0;
        let direction = (walls[0].evaluate(1.0, v) - p) * (1.0 / radii[0]);
        assert!((direction.length() - 1.0).abs() < 1e-12);
        assert!(direction.dot(axis).abs() < 1e-12);
        for (i, wall) in walls.iter().enumerate() {
            let h = (centers[i + 1] - centers[i]).dot(axis);
            for k in 0..=8 {
                let t = f64::from(k) / 8.0;
                let s = t * t * (3.0 - 2.0 * t);
                let center = centers[i] + (centers[i + 1] - centers[i]) * s + axis * (h * (t - s));
                let r = radii[i] + (radii[i + 1] - radii[i]) * s;
                let point = wall.evaluate(1.0 - t, v);
                assert!((point - (center + direction * r)).length() < 1e-10);
                assert!(wall.normal(1.0 - t, v).unwrap().dot(direction) > 0.0);
            }
            for u in [0.0, 1.0] {
                let derivative = wall.derivatives(u, v, 1)[1][0];
                assert!((derivative + axis * h).length() < 1e-10);
            }
        }
    }
    check(&topo, solid, volume(2.0, 4.0, 3.0) + volume(4.0, 1.5, 8.0));
}

#[cfg(not(target_arch = "wasm32"))]
#[test]
fn varying_circular_sections_include_the_inner_loft_wall() {
    let mut topo = Topology::new();
    let height = 4.0;
    let bore = 0.75;
    let (a, b) = (2.0, 5.0);
    let sections = [(0.0, a), (height, b)].map(|(z, r)| {
        profile(
            &mut topo,
            Point3::new(0., 0., z),
            Z,
            r,
            &[0.2, 2.1, 4.],
            &[(0.0, bore)],
        )
    });
    let solid = loft_through(&mut topo, &sections).unwrap();
    // The meridian follows r(t) = a + (b-a) t² (3-2t). Its speed is
    // symmetric, so the radius averages to (a+b)/2 along the profile.
    // Simpson's rule here is independent of the surface integrator.
    let speed = |t: f64| height.hypot(6. * (b - a) * t * (1. - t));
    let steps = 1024;
    let h = 1. / f64::from(steps);
    let length: f64 = (0..steps)
        .map(|i| {
            let t = f64::from(i) * h;
            (speed(t) + 4. * speed(t + h / 2.) + speed(t + h)) * h / 6.
        })
        .sum();
    let caps = PI * (a * a + b * b - 2. * bore * bore);
    let expected = caps + TAU * bore * height + PI * (a + b) * length;
    let area = crate::measure::solid_area_with_ruled_walls(&topo, solid, 1e-4).unwrap();
    assert!((area - expected).abs() < 1e-8, "{area} vs {expected}");
}

#[cfg(not(target_arch = "wasm32"))]
#[test]
fn equal_circular_sections_have_the_area_of_their_cylinder() {
    let mut topo = Topology::new();
    let axis = Vec3::new(-4., 2., 1.).normalize().unwrap();
    let origin = Point3::new(-3., 4., -5.);
    let (radius, height) = (5., 8.5);
    let sections =
        [0., 2., height].map(|z| profile(&mut topo, origin + axis * z, axis, radius, &[z], &[]));
    let solid = loft_through(&mut topo, &sections).unwrap();
    let expected = TAU * radius * (height + radius);
    let area = crate::measure::solid_area_with_ruled_walls(&topo, solid, 1e-4).unwrap();
    assert!((area - expected).abs() < 1e-8, "{area} vs {expected}");
}

#[test]
fn repeated_sections_are_an_extrusion_even_with_a_rational_rim() {
    let mut topo = Topology::new();
    let mut sections: Vec<_> = [0.0, 1.0, 7.0]
        .into_iter()
        .map(|z| {
            profile(
                &mut topo,
                Point3::new(0.0, 0.0, z),
                Z,
                3.0,
                &[z, z + 0.4, z + 3.5],
                &[],
            )
        })
        .collect();
    let untrimmed = profile(&mut topo, Point3::new(0.0, 0.0, 8.0), Z, 3.0, &[1.7], &[]);
    let wire = topo.face(untrimmed).unwrap().outer_wire();
    let edge = topo.wire(wire).unwrap().edges()[0].edge();
    topo.edge_mut(edge).unwrap().set_trim(None);
    sections.push(untrimmed);
    let c = Circle3D::new(Point3::new(0.0, 0.0, 9.0), Z, 3.0).unwrap();
    let wire = ring(&mut topo, &c, &[0.0], false);
    let edge = topo.wire(wire).unwrap().edges()[0].edge();
    let curve = circle_to_nurbs(&c, 0.0, TAU).unwrap();
    let domain = curve.domain();
    topo.edge_mut(edge)
        .unwrap()
        .set_curve(EdgeCurve::NurbsCurve(curve));
    topo.edge_mut(edge).unwrap().set_trim(Some(domain));
    sections.push(topo.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane { normal: Z, d: 9.0 },
    )));
    let solid = loft_through(&mut topo, &sections).unwrap();
    // One cylinder from the first height to the last, however each rim is cut.
    let mut walls = 0;
    for id in solid_faces(&topo, solid).unwrap() {
        let surface = topo.face(id).unwrap().surface();
        if let FaceSurface::Cylinder(c) = surface {
            walls += 1;
            assert!((c.radius() - 3.0).abs() < 1e-10);
            assert!(c.origin().x().hypot(c.origin().y()) < 1e-10);
            assert!(c.axis().cross(Z).length() < 1e-12);
        } else {
            assert!(matches!(surface, FaceSurface::Plane { .. }), "{surface:?}");
        }
    }
    assert_eq!(walls, 1);
    check(&topo, solid, 81.0 * PI);
}

#[test]
fn holes_follow_projected_overlap_instead_of_wire_order() {
    let mut topo = Topology::new();
    let lower = profile(
        &mut topo,
        Point3::new(0.0, 0.0, 0.0),
        Z,
        8.0,
        &[0.1],
        &[(-3.0, 1.0), (3.0, 2.0)],
    );
    let upper = profile(
        &mut topo,
        Point3::new(0.0, 0.0, 6.0),
        Z,
        7.0,
        &[0.2, 2.4],
        &[(2.5, 1.5), (-3.25, 0.75)],
    );
    let solid = loft_through(&mut topo, &[lower, upper]).unwrap();
    let walls = bands(&topo, solid);
    assert_eq!(walls.len(), 3);
    for (wall, x) in walls[1..].iter().zip([-3.125, 2.75]) {
        let p = wall.evaluate(0.5, 0.0);
        let q = wall.evaluate(0.5, 0.5);
        assert!(((p.x() + q.x()) * 0.5 - x).abs() < 1e-10);
        assert!(wall.normal(0.5, 0.0).unwrap().dot(q - p) > 0.0);
    }
    check(
        &topo,
        solid,
        volume(8.0, 7.0, 6.0) - volume(1.0, 0.75, 6.0) - volume(2.0, 1.5, 6.0),
    );
}

#[test]
fn invalid_stacks_are_refused_before_allocation() {
    let mut topo = Topology::new();
    let mut make = |z, holes: &[(f64, f64)]| {
        profile(&mut topo, Point3::new(0.0, 0.0, z), Z, 8.0, &[0.0], holes)
    };
    let base = make(0.0, &[]);
    let top = make(4.0, &[]);
    let middle = make(3.0, &[]);
    let pair = make(0.0, &[(-2.0, 1.5), (2.0, 1.5)]);
    let ambiguous = make(4.0, &[(0.0, 1.0), (5.0, 1.0)]);
    let outside = make(4.0, &[(-2.0, 1.0), (6.0, 2.1)]);
    let intersecting = make(4.0, &[(-1.0, 1.1), (1.0, 1.1)]);
    let tilted = profile(
        &mut topo,
        Point3::new(0.0, 0.0, 4.0),
        Vec3::new(1.0, 0.0, 0.0),
        3.0,
        &[0.0],
        &[],
    );
    let doubled = profile(&mut topo, Point3::new(0.0, 0.0, 5.0), Z, 3.0, &[0.0], &[]);
    let wire = topo.face(doubled).unwrap().outer_wire();
    let edge = topo.wire(wire).unwrap().edges()[0];
    let twice = topo.add_wire(Wire::new(vec![edge, edge], true).unwrap());
    topo.set_face_boundary_wires(doubled, twice, vec![])
        .unwrap();
    let before = topo.allocated_slot_count();
    assert!(matches!(
        loft_through(&mut topo, &[pair, ambiguous]),
        Err(OperationsError::Unsupported {
            operation: "loft_through",
            ..
        })
    ));
    assert_eq!(topo.allocated_slot_count(), before);
    for ids in [
        &[][..],
        &[base],
        &[base, base],
        &[top, base],
        &[base, top, middle],
        &[pair, top],
        &[pair, outside],
        &[pair, intersecting],
        &[base, tilted],
        &[base, doubled],
    ] {
        assert!(loft_through(&mut topo, ids).is_err(), "{ids:?}");
        assert_eq!(topo.allocated_slot_count(), before);
    }
    assert!(topo.face(base).is_ok());
}

#[test]
fn unresolved_cubic_rolls_back_allocated_rims_and_cap() {
    let mut topo = Topology::new();
    // One unit remains representable, but both inner controls would
    // collapse onto the end rows.
    let z = 2.0_f64.powi(52);
    let ids =
        [z, z + 1.0].map(|h| profile(&mut topo, Point3::new(0.0, 0.0, h), Z, 2.0, &[0.0], &[]));
    let counts = |t: &Topology| {
        [
            t.num_vertices(),
            t.num_edges(),
            t.num_wires(),
            t.num_faces(),
            t.num_shells(),
            t.num_solids(),
            t.num_loops(),
            t.num_coedges(),
        ]
    };
    let before = counts(&topo);
    let slots = topo.allocated_slot_count();
    assert!(matches!(
        loft_through(&mut topo, &ids),
        Err(OperationsError::ExactOnlyUnattainable { .. })
    ));
    assert!(topo.allocated_slot_count() > slots);
    assert_eq!(counts(&topo), before);
    for id in ids {
        remus_topology::validation::validate_face_loops(&topo, id).unwrap();
    }
}

#[test]
fn unsupported_and_malformed_boundaries_never_fall_back_to_facets() {
    let mut topo = Topology::new();
    let base = profile(&mut topo, Point3::new(0.0, 0.0, 0.0), Z, 2.0, &[0.0], &[]);
    let center = Point3::new(0.0, 0.0, 3.0);
    let plane = FaceSurface::Plane { normal: Z, d: 3.0 };
    let polygon = remus_topology::builder::make_polygon_wire(
        &mut topo,
        &[
            center,
            Point3::new(1.0, 0.0, 3.0),
            Point3::new(0.0, 1.0, 3.0),
        ],
        Tolerance::new().linear,
    )
    .unwrap();
    let triangle = topo.add_face(Face::new(polygon, vec![], plane.clone()));
    let damaged = profile(&mut topo, center, Z, 2.0, &[0.0, PI], &[]);
    let wire = topo.face(damaged).unwrap().outer_wire();
    let edge = topo.wire(wire).unwrap().edges()[0].edge();
    topo.edge_mut(edge).unwrap().set_trim(Some((0.0, PI * 0.5)));
    let other = Circle3D::new(center, Z, 2.0).unwrap();
    let arcs = ring(&mut topo, &other, &[0.0, PI], false);
    let arc = topo.wire(arcs).unwrap().edges()[0].edge();
    let backtrack = topo.add_wire(
        Wire::new(
            vec![OrientedEdge::new(arc, true), OrientedEdge::new(arc, false)],
            true,
        )
        .unwrap(),
    );
    let reversed = topo.add_face(Face::new(backtrack, vec![], plane));
    let before = topo.allocated_slot_count();
    for upper in [triangle, damaged, reversed] {
        assert!(loft_through(&mut topo, &[base, upper]).is_err());
        assert_eq!(topo.allocated_slot_count(), before);
    }
}

#[test]
fn tiny_rises_cannot_round_a_tangent_to_a_crease() {
    let mut topo = Topology::new();
    let axis = Vec3::new(0.3, 0.0, 0.91_f64.sqrt());
    let origin = Point3::new(2.0_f64.powi(28) + 32.0, 0.0, 0.0);
    let sections = [0.0, 2e-7, 8e-7].map(|h| Section {
        outer: Circle3D::new(origin + axis * h, axis, 2.0).unwrap(),
        holes: vec![],
    });
    // At this placement the short band's X increment rounds to zero
    // while the longer one spans a full ulp. Check the builder itself,
    // before a downstream solid validation can mask the crease.
    assert!(matches!(
        build(&mut topo, &sections, axis, axis),
        Err(OperationsError::ExactOnlyUnattainable { .. })
    ));
}

#[cfg(not(target_arch = "wasm32"))]
#[test]
fn circular_loft_with_steep_sides_still_measures() {
    let mut topo = Topology::new();
    let sections = [(0., 0.01), (0.1, 100.)]
        .map(|(z, r)| profile(&mut topo, Point3::new(0., 0., z), Z, r, &[0.], &[]));
    let solid = loft_through(&mut topo, &sections).unwrap();
    let area = crate::measure::solid_area_with_ruled_walls(&topo, solid, 1e-10).unwrap();
    let footprint = PI * 100. * 100.;
    assert!(area > 2. * footprint && area < 2. * footprint + TAU * 100. * 0.1);
}
