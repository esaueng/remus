#![allow(clippy::unwrap_used, clippy::expect_used)]

use remus_math::mat::Mat4;
use remus_topology::validation::{
    validate_boundary_authority, validate_shell_closed, validate_shell_manifold,
    validate_solid_pcurve_contracts,
};

use super::*;
use crate::classify::{PointClassification, classify_point};
use crate::measure::{mass_properties, solid_volume};
use crate::transform::transform_solid;

const SINGLE: [f64; 8] = [0., 0., 0., 0., 1., 1., 1., 1.];
const U: [f64; 10] = [0., 0., 0., 0., 0.17, 0.71, 1., 1., 1., 1.];
const V: [f64; 11] = [0., 0., 0., 0., 0.29, 0.46, 0.83, 1., 1., 1., 1.];

fn polynomial(topo: &mut Topology) -> SolidId {
    // The blossom of t³ is abc. Thus h(u,v) = (1+u³)(2+v³)
    // regardless of the positions and number of the interior knots.
    let coefficients = |k: &[f64], offset: f64| {
        k[1..k.len() - 1]
            .windows(3)
            .map(|w| offset + w[0] * w[1] * w[2])
            .collect::<Vec<_>>()
    };
    let ys = coefficients(&V, 2.);
    let heights: Vec<_> = coefficients(&U, 1.)
        .into_iter()
        .map(|x| ys.iter().map(|y| x * y).collect())
        .collect();
    make_height_field(topo, [2., 3.], &U, &V, &heights).unwrap()
}

fn close(actual: f64, expected: f64) {
    assert!((actual - expected).abs() < 1e-10, "{actual} != {expected}");
}

fn check_shell(topo: &Topology, solid: SolidId) {
    let shell = topo
        .shell(topo.solid(solid).unwrap().outer_shell())
        .unwrap();
    assert_eq!(shell.faces().len(), 6);
    validate_shell_closed(shell, topo).unwrap();
    validate_shell_manifold(shell, topo).unwrap();
    validate_boundary_authority(topo).unwrap();
    let report = crate::validate::validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{report:?}");
    let proof = validate_solid_pcurve_contracts(topo, solid, Tolerance::new().linear, 0).unwrap();
    assert_eq!(proof.boundary_uses, 24);
    assert_eq!(proof.validated_uses, 24);
    for (id, edge) in topo.edges().iter() {
        edge.strict_domain().unwrap();
        let uses = topo.pcurves_for_edge(id);
        assert_eq!(uses.len(), 2);
        assert_ne!(uses[0].1, uses[1].1);
    }
}

#[test]
fn flat_height_field_has_box_moments_and_outward_faces() {
    let mut topo = Topology::new();
    let solid =
        make_height_field(&mut topo, [2., 3.], &SINGLE, &SINGLE, &vec![vec![4.; 4]; 4]).unwrap();
    check_shell(&topo, solid);
    let props = mass_properties(&topo, solid).unwrap();
    close(props.mass, 24.);
    close(solid_volume(&topo, solid, 0.01).unwrap(), 24.);
    let center = Point3::new(1., 1.5, 2.);
    close((props.center - center).length(), 0.);
    for (actual, expected) in props.inertia.into_iter().zip([50., 40., 26., 0., 0., 0.]) {
        close(actual, expected);
    }
    for (_, face) in topo.faces().iter() {
        let surface = face.surface();
        let p = match surface {
            FaceSurface::Plane { normal, d } => Point3::new(0., 0., 0.) + *normal * *d,
            FaceSurface::Cone(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Nurbs(_) => surface.evaluate(0.5, 0.5).unwrap(),
        };
        assert!(!face.is_reversed());
        assert!((p - center).dot(surface.normal(0.5, 0.5)) > 0.);
    }
}

#[test]
fn nonuniform_bicubic_moments_and_rigid_placement() {
    let mut topo = Topology::new();
    let solid = polynomial(&mut topo);
    check_shell(&topo, solid);
    // Integral of x^i y^j z^k over the solid is the unit-square
    // integral of 6 (2u)^i (3v)^j h^(k+1)/(k+1), separable in u,v.
    let volume = 135. / 8.;
    let center = Point3::new(28. / 25., 8. / 5., 368. / 245.);
    let inertia = [
        1_768_833. / 60_025.,
        26_711_451. / 1_200_500.,
        9441. / 500.,
        0.,
        81. / 25.,
        10_557. / 3920.,
    ];
    let props = mass_properties(&topo, solid).unwrap();
    close(props.mass, volume);
    close(solid_volume(&topo, solid, 0.01).unwrap(), volume);
    close((props.center - center).length(), 0.);
    for (actual, expected) in props.inertia.into_iter().zip(inertia) {
        close(actual, expected);
    }
    let placement = Mat4::translation(7., -5., 3.) * Mat4::rotation_x(0.61);
    transform_solid(&mut topo, solid, &placement).unwrap();
    check_shell(&topo, solid);
    let moved = mass_properties(&topo, solid).unwrap();
    close(moved.mass, volume);
    close((moved.center - placement.mul_point(center)).length(), 0.);
    close(solid_volume(&topo, solid, 0.01).unwrap(), volume);
}

#[test]
fn nonuniform_graph_and_containment() {
    let mut topo = Topology::new();
    let solid = polynomial(&mut topo);
    let surfaces: Vec<_> = topo
        .faces()
        .iter()
        .filter_map(|(_, f)| match f.surface() {
            FaceSurface::Nurbs(s) => Some(s),
            FaceSurface::Cone(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Plane { .. } => None,
        })
        .collect();
    assert_eq!(surfaces.len(), 1);
    let graph = surfaces[0];
    assert_eq!((graph.degree_u(), graph.degree_v()), (3, 3));
    assert_eq!(graph.knots_u(), U);
    assert_eq!(graph.knots_v(), V);
    for (u, v) in [
        (0., 0.),
        (0.07, 0.21),
        (0.17, 0.46),
        (0.63, 0.74),
        (0.92, 0.94),
        (1., 1.),
    ] {
        let h = (1. + u * u * u) * (2. + v * v * v);
        close(
            (graph.evaluate(u, v) - Point3::new(2. * u, 3. * v, h)).length(),
            0.,
        );
    }
    let classify =
        |x, y, z| classify_point(&topo, solid, Point3::new(x, y, z), 0.01, 1e-7).unwrap();
    let h = (1. + 0.5_f64.powi(3)) * (2. + 0.4_f64.powi(3));
    assert_eq!(classify(1., 1.2, h - 0.01), PointClassification::Inside);
    assert_eq!(classify(1., 1.2, h), PointClassification::OnBoundary);
    assert_eq!(classify(1., 1.2, h + 0.01), PointClassification::Outside);
    assert_eq!(classify(1., 1.2, -0.01), PointClassification::Outside);
    assert_eq!(classify(2.01, 1.2, 1.), PointClassification::Outside);
}

#[test]
fn invalid_data_is_rejected_before_any_allocation() {
    let mut topo = Topology::new();
    let original = polynomial(&mut topo);
    let ticks = topo.mutation_ticks();
    let mut reject = |size, u: &[f64], v: &[f64], heights: &[Vec<f64>]| {
        assert!(matches!(
            make_height_field(&mut topo, size, u, v, heights),
            Err(crate::OperationsError::InvalidInput { .. })
        ));
        assert_eq!(topo.mutation_ticks(), ticks);
    };
    let size = [2., 3.];
    let grid = vec![vec![2.; 4]; 4];
    for bad in [0., -1., Tolerance::new().linear, f64::INFINITY, f64::NAN] {
        reject([bad, 1.], &SINGLE, &SINGLE, &grid);
        reject([1., bad], &SINGLE, &SINGLE, &grid);
        let mut heights = grid.clone();
        heights[2][1] = bad;
        reject(size, &SINGLE, &SINGLE, &heights);
    }
    reject(size, &SINGLE, &SINGLE, &[]);
    reject(size, &SINGLE, &SINGLE, &grid[..3]);
    reject(
        size,
        &SINGLE,
        &SINGLE,
        &[vec![2.; 4], vec![], vec![2.; 4], vec![2.; 4]],
    );
    reject(size, &[], &SINGLE, &grid);
    reject(size, &SINGLE, &U, &grid);
    for (i, bad) in [
        (0, -1.),
        (3, 1e-14),
        (4, 0.),
        (4, -0.1),
        (4, 0.8),
        (5, 1.),
        (5, 1.2),
        (5, f64::NAN),
        (5, f64::INFINITY),
        (6, 1. - 1e-14),
        (9, 2.),
    ] {
        let mut knots = U;
        knots[i] = bad;
        reject(size, &knots, &SINGLE, &vec![vec![1.; 4]; 6]);
        reject(size, &SINGLE, &knots, &vec![vec![1.; 6]; 4]);
    }
    let split = [0., 0., 0., 0., 0.3, 0.3, 0.3, 0.3, 1., 1., 1., 1.];
    reject(size, &split, &SINGLE, &vec![vec![1.; 4]; 8]);
    check_shell(&topo, original);
}

#[test]
fn a_triple_interior_knot_keeps_the_graph_connected() {
    let mut topo = Topology::new();
    let knots = [0., 0., 0., 0., 0.3, 0.3, 0.3, 1., 1., 1., 1.];
    let mut heights = vec![vec![1.; 4]; 7];
    heights[3].fill(2.);
    let solid = make_height_field(&mut topo, [2., 3.], &knots, &SINGLE, &heights).unwrap();
    check_shell(&topo, solid);
    // Cubic Bernstein endpoint basis integrates to one quarter of each span.
    close(mass_properties(&topo, solid).unwrap().mass, 7.5);
}

#[test]
fn unrepresentable_wall_trim_rolls_back_staged_geometry() {
    let mut topo = Topology::new();
    let original = polynomial(&mut topo);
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
            t.num_pcurves(),
        ]
    };
    let before = counts(&topo);
    // A finite corner whose squared edge length overflows. The roof and
    // floor have already been built when the vertical line trim fails.
    let mut heights = vec![vec![1.; 4]; 4];
    heights[0][0] = 1e200;
    assert!(matches!(
        make_height_field(&mut topo, [2., 3.], &SINGLE, &SINGLE, &heights),
        Err(crate::OperationsError::ExactOnlyUnattainable { .. })
    ));
    assert_eq!(counts(&topo), before);
    check_shell(&topo, original);
    close(solid_volume(&topo, original, 0.01).unwrap(), 135. / 8.);
}

#[test]
fn parabolic_roof_area_includes_curved_wall_edges_after_placement() {
    // h(x,y) = 1+x² over [0,3] x [0,2]. In cubic Bernstein form
    // the four coefficients of 1+9u² are 1, 1, 4 and 10.
    let mut topo = Topology::new();
    let heights = [1., 1., 4., 10.].map(|z| vec![z; 4]);
    let s = make_height_field(&mut topo, [3., 2.], &SINGLE, &SINGLE, &heights).unwrap();
    // The floor is 6, the two constant walls total 22 and the
    // other walls total 2 * integral(1+x², x=0..3) = 24.
    let expected = 52. + 3. * 37.0_f64.sqrt() + 6.0_f64.asinh() / 2.;
    for pose in [
        Mat4::translation(0., 0., 0.),
        Mat4::translation(15., -8., 21.) * Mat4::rotation_y(0.48),
    ] {
        transform_solid(&mut topo, s, &pose).unwrap();
        let area = crate::measure::solid_area_with_ruled_walls(&topo, s, 1e-4).unwrap();
        assert!(
            (area - expected).abs() < 1e-8,
            "got {area}, expected {expected}"
        );
    }
}

#[test]
fn steep_parabolic_roof_resolves_the_interior_turning_point() {
    // h = 1000 + 1000(x - 1/2)² on the unit square, also with x and y
    // exchanged. The roof density has a narrow minimum halfway across.
    let profile = [1250., 2750. / 3., 2750. / 3., 1250.];
    let roof = 1_000_001.0_f64.sqrt() / 2. + 1000.0_f64.asinh() / 2000.;
    let expected = 1. + 2. * 1250. + 2. * (1000. + 1000. / 12.) + roof;
    for heights in [
        profile.map(|z| vec![z; 4]),
        [(); 4].map(|()| profile.to_vec()),
    ] {
        let mut topo = Topology::new();
        let s = make_height_field(&mut topo, [1., 1.], &SINGLE, &SINGLE, &heights).unwrap();
        let area = crate::measure::solid_area_with_ruled_walls(&topo, s, 1e-4).unwrap();
        assert!(
            (area - expected).abs() < 1e-7,
            "got {area}, expected {expected}"
        );
    }
}
