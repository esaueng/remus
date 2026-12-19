//! One-sided feature dimensions preserve the original signed operations.
#![allow(clippy::unwrap_used)]

use remus_math::vec::{Point3, Vec3};
use remus_operations::{OperationsError, draft, loft, measure, offset_v2, primitives};
use remus_topology::{Topology, explorer::solid_faces, face::FaceSurface};

#[test]
fn outward_growth_inward_draft_and_tapered_loft_have_explicit_directions() {
    let mut t = Topology::new();
    let block = primitives::make_box(&mut t, 10., 10., 10.).unwrap();
    let faces = solid_faces(&t, block).unwrap();
    let plane = |u: Vec3, level: f64| {
        *faces
            .iter()
            .find(|&&f| {
                matches!(t.face(f).unwrap().surface(), FaceSurface::Plane { normal, d }
                if normal.dot(u).abs() > 0.99 && (d.abs()-level).abs() < 1e-8)
            })
            .unwrap()
    };
    let pull = Vec3::new(0., 0., 1.);
    let side = [plane(Vec3::new(1., 0., 0.), 10.)];
    let base = plane(pull, 0.);
    let top = plane(pull, 10.);
    let origin = Point3::new(0., 0., 0.);
    for bad in [0., -1., f64::NAN, f64::INFINITY] {
        for refused in [
            draft::draft_inward(&mut t, block, &side, pull, origin, bad),
            offset_v2::grow_solid(&mut t, block, bad),
            loft::loft_tapered(&mut t, base, top, bad, 10.),
            loft::loft_tapered(&mut t, base, top, 1., bad),
        ] {
            assert!(matches!(refused, Err(OperationsError::InvalidInput { .. })));
        }
    }
    let post = loft::loft_tapered(&mut t, base, top, 1., 10.).unwrap();
    let narrow = draft::draft_inward(&mut t, block, &side, pull, origin, 0.1).unwrap();
    let rounded = offset_v2::grow_solid(&mut t, block, 1.).unwrap();
    for (solid, expected) in [
        (post, 1000.),
        (narrow, 1000. - 500. * 0.1_f64.tan()),
        (rounded, 1600. + (30. + 4. / 3.) * std::f64::consts::PI),
        (block, 1000.),
    ] {
        let actual = measure::mass_properties(&t, solid).unwrap().mass;
        assert!((actual - expected).abs() < 1e-7, "{actual} vs {expected}");
    }
}

#[test]
fn circular_sections_must_match_both_taper_dimensions() {
    use remus_topology::{
        builder::make_circle_edge,
        face::Face,
        wire::{OrientedEdge, Wire},
    };
    let mut t = Topology::new();
    let normal = Vec3::new(0., 0., 1.);
    let mut disk = |z: f64| {
        let edge = make_circle_edge(&mut t, Point3::new(0., 0., z), normal, 2., 1e-9).unwrap();
        let wire = t.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
        t.add_face(Face::new(wire, vec![], FaceSurface::Plane { normal, d: z }))
    };
    let (a, b) = (disk(0.), disk(10.));
    for (scale, height) in [(0.5, 10.), (1., 5.), (0.5, 5.)] {
        assert!(matches!(
            loft::loft_tapered(&mut t, a, b, scale, height),
            Err(OperationsError::Unsupported { .. })
        ));
    }
    let post = loft::loft_tapered(&mut t, a, b, 1., 10.).unwrap();
    let mass = measure::mass_properties(&t, post).unwrap().mass;
    assert!((mass - 40. * std::f64::consts::PI).abs() < 1e-8);
}

#[test]
fn taper_matches_corners_across_subdivided_sides_and_reversed_winding() {
    use remus_topology::builder::make_planar_face;
    let mut t = Topology::new();
    let a = make_planar_face(
        &mut t,
        &[
            Point3::new(2., 0., 0.),
            Point3::new(4., 0., 0.),
            Point3::new(4., 4., 0.),
            Point3::new(0., 4., 0.),
            Point3::new(0., 0., 0.),
        ],
        1e-9,
    )
    .unwrap();
    let b = make_planar_face(
        &mut t,
        &[
            Point3::new(2., 2., 3.),
            Point3::new(2., 0., 3.),
            Point3::new(0., 0., 3.),
            Point3::new(0., 2., 3.),
        ],
        1e-9,
    )
    .unwrap();
    for (lo, hi, scale) in [(a, b, 0.5), (b, a, 2.)] {
        assert!(loft::loft_tapered(&mut t, lo, hi, 1., 3.).is_err());
        assert!(loft::loft_tapered(&mut t, lo, hi, scale, 5.).is_err());
        let post = loft::loft_tapered(&mut t, lo, hi, scale, 3.).unwrap();
        let mass = measure::mass_properties(&t, post).unwrap().mass;
        assert!((mass - 28.).abs() < 1e-8, "{mass}");
    }
}
