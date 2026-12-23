#![allow(clippy::unwrap_used)]

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_topology::builder::{make_circle_edge, make_planar_face_from_wire, make_polygon_wire};
use remus_topology::explorer::solid_edges;
use remus_topology::face::Face;
use remus_topology::wire::{OrientedEdge, Wire};

use super::PlanarPathSegment::{Bend, Run};
use super::*;
use crate::classify::{PointClassification, classify_point};

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);

fn rectangle(y: f64) -> PlanarSection {
    let mut topo = Topology::new();
    let corners = [(-0.5, y), (1.5, y), (1.5, y + 2.0), (-0.5, y + 2.0)];
    let wire = make_polygon_wire(
        &mut topo,
        &corners.map(|(x, y)| Point3::new(x, y, 0.0)),
        1e-7,
    )
    .unwrap();
    let face = make_planar_face_from_wire(&mut topo, wire).unwrap();
    PlanarSection::from_face(&topo, face).unwrap()
}

const fn quarter(radius: f64) -> PlanarPathSegment {
    Bend {
        radius,
        angle: FRAC_PI_2,
    }
}

fn check_volume(topo: &Topology, solid: SolidId, expected: f64) {
    assert!(
        crate::validate::validate_solid(topo, solid)
            .unwrap()
            .is_valid()
    );
    let mass = crate::measure::mass_properties(topo, solid).unwrap().mass;
    assert!((mass - expected).abs() < 1e-7, "{mass} vs {expected}");
}

#[test]
fn turns_use_the_current_heading_and_leave_no_spine_edges() {
    let section = rectangle(-1.0);
    let mut topo = Topology::new();
    let path = [
        Run { length: 4.0 },
        quarter(5.0),
        Run { length: 3.0 },
        quarter(3.0),
        Run { length: 2.0 },
    ];
    for _ in 0..2 {
        let before = topo.num_edges();
        let solid = sweep_planar_path(&mut topo, &section, &path).unwrap();
        assert_eq!(
            topo.num_edges() - before,
            solid_edges(&topo, solid).unwrap().len()
        );
        // The centroid is 0.5 inside each bend. The final section is
        // centred at (10.5, 0, 4) and faces -Z.
        check_volume(&topo, solid, 4.0 * (9.0 + (4.5 + 2.5) * FRAC_PI_2));
        for (x, z, expected) in [
            (10.5, 4.0, PointClassification::OnBoundary),
            (10.5, 5.0, PointClassification::Inside),
            (11.75, 5.0, PointClassification::Outside),
        ] {
            assert_eq!(
                classify_point(&topo, solid, Point3::new(x, 0.0, z), 0.01, 1e-7).unwrap(),
                expected
            );
        }
    }
}

#[test]
fn rejects_invalid_dimensions_and_the_smallest_bend_without_consuming_a_handle() {
    let mut topo = Topology::new();
    let section = rectangle(-1.0);
    let old = sweep_planar_path(&mut topo, &section, &[Run { length: 3.0 }]).unwrap();
    let slots = topo.allocated_slot_count();
    let mut refuse = |section, path: &[PlanarPathSegment]| {
        assert!(matches!(
            sweep_planar_path(&mut topo, section, path),
            Err(OperationsError::InvalidInput { .. })
        ));
        assert_eq!(topo.allocated_slot_count(), slots);
    };
    refuse(&section, &[]);
    for value in [-1.0, 0.0, f64::INFINITY, f64::NAN] {
        for bad in [
            Run { length: value },
            quarter(value),
            Bend {
                radius: 5.0,
                angle: value,
            },
        ] {
            refuse(&section, &[Run { length: 2.0 }, bad]);
        }
    }
    refuse(
        &section,
        &[Bend {
            radius: 5.0,
            angle: TAU + 0.1,
        }],
    );
    // A section offset along the bend axis is clear of the axis itself,
    // but its radial reach exceeds the second bend radius.
    let high = rectangle(6.0);
    refuse(&high, &[quarter(10.0), Run { length: 2.0 }, quarter(5.0)]);
    check_volume(&topo, old, 12.0);
}

#[test]
fn a_trimmed_arc_counts_its_interior_maximum_only_when_reached() {
    let mut topo = Topology::new();
    for (y, sign, fits) in [
        (4.0, 1.0, false),
        (4.25, 1.0, false),
        (4.25, -1.0, true),
        (3.5, 1.0, true),
    ] {
        let points = [(1.0, y), (-1.0, y), (-1.0, y - 2.0), (1.0, y - 2.0)];
        let wire = make_polygon_wire(
            &mut topo,
            &points.map(|(x, y)| Point3::new(x, y, 0.0)),
            1e-7,
        )
        .unwrap();
        let id = topo.wire(wire).unwrap().edges()[0].edge();
        let circle =
            Circle3D::with_axes(Point3::new(0.0, y, 0.0), Z * sign, 1.0, X, Y * sign).unwrap();
        let edge = topo.edge_mut(id).unwrap();
        edge.set_curve(EdgeCurve::Circle(circle));
        edge.set_trim(Some((0.0, PI)));
        let face = make_planar_face_from_wire(&mut topo, wire).unwrap();
        let section = PlanarSection::from_face(&topo, face).unwrap();
        let result = sweep_planar_path(&mut topo, &section, &[quarter(5.0)]);
        if fits {
            check_volume(
                &topo,
                result.unwrap(),
                (4.0 + sign * FRAC_PI_2) * 5.0 * FRAC_PI_2,
            );
        } else {
            assert!(matches!(result, Err(OperationsError::InvalidInput { .. })));
        }
    }
}

#[test]
fn closed_path_retains_a_hole_and_rejects_an_out_of_plane_profile() {
    let mut topo = Topology::new();
    let mut circle = |r, forward| {
        let edge = make_circle_edge(&mut topo, ORIGIN, Z, r, 1e-7).unwrap();
        topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, forward)], true).unwrap())
    };
    let outer = circle(2.0, true);
    let hole = circle(1.0, false);
    let face = topo.add_face(Face::new(
        outer,
        vec![hole],
        FaceSurface::Plane { normal: Z, d: 0.0 },
    ));
    let section = PlanarSection::from_face(&topo, face).unwrap();
    let solid = sweep_planar_path(
        &mut topo,
        &section,
        &[Bend {
            radius: 5.0,
            angle: TAU,
        }],
    )
    .unwrap();
    assert_eq!(topo.solid(solid).unwrap().inner_shells().len(), 1);
    check_volume(&topo, solid, 3.0 * PI * 5.0 * TAU);
    let wire = make_polygon_wire(&mut topo, &[ORIGIN, ORIGIN + X, ORIGIN + Z], 1e-7).unwrap();
    let tilted = make_planar_face_from_wire(&mut topo, wire).unwrap();
    assert!(matches!(
        PlanarSection::from_face(&topo, tilted),
        Err(OperationsError::InvalidInput { .. })
    ));
}
