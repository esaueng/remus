//! Closed-form cases for the cylindrical boundary span reading: what the
//! tolerance allowances admit, and what they must not.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::curves::Circle3D;
use remus_math::surfaces::CylindricalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::edge::EdgeCurve;

use super::{BoundaryCurveOverride, cylindrical_boundary_spans, stated_override_spans};

fn z_cylinder(radius: f64) -> CylindricalSurface {
    CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), radius).unwrap()
}

/// A round's quarter wall whose trimmed contact sits 2.2e-7 off its circle
/// (inside the placing tolerance): its long sides are rulings and the loop
/// closes. Measured on a block face moved 20 mm into a boss (#2018).
#[test]
fn a_contact_a_few_tolerances_off_its_circle_still_closes() {
    let cylinder = CylindricalSurface::new(
        Point3::new(0.0, -18.0, 20.5),
        Vec3::new(-1.0, 0.0, 0.0),
        2.0,
    )
    .unwrap();
    let verts = [
        Point3::new(61.0, -18.0, 22.5),
        Point3::new(16.620_770_376_426_05, -17.999_999_780_392_17, 22.5),
        Point3::new(16.620_770_376_426_05, -20.0, 20.5),
        Point3::new(61.0, -20.0, 20.5),
    ];
    let spans = cylindrical_boundary_spans(&cylinder, &verts, &[], Tolerance::new()).unwrap();
    assert!(spans[0].is_none() && spans[2].is_none(), "{spans:?}");
}

/// On a cylinder a few tolerances thick, a step that crosses a sixth of a
/// turn is a diagonal, however short its chord: it is not read as a ruling.
#[test]
fn a_thin_cylinder_reads_no_diagonal_as_a_ruling() {
    let cylinder = z_cylinder(1e-6);
    let degrees = f64::to_radians;
    let verts = [
        cylinder.evaluate(degrees(0.0), 0.0),
        cylinder.evaluate(degrees(60.0), 0.0),
        cylinder.evaluate(degrees(150.0), 0.01),
        cylinder.evaluate(degrees(90.0), 0.01),
    ];
    assert!(cylindrical_boundary_spans(&cylinder, &verts, &[], Tolerance::new()).is_err());
}

/// On a cylinder thinner than the tolerance allowance, a loop a whole turn
/// open is not closed, whichever vertex it starts from.
#[test]
fn a_thin_cylinder_admits_no_open_turn() {
    let cylinder = z_cylinder(2e-7);
    let degrees = f64::to_radians;
    let loop_from = |start: usize| {
        let points = [
            (270.0, 0.01),
            (0.0, 0.01),
            (0.0, 0.0),
            (135.0, 0.0),
            (270.0, 0.0),
        ];
        (0..points.len())
            .map(|k| {
                let (u, v) = points[(start + k) % points.len()];
                cylinder.evaluate(degrees(u), v)
            })
            .collect::<Vec<_>>()
    };
    for start in 0..5 {
        assert!(
            cylindrical_boundary_spans(&cylinder, &loop_from(start), &[], Tolerance::new())
                .is_err(),
            "start {start}"
        );
    }
}

/// A circle through a step's endpoints that is not a rim of the cylinder
/// (off its axis, at another radius) runs off the wall between them and
/// states no span on it.
#[test]
fn an_off_axis_circle_states_no_span() {
    let cylinder = z_cylinder(1.0);
    let (start, end) = (Point3::new(1.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0));
    let centre = Point3::new(-0.5, -0.5, 0.0);
    let circle =
        Circle3D::new(centre, Vec3::new(0.0, 0.0, 1.0), (start - centre).length()).unwrap();
    let override_arc = BoundaryCurveOverride {
        start,
        end,
        trim: (circle.project(start), circle.project(end)),
        curve: EdgeCurve::Circle(circle),
    };
    let verts = [
        start,
        end,
        Point3::new(0.0, 1.0, 1.0),
        Point3::new(1.0, 0.0, 1.0),
    ];
    let short = [Some(1.0), None, Some(-1.0), None];
    assert!(
        stated_override_spans(&cylinder, &verts, &[override_arc], Tolerance::new(), &short)
            .is_none()
    );
}

/// A circle through a step's endpoints with its centre a few tolerances off
/// the axis of a small cylinder bulges off the wall between them by more
/// than the tolerance, and states no span.
#[test]
fn a_nearly_coaxial_circle_off_the_wall_states_no_span() {
    let radius = 0.02;
    let cylinder = z_cylinder(radius);
    let degrees = f64::to_radians;
    let start = cylinder.evaluate(degrees(30.0), 0.0);
    let end = cylinder.evaluate(degrees(-30.0), 0.0);
    // Shifted 8e-7 toward azimuth 0, and re-sized to pass both ends.
    let centre = Point3::new(8e-7, 0.0, 0.0);
    let circle =
        Circle3D::new(centre, Vec3::new(0.0, 0.0, 1.0), (start - centre).length()).unwrap();
    let (a0, a1) = (circle.project(start), circle.project(end));
    let override_arc = BoundaryCurveOverride {
        start,
        end,
        // The long way round, through azimuth 180.
        trim: (a0, a0 + (a1 - a0).rem_euclid(std::f64::consts::TAU)),
        curve: EdgeCurve::Circle(circle),
    };
    let verts = [
        start,
        end,
        cylinder.evaluate(degrees(-30.0), 1.0),
        cylinder.evaluate(degrees(30.0), 1.0),
    ];
    let short = [Some(degrees(-60.0)), None, Some(degrees(60.0)), None];
    assert!(
        stated_override_spans(&cylinder, &verts, &[override_arc], Tolerance::new(), &short)
            .is_none()
    );
}

/// A wall on a cylinder 1e-4 thick whose side drifts 5e-8 round the axis
/// (inside the linear tolerance) is still closed.
#[test]
fn a_thin_wall_drifting_within_tolerance_still_closes() {
    let cylinder = z_cylinder(1e-4);
    let quarter = std::f64::consts::FRAC_PI_2;
    let verts = [
        cylinder.evaluate(0.0, 0.0),
        cylinder.evaluate(quarter, 0.0),
        cylinder.evaluate(quarter + 5e-4, 1.0),
        cylinder.evaluate(0.0, 1.0),
    ];
    assert!(cylindrical_boundary_spans(&cylinder, &verts, &[], Tolerance::new()).is_ok());
}

/// A circle a little off the axis and a little larger than the wall can
/// meet it at its ends and its middle yet leave it between: the whole arc
/// is bounded, so it states no span.
#[test]
fn a_circle_off_the_wall_between_its_samples_states_no_span() {
    let radius = 0.02;
    let cylinder = z_cylinder(radius);
    let circle = Circle3D::new(
        Point3::new(8e-8, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        radius + 8e-8,
    )
    .unwrap();
    let degrees = f64::to_radians;
    let (t0, t1) = (degrees(-80.0), degrees(250.0));
    let (start, end) = (circle.evaluate(t0), circle.evaluate(t1));
    let override_arc = BoundaryCurveOverride {
        start,
        end,
        trim: (t0, t1),
        curve: EdgeCurve::Circle(circle),
    };
    let verts = [
        start,
        end,
        Point3::new(end.x(), end.y(), 1.0),
        Point3::new(start.x(), start.y(), 1.0),
    ];
    let short = [Some(degrees(-30.0)), None, Some(degrees(30.0)), None];
    assert!(
        stated_override_spans(&cylinder, &verts, &[override_arc], Tolerance::new(), &short)
            .is_none()
    );
}

/// Two near rulings crossed inside the placing allowance close a bow-tie
/// with no width: refused from every starting vertex.
#[test]
fn a_crossed_sliver_is_refused_from_every_start() {
    let cylinder = z_cylinder(1e-3);
    let corners = [(0.0, 0.0), (2e-4, 0.0), (0.0, 1.0), (2e-4, 1.0)];
    for start in 0..corners.len() {
        let verts: Vec<_> = (0..corners.len())
            .map(|k| {
                let (u, v) = corners[(start + k) % corners.len()];
                cylinder.evaluate(u, v)
            })
            .collect();
        assert!(
            cylindrical_boundary_spans(&cylinder, &verts, &[], Tolerance::new()).is_err(),
            "start {start}"
        );
    }
}
