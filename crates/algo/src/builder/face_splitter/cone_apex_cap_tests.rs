//! Closed-form oracles for [`cone_apex_cap_interior`], the interior point of
//! a cone sub-face that surrounds its carrier's apex: a rim winding once round
//! the axis and one seam ruling run out to the apex and back.
//!
//! The reading is narrowed to caps whose rim is not wholly parallels. A cap
//! rimmed by a parallel (an ordinary pointed cone cut square to its axis)
//! keeps the established chart reading, so it answers `None`; a rim tilted
//! off the axis's normal plane answers a point of the carrier strictly
//! between the apex and the rim, also with the part placed far out.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use super::*;
use remus_math::curves::Circle3D;
use remus_math::curves2d::{Curve2D, Line2D};
use remus_math::surfaces::ConicalSurface;
use remus_math::vec::Vec2;
use std::f64::consts::TAU;

fn dummy_pcurve() -> Curve2D {
    Curve2D::Line(Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap())
}

fn edge(curve_3d: EdgeCurve, trim: Option<(f64, f64)>, a: Point3, b: Point3) -> OrientedPCurveEdge {
    OrientedPCurveEdge {
        curve_3d,
        trim,
        pcurve: dummy_pcurve(),
        start_uv: Point2::new(0.0, 0.0),
        end_uv: Point2::new(0.0, 0.0),
        start_3d: a,
        end_3d: b,
        forward: true,
        source_edge_idx: None,
        pave_block_id: None,
        source_topo_edge: None,
    }
}

/// A cap of a cone (generators 0.3 off the axis's normal plane, axis +z) with its apex at `apex`: the
/// rim `circle` from its `t = 0` point round once, then the seam ruling from
/// there up to the apex and back down.
fn cap(apex: Point3, circle: Circle3D) -> (ConicalSurface, SplitSubFace) {
    let cone = ConicalSurface::new(apex, Vec3::new(0.0, 0.0, 1.0), 0.3).unwrap();
    let foot = circle.evaluate(0.0);
    // The seam's apex end as a boolean would compute it, rounded at the
    // part's placement.
    let tip = foot + (apex - foot);
    let outer_wire = vec![
        edge(EdgeCurve::Circle(circle), Some((0.0, TAU)), foot, foot),
        edge(EdgeCurve::Line, None, foot, tip),
        edge(EdgeCurve::Line, None, tip, foot),
    ];
    let sub_face = SplitSubFace {
        surface: FaceSurface::Cone(cone.clone()),
        outer_wire,
        inner_wires: Vec::new(),
        reversed: false,
        parent: remus_topology::test_utils::make_unit_square_face(&mut Topology::new()),
        rank: Rank::A,
        precomputed_interior: None,
    };
    (cone, sub_face)
}

/// The parallel at distance `height` along the axis above the apex.
fn parallel(apex: Point3, height: f64) -> Circle3D {
    Circle3D::new(
        apex + Vec3::new(0.0, 0.0, height),
        Vec3::new(0.0, 0.0, 1.0),
        height / 0.3_f64.tan(),
    )
    .unwrap()
}

/// The same circle turned `tilt` about the x axis: no longer a parallel.
fn tilted(apex: Point3, height: f64, tilt: f64) -> Circle3D {
    let (s, c) = tilt.sin_cos();
    Circle3D::new(
        apex + Vec3::new(0.0, 0.0, height),
        Vec3::new(0.0, -s, c),
        height / 0.3_f64.tan(),
    )
    .unwrap()
}

#[test]
fn a_cap_rimmed_by_a_parallel_keeps_the_chart_reading() {
    for apex in [Point3::new(1.0, 2.0, 3.0), Point3::new(1e9, -2e8, 5e8)] {
        let (_, sub_face) = cap(apex, parallel(apex, 4.0));
        assert!(
            cone_apex_cap_interior(&sub_face).is_none(),
            "apex {apex:?}: a parallel rim must keep the established reading"
        );
    }
}

#[test]
fn a_cap_rimmed_off_the_parallels_is_read_inside_the_cap() {
    for apex in [Point3::new(1.0, 2.0, 3.0), Point3::new(1e9, -2e8, 5e8)] {
        let circle = tilted(apex, 4.0, 0.2);
        let (cone, sub_face) = cap(apex, circle.clone());
        let point = cone_apex_cap_interior(&sub_face)
            .unwrap_or_else(|| panic!("apex {apex:?}: the tilted cap is not read"));
        let (u, v) = cone.project_point(point);
        // On the carrier, to the rounding of the part's placement.
        let rounding = 1e3 * f64::EPSILON * (apex - Point3::new(0.0, 0.0, 0.0)).length().max(1.0);
        assert!(
            (cone.evaluate(u, v) - point).length() <= rounding,
            "apex {apex:?}: {point:?} is off the cone"
        );
        // Strictly between the apex and the rim along the rulings, against
        // a far denser reading of the rim than the reader's own.
        let lowest = (0..4096)
            .map(|k| {
                cone.project_point(circle.evaluate(TAU * f64::from(k) / 4096.0))
                    .1
            })
            .fold(f64::INFINITY, f64::min);
        assert!(
            v > 0.0 && v < lowest,
            "apex {apex:?}: v = {v} is not between the apex and the rim ({lowest})"
        );
    }
}

#[test]
fn a_cap_whose_rim_reaches_the_apex_is_not_read() {
    // A rim sample on the other side of the apex (`v` of the other sign)
    // leaves the cap without a punctured neighbourhood of the apex.
    let apex = Point3::new(0.0, 0.0, 0.0);
    let (_, mut sub_face) = cap(apex, tilted(apex, 4.0, 0.2));
    let below = Circle3D::new(
        Point3::new(0.0, 0.0, -1.0),
        Vec3::new(0.0, 0.3, 1.0),
        1.0 / 0.3_f64.tan(),
    )
    .unwrap();
    let start = below.evaluate(0.0);
    sub_face.inner_wires.push(vec![edge(
        EdgeCurve::Circle(below),
        Some((0.0, TAU)),
        start,
        start,
    )]);
    assert!(cone_apex_cap_interior(&sub_face).is_none());
}
