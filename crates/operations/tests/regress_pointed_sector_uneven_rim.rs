//! A cone sector whose rim runs unevenly in its parameter: a spline that
//! draws its circle, most of it in a small part of its range. Samples along
//! such a rim leave a wider gap on the wall itself than the wedge the cone has
//! lost, and the ray classifier once took that gap for the wedge: a cube in
//! the wall's material was not cut, and one in the wedge came back whole from
//! an intersection.
//!
//! Oracle: the sector's own volume `sweep / 6` and the cube's `8e-6`, which
//! lies wholly in the one or in the other.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::TAU;

use remus_math::mat::Mat4;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::heal::unify_faces;
use remus_operations::measure::mass_properties;
use remus_operations::primitives::make_box;
use remus_operations::revolve::{AxisCorners, RevolveOptions, revolve_with_options};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::builder::make_polygon_wire;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;

/// The cone of radius 1 and height 1 about `z`, its base at `z = 0`, over
/// `sweep` from longitude `from`, its wall one face where the layout lets it be.
fn sector(topo: &mut Topology, from: f64, sweep: f64, corners: AxisCorners) -> SolidId {
    let (sin, cos) = from.sin_cos();
    let points = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(cos, sin, 0.0),
        Point3::new(0.0, 0.0, 1.0),
    ];
    let wire = make_polygon_wire(topo, &points, 1e-7).unwrap();
    let normal = Vec3::new(sin, -cos, 0.0);
    let plane = FaceSurface::Plane { normal, d: 0.0 };
    let face = topo.add_face(Face::new(wire, vec![], plane));
    let options = RevolveOptions::new().with_axis_corners(corners);
    let up = Vec3::new(0.0, 0.0, 1.0);
    let solid = revolve_with_options(topo, face, points[0], up, sweep, options).unwrap();
    unify_faces(topo, solid).unwrap();
    let faces = solid_faces(topo, solid).unwrap().into_iter();
    let walls = faces.filter(|&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Cone(_)));
    // A corner per ring keeps the quarters of the wall apart.
    let shared = corners == AxisCorners::Shared;
    assert_eq!(walls.count(), if shared { 1 } else { 4 }, "{corners:?}");
    solid
}

/// Draws every arc of a sector's rim again as a spline, over a rising trim or
/// a falling one, and answers how many. The first is `pace` squared times
/// slower at its end than at its start, the next the other way round, and so
/// on.
fn draw_unevenly(topo: &mut Topology, solid: SolidId, pace: f64, falling: bool) -> usize {
    let mut pace = pace;
    let mut drawn = 0;
    for id in solid_edges(topo, solid).unwrap() {
        let edge = topo.edge(id).unwrap().clone();
        let [start, end] = [edge.start(), edge.end()].map(|v| topo.vertex(v).unwrap().point());
        let out = |p: Point3| p.x().hypot(p.y());
        if matches!(edge.curve(), EdgeCurve::Line) || out(start) < 0.5 {
            continue;
        }
        let (t0, t1) = edge.strict_domain().unwrap();
        let middle = edge
            .curve()
            .evaluate_with_endpoints(f64::midpoint(t0, t1), start, end);
        // The arc turns by less than half a turn, so its poles are its ends
        // and where the tangents there meet.
        let half = 2.0 * ((middle - start).length() / 2.0).asin();
        let pole = Point3::new(middle.x() / half.cos(), middle.y() / half.cos(), 0.0);
        let (poles, along, trim) = if falling {
            (vec![end, pole, start], pace.recip(), (1.0, 0.0))
        } else {
            (vec![start, pole, end], pace, (0.0, 1.0))
        };
        let weights = vec![1.0, along * half.cos(), along * along];
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let spline = NurbsCurve::new(2, knots, poles, weights).unwrap();
        let edge = topo.edge_mut(id).unwrap();
        edge.set_curve(EdgeCurve::NurbsCurve(spline));
        edge.set_trim(Some(trim));
        pace = pace.recip();
        drawn += 1;
    }
    drawn
}

/// A cube of side 0.02 with its middle 0.55 out and 0.27 up at `longitude`.
fn cube(topo: &mut Topology, longitude: f64) -> SolidId {
    let cube = make_box(topo, 0.02, 0.02, 0.02).unwrap();
    let place = Mat4::rotation_z(longitude) * Mat4::translation(0.54, -0.01, 0.26);
    transform_solid(topo, cube, &place).unwrap();
    cube
}

/// The volume of `a` less `b` or of what they share, zero for none.
fn volume(topo: &Topology, op: BooleanOp, a: SolidId, b: SolidId) -> Option<f64> {
    let mut topo = topo.clone();
    let solid = boolean(&mut topo, op, a, b).ok()?;
    if solid_faces(&topo, solid).unwrap().is_empty() {
        return Some(0.0);
    }
    let report = validate_solid(&topo, solid).unwrap();
    assert!(report.is_valid(), "{op:?}: {:?}", report.issues);
    Some(mass_properties(&topo, solid).unwrap().mass)
}

#[test]
fn a_cube_is_cut_from_the_wall_and_not_from_the_wedge() {
    for corners in [AxisCorners::PerRing, AxisCorners::Shared] {
        for falling in [false, true] {
            for (from, sweep, pace) in [(-55.0_f64, 295.0_f64, 100.0), (20.0, 340.0, 0.03)] {
                let label = format!("{corners:?}, {sweep} deg from {from}, falling {falling}");
                let (from, sweep) = (from.to_radians(), sweep.to_radians());
                let mut topo = Topology::new();
                let body = sector(&mut topo, from, sweep, corners);
                assert_eq!(draw_unevenly(&mut topo, body, pace, falling), 4, "{label}");
                let report = validate_solid(&topo, body).unwrap();
                assert!(report.is_valid(), "{label}: {:?}", report.issues);
                let middle = f64::midpoint(sweep, TAU);
                for along in [55.0_f64.to_radians(), 0.4, 2.0, 4.4, middle] {
                    let tool = cube(&mut topo, from + along);
                    let shared = if along < sweep { 8e-6 } else { 0.0 };
                    let label = format!("{label}, cube at {along}");
                    let got = volume(&topo, BooleanOp::Intersect, body, tool);
                    // That they share nothing may stay unproven, and is
                    // then refused.
                    let refused = got.is_none() && along > sweep;
                    let shares = got.is_some_and(|got| (got - shared).abs() < 1e-11);
                    assert!(refused || shares, "{label}: shares {got:?}");
                    let got = volume(&topo, BooleanOp::Cut, body, tool);
                    let got = got.unwrap_or_else(|| panic!("{label}: refused"));
                    let left = sweep / 6.0 - shared;
                    assert!(
                        (got - left).abs() < 1e-8,
                        "{label}: leaves {got}, not {left}"
                    );
                }
            }
        }
    }
}
