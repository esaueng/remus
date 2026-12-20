//! A complete circle tangent to the revolution axis, swept part of a turn.
//!
//! The circle's own torus is a horn torus: its tube closes on the axis at a
//! single pole. A partial turn of it is a wedge whose two disc caps touch at
//! that pole. Its measures follow from Pappus alone, for a circle of radius
//! `r` whose centre lies `r` from the axis, swept through `θ`:
//!
//! - volume `π r³ θ`;
//! - surface `2π r² θ` (wall) plus `2π r²` (two caps);
//! - first moment along the sweep's bisector `2 sin(θ/2) ∫ρ² dA`, with
//!   `∫ρ² dA = π r² (r² + r²/4)` for the disc.
//!
//! The chorded fallback inscribed the circle, so every one of these came out
//! about 2% low while the solid still validated. Ring tori (centre `R > r`
//! from the axis) are the controls, with `r²` replaced by `R r` and `R²`.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_math::curves::Circle3D;
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::classify::{PointClassification, classify_point};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

/// The circle of radius `r` about `(major, 0, z0)` in the plane `y = 0`, with
/// its vertex at `phase`, turned by the rotation `turn` about the origin.
/// With `major == r` it touches the turned `z` axis.
fn circle_face(
    topo: &mut Topology,
    turn: &Mat4,
    major: f64,
    r: f64,
    z0: f64,
    phase: f64,
    forward: bool,
) -> remus_topology::face::FaceId {
    let direction = |x, y, z| {
        let p = turn.mul_point(Point3::new(x, y, z));
        Vec3::new(p.x(), p.y(), p.z())
    };
    let circle = Circle3D::with_axes(
        turn.mul_point(Point3::new(major, 0.0, z0)),
        direction(0.0, -1.0, 0.0),
        r,
        direction(1.0, 0.0, 0.0),
        direction(0.0, 0.0, 1.0),
    )
    .unwrap();
    let vertex = topo.add_vertex(Vertex::new(circle.evaluate(phase), 1e-7));
    let mut edge = Edge::new(vertex, vertex, EdgeCurve::Circle(circle));
    edge.set_trim(Some((phase, phase + 2.0 * PI)));
    let edge = topo.add_edge(edge);
    let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, forward)], true).unwrap());
    let (normal, d) = remus_topology::builder::wire_plane(topo, wire).unwrap();
    topo.add_face(Face::new(wire, vec![], FaceSurface::Plane { normal, d }))
}

fn mesh_signed_volume(mesh: &remus_operations::tessellate::TriangleMesh) -> f64 {
    mesh.indices
        .chunks(3)
        .map(|t| {
            let [a, b, c] = [0, 1, 2].map(|k| {
                let p = mesh.positions[t[k] as usize];
                Vec3::new(p.x(), p.y(), p.z())
            });
            a.dot(b.cross(c))
        })
        .sum::<f64>()
        / 6.0
}

fn open_edges(mesh: &remus_operations::tessellate::TriangleMesh) -> usize {
    let mut directed = std::collections::BTreeMap::<(u32, u32), i64>::new();
    for t in mesh.indices.chunks(3) {
        for k in 0..3 {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            *directed.entry((a.min(b), a.max(b))).or_default() += if a < b { 1 } else { -1 };
        }
    }
    directed.values().filter(|&&n| n != 0).count()
}

/// Every measure of the wedge against its closed form, with the solid placed
/// by `place` (identity, or a rigid motion applied after construction).
fn assert_wedge(
    topo: &Topology,
    solid: SolidId,
    major: f64,
    r: f64,
    z0: f64,
    angle: f64,
    place: &Mat4,
) {
    let label = format!("R {major}, r {r}, θ {angle}");
    let report = remus_operations::validate::validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: {report:?}");

    let disc = PI * r * r;
    let volume = disc * major * angle;
    let area = 2.0 * PI * r * (major * angle + r);
    let bisector = 0.5 * angle;
    let reach = 2.0 * bisector.sin() * disc * (major * major + 0.25 * r * r) / volume;
    let local_centroid = Point3::new(reach * bisector.cos(), reach * bisector.sin(), z0);
    let centroid = place.mul_point(local_centroid);

    let measured = remus_operations::measure::solid_volume(topo, solid, 0.01).unwrap();
    assert!(
        (measured - volume).abs() <= 1e-9 * volume,
        "{label}: volume {measured} against {volume}"
    );
    let surface = remus_operations::measure::solid_surface_area(topo, solid, 0.01).unwrap();
    assert!(
        (surface - area).abs() <= 1e-9 * area,
        "{label}: area {surface} against {area}"
    );
    let props = remus_operations::measure::mass_properties(topo, solid).unwrap();
    assert!(
        (props.mass - volume).abs() <= 1e-9 * volume,
        "{label}: mass {} against {volume}",
        props.mass
    );
    assert!(
        (props.center - centroid).length() <= 1e-9 * (major + r),
        "{label}: centroid {:?} against {centroid:?}",
        props.center
    );

    // Material in closed form: inside the tube and between the caps.
    let at = |rho: f64, phi: f64, z: f64| {
        place.mul_point(Point3::new(rho * phi.cos(), rho * phi.sin(), z0 + z))
    };
    let (inside, outside) = (PointClassification::Inside, PointClassification::Outside);
    for (p, want) in [
        (at(major, bisector, 0.0), inside),
        (at(major - 0.8 * r, bisector, 0.0), inside),
        (at(major + 0.9 * r, bisector, 0.0), inside),
        (at(major - 0.02 * r, bisector, 0.98 * r), inside),
        (at(major, 0.01, 0.0), inside),
        (at(major, angle - 0.01, 0.0), inside),
        (at(major, -0.01, 0.0), outside),
        (at(major, angle + 0.01, 0.0), outside),
        (at(major, bisector, 1.05 * r), outside),
        (at(major - 0.9 * r, bisector, 0.5 * r), outside),
        (at(major + 1.05 * r, bisector, 0.0), outside),
        (at(major, bisector + PI, 0.0), outside),
        (at(0.0, 0.0, 0.3 * r), outside),
    ] {
        let got = classify_point(topo, solid, p, 0.01, 1e-7).unwrap();
        assert_eq!(got, want, "{label}: probe {p:?}");
    }

    // The mesh inscribes the curved faces, so it closes from just below.
    for deflection in [0.05 * r, 0.01 * r] {
        let mesh = remus_operations::tessellate::tessellate_solid(topo, solid, deflection).unwrap();
        assert_eq!(open_edges(&mesh), 0, "{label}: mesh at {deflection}");
        let meshed = mesh_signed_volume(&mesh);
        assert!(
            meshed > 0.0 && meshed < volume && volume - meshed <= 4.0 * deflection * area,
            "{label}: mesh volume {meshed} against {volume} at {deflection}"
        );
    }
}

#[test]
fn partial_turns_of_a_circle_tangent_to_the_axis_measure_exactly() {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let axis = Vec3::new(0.0, 0.0, 1.0);
    for r in [1.25, 3.5] {
        for angle in [0.5 * PI, PI, 1.5 * PI] {
            for (phase, forward) in [(0.0, true), (0.0, false), (0.7, true)] {
                let mut topo = Topology::new();
                let face = circle_face(&mut topo, &Mat4::identity(), r, r, 2.0, phase, forward);
                let solid =
                    remus_operations::revolve::revolve(&mut topo, face, origin, axis, angle)
                        .unwrap();
                assert_wedge(&topo, solid, r, r, 2.0, angle, &Mat4::identity());
            }
        }
    }
}

#[test]
fn placed_partial_horn_wedges_keep_their_measures() {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let axis = Vec3::new(0.0, 0.0, 1.0);
    let place = Mat4::translation(3.8, -4.1, 2.9)
        * Mat4::rotation_z(0.9)
        * Mat4::rotation_x(-1.1)
        * Mat4::rotation_y(0.4);
    for angle in [0.5 * PI, PI, 1.5 * PI] {
        let mut topo = Topology::new();
        let face = circle_face(&mut topo, &Mat4::identity(), 1.5, 1.5, -1.0, 0.0, true);
        let solid =
            remus_operations::revolve::revolve(&mut topo, face, origin, axis, angle).unwrap();
        remus_operations::transform::transform_solid(&mut topo, solid, &place).unwrap();
        assert_wedge(&topo, solid, 1.5, 1.5, -1.0, angle, &place);
    }
}

#[test]
fn ring_tori_beside_the_tangent_circle_keep_their_measures() {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let axis = Vec3::new(0.0, 0.0, 1.0);
    for major in [2.0, 1.25 + 1e-3] {
        for angle in [0.5 * PI, PI, 1.5 * PI] {
            let mut topo = Topology::new();
            let face = circle_face(&mut topo, &Mat4::identity(), major, 1.25, 2.0, 0.0, true);
            let solid =
                remus_operations::revolve::revolve(&mut topo, face, origin, axis, angle).unwrap();
            assert_wedge(&topo, solid, major, 1.25, 2.0, angle, &Mat4::identity());
        }
    }
}

/// Without an exact wedge the partial turn is refused, never chorded.
#[test]
fn unqualified_partial_horns_are_refused_unchanged() {
    let cases = [
        // The tangency is exact in the reals but rounded in the stored
        // coordinates of a tilted axis and profile.
        (Mat4::rotation_z(0.3) * Mat4::rotation_x(0.7), 0.0),
        // The profile vertex lies on the pole, where no sweep seam exists.
        (Mat4::identity(), PI),
    ];
    for (turn, phase) in cases {
        for angle in [0.5 * PI, PI, 1.5 * PI] {
            let mut topo = Topology::new();
            let face = circle_face(&mut topo, &turn, 1.25, 1.25, 2.0, phase, true);
            let slots = topo.allocated_slot_count();
            let axis = turn.mul_point(Point3::new(0.0, 0.0, 1.0));
            let axis = Vec3::new(axis.x(), axis.y(), axis.z());
            let result = remus_operations::revolve::revolve(
                &mut topo,
                face,
                Point3::new(0.0, 0.0, 0.0),
                axis,
                angle,
            );
            assert!(
                matches!(
                    result,
                    Err(remus_operations::OperationsError::Unsupported {
                        operation: "revolve",
                        ..
                    })
                ),
                "phase {phase}, θ {angle}: {result:?}"
            );
            assert_eq!(topo.allocated_slot_count(), slots);
        }
    }
}

#[test]
fn tilted_partial_horns_at_large_scales_never_fall_through_to_chords() {
    let turn = Mat4::rotation_z(0.3) * Mat4::rotation_x(0.7);
    let axis = turn.mul_point(Point3::new(0., 0., 1.));
    let axis = Vec3::new(axis.x(), axis.y(), axis.z());
    let origin = Point3::new(0., 0., 0.);
    let radial = turn.mul_point(Point3::new(1., 0., 0.)) - origin;
    let normal = turn.mul_point(Point3::new(0., -1., 0.)) - origin;
    for r in [1e9, 2e9, 4e9, 7e9] {
        let mut t = Topology::new();
        let center = turn.mul_point(Point3::new(r, 0., 2.));
        let c = Circle3D::with_axes(center, normal, r, radial, axis).unwrap();
        // At this scale the endpoints of a full circle differ by r sin(2π).
        let precision = 8. * f64::EPSILON * r;
        let at = t.add_vertex(Vertex::new(c.evaluate(0.), precision));
        let mut edge = Edge::new(at, at, EdgeCurve::Circle(c));
        edge.set_trim(Some((0., 2. * PI)));
        edge.set_tolerance(Some(precision)).unwrap();
        edge.strict_domain().unwrap();
        let id = t.add_edge(edge);
        let wire = t.add_wire(Wire::new(vec![OrientedEdge::new(id, true)], true).unwrap());
        let face = t.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Plane {
                normal,
                d: normal.dot(center - origin),
            },
        ));
        let slots = t.allocated_slot_count();
        let result =
            remus_operations::revolve::revolve(&mut t, face, Point3::new(0., 0., 0.), axis, PI);
        assert!(
            matches!(
                &result,
                Err(remus_operations::OperationsError::Unsupported {
                    operation: "revolve",
                    reason
                }) if reason.contains("tangency is not exactly qualified")
            ),
            "{r}: {result:?}"
        );
        assert_eq!(slots, t.allocated_slot_count());
    }
}

#[test]
fn descending_trim_and_a_seam_close_to_the_pole() {
    for phase in [
        0.7,
        PI - 3.9e-4,
        PI + 4.1e-4,
        PI - 1e-3,
        PI + 1e-3,
        PI - 1e-5,
        PI + 1e-5,
    ] {
        let mut t = Topology::new();
        let face = circle_face(&mut t, &Mat4::identity(), 1.25, 1.25, 2., phase, true);
        let id = t.wire(t.face(face).unwrap().outer_wire()).unwrap().edges()[0].edge();
        t.edge_mut(id)
            .unwrap()
            .set_trim(Some((phase + 2. * PI, phase)));
        let slots = t.allocated_slot_count();
        let result = remus_operations::revolve::revolve(
            &mut t,
            face,
            Point3::new(0., 0., 0.),
            Vec3::new(0., 0., 1.),
            PI,
        );
        if (phase - PI).abs() < 4e-4 {
            assert!(matches!(
                result,
                Err(remus_operations::OperationsError::Unsupported {
                    operation: "revolve",
                    ..
                })
            ));
            assert_eq!(slots, t.allocated_slot_count());
        } else {
            assert_wedge(&t, result.unwrap(), 1.25, 1.25, 2., PI, &Mat4::identity());
        }
    }
}

#[test]
fn uncertain_partial_seam_and_offset_axis_refuse_before_allocation() {
    for (offset, tolerance, reason) in [
        (0., 1e-6, "pole"),
        (5e-6, 1e-7, "tangency is not exactly qualified"),
    ] {
        let mut t = Topology::new();
        let face = circle_face(&mut t, &Mat4::identity(), 1.25, 1.25, 2., PI + 1e-3, true);
        let edge = t.wire(t.face(face).unwrap().outer_wire()).unwrap().edges()[0].edge();
        let v = t.edge(edge).unwrap().start();
        t.vertex_mut(v).unwrap().set_tolerance(tolerance).unwrap();
        let slots = t.allocated_slot_count();
        let result = remus_operations::revolve::revolve(
            &mut t,
            face,
            Point3::new(0., offset, 0.),
            Vec3::new(0., 0., 1.),
            PI,
        );
        assert!(
            matches!(&result, Err(remus_operations::OperationsError::Unsupported {operation:"revolve",reason: message}) if message.contains(reason)),
            "{offset}: {result:?}"
        );
        assert_eq!(slots, t.allocated_slot_count());
    }
}

#[test]
fn a_displaced_axis_cannot_move_the_trimmed_circle_off_the_ring() {
    for (major, r) in [(1.25 + 2e-7, 1.25), (1e-4, 1e-4)] {
        let mut t = Topology::new();
        let face = circle_face(&mut t, &Mat4::identity(), major, r, 2., 0., true);
        let slots = t.allocated_slot_count();
        let result = remus_operations::revolve::revolve(
            &mut t,
            face,
            Point3::new(0., 5e-6, 0.),
            Vec3::new(0., 0., 1.),
            PI,
        );
        assert!(
            matches!(&result, Err(remus_operations::OperationsError::Unsupported {operation:"revolve",reason}) if reason.contains("meridian")),
            "{major}: {result:?}"
        );
        assert_eq!(slots, t.allocated_slot_count());
    }
    // With ample inner clearance the same offset is harmless.
    let mut t = Topology::new();
    let face = circle_face(&mut t, &Mat4::identity(), 10., 1., 2., 0., true);
    let ring = remus_operations::revolve::revolve(
        &mut t,
        face,
        Point3::new(0., 5e-6, 0.),
        Vec3::new(0., 0., 1.),
        PI,
    )
    .unwrap();
    let mass = remus_operations::measure::mass_properties(&t, ring)
        .unwrap()
        .mass;
    assert!((mass - 10. * PI * PI).abs() < 1e-7, "{mass}");
}

#[test]
fn a_short_sweep_needs_distinct_horn_seam_endpoints() {
    let mut t = Topology::new();
    let face = circle_face(
        &mut t,
        &Mat4::identity(),
        1.25,
        1.25,
        2.,
        PI + 1.55e-3,
        true,
    );
    let edge = t.wire(t.face(face).unwrap().outer_wire()).unwrap().edges()[0].edge();
    let v = t.edge(edge).unwrap().start();
    t.vertex_mut(v).unwrap().set_tolerance(1e-6).unwrap();
    let slots = t.allocated_slot_count();
    let result = remus_operations::revolve::revolve(
        &mut t,
        face,
        Point3::new(0., 0., 0.),
        Vec3::new(0., 0., 1.),
        PI / 3.,
    );
    assert!(
        matches!(&result, Err(remus_operations::OperationsError::Unsupported {operation:"revolve",reason}) if reason.contains("seam endpoints")),
        "{result:?}"
    );
    assert_eq!(slots, t.allocated_slot_count());

    // The longer arc on the same profile separates those two endpoints.
    let wedge = remus_operations::revolve::revolve(
        &mut t,
        face,
        Point3::new(0., 0., 0.),
        Vec3::new(0., 0., 1.),
        PI,
    )
    .unwrap();
    assert_wedge(&t, wedge, 1.25, 1.25, 2., PI, &Mat4::identity());
}
