//! Planes parallel to a cylinder's axis: the plane meets the carrier in 0, 1
//! (tangent) or 2 straight rulings, trimmed by the face. Solid cylinders and
//! boxes with a cylindrical through-hole, cut through the axis, off it inside
//! the radius, tangent and just outside, against closed-form areas; every
//! section vertex on the plane, every edge a line, the rulings on the
//! cylinder and along its axis. A plane only within tolerance of parallel is
//! treated as parallel; one tilted past it keeps its refusal.

#![allow(clippy::unwrap_used, clippy::panic)]

use std::f64::consts::FRAC_PI_2;

use remus_math::mat::Mat4;

use super::*;

const RADIUS: f64 = 5.0;
const HEIGHT: f64 = 10.0;

/// A box `20 × 20 × 10` with a radius-3 hole along z through it, its axis
/// at `(10, 10)`.
const BOX: f64 = 20.0;
const BOX_HEIGHT: f64 = 10.0;
const HOLE: f64 = 3.0;

fn transformed(topo: &mut Topology, solid: SolidId, matrix: &Mat4) -> SolidId {
    crate::transform::transform_solid(topo, solid, matrix).unwrap();
    solid
}

fn holed_box(topo: &mut Topology) -> SolidId {
    let solid = crate::primitives::make_box(topo, BOX, BOX, BOX_HEIGHT).unwrap();
    let hole = crate::primitives::make_cylinder(topo, HOLE, BOX_HEIGHT + 4.0).unwrap();
    let hole = transformed(topo, hole, &Mat4::translation(10.0, 10.0, -2.0));
    crate::boolean::boolean(topo, crate::boolean::BooleanOp::Cut, solid, hole).unwrap()
}

/// The plane through `point` with unit `normal`, as the section sees it.
fn cut(topo: &mut Topology, solid: SolidId, point: Point3, normal: Vec3) -> Section {
    section(topo, solid, point, normal)
        .unwrap_or_else(|error| panic!("section at {point:?} along {normal:?}: {error}"))
}

/// The axis a ruling must run along, and the cylinder it must lie on.
struct Axis {
    origin: Point3,
    direction: Vec3,
    radius: f64,
}

impl Axis {
    fn distance(&self, p: Point3) -> f64 {
        let w = p - self.origin;
        (w - self.direction * w.dot(self.direction)).length()
    }

    /// Whether the line from `a` to `b` is a ruling: both ends on the
    /// cylinder, the chord along the axis.
    fn holds(&self, a: Point3, b: Point3) -> bool {
        let along = b - a;
        along.length() > 1e-6
            && (self.distance(a) - self.radius).abs() <= 1e-9
            && (self.distance(b) - self.radius).abs() <= 1e-9
            && along.cross(self.direction).length() <= 1e-9 * along.length()
    }
}

/// Checks the section's faces and returns the lengths of its rulings on
/// `axis`: `faces` faces with no holes, `area` in all (to 1e-9 relative),
/// every vertex on the plane and every edge a line.
fn assert_section(
    topo: &Topology,
    sec: &Section,
    (point, normal): (Point3, Vec3),
    faces: usize,
    area: f64,
    axis: &Axis,
) -> Vec<f64> {
    assert_eq!(sec.faces.len(), faces, "section face count");
    let mut total = 0.0;
    let mut rulings = Vec::new();
    for &face in &sec.faces {
        let data = topo.face(face).unwrap();
        assert!(data.inner_wires().is_empty(), "a bore crossing is no hole");
        for oriented in topo.wire(data.outer_wire()).unwrap().edges() {
            let edge = topo.edge(oriented.edge()).unwrap();
            assert!(
                matches!(edge.curve(), EdgeCurve::Line),
                "section edge {} is not a line",
                edge.curve().type_tag()
            );
            let a = topo.vertex(edge.start()).unwrap().point();
            let b = topo.vertex(edge.end()).unwrap().point();
            for p in [a, b] {
                assert!(
                    normal.dot(p - point).abs() <= 1e-9,
                    "section vertex {p:?} off the plane"
                );
            }
            if axis.holds(a, b) {
                rulings.push((b - a).length());
            }
        }
        total += crate::measure::face_area(topo, face, 0.01).unwrap();
    }
    assert!(
        (total - area).abs() <= 1e-9 * area,
        "section area {total}, expected {area}"
    );
    rulings
}

fn z_axis(origin: Point3, radius: f64) -> Axis {
    Axis {
        origin,
        direction: Vec3::new(0.0, 0.0, 1.0),
        radius,
    }
}

/// The unit normal at `angle` round the z axis, square to it.
fn horizontal(angle: f64) -> Vec3 {
    Vec3::new(angle.cos(), angle.sin(), 0.0)
}

/// A plane holding the axis of a solid cylinder cuts it in the rectangle
/// between two rulings, `2r × h`, at every turn of the plane (angle 0 holds
/// the lateral face's seam).
#[test]
fn a_plane_through_a_cylinders_axis_cuts_a_rectangle() {
    for angle in [0.0, 0.3, FRAC_PI_2, 2.0, 4.1] {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_cylinder(&mut topo, RADIUS, HEIGHT).unwrap();
        let normal = horizontal(angle);
        let point = Point3::new(0.0, 0.0, 3.0);
        let sec = cut(&mut topo, solid, point, normal);
        let rulings = assert_section(
            &topo,
            &sec,
            (point, normal),
            1,
            2.0 * RADIUS * HEIGHT,
            &z_axis(Point3::new(0.0, 0.0, 0.0), RADIUS),
        );
        assert_eq!(rulings.len(), 2, "angle {angle}: two rulings");
        for length in rulings {
            assert!((length - HEIGHT).abs() <= 1e-9, "ruling length {length}");
        }
    }
}

/// Off the axis by `c < r`, the rulings are `2√(r² − c²)` apart.
#[test]
fn a_plane_off_a_cylinders_axis_inside_its_radius_cuts_a_narrower_rectangle() {
    for (angle, c) in [(0.0, 3.0), (1.0, -4.0), (2.5, 4.999), (5.0, 0.5)] {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_cylinder(&mut topo, RADIUS, HEIGHT).unwrap();
        let normal = horizontal(angle);
        let point = Point3::new(0.0, 0.0, 0.0) + normal * c;
        let sec = cut(&mut topo, solid, point, normal);
        let width = 2.0 * RADIUS.mul_add(RADIUS, -(c * c)).sqrt();
        let rulings = assert_section(
            &topo,
            &sec,
            (point, normal),
            1,
            width * HEIGHT,
            &z_axis(Point3::new(0.0, 0.0, 0.0), RADIUS),
        );
        assert_eq!(rulings.len(), 2, "offset {c}: two rulings");
    }
}

/// Tangent, the plane meets the cylinder in one ruling, which bounds no
/// material: an empty section, as for a plane touching a box's edge from
/// outside its faces. Just outside, it misses.
#[test]
fn a_plane_tangent_to_or_just_outside_a_cylinder_cuts_nothing() {
    for (angle, c) in [
        (FRAC_PI_2, RADIUS),
        (0.7, RADIUS),
        (0.7, -RADIUS),
        (0.7, RADIUS + 1e-9),
        (0.7, RADIUS + 1e-6),
        (FRAC_PI_2, RADIUS + 1e-3),
        (3.0, RADIUS + 1.0),
    ] {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_cylinder(&mut topo, RADIUS, HEIGHT).unwrap();
        let normal = horizontal(angle);
        let point = Point3::new(0.0, 0.0, 5.0) + normal * c;
        let sec = cut(&mut topo, solid, point, normal);
        assert!(
            sec.faces.is_empty(),
            "angle {angle}, offset {c}: {} faces",
            sec.faces.len()
        );
    }
}

/// A cylinder whose axis runs along no coordinate axis, cut through its
/// axis and off it: the carrier's own frame, not the world's.
#[test]
fn a_tilted_cylinder_cut_along_its_axis() {
    let rotation = Mat4::rotation_z(0.4) * Mat4::rotation_x(0.9);
    let mut topo = Topology::new();
    let solid = crate::primitives::make_cylinder(&mut topo, RADIUS, HEIGHT).unwrap();
    let solid = transformed(&mut topo, solid, &rotation);
    let solid = transformed(&mut topo, solid, &Mat4::translation(3.0, -2.0, 7.0));
    let origin = Point3::new(3.0, -2.0, 7.0);
    let direction = rotation.mul_point(Point3::new(0.0, 0.0, 1.0))
        - rotation.mul_point(Point3::new(0.0, 0.0, 0.0));
    let axis = Axis {
        origin,
        direction,
        radius: RADIUS,
    };
    // A unit normal square to the axis.
    let normal = direction
        .cross(Vec3::new(1.0, 0.0, 0.0))
        .normalize()
        .unwrap();
    for c in [0.0, 2.0, -3.5] {
        let mut topo = topo.clone();
        let point = origin + direction * 4.0 + normal * c;
        let sec = cut(&mut topo, solid, point, normal);
        let width = 2.0 * RADIUS.mul_add(RADIUS, -(c * c)).sqrt();
        let rulings = assert_section(&topo, &sec, (point, normal), 1, width * HEIGHT, &axis);
        assert_eq!(rulings.len(), 2, "offset {c}: two rulings");
        for length in rulings {
            assert!((length - HEIGHT).abs() <= 1e-9, "ruling length {length}");
        }
    }
}

/// A plane through the bore of a box with a through-hole, parallel to the
/// hole's axis, cuts the box's rectangle less the strip between the two
/// rulings: two rectangles, each ending on a ruling of the bore.
#[test]
fn a_plane_through_a_bore_parallel_to_its_axis_leaves_two_rectangles() {
    let center = Point3::new(10.0, 10.0, 0.0);
    // (normal, offset from the axis, length of the cut across the box).
    let cases = [
        (horizontal(FRAC_PI_2), 0.0, BOX),
        (horizontal(0.0), 0.0, BOX),
        (horizontal(FRAC_PI_2), 2.0, BOX),
        (horizontal(0.0), -2.9, BOX),
        // x + 2y = 30 (through the axis): from (0, 15) to (20, 5).
        (
            Vec3::new(1.0, 2.0, 0.0).normalize().unwrap(),
            0.0,
            500.0_f64.sqrt(),
        ),
        // Between two of the hole rim's 32 samples: the rulings are
        // 0.155 apart, under the 0.59 between samples.
        (horizontal(FRAC_PI_2), 2.999, BOX),
    ];
    for (normal, c, across) in cases {
        let mut topo = Topology::new();
        let solid = holed_box(&mut topo);
        let point = center + normal * c + Vec3::new(0.0, 0.0, 4.0);
        let sec = cut(&mut topo, solid, point, normal);
        let gap = 2.0 * HOLE.mul_add(HOLE, -(c * c)).sqrt();
        let rulings = assert_section(
            &topo,
            &sec,
            (point, normal),
            2,
            (across - gap) * BOX_HEIGHT,
            &z_axis(center, HOLE),
        );
        assert_eq!(rulings.len(), 2, "offset {c}: one ruling on each side");
        for length in rulings {
            assert!(
                (length - BOX_HEIGHT).abs() <= 1e-9,
                "ruling length {length}"
            );
        }
    }
}

/// Tangent to the bore, or just clear of it, the plane cuts the box's
/// whole rectangle: the line contact removes no material.
#[test]
fn a_plane_tangent_to_or_clear_of_a_bore_cuts_the_whole_rectangle() {
    let center = Point3::new(10.0, 10.0, 0.0);
    for (angle, c) in [
        (FRAC_PI_2, HOLE),
        (0.0, -HOLE),
        (FRAC_PI_2, HOLE + 1e-9),
        (FRAC_PI_2, HOLE + 1e-3),
        (0.0, HOLE + 2.0),
    ] {
        let mut topo = Topology::new();
        let solid = holed_box(&mut topo);
        let normal = horizontal(angle);
        let point = center + normal * c + Vec3::new(0.0, 0.0, 4.0);
        let sec = cut(&mut topo, solid, point, normal);
        let rulings = assert_section(
            &topo,
            &sec,
            (point, normal),
            1,
            BOX * BOX_HEIGHT,
            &z_axis(center, HOLE),
        );
        assert!(rulings.is_empty(), "offset {c}: no ruling, got {rulings:?}");
        let outline = topo
            .wire(topo.face(sec.faces[0]).unwrap().outer_wire())
            .unwrap();
        assert_eq!(outline.edges().len(), 4, "offset {c}: the box's rectangle");
    }
}

/// A hole along x through the box, cut by planes holding its axis: the
/// rulings run along x, and the planar faces the bore pierces (the box's
/// ends, and its top and bottom in the second plane) are split at the bore.
#[test]
fn a_bore_along_x_cut_through_its_axis() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, BOX, BOX, BOX_HEIGHT).unwrap();
    let hole = crate::primitives::make_cylinder(&mut topo, HOLE, BOX + 4.0).unwrap();
    let hole = transformed(&mut topo, hole, &Mat4::rotation_y(FRAC_PI_2));
    let hole = transformed(&mut topo, hole, &Mat4::translation(-2.0, 10.0, 5.0));
    let solid =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, solid, hole).unwrap();
    let axis = Axis {
        origin: Point3::new(0.0, 10.0, 5.0),
        direction: Vec3::new(1.0, 0.0, 0.0),
        radius: HOLE,
    };
    // z = 5: the box's 20 × 20 less a 6-wide strip; y = 10: its 20 × 10.
    for (normal, area) in [
        (Vec3::new(0.0, 0.0, 1.0), BOX * (BOX - 2.0 * HOLE)),
        (Vec3::new(0.0, 1.0, 0.0), BOX * (BOX_HEIGHT - 2.0 * HOLE)),
    ] {
        let mut topo = topo.clone();
        let point = Point3::new(7.0, 10.0, 5.0);
        let sec = cut(&mut topo, solid, point, normal);
        let rulings = assert_section(&topo, &sec, (point, normal), 2, area, &axis);
        assert_eq!(rulings.len(), 2, "{normal:?}: two rulings");
        for length in rulings {
            assert!((length - BOX).abs() <= 1e-9, "ruling length {length}");
        }
    }
}

/// A half cylinder (a cylinder less the box on `x > 0`) has a lateral face
/// that is no two-rim band: two half rims and two lines. Its rulings are
/// clipped to its trims: off the flat face's plane only the one at `x < 0`
/// is on the face; square to it, both are; tangent, none.
#[test]
fn a_half_cylinders_wall_keeps_only_its_own_rulings() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_cylinder(&mut topo, RADIUS, HEIGHT).unwrap();
    let knife = crate::primitives::make_box(&mut topo, 20.0, 40.0, 20.0).unwrap();
    let knife = transformed(&mut topo, knife, &Mat4::translation(0.0, -20.0, -5.0));
    let solid =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, solid, knife).unwrap();
    let axis = z_axis(Point3::new(0.0, 0.0, 0.0), RADIUS);
    // (point, normal, area, rulings): y = 3 runs from the ruling at x = −4
    // to the flat face; x = −3 between the rulings at y = ±4.
    let cases = [
        (
            Point3::new(0.0, 3.0, 5.0),
            Vec3::new(0.0, 1.0, 0.0),
            4.0 * HEIGHT,
            1,
        ),
        (
            Point3::new(-3.0, 0.0, 5.0),
            Vec3::new(1.0, 0.0, 0.0),
            8.0 * HEIGHT,
            2,
        ),
    ];
    for (point, normal, area, count) in cases {
        let mut topo = topo.clone();
        let sec = cut(&mut topo, solid, point, normal);
        let rulings = assert_section(&topo, &sec, (point, normal), 1, area, &axis);
        assert_eq!(rulings.len(), count, "{point:?}: rulings");
    }
    let mut tangent = topo.clone();
    let sec = cut(
        &mut tangent,
        solid,
        Point3::new(-RADIUS, 0.0, 5.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    assert!(sec.faces.is_empty(), "tangent: {} faces", sec.faces.len());
}

/// A plane tilted off the axis by `1e-10` leaves it by `1e-9` over the
/// height, within `tol.linear`: parallel, and cut in rulings. Tilted by
/// `1e-6` it leaves it by `1e-5`: a loop that would cross both rims, still
/// refused. And a band so long that even an angular-tolerance tilt leaves
/// the axis by more than `tol.linear` is refused, not divided by zero.
#[test]
fn only_a_plane_parallel_within_tolerance_is_cut_in_rulings() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_cylinder(&mut topo, RADIUS, HEIGHT).unwrap();
    let point = Point3::new(0.0, 0.0, 5.0);

    let normal = Vec3::new(0.0, 1.0, 1e-10).normalize().unwrap();
    let mut parallel = topo.clone();
    let sec = cut(&mut parallel, solid, point, normal);
    let rulings = assert_section(
        &parallel,
        &sec,
        (point, normal),
        1,
        2.0 * RADIUS * HEIGHT,
        &z_axis(Point3::new(0.0, 0.0, 0.0), RADIUS),
    );
    assert_eq!(rulings.len(), 2);

    let tilted = Vec3::new(0.0, 1.0, 1e-6).normalize().unwrap();
    let mut oblique = topo.clone();
    assert!(matches!(
        section(&mut oblique, solid, point, tilted),
        Err(crate::OperationsError::Unsupported { .. })
    ));

    let mut long = Topology::new();
    let solid = crate::primitives::make_cylinder(&mut long, RADIUS, 1e6).unwrap();
    let normal = Vec3::new(0.0, 1.0, 1e-12).normalize().unwrap();
    assert!(matches!(
        section(&mut long, solid, Point3::new(0.0, 0.0, 5e5), normal),
        Err(crate::OperationsError::Unsupported { .. })
    ));
}

/// A plate with a square through-hole, cut square to it through the hole:
/// the planar top and bottom faces carry the hole as an inner wire, and the
/// cut must break at it rather than bridge it. Two rectangles, no cylinder.
#[test]
fn a_plane_through_a_square_hole_breaks_the_faces_it_crosses() {
    let mut topo = Topology::new();
    let plate = crate::primitives::make_box(&mut topo, 10.0, 10.0, 2.0).unwrap();
    let hole = crate::primitives::make_box(&mut topo, 2.0, 2.0, 4.0).unwrap();
    let hole = transformed(&mut topo, hole, &Mat4::translation(4.0, 4.0, -1.0));
    let solid =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, plate, hole).unwrap();
    let point = Point3::new(5.0, 0.0, 0.0);
    let normal = Vec3::new(1.0, 0.0, 0.0);
    let sec = cut(&mut topo, solid, point, normal);
    // No cylinder here: the hole's walls at y = 4 and 6 end the faces,
    // each a line from z = 0 to 2, square to the plate.
    let walls = assert_section(
        &topo,
        &sec,
        (point, normal),
        2,
        (10.0 - 2.0) * 2.0,
        &z_axis(Point3::new(5.0, 5.0, 0.0), 1.0),
    );
    assert_eq!(walls, [2.0, 2.0], "each rectangle ends on a hole wall");
}

/// A plane lying along a square bore's wall within tolerance touches the
/// hole's corners without crossing the hole: the cut is the slab's whole
/// `6 × 2` rectangle, not two rectangles with the `2 × 2` strip under the
/// hole left out (review of #2176). Only a curved trim's exact roots open a
/// gap between two points on the plane.
#[test]
fn a_plane_along_a_square_bores_wall_within_tolerance_cuts_the_whole_slab() {
    for x in [1.0, 1.0 + 5e-8, 1.0 + 9e-8] {
        let mut topo = Topology::new();
        let slab = crate::primitives::make_box(&mut topo, 6.0, 6.0, 2.0).unwrap();
        let slab = transformed(&mut topo, slab, &Mat4::translation(-3.0, -3.0, 0.0));
        let hole = crate::primitives::make_box(&mut topo, 2.0, 2.0, 4.0).unwrap();
        let hole = transformed(&mut topo, hole, &Mat4::translation(-1.0, -1.0, -1.0));
        let solid =
            crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, slab, hole).unwrap();
        let point = Point3::new(x, 0.0, 0.0);
        let normal = Vec3::new(1.0, 0.0, 0.0);
        let sec = cut(&mut topo, solid, point, normal);
        assert_section(
            &topo,
            &sec,
            (point, normal),
            1,
            6.0 * 2.0,
            &z_axis(Point3::new(0.0, 0.0, 0.0), 1e3),
        );
    }
}

/// A plane just inside a square bore's wall crosses the hole: the hole's
/// corners lie within tolerance of the plane but strictly past it, so the
/// cut breaks at the hole into two `2 × 2` rectangles (re-check of #2176),
/// where on the wall or just outside it it touches the corners only.
#[test]
fn a_plane_just_inside_a_square_bores_wall_breaks_at_the_hole() {
    let mut topo = Topology::new();
    let slab = crate::primitives::make_box(&mut topo, 6.0, 6.0, 2.0).unwrap();
    let slab = transformed(&mut topo, slab, &Mat4::translation(-3.0, -3.0, 0.0));
    let hole = crate::primitives::make_box(&mut topo, 2.0, 2.0, 4.0).unwrap();
    let hole = transformed(&mut topo, hole, &Mat4::translation(-1.0, -1.0, -1.0));
    let solid =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, slab, hole).unwrap();
    let point = Point3::new(1.0 - 5e-8, 0.0, 0.0);
    let normal = Vec3::new(1.0, 0.0, 0.0);
    let sec = cut(&mut topo, solid, point, normal);
    assert_eq!(sec.faces.len(), 2, "section face count");
    let mut total = 0.0;
    for &face in &sec.faces {
        let data = topo.face(face).unwrap();
        assert!(data.inner_wires().is_empty());
        for oriented in topo.wire(data.outer_wire()).unwrap().edges() {
            let edge = topo.edge(oriented.edge()).unwrap();
            let p = topo.vertex(edge.start()).unwrap().point();
            // The hole's corners are kept as the section's vertices, within
            // tolerance of the plane, as every face through them sees them.
            assert!(normal.dot(p - point).abs() <= 1e-7, "{p:?} off the plane");
            assert!(p.y().abs() >= 1.0 - 1e-12, "{p:?} inside the hole");
        }
        total += crate::measure::face_area(&topo, face, 0.01).unwrap();
    }
    assert!((total - 8.0).abs() <= 1e-9 * 8.0, "section area {total}");
}

/// The same slab moved two million units along y, parallel to the plane:
/// the signed distances are unchanged, and so is the section. Just inside
/// the wall it breaks at the hole, on the wall it is the whole slab, the
/// rounding of coordinates that large far under the 5e-8 offset (re-check
/// of #2176).
#[test]
fn a_bore_far_from_the_origin_is_crossed_as_near_it() {
    let mut topo = Topology::new();
    let slab = crate::primitives::make_box(&mut topo, 6.0, 6.0, 2.0).unwrap();
    let slab = transformed(&mut topo, slab, &Mat4::translation(-3.0, -3.0, 0.0));
    let hole = crate::primitives::make_box(&mut topo, 2.0, 2.0, 4.0).unwrap();
    let hole = transformed(&mut topo, hole, &Mat4::translation(-1.0, -1.0, -1.0));
    let solid =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, slab, hole).unwrap();
    let solid = transformed(&mut topo, solid, &Mat4::translation(0.0, 2e6, 0.0));
    let normal = Vec3::new(1.0, 0.0, 0.0);
    for (x, y, faces, area) in [
        (1.0 - 5e-8, 0.0, 2, 8.0),
        (1.0 - 5e-8, 2e6, 2, 8.0),
        (1.0, 0.0, 1, 12.0),
        (1.0, 2e6, 1, 12.0),
    ] {
        let point = Point3::new(x, y, 0.0);
        let mut cut_topo = topo.clone();
        let sec = cut(&mut cut_topo, solid, point, normal);
        assert_eq!(sec.faces.len(), faces, "faces at x = {x}, point y = {y}");
        let total: f64 = sec
            .faces
            .iter()
            .map(|&face| crate::measure::face_area(&cut_topo, face, 0.01).unwrap())
            .sum();
        assert!(
            (total - area).abs() <= 1e-6 * area,
            "area {total} at x = {x}, point y = {y}"
        );
    }
}

/// The same slab at the origin, cut by one plane given through points far
/// along it: a coordinate the normal does not weight adds no rounding to a
/// signed distance, so it must not hide a crossing either. Just inside the
/// wall (5e-9 and 5e-8) the cut breaks at the hole wherever the point is,
/// on the wall it is the whole slab (re-check of #2176).
#[test]
fn where_a_plane_is_given_along_it_does_not_change_its_section() {
    let mut topo = Topology::new();
    let slab = crate::primitives::make_box(&mut topo, 6.0, 6.0, 2.0).unwrap();
    let slab = transformed(&mut topo, slab, &Mat4::translation(-3.0, -3.0, 0.0));
    let hole = crate::primitives::make_box(&mut topo, 2.0, 2.0, 4.0).unwrap();
    let hole = transformed(&mut topo, hole, &Mat4::translation(-1.0, -1.0, -1.0));
    let solid =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, slab, hole).unwrap();
    let normal = Vec3::new(1.0, 0.0, 0.0);
    for (x, faces, area) in [(1.0 - 5e-9, 2, 8.0), (1.0 - 5e-8, 2, 8.0), (1.0, 1, 12.0)] {
        for (y, z) in [(0.0, 0.0), (2e6, 0.0), (1.5e7, -1e9), (-1e12, 3e11)] {
            let point = Point3::new(x, y, z);
            let mut cut_topo = topo.clone();
            let sec = cut(&mut cut_topo, solid, point, normal);
            assert_eq!(sec.faces.len(), faces, "faces through {point:?}");
            let total: f64 = sec
                .faces
                .iter()
                .map(|&face| crate::measure::face_area(&cut_topo, face, 0.01).unwrap())
                .sum();
            assert!(
                (total - area).abs() <= 1e-6 * area,
                "area {total} through {point:?}"
            );
        }
    }
}

/// The same slab turned 45° about z and scaled by √2, cut by `x + y = 1`,
/// which holds the bore's wall exactly: its corners' signed distances are
/// zero but for rounding (`±2.2e-16`), which depends on the point given
/// for the plane.
/// Either way the plane touches the corners without crossing the hole: one
/// face, the slab's whole `6√2 × 2` (re-check of #2176).
#[test]
fn a_plane_holding_a_turned_bores_wall_touches_it_whatever_its_point() {
    let mut topo = Topology::new();
    let slab = crate::primitives::make_box(&mut topo, 6.0, 6.0, 2.0).unwrap();
    let slab = transformed(&mut topo, slab, &Mat4::translation(-3.0, -3.0, 0.0));
    let hole = crate::primitives::make_box(&mut topo, 2.0, 2.0, 4.0).unwrap();
    let hole = transformed(&mut topo, hole, &Mat4::translation(-1.0, -1.0, -1.0));
    let solid =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, slab, hole).unwrap();
    // (x, y, z) → (x − y + 6.5, x + y − 7.5, z): the wall x = 1 lands on
    // x + y = 1, its corners at (6.5, −5.5) and (8.5, −7.5).
    let turn = Mat4([
        [1.0, -1.0, 0.0, 6.5],
        [1.0, 1.0, 0.0, -7.5],
        [0.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ]);
    let solid = transformed(&mut topo, solid, &turn);
    let normal = Vec3::new(1.0, 1.0, 0.0).normalize().unwrap();
    // Points along the plane, some (such as (−14.8, 15.8, 0)) leaving the
    // corners a rounding past it.
    for k in -40..=40 {
        let t = f64::from(k) * 0.37;
        let point = Point3::new(t, 1.0 - t, 0.0);
        let mut cut_topo = topo.clone();
        let sec = cut(&mut cut_topo, solid, point, normal);
        assert_section(
            &cut_topo,
            &sec,
            (point, normal),
            1,
            6.0 * std::f64::consts::SQRT_2 * 2.0,
            &z_axis(Point3::new(0.0, 0.0, 0.0), 1e3),
        );
    }
}

/// A unit cylinder whose rims are circles of radius `1 + 5e-8`, within
/// tolerance of the wall, cut by `x = 1 + 2.5e-8 − 5e-8·z`: the plane
/// misses the carrier at the bottom rim but crosses both rim circles, the
/// bottom ones near the axis's trace. Each side of the section must join
/// the two rims' crossings on one side of it; pairing a bottom crossing with
/// the top one across the trace makes a bow tie (re-check of #2176). The
/// section is a face whose sides never cross the trace, or a typed refusal.
#[test]
fn rim_crossings_near_the_axis_trace_pair_on_their_own_side() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_cylinder(&mut topo, 1.0, 1.0).unwrap();
    let lateral = remus_topology::explorer::solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&id| matches!(topo.face(id).unwrap().surface(), FaceSurface::Cylinder(_)))
        .unwrap();
    let rims: Vec<_> = topo
        .wire(topo.face(lateral).unwrap().outer_wire())
        .unwrap()
        .edges()
        .iter()
        .map(OrientedEdge::edge)
        .filter(|&edge| matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::Circle(_)))
        .collect();
    assert_eq!(rims.len(), 2);
    for rim in rims {
        let trim = topo.edge(rim).unwrap().trim();
        let EdgeCurve::Circle(circle) = topo.edge(rim).unwrap().curve().clone() else {
            unreachable!()
        };
        let wider = Circle3D::with_axes(
            circle.center(),
            circle.normal(),
            circle.radius() + 5e-8,
            circle.u_axis(),
            circle.v_axis(),
        )
        .unwrap();
        let edge = topo.edge_mut(rim).unwrap();
        edge.set_curve(EdgeCurve::Circle(wider));
        edge.set_trim(trim);
    }
    let normal = Vec3::new(1.0, 0.0, 5e-8).normalize().unwrap();
    let point = Point3::new(1.0 + 2.5e-8, 0.0, 0.0);
    let sec = match section(&mut topo, solid, point, normal) {
        Ok(sec) => sec,
        Err(crate::OperationsError::Unsupported { .. }) => return,
        Err(error) => panic!("section: {error}"),
    };
    assert_eq!(sec.faces.len(), 1);
    for oriented in topo
        .wire(topo.face(sec.faces[0]).unwrap().outer_wire())
        .unwrap()
        .edges()
    {
        let edge = topo.edge(oriented.edge()).unwrap();
        let a = topo.vertex(edge.start()).unwrap().point();
        let b = topo.vertex(edge.end()).unwrap().point();
        for p in [a, b] {
            assert!(normal.dot(p - point).abs() <= 1e-9, "{p:?} off the plane");
        }
        // Rim chords cross the trace; a side keeps to one side of it.
        let rim = (a.z() - b.z()).abs() <= 1e-12;
        assert!(
            rim || a.y() * b.y() >= 0.0,
            "side {a:?} to {b:?} crosses the axis's trace: a bow tie"
        );
    }
}

/// `x = 1 − 1e-8 − 8e-8·z` on a unit cylinder of height 1 leaves the axis
/// by `8e-8` over the height, within `tol.linear` of parallel, but it is
/// nearly tangent: the section's half-width runs from `1.414e-4` at the
/// bottom rim through `3.162e-4` at mid-height to `4.243e-4` at the top, a
/// curve `3.3e-5` off the straight ruling between the rims (review of
/// #2176). Each side is followed by exact section points instead, every
/// chord within `tol.linear` of the curve: the area matches the curve's own
/// integral to that, on a band and on a half cylinder alike. Exactly
/// parallel, the same offset is two straight rulings.
#[test]
fn a_nearly_tangent_plane_only_nearly_parallel_follows_its_curve() {
    let normal = Vec3::new(1.0, 0.0, 8e-8).normalize().unwrap();
    let point = Point3::new(1.0 - 1e-8, 0.0, 0.0);
    // The section's width at height z is 2√(δ(2 − δ)), δ = 1e-8 + 8e-8·z
    // (the plane's slope off vertical changes lengths by 3e-15): Simpson's
    // rule, its error far under the bound below.
    let steps = 200_000_u32;
    let width = |z: f64| {
        let dip = 8e-8_f64.mul_add(z, 1e-8);
        2.0 * (dip * (2.0 - dip)).sqrt()
    };
    let h = 1.0 / f64::from(steps);
    let exact = (0..=steps)
        .map(|k| {
            let weight = if k == 0 || k == steps {
                1.0
            } else if k % 2 == 1 {
                4.0
            } else {
                2.0
            };
            weight * width(f64::from(k) * h)
        })
        .sum::<f64>()
        * h
        / 3.0;
    let check = |topo: &Topology, sec: &Section| {
        assert_eq!(sec.faces.len(), 1);
        let area = crate::measure::face_area(topo, sec.faces[0], 1e-3).unwrap();
        // Two sides of height 1, each within tol.linear of its curve.
        assert!(
            (area - exact).abs() <= 2.0 * 1e-7,
            "area {area}, the curve's {exact}"
        );
        let wire = topo.face(sec.faces[0]).unwrap().outer_wire();
        let edges = topo.wire(wire).unwrap().edges().len();
        assert!(edges > 4, "the sides bend: {edges} edges");
        for oriented in topo.wire(wire).unwrap().edges() {
            let edge = topo.edge(oriented.edge()).unwrap();
            let p = topo.vertex(edge.start()).unwrap().point();
            assert!(normal.dot(p - point).abs() <= 1e-12, "{p:?} off the plane");
            if p.z() > 1e-12 && p.z() < 1.0 - 1e-12 {
                assert!(
                    (p.x().hypot(p.y()) - 1.0).abs() <= 1e-12,
                    "{p:?} off the wall"
                );
            }
        }
    };
    let mut topo = Topology::new();
    let solid = crate::primitives::make_cylinder(&mut topo, 1.0, 1.0).unwrap();
    let mut band = topo.clone();
    let sec = cut(&mut band, solid, point, normal);
    check(&band, &sec);
    // The half cylinder's wall keeps the lateral face's seam as an edge;
    // turned to angle 1 it is clear of the plane (at angle 0 the plane would
    // hold that whole edge within tolerance, a different degeneracy).
    let mut topo = Topology::new();
    let solid = crate::primitives::make_cylinder(&mut topo, 1.0, 1.0).unwrap();
    let solid = transformed(&mut topo, solid, &Mat4::rotation_z(1.0));
    let knife = crate::primitives::make_box(&mut topo, 4.0, 4.0, 4.0).unwrap();
    let knife = transformed(&mut topo, knife, &Mat4::translation(-4.0, -2.0, -1.0));
    let half =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, solid, knife).unwrap();
    let sec = cut(&mut topo, half, point, normal);
    check(&topo, &sec);
    // The same offset exactly parallel is cut in two rulings.
    let mut parallel = Topology::new();
    let solid = crate::primitives::make_cylinder(&mut parallel, 1.0, 1.0).unwrap();
    let normal = Vec3::new(1.0, 0.0, 0.0);
    let sec = cut(&mut parallel, solid, point, normal);
    let width = 2.0 * (1.0 - (1.0 - 1e-8) * (1.0 - 1e-8_f64)).sqrt();
    let rulings = assert_section(
        &parallel,
        &sec,
        (point, normal),
        1,
        width,
        &z_axis(Point3::new(0.0, 0.0, 0.0), 1.0),
    );
    assert_eq!(rulings.len(), 2);
}
