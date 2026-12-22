//! A cylinder whose end disc is crossed by a plane of another solid near its
//! rim, the rim's centre inside that solid.
//!
//! The part of the cylinder outside the other solid is a thin wedge bounded
//! by three faces: a piece of the wall, a segment of the end disc and a
//! segment of the plane. Their three edges share both ends, the two points
//! where the plane crosses the rim: the rim's arc (a circle), the disc's
//! chord (a line) and the wall's plane section (an ellipse). Shell assembly
//! merges edges that share their ends, and its cross-kind pass took the
//! lowest edge id as the group's canonical edge. When that was the rim arc,
//! the ellipse arc was merged into it unchecked (the guard against folding a
//! lens covered line/conic and conic/NURBS pairs, never circle/ellipse), the
//! wall piece collapsed onto one doubled edge and was dropped, and the wedge
//! went with it. Which edge came first depended only on where the
//! cylinder's seam lay: with the seam on the far side of the rim, the cut was
//! refused and the fuse lost the wedge; a cylinder poking out of both caps of
//! a loft kept only one of its two wedges (ruled-loft B4, 0.034 mm³ short).
//!
//! Every result is read against the closed form of the wedge, for each seam
//! angle, every operation in both operand orders, at three scales and
//! placements, and with the rim's centre outside the plane as a control:
//! exact quality, strict validation, the volume and ray-cast material probes.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::curves::Circle3D;
use remus_math::mat::Mat4;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, BooleanQuality, boolean_with_context};
use remus_operations::extrude::extrude_preserving_curves;
use remus_operations::measure::mass_properties;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::transform::transform_solid;
use remus_operations::validate::{Severity, validate_solid};
use remus_topology::Topology;
use remus_topology::builder::{make_planar_face_from_wire, make_polygon_wire};
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

/// Cylinder radius and height (axis z, base at z = 0) at unit scale.
const R: f64 = 1.0;
const H: f64 = 10.0;
/// The cutting plane's tilt about x, in degrees.
const TILT: f64 = 19.0;
/// Edge of the cube whose bottom face is the cutting plane.
const BOX: f64 = 20.0;

/// One placement of the pair.
#[derive(Clone, Copy, Debug)]
struct Setup {
    /// Where the cylinder's seam lies round its axis, in degrees.
    seam: f64,
    /// Height at which the plane crosses the axis (unit scale). Negative:
    /// the rim's centre lies inside the cube.
    zc: f64,
    scale: f64,
    offset: [f64; 3],
}

/// The plane's slope `tan(TILT)` along y.
fn tan() -> f64 {
    TILT.to_radians().tan()
}

impl Setup {
    /// Where the plane meets the base plane `z = 0`: `y0 = −zc / tan`.
    fn y0(self) -> f64 {
        -self.zc / tan()
    }

    /// The wedge of the cylinder under the plane `z = zc + y·tan`, at unit
    /// scale: `tan ∫∫_{y > y0} (y − y0) dA` over the disc, by the segment's
    /// area and first moment.
    fn wedge(self) -> f64 {
        let y0 = self.y0();
        let half_chord = (R * R - y0 * y0).sqrt();
        let area = R * R * (y0 / R).acos() - y0 * half_chord;
        let moment = 2.0 / 3.0 * half_chord.powi(3);
        tan() * (moment - y0 * area)
    }

    fn at(self, p: [f64; 3]) -> Point3 {
        Point3::new(
            p[0] * self.scale + self.offset[0],
            p[1] * self.scale + self.offset[1],
            p[2] * self.scale + self.offset[2],
        )
    }

    /// A point inside the wedge, halfway up it above the middle of its
    /// footprint.
    fn wedge_probe(self) -> Point3 {
        let y = 0.5 * (self.y0() + R);
        let top = self.zc + y * tan();
        self.at([0.0, y, 0.5 * top])
    }

    /// A point inside both solids, on the axis halfway up the cylinder.
    fn shared_probe(self) -> Point3 {
        self.at([0.0, 0.0, 0.5 * H])
    }

    fn build(self, topo: &mut Topology) -> (SolidId, SolidId) {
        let k = self.scale;
        let [ox, oy, oz] = self.offset;
        let cyl = make_cylinder(topo, R * k, H * k).unwrap();
        let (s, c) = self.seam.to_radians().sin_cos();
        place(
            topo,
            cyl,
            [ox, oy, oz],
            [c, s, 0.0],
            [-s, c, 0.0],
            [0.0, 0.0, 1.0],
        );
        let cube = make_box(topo, BOX * k, BOX * k, BOX * k).unwrap();
        // The cube's bottom face is the plane through (0, 0, zc) whose
        // normal is (0, −sin, cos); the cube stands above it.
        let (ts, tc) = TILT.to_radians().sin_cos();
        let y = [0.0, tc, ts];
        let z = [0.0, -ts, tc];
        let half = 0.5 * BOX;
        place(
            topo,
            cube,
            [
                ox - half * k,
                oy - half * y[1] * k,
                oz + (self.zc - half * y[2]) * k,
            ],
            [1.0, 0.0, 0.0],
            y,
            z,
        );
        (cyl, cube)
    }
}

fn place(topo: &mut Topology, s: SolidId, o: [f64; 3], x: [f64; 3], y: [f64; 3], z: [f64; 3]) {
    let m = Mat4([
        [x[0], y[0], z[0], o[0]],
        [x[1], y[1], z[1], o[1]],
        [x[2], y[2], z[2], o[2]],
        [0.0, 0.0, 0.0, 1.0],
    ]);
    transform_solid(topo, s, &m).unwrap();
}

fn exact_only() -> OperationContext {
    let mut context = OperationContext::new();
    context.fallback = FallbackPolicy::ExactOnly;
    context
}

/// Runs `op`, checks quality, validation, volume and material probes.
fn check(
    setup: Setup,
    label: &str,
    op: BooleanOp,
    swap: bool,
    expected: f64,
    probes: &[(Point3, PointClassification)],
) {
    let mut topo = Topology::new();
    let (cyl, cube) = setup.build(&mut topo);
    let (a, b) = if swap { (cube, cyl) } else { (cyl, cube) };
    let out = boolean_with_context(&mut topo, op, a, b, &exact_only())
        .unwrap_or_else(|e| panic!("{setup:?} {label}: refused: {e}"));
    assert!(
        matches!(out.quality, BooleanQuality::Exact),
        "{setup:?} {label}: not exact: {:?}",
        out.quality
    );
    let report = validate_solid(&topo, out.solid).unwrap();
    let errors: Vec<_> = report
        .issues
        .iter()
        .filter(|i| i.severity == Severity::Error)
        .map(|i| i.description.clone())
        .collect();
    assert!(errors.is_empty(), "{setup:?} {label}: invalid: {errors:?}");
    let volume = mass_properties(&topo, out.solid).unwrap().mass;
    let k3 = setup.scale.powi(3);
    let tol = 1e-9 * BOX.powi(3) * k3;
    assert!(
        (volume - expected * k3).abs() <= tol,
        "{setup:?} {label}: volume {volume} against {} (off {:e})",
        expected * k3,
        volume - expected * k3
    );
    for &(point, side) in probes {
        let got = classify_point(&topo, out.solid, point, &ClassifyOptions::default()).unwrap();
        assert_eq!(got, side, "{setup:?} {label}: probe {point:?}");
    }
}

fn run(setup: Setup) {
    let wedge = setup.wedge();
    let cyl = std::f64::consts::PI * R * R * H;
    let cube = BOX.powi(3);
    let inside = PointClassification::Inside;
    let outside = PointClassification::Outside;
    let (w, s) = (setup.wedge_probe(), setup.shared_probe());
    for swap in [false, true] {
        let order = if swap {
            "cube, cylinder"
        } else {
            "cylinder, cube"
        };
        let fuse = format!("fuse ({order})");
        check(
            setup,
            &fuse,
            BooleanOp::Fuse,
            swap,
            cube + wedge,
            &[(w, inside), (s, inside)],
        );
        let common = format!("intersect ({order})");
        check(
            setup,
            &common,
            BooleanOp::Intersect,
            swap,
            cyl - wedge,
            &[(w, outside), (s, inside)],
        );
    }
    check(
        setup,
        "cylinder − cube",
        BooleanOp::Cut,
        false,
        wedge,
        &[(w, inside), (s, outside)],
    );
    check(
        setup,
        "cube − cylinder",
        BooleanOp::Cut,
        true,
        cube - (cyl - wedge),
        &[(w, outside), (s, outside)],
    );
}

/// The rim's centre inside the cube: the wedge is the minor segment's,
/// bounded by a lens of rim arc, chord and section ellipse.
#[test]
fn wedge_under_a_plane_across_the_rim_at_every_seam() {
    for seam in (0..8).map(|k| f64::from(k) * 45.0) {
        run(Setup {
            seam,
            zc: -0.1,
            scale: 1.0,
            offset: [0.0; 3],
        });
    }
}

/// The ruled-loft case's proportions: radius 0.65 against a crossing
/// 0.05 from the rim's centre.
#[test]
fn shallow_wedge_at_every_seam() {
    for seam in (0..8).map(|k| f64::from(k) * 45.0 + 15.0) {
        run(Setup {
            seam,
            zc: -0.05,
            scale: 1.0,
            offset: [0.0; 3],
        });
    }
}

#[test]
fn wedge_at_other_scales_and_placements() {
    for (scale, offset) in [
        (1e-1, [0.0; 3]),
        (1e2, [0.0; 3]),
        (1.0, [250.0, -125.0, 60.0]),
    ] {
        for seam in [90.0, 270.0] {
            run(Setup {
                seam,
                zc: -0.1,
                scale,
                offset,
            });
        }
    }
}

/// Control: the rim's centre outside the cube, so the wedge is the major
/// segment's (this placement was already exact).
#[test]
fn major_wedge_control() {
    for seam in [0.0, 90.0, 270.0] {
        run(Setup {
            seam,
            zc: 0.05,
            scale: 1.0,
            offset: [0.0; 3],
        });
    }
}

/// A half-cylinder wall on an extruded slot uses one unwrapped chart.
/// Clip its left end by 4x + 3z >= -2 (unit coordinates). Both ends
/// of the section ellipse land on the same rim at z = 0.
fn clipped_slot(scale: f64, origin: [f64; 3], angle: f64, swap: bool) {
    use std::f64::consts::{FRAC_PI_2, PI};

    let mut topo = Topology::new();
    let (s, c) = angle.sin_cos();
    let x = Vec3::new(c, s, 0.);
    let y = Vec3::new(-s, c, 0.);
    let z = Vec3::new(0., 0., 1.);
    let at = |u: f64, v: f64, w: f64| {
        Point3::new(origin[0], origin[1], origin[2])
            + x * (scale * u)
            + y * (scale * v)
            + z * (scale * w)
    };
    let corners = [
        at(0., -1., 0.),
        at(2., -1., 0.),
        at(2., 1., 0.),
        at(0., 1., 0.),
    ];
    let wire = make_polygon_wire(&mut topo, &corners, Tolerance::new().linear).unwrap();
    for (i, u, t) in [(1, 2., -FRAC_PI_2), (3, 0., FRAC_PI_2)] {
        let circle = Circle3D::with_axes(at(u, 0., 0.), z, scale, x, y).unwrap();
        let id = topo.wire(wire).unwrap().edges()[i].edge();
        let edge = topo.edge_mut(id).unwrap();
        edge.set_curve(EdgeCurve::Circle(circle));
        edge.set_trim(Some((t, t + PI)));
    }
    let face = make_planar_face_from_wire(&mut topo, wire).unwrap();
    let slot = extrude_preserving_curves(&mut topo, face, z, 3. * scale).unwrap();
    let side = 10. * scale;
    let cube = make_box(&mut topo, side, side, side).unwrap();
    let o = at(2.5, -5., -4.);
    place(
        &mut topo,
        cube,
        [o.x(), o.y(), o.z()],
        [0.8 * c, 0.8 * s, 0.6],
        [-s, c, 0.],
        [-0.6 * c, -0.6 * s, 0.8],
    );
    let (a, b) = if swap { (cube, slot) } else { (slot, cube) };
    let out = boolean_with_context(&mut topo, BooleanOp::Intersect, a, b, &exact_only()).unwrap();
    assert!(matches!(out.quality, BooleanQuality::Exact));
    assert!(validate_solid(&topo, out.solid).unwrap().is_valid());

    assert_shared_ellipse(&topo, out.solid, false, 2);

    // Removed height = 4/3 (-x - 1/2) over the unit disc segment x < -1/2.
    let moment = 3_f64.sqrt() / 4.;
    let area = PI / 3. - moment;
    let expected = 3. * (4. + PI) - (4. / 3.) * (moment - 0.5 * area);
    let volume = mass_properties(&topo, out.solid).unwrap().mass / scale.powi(3);
    assert!((volume - expected).abs() < 1e-9, "{volume} vs {expected}");
    for (h, side) in [
        (0.1, PointClassification::Outside),
        (0.6, PointClassification::Inside),
    ] {
        assert_eq!(
            classify_point(
                &topo,
                out.solid,
                at(-0.75, 0., h),
                &ClassifyOptions::default()
            )
            .unwrap(),
            side
        );
    }
}

#[test]
fn slot_wall_keeps_the_elliptic_section_across_chart_translations() {
    for swap in [false, true] {
        clipped_slot(0.1, [7., 21., -5.], 0., swap);
        clipped_slot(1., [0.; 3], 0., swap);
        clipped_slot(10., [7., 21., -5.], 1.2, swap);
    }
}

fn assert_shared_ellipse(topo: &Topology, solid: SolidId, plane_hole: bool, lens_edges: usize) {
    // A shell can validate even with the flat chord on its cylindrical wall.
    // Require the wall and the cutting plane to share the ellipse.
    let mut wall = None;
    let mut lens = None;
    for id in solid_faces(topo, solid).unwrap() {
        let face = topo.face(id).unwrap();
        let outer = face.outer_wire();
        let wires = if plane_hole && matches!(face.surface(), FaceSurface::Plane { .. }) {
            face.inner_wires()
        } else {
            std::slice::from_ref(&outer)
        };
        for &wire in wires {
            let edges = topo.wire(wire).unwrap().edges();
            for oe in edges {
                if matches!(topo.edge(oe.edge()).unwrap().curve(), EdgeCurve::Ellipse(_)) {
                    match face.surface() {
                        FaceSurface::Cylinder(_) => wall = Some(oe.edge()),
                        FaceSurface::Plane { .. } if edges.len() == lens_edges => {
                            lens = Some(oe.edge());
                        }
                        _ => {}
                    }
                }
            }
        }
    }
    assert!(
        wall.is_some() && wall == lens,
        "wall {wall:?}, lens {lens:?}"
    );
}

/// A tilted plane cuts a wedge at the end of a circular extrusion.
/// Angles run from -a to a. Positive gaps put the crossing inside
/// the arc, negative ones just beyond its end on the straight side.
#[derive(Clone, Copy, Debug)]
enum Rim {
    Segment,
    HalfDisc { tilt: f64, far: f64 },
    BottomSegment { tilt: f64 },
    BottomSector,
}

fn corner_wedge(radius: f64, gap: f64, rim: Rim, translation: [f64; 3]) {
    use std::f64::consts::{FRAC_PI_2, FRAC_PI_3, FRAC_PI_6};
    let bottom = matches!(rim, Rim::BottomSegment { .. } | Rim::BottomSector);
    let sector = matches!(rim, Rim::BottomSector);
    let (a, height, tilt, rotation) = match rim {
        Rim::Segment => (FRAC_PI_3, 1., FRAC_PI_6, 1.1_f64),
        Rim::HalfDisc { tilt, .. } => (FRAC_PI_2, 0.5, tilt.to_radians(), 1.),
        Rim::BottomSegment { tilt } => (FRAC_PI_3, 3., tilt.to_radians(), 1.1),
        Rim::BottomSector => (FRAC_PI_3, 1., 5_f64.to_radians(), 1.1),
    };
    let mut topo = Topology::new();
    let (s, c) = rotation.sin_cos();
    let x = Vec3::new(c, s, 0.);
    let y = Vec3::new(-s, c, 0.);
    let z = Vec3::new(0., 0., 1.);
    let [tx, ty, tz] = translation;
    let origin = Point3::new(tx, ty, tz);
    let centre = origin + x * (radius * a.cos());
    let third = if sector { origin } else { centre };
    let half = y * (radius * a.sin());
    let tol = Tolerance::new().linear;
    let wire = make_polygon_wire(&mut topo, &[centre - half, centre + half, third], tol).unwrap();
    let id = topo.wire(wire).unwrap().edges()[0].edge();
    let edge = topo.edge_mut(id).unwrap();
    let circle = Circle3D::with_axes(origin, z, radius, x, y).unwrap();
    edge.set_curve(EdgeCurve::Circle(circle));
    edge.set_trim(Some((-a, a)));
    let face = make_planar_face_from_wire(&mut topo, wire).unwrap();
    let segment = extrude_preserving_curves(&mut topo, face, z, height * radius).unwrap();

    let near = a - gap / radius;
    let far = match rim {
        Rim::Segment => 0.28 - near,
        Rim::HalfDisc { far, .. } => far,
        Rim::BottomSegment { .. } => near - 1.,
        Rim::BottomSector => 1.1e-7 / radius - a,
    };
    let beta = if bottom { -1. } else { 1. } * f64::midpoint(near, far);
    let axis = x * beta.cos() + y * beta.sin();
    let alpha = 0.5 * (near - far);
    let (sin, cos) = tilt.sin_cos();
    let normal = axis * (if bottom { -sin } else { sin }) + z * cos;
    let along = z.cross(if bottom { -axis } else { axis });
    let up = normal.cross(along);
    let side = 10. * radius;
    let level = if bottom { 0. } else { height };
    let corner =
        origin + axis * (radius * alpha.cos()) + z * (level * radius) - (along + up) * (0.5 * side);
    let cube = make_box(&mut topo, side, side, side).unwrap();
    let xyz = |v: Vec3| [v.x(), v.y(), v.z()];
    place(
        &mut topo,
        cube,
        xyz(corner - Point3::new(0., 0., 0.)),
        xyz(along),
        xyz(up),
        xyz(normal),
    );

    // Integrate tan(tilt) * (projection onto axis - cos(alpha)).
    // For a crossing just past the corner the omitted strip has
    // width and height O(gap/radius), below the volume tolerance.
    let area = alpha - alpha.sin() * alpha.cos();
    let wedge = tilt.tan() * (2. / 3. * alpha.sin().powi(3) - alpha.cos() * area);
    let total = height * if sector { a } else { a - a.cos() * a.sin() };
    let common = if bottom { total - wedge } else { wedge };
    let rest = total - common;
    for (op, lhs, rhs, expected) in [
        (BooleanOp::Cut, segment, cube, rest),
        (BooleanOp::Intersect, segment, cube, common),
        (BooleanOp::Intersect, cube, segment, common),
        (BooleanOp::Cut, cube, segment, 1000. - common),
        (BooleanOp::Fuse, segment, cube, 1000. + rest),
        (BooleanOp::Fuse, cube, segment, 1000. + rest),
    ] {
        let mut t = topo.clone();
        let out = boolean_with_context(&mut t, op, lhs, rhs, &exact_only())
            .unwrap_or_else(|e| panic!("{op:?} {radius} {gap} {lhs:?}: {e}"));
        assert!(matches!(out.quality, BooleanQuality::Exact));
        assert!(validate_solid(&t, out.solid).unwrap().is_valid());
        let volume = mass_properties(&t, out.solid).unwrap().mass / radius.powi(3);
        assert!(
            (volume - expected).abs() < tol / radius,
            "{op:?} {radius} {gap} {volume} vs {expected}"
        );
        // Where the cube remains, the lens bounds a hole in its bottom.
        let plane_hole = op == BooleanOp::Fuse || (op == BooleanOp::Cut && lhs == cube);
        // A cut extending onto the flat side also leaves the short
        // straight piece between the crossing and the wall corner.
        // At x = 0 the chord meets the diameter at y = cos(alpha) / sin(beta).
        let side_piece = matches!(rim, Rim::HalfDisc { .. })
            && radius * (1. - alpha.cos() / beta.sin()) > tol
            && (op == BooleanOp::Fuse || (op == BooleanOp::Cut && lhs == segment));
        assert_shared_ellipse(&t, out.solid, plane_hole, if side_piece { 3 } else { 2 });
        if op == BooleanOp::Intersect {
            let middle = 0.5 * (1. + alpha.cos());
            let depth = 0.5 * tilt.tan() * (middle - alpha.cos());
            for (h, inside) in [(depth, !bottom), (3. * depth, bottom)] {
                let p = origin
                    + axis * (radius * middle)
                    + z * (radius * if bottom { h } else { height - h });
                assert_eq!(
                    classify_point(&t, out.solid, p, &ClassifyOptions::default()).unwrap(),
                    if inside {
                        PointClassification::Inside
                    } else {
                        PointClassification::Outside
                    }
                );
            }
        }
        if (op == BooleanOp::Intersect && !bottom)
            || (bottom && op == BooleanOp::Cut && lhs == segment)
        {
            // No extra arc sewn into the plane at a discarded split point.
            let faces = solid_faces(&t, out.solid).unwrap();
            assert_eq!(faces.len(), 3);
            for id in faces {
                let f = t.face(id).unwrap();
                let edges = t.wire(f.outer_wire()).unwrap().edges();
                assert_eq!(edges.len(), 2);
                if matches!(f.surface(), FaceSurface::Cylinder(_)) {
                    assert!(edges.iter().any(|oe| matches!(
                        t.edge(oe.edge()).unwrap().curve(),
                        EdgeCurve::Circle(_)
                    )));
                }
            }
        }
    }
}

#[test]
fn partial_wall_keeps_the_wedge_at_a_welded_rim_corner() {
    for radius in [0.1, 0.01, 1.] {
        // The rim crossing can be farther from the corner than the
        // cutting plane. Also check a fully separated crossing.
        for gap in [9e-8, 1.1e-7, 2e-7, 1e-3] {
            corner_wedge(radius, gap, Rim::Segment, [0.; 3]);
        }
    }
}

#[test]
fn half_disc_leaving_through_the_flat_side() {
    for (radius, gap, tilt, far) in [
        (0.01, -7e-8, 30., -0.6),
        (0.01, -9e-8, 45., -0.2),
        (0.002, -5e-8, 20., -0.2),
    ] {
        corner_wedge(radius, gap, Rim::HalfDisc { tilt, far }, [0.; 3]);
    }
}

#[test]
fn segment_cut_at_the_bottom_rim_corner() {
    for origin in [[0.; 3], [0.5, -1., 2.]] {
        for gap in [9e-8, 0., 5e-8, 1e-3] {
            corner_wedge(0.1, gap, Rim::BottomSegment { tilt: 60. }, origin);
        }
    }
}

#[test]
fn sector_with_both_ends_close_to_rim_corners() {
    for origin in [[0.; 3], [0.5, -1., 2.]] {
        for gap in [9e-8, 0.] {
            corner_wedge(0.1, gap, Rim::BottomSector, origin);
        }
    }
}

#[test]
fn small_segment_leaving_through_the_flat_side() {
    corner_wedge(0.01, -5e-8, Rim::BottomSegment { tilt: 45. }, [0.; 3]);
}

/// A sector with two crossings very close to its radial sides.
/// Signed distances along the rim are positive inside the arc. The box
/// occupies the half space above its slanted bottom over the entire sector.
fn sector_pair(
    half_angle: f64,
    radius: f64,
    height: f64,
    tilt: f64,
    level: f64,
    gaps: [f64; 2],
    frame: (Point3, [Vec3; 3]),
) -> (Topology, SolidId, SolidId) {
    let mut topo = Topology::new();
    let (origin, [x, y, z]) = frame;
    let a = half_angle.to_radians();
    let point = |t: f64| origin + x * (radius * t.cos()) + y * (radius * t.sin());
    let wire = make_polygon_wire(
        &mut topo,
        &[point(-a), point(a), origin],
        Tolerance::new().linear,
    )
    .unwrap();
    let id = topo.wire(wire).unwrap().edges()[0].edge();
    let edge = topo.edge_mut(id).unwrap();
    edge.set_curve(EdgeCurve::Circle(
        Circle3D::with_axes(origin, z, radius, x, y).unwrap(),
    ));
    edge.set_trim(Some((-a, a)));
    let face = make_planar_face_from_wire(&mut topo, wire).unwrap();
    let sector = extrude_preserving_curves(&mut topo, face, z, height * radius).unwrap();

    let [left, right] = gaps;
    let (sy, sx) = (-a + left / radius).sin_cos();
    let (ey, ex) = (a - right / radius).sin_cos();
    let (dx, dy) = (ex - sx, ey - sy);
    let length = dx.hypot(dy);
    let (nx, ny) = (dy / length * tilt.signum(), -dx / length * tilt.signum());
    let radial = x * nx + y * ny;
    let (sin, cos) = tilt.abs().to_radians().sin_cos();
    let d = sin * (nx * sx + ny * sy) + cos * level;
    let normal = radial * sin + z * cos;
    let along = z.cross(radial);
    let up = normal.cross(along);
    let corner =
        origin + normal * (d * radius) - along * (0.47 * 12. * radius) - up * (0.53 * 12. * radius);
    let side = 12. * radius;
    let cube = make_box(&mut topo, side, side, side).unwrap();
    let xyz = |v: Vec3| [v.x(), v.y(), v.z()];
    place(
        &mut topo,
        cube,
        xyz(corner - Point3::new(0., 0., 0.)),
        xyz(along),
        xyz(up),
        xyz(normal),
    );
    (topo, sector, cube)
}

fn flat_frame() -> (Point3, [Vec3; 3]) {
    let (s, c) = 1_f64.sin_cos();
    (
        Point3::new(0., 0., 0.),
        [
            Vec3::new(c, s, 0.),
            Vec3::new(-s, c, 0.),
            Vec3::new(0., 0., 1.),
        ],
    )
}

// Independent volumes below integrate the clipped column height over
// the sector in polar coordinates, at unit radius. Along each ray the
// height is affine in radius, clamped to [0, height]. Integrate r times
// that height piecewise, then integrate over angle by adaptive Simpson.
fn check_sector(
    mut pair: (Topology, SolidId, SolidId),
    radius: f64,
    op: BooleanOp,
    cube_first: bool,
    expected: f64,
    allow_refusal: bool,
) {
    let (topo, sector, cube) = &mut pair;
    let (a, b) = if cube_first {
        (*cube, *sector)
    } else {
        (*sector, *cube)
    };
    let result = boolean_with_context(topo, op, a, b, &exact_only());
    if allow_refusal
        && matches!(
            result,
            Err(remus_operations::OperationsError::ExactOnlyUnattainable { .. })
        )
    {
        return;
    }
    let out = result.unwrap();
    assert!(matches!(out.quality, BooleanQuality::Exact));
    assert!(validate_solid(topo, out.solid).unwrap().is_valid());
    let tol = Tolerance::new().linear;
    let volume = mass_properties(topo, out.solid).unwrap().mass / radius.powi(3);
    assert!(
        (volume - expected).abs() < tol / radius,
        "{op:?} {volume} vs {expected}"
    );
    for id in solid_faces(topo, out.solid).unwrap() {
        let face = topo.face(id).unwrap();
        if let FaceSurface::Cylinder(c) = face.surface() {
            for oe in topo.wire(face.outer_wire()).unwrap().edges() {
                let edge = topo.edge(oe.edge()).unwrap();
                let p = topo.vertex(edge.start()).unwrap().point();
                let q = topo.vertex(edge.end()).unwrap().point();
                let (lo, hi) = edge.strict_domain().unwrap();
                let mid = edge
                    .curve()
                    .evaluate_with_endpoints(f64::midpoint(lo, hi), p, q);
                let v = mid - c.origin();
                assert!(((v - c.axis() * v.dot(c.axis())).length() - c.radius()).abs() < tol);
            }
        }
    }
}

#[test]
fn sector_separate_splits_near_two_corners() {
    let pair = sector_pair(75., 0.1, 1., -20., 1., [9e-7, 2e-7], flat_frame());
    let common = 0.007_850_685_790_543_7;
    for cube_first in [false, true] {
        check_sector(
            pair.clone(),
            0.1,
            BooleanOp::Intersect,
            cube_first,
            common,
            false,
        );
    }
    check_sector(pair, 0.1, BooleanOp::Cut, true, 1728. - common, false);
}

#[test]
fn sector_cut_remains_measurable() {
    let pair = sector_pair(75., 10., 3., 30., 0., [2e-7, 1.1e-7], flat_frame());
    check_sector(
        pair,
        10.,
        BooleanOp::Cut,
        false,
        0.012_452_439_274_445_8,
        false,
    );
}

#[test]
fn sector_side_exit_cannot_close_a_false_union() {
    let pair = sector_pair(75., 10., 1., -5., 0., [2e-5, -1.5e-7], flat_frame());
    check_sector(
        pair,
        10.,
        BooleanOp::Fuse,
        true,
        1_728.028_584_685_610_4,
        true,
    );
}

#[test]
fn sector_chord_cannot_replace_a_wall_section() {
    let frame = (
        Point3::new(
            22.801_406_915_987_954,
            173.270_167_309_328_49,
            -6.304_687_412_244_903,
        ),
        [
            Vec3::new(
                -0.756_956_995_843_642_1,
                -0.605_396_181_555_133_1,
                -0.245_990_995_367_376_92,
            ),
            Vec3::new(
                0.611_326_542_282_820_6,
                -0.789_045_401_474_796_6,
                0.060_722_426_763_165_51,
            ),
            Vec3::new(
                -0.230_859_188_996_018_37,
                -0.104_416_558_887_666_5,
                0.967_368_191_065_924_5,
            ),
        ],
    );
    let pair = sector_pair(75., 10., 3., -30., 0., [3e-6, 3e-6], frame);
    check_sector(
        pair,
        10.,
        BooleanOp::Intersect,
        false,
        3.738_355_957_938_35,
        true,
    );
}

#[test]
fn sector_half_turn_keeps_an_authoritative_trim() {
    let pair = sector_pair(90., 1., 1., 30., 1., [2e-7, -1.1e-7], flat_frame());
    check_sector(
        pair,
        1.,
        BooleanOp::Intersect,
        false,
        0.384_900_138_649_265,
        true,
    );
}

fn disc_and_prism(r: f64, h: f64, points: &[Point3], height: f64) -> (Topology, SolidId, SolidId) {
    use remus_operations::extrude::extrude;
    use remus_topology::builder::make_circle_edge;
    use remus_topology::face::Face;
    use remus_topology::wire::{OrientedEdge, Wire};

    let mut topo = Topology::new();
    let z = Vec3::new(0.0, 0.0, 1.0);
    // Leave the seam away from the short chord at +x.
    let edge = make_circle_edge(&mut topo, Point3::new(0.0, 0.0, 0.0), z, r, 1e-7).unwrap();
    let rim = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
    let cap = topo.add_face(Face::new(
        rim,
        vec![],
        FaceSurface::Plane { normal: z, d: 0.0 },
    ));
    let disc = extrude(&mut topo, cap, z, h).unwrap();

    let wire = make_polygon_wire(&mut topo, points, 1e-7).unwrap();
    let base = make_planar_face_from_wire(&mut topo, wire).unwrap();
    let prism = extrude(&mut topo, base, z, height).unwrap();
    (topo, disc, prism)
}

/// The prisms share only a cap. The disc's arc bows outside the blank
/// across its shortest side. Counting that arc and the side as a second
/// region of the blank adds an exterior lens with two misoriented edges.
#[test]
fn touching_caps_do_not_add_an_exterior_lens_to_a_cut() {
    for scale in [1.0_f64, 0.01, 100.0] {
        let (r, h) = (4.0 * scale, 2.0 * scale);
        let a = (1.0 - 1.01e-7 / r).acos();
        let angles = [-a, a, 0.65, 1.6, 3.2, 4.1, 5.3];
        let points = angles.map(|t| Point3::new(r * t.cos(), r * t.sin(), -h));
        let (topo, disc, prism) = disc_and_prism(r, h, &points, h);
        let area = 0.5
            * r
            * r
            * angles
                .iter()
                .zip(angles.iter().cycle().skip(1))
                .map(|(u, v)| (v - u).sin())
                .sum::<f64>();
        for (blank, tool, expected) in [
            (prism, disc, area * h),
            (disc, prism, std::f64::consts::PI * r * r * h),
        ] {
            let mut t = topo.clone();
            let out =
                boolean_with_context(&mut t, BooleanOp::Cut, blank, tool, &exact_only()).unwrap();
            assert!(matches!(out.quality, BooleanQuality::Exact));
            assert!(
                validate_solid(&t, out.solid).unwrap().is_valid(),
                "scale {scale}"
            );
            if blank == prism {
                assert_eq!(solid_faces(&t, out.solid).unwrap().len(), angles.len() + 2);
            }
            let volume = mass_properties(&t, out.solid).unwrap().mass;
            assert!((volume - expected).abs() < 1e-12 * expected);
        }
    }
}

/// The near edge of the rectangle is a chord. The arc on its material
/// side has to close the segment, even though it comes from a section.
#[test]
fn overlapping_rectangle_keeps_the_circular_segment() {
    let (r, x) = (4.0_f64, 3.99_f64);
    let b = (r * r - x * x).sqrt();
    let segment = r * r * (x / r).acos() - x * b;
    for side in [1.0, -1.0] {
        let points =
            [(x, -b), (6., -b), (6., b), (x, b)].map(|(u, v)| Point3::new(side * u, side * v, 1.));
        let (topo, disc, rect) = disc_and_prism(r, 2., &points, 1.);
        for (lhs, rhs) in [(rect, disc), (disc, rect)] {
            let mut t = topo.clone();
            let out = boolean_with_context(&mut t, BooleanOp::Intersect, lhs, rhs, &exact_only())
                .unwrap();
            assert!(matches!(out.quality, BooleanQuality::Exact));
            assert!(validate_solid(&t, out.solid).unwrap().is_valid());
            assert_eq!(solid_faces(&t, out.solid).unwrap().len(), 4);
            let volume = mass_properties(&t, out.solid).unwrap().mass;
            assert!((volume - segment).abs() < 1e-12);
        }
    }
}

// A closed and consistently oriented shell can still use a chord off
// the cylinder or a seam vertex off the plane. Check inner wires too.
fn assert_on_carriers(t: &Topology, solid: SolidId) {
    for id in solid_faces(t, solid).unwrap() {
        let surface = t.face(id).unwrap().surface();
        for eid in remus_topology::explorer::face_edges(t, id).unwrap() {
            let edge = t.edge(eid).unwrap();
            let p = t.vertex(edge.start()).unwrap().point();
            let q = t.vertex(edge.end()).unwrap().point();
            let (lo, hi) = edge.strict_domain().unwrap();
            for fraction in [0., 0.25, 0.5, 0.75, 1.] {
                let m = edge
                    .curve()
                    .evaluate_with_endpoints(lo + (hi - lo) * fraction, p, q);
                let error = match surface {
                    FaceSurface::Cylinder(c) => {
                        let v = m - c.origin();
                        ((v - c.axis() * v.dot(c.axis())).length() - c.radius()).abs()
                    }
                    FaceSurface::Plane { normal, d } => {
                        (normal.dot(m - Point3::new(0., 0., 0.)) - d).abs()
                    }
                    _ => panic!("unexpected surface"),
                };
                assert!(
                    error <= Tolerance::new().linear,
                    "{id:?} {eid:?} at {fraction}: {error}"
                );
            }
        }
    }
}

fn exact_or_refused(t: &mut Topology, op: BooleanOp, a: SolidId, b: SolidId) -> Option<SolidId> {
    match boolean_with_context(t, op, a, b, &exact_only()) {
        Err(remus_operations::OperationsError::ExactOnlyUnattainable { .. }) => None,
        Err(error) => panic!("{error}"),
        Ok(out) => {
            assert!(matches!(out.quality, BooleanQuality::Exact));
            assert!(validate_solid(t, out.solid).unwrap().is_valid());
            assert_on_carriers(t, out.solid);
            Some(out.solid)
        }
    }
}

fn cap_pair(
    depth: f64,
    seam: f64,
    reverse: bool,
    hole: bool,
    placement: Option<Mat4>,
) -> (Topology, SolidId, SolidId, f64) {
    use remus_operations::extrude::extrude;
    use remus_topology::{builder::wire_plane, face::Face};

    let r = 0.04;
    let h = r / 2.;
    let a = (1. - depth / r).acos();
    let angles = [-a, a, 0.65, 1.6, 3.2, 4.1, 5.3];
    let mut points = angles.map(|t| Point3::new(r * t.cos(), r * t.sin(), -h));
    if reverse {
        points.reverse();
    }
    let mut t = Topology::new();
    let disc = make_cylinder(&mut t, r, h).unwrap();
    transform_solid(&mut t, disc, &Mat4::rotation_z(seam)).unwrap();
    let w = make_polygon_wire(&mut t, &points, 1e-7).unwrap();
    let u = 0.006;
    let base = if hole {
        let inner = [(-u, -u), (-u, u), (u, u), (u, -u)].map(|(x, y)| Point3::new(x, y, -h));
        let inner = make_polygon_wire(&mut t, &inner, 1e-7).unwrap();
        let (normal, d) = wire_plane(&t, w).unwrap();
        t.add_face(Face::new(w, vec![inner], FaceSurface::Plane { normal, d }))
    } else {
        make_planar_face_from_wire(&mut t, w).unwrap()
    };
    let prism = extrude(&mut t, base, Vec3::new(0., 0., 1.), h).unwrap();
    for id in [disc, prism] {
        if let Some(placement) = &placement {
            transform_solid(&mut t, id, placement).unwrap();
        }
        assert!(validate_solid(&t, id).unwrap().is_valid());
    }
    let area = 0.5
        * r
        * r
        * angles
            .iter()
            .zip(angles.iter().cycle().skip(1))
            .map(|(v, w)| (w - v).sin())
            .sum::<f64>();
    let volume = h * (std::f64::consts::PI * r * r + area - if hole { 4. * u * u } else { 0. });
    (t, disc, prism, volume)
}

/// A seam through a shallow section used to leave a vertical edge off
/// the wall even though the resulting shell passed validation.
#[test]
fn seam_crossing_rectangle_must_keep_the_full_segment_or_refuse() {
    use remus_operations::extrude::extrude;
    let r = 400.0_f64;
    let x = r - 1.5e-7;
    let b = (r * r - x * x).sqrt();
    let points = [(x, -b), (600., -b), (600., b), (x, b)].map(|(x, y)| Point3::new(x, y, 100.));
    let mut topo = Topology::new();
    let disc = make_cylinder(&mut topo, r, 200.).unwrap();
    let wire = make_polygon_wire(&mut topo, &points, 1e-7).unwrap();
    let face = make_planar_face_from_wire(&mut topo, wire).unwrap();
    let rect = extrude(&mut topo, face, Vec3::new(0., 0., 1.), 100.).unwrap();
    let a = (x / r).acos();
    // a - sin(2a)/2, expanded to avoid cancellation at this angle.
    let expected = 100. * r * r * a.powi(3) * (2. / 3. - 2. * a * a / 15.);
    for (lhs, rhs) in [(rect, disc), (disc, rect)] {
        let mut t = topo.clone();
        if let Some(s) = exact_or_refused(&mut t, BooleanOp::Intersect, lhs, rhs) {
            assert!((mass_properties(&t, s).unwrap().mass - expected).abs() < 1e-12);
        }
    }
}

#[test]
fn reversed_touching_cap_must_orient_the_shared_edges_or_refuse() {
    let (topo, disc, prism, expected) = cap_pair(1e-6, 0.3, true, false, None);
    for (lhs, rhs) in [(prism, disc), (disc, prism)] {
        let mut t = topo.clone();
        if let Some(s) = exact_or_refused(&mut t, BooleanOp::Fuse, lhs, rhs) {
            assert!((mass_properties(&t, s).unwrap().mass - expected).abs() < 1e-12);
        }
    }
}

#[test]
fn translated_touching_caps_keep_their_rim_with_or_without_a_hole() {
    for hole in [false, true] {
        let (topo, disc, prism, expected) = cap_pair(
            2.01e-7,
            0.00015,
            false,
            hole,
            Some(Mat4::translation(130.5, -275.25, 97.75)),
        );
        for (lhs, rhs) in [(prism, disc), (disc, prism)] {
            let mut t = topo.clone();
            let s = exact_or_refused(&mut t, BooleanOp::Fuse, lhs, rhs)
                .expect("translated cap must build");
            assert_eq!(
                solid_faces(&t, s).unwrap().len(),
                if hole { 22 } else { 17 }
            );
            assert!((mass_properties(&t, s).unwrap().mass - expected).abs() < 1e-11);
        }
    }
}

/// A touching union retains the exposed disc between each chord and
/// the rim. Volume alone barely responds if a chord replaces a short arc.
#[test]
fn touching_caps_keep_the_exposed_disc_or_refuse() {
    let r = 4.0_f64;
    let a = (1.0 - 1.01e-7 / r).acos();
    for angles in [
        &[-a, a, 0.65, 1.6, 3.2, 4.1, 5.3][..],
        &[-a, a, 1.55, 3.2 - a, 3.2 + a, 4.85],
    ] {
        let points: Vec<_> = angles
            .iter()
            .map(|t| Point3::new(r * t.cos(), r * t.sin(), -2.))
            .collect();
        let (mut topo, disc, prism) = disc_and_prism(r, 2., &points, 2.);
        // This cylinder has its seam directly above the short chord.
        let seam = make_cylinder(&mut topo, r, 2.).unwrap();
        let expected = 2. * std::f64::consts::PI * r * r
            + r * r
                * angles
                    .iter()
                    .zip(angles.iter().cycle().skip(1))
                    .map(|(u, v)| (v - u).sin())
                    .sum::<f64>();
        for (lhs, rhs) in [(prism, disc), (disc, prism), (prism, seam), (seam, prism)] {
            let mut t = topo.clone();
            if let Some(s) = exact_or_refused(&mut t, BooleanOp::Fuse, lhs, rhs) {
                assert!((mass_properties(&t, s).unwrap().mass - expected).abs() < 1e-10);
                let faces = solid_faces(&t, s).unwrap();
                assert_eq!(faces.len(), 2 * angles.len() + 3);
                let wall = faces
                    .into_iter()
                    .find(|&id| matches!(t.face(id).unwrap().surface(), FaceSurface::Cylinder(_)))
                    .unwrap();
                for id in remus_topology::explorer::face_edges(&t, wall).unwrap() {
                    let edge = t.edge(id).unwrap();
                    let p = t.vertex(edge.start()).unwrap().point();
                    let q = t.vertex(edge.end()).unwrap().point();
                    // The seam runs axially. Every rim piece must be circular.
                    if (p.z() - q.z()).abs() < 1e-7 {
                        assert!(matches!(edge.curve(), EdgeCurve::Circle(_)));
                    }
                }
            }
        }
    }
}

/// Two shallow chords meet on the rim. The two lens floors are real
/// material boundaries, even if an open pair of wall fragments is discarded.
#[test]
fn adjacent_chords_leave_both_segment_floors() {
    let r = 4.0_f64;
    let a = (1.0 - 1.01e-7 / r).acos();
    let (x, y) = (r * (2. * a).cos(), r * (2. * a).sin());
    let points = [(x, -y), (6., -y), (6., y), (x, y), (r, 0.)].map(|(u, v)| Point3::new(u, v, 1.));
    let (mut t, disc, prism) = disc_and_prism(r, 2., &points, 1.);
    let solid =
        exact_or_refused(&mut t, BooleanOp::Cut, disc, prism).expect("both floors must survive");
    let expected = 2. * r * r * (std::f64::consts::PI - (a - a.sin() * a.cos()));
    assert!((mass_properties(&t, solid).unwrap().mass - expected).abs() < 1e-11);
    let floors = solid_faces(&t, solid).unwrap().into_iter().filter(|&id| {
        let face = t.face(id).unwrap();
        matches!(face.surface(), FaceSurface::Plane { normal, d } if (normal.z().abs() - 1.).abs() < 1e-12 && (d.abs() - 1.).abs() < 1e-12)
    }).count();
    assert_eq!(floors, 2);
}
