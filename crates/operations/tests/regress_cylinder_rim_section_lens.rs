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
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::boolean::{BooleanOp, BooleanQuality, boolean_with_context};
use remus_operations::measure::mass_properties;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::transform::transform_solid;
use remus_operations::validate::{Severity, validate_solid};
use remus_topology::Topology;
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
