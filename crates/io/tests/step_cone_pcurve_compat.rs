//! STEP cone pcurve compatibility after #2418 (#2244).
//!
//! - A Remus export of a cone placed far from the origin reopens: the lift
//!   certificate's rounding follows the part's size, not its placement.
//! - A 2026.3.2 export whose rim pcurve is a two-pole degree-one B-spline in
//!   the old apex chart reopens as the line it traces, with its knots kept.
#![allow(clippy::expect_used, clippy::panic, clippy::unwrap_used)]

use std::f64::consts::PI;

use remus_io::IoError;
use remus_io::step::{StepImportDiagnostic, read_step_with_report, write_step};
use remus_math::curves2d::Curve2D;
use remus_math::mat::Mat4;
use remus_math::surfaces::ConicalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_operations::copy::copy_and_transform_solid;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::make_box;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

/// The ISO upper-nappe cone in centimetres and degrees: apex (10, 20, 30)
/// mm, axis +Y, rim radius 4 mm at 3 mm above the apex (volume 16π mm³).
const UPPER: &str = include_str!("data/iso_cone_upper_nappe.step");
/// The same cone on the lower nappe (#2418's fixture).
const LOWER: &str = include_str!("data/iso_cone_lower_nappe.step");
/// Written by the committed 2026.3.2 `remus-wasm-io` package's
/// `exportStep` from an upper-nappe cone whose rim pcurve was a two-pole
/// degree-one B-spline with knots 8 and 11. Its rim (#29) keeps that
/// B-spline in the old millimetre/radian apex chart, its seams are lines.
const SPLINE_3_2: &str = include_str!("data/remus_2026_3_2_cone_spline_rim.step");

/// A cone point's offset from the apex, so the check below adds no
/// rounding from the part's placement.
fn cone_offset(cone: &ConicalSurface, u: f64, v: f64) -> Vec3 {
    let (sin_a, cos_a) = cone.half_angle().sin_cos();
    let radial = cone.x_axis() * u.cos() + cone.y_axis() * u.sin();
    (radial * cos_a + cone.axis() * sin_a) * v
}

/// Every explicit cone pcurve follows its oriented edge at 33 trim
/// fractions, the solid is valid and holds 16π mm³. Returns the pcurves.
fn assert_cone_solid(topo: &Topology, solid: SolidId, apex: Point3) -> Vec<Curve2D> {
    assert!(validate_solid(topo, solid).unwrap().is_valid());
    let volume = solid_volume(topo, solid, 0.01).unwrap();
    assert!((volume - 16.0 * PI).abs() < 1e-6 * 16.0 * PI, "{volume}");
    let mut pcurves = Vec::new();
    for face in solid_faces(topo, solid).unwrap() {
        let face = topo.face(face).unwrap();
        let FaceSurface::Cone(cone) = face.surface() else {
            continue;
        };
        assert!((cone.apex() - apex).length() < 1e-6, "{:?}", cone.apex());
        for &bound in face.boundary_loops() {
            for &use_id in topo.face_loop(bound).unwrap().coedges() {
                let coedge = topo.coedge(use_id).unwrap();
                let Some(pcurve) = coedge.pcurve() else {
                    continue;
                };
                let edge = topo.edge(coedge.edge()).unwrap();
                let head = topo.vertex(edge.start()).unwrap().point();
                let tail = topo.vertex(edge.end()).unwrap().point();
                let (from, to) = if matches!(edge.curve(), EdgeCurve::Line) {
                    (0.0, 1.0)
                } else {
                    edge.strict_domain().unwrap()
                };
                let (from, to) = if coedge.is_forward() {
                    (from, to)
                } else {
                    (to, from)
                };
                for i in 0..=32 {
                    let fraction = f64::from(i) / 32.0;
                    let uv = pcurve.evaluate(
                        pcurve.t_start() + fraction * (pcurve.t_end() - pcurve.t_start()),
                    );
                    let expected = edge.curve().evaluate_with_endpoints(
                        from + fraction * (to - from),
                        head,
                        tail,
                    ) - cone.apex();
                    let gap = (cone_offset(cone, uv.x(), uv.y()) - expected).length();
                    assert!(gap < 1e-7, "use {use_id:?} at {fraction}: {gap}");
                }
                pcurves.push(pcurve.curve().clone());
            }
        }
    }
    pcurves
}

/// The ISO lower-nappe fixture with every point moved `dy` cm along +Y.
fn lower_at(dy: &str) -> String {
    LOWER
        .replace("(1., 2., 3.)", &format!("(1., {dy}2., 3.)"))
        .replace("(1., 1.7, 3.)", &format!("(1., {dy}1.7, 3.)"))
        .replace("(1., 1.7, 2.6)", &format!("(1., {dy}1.7, 2.6)"))
}

#[test]
fn far_placed_cone_exports_reopen_on_both_nappes() {
    for (name, source) in [("upper", UPPER), ("lower", LOWER)] {
        let mut topo = Topology::new();
        let source = read_step_with_report(source, &mut topo).unwrap().solids()[0];
        // 1.2e8 mm along the axis was #2244's refusal; the others move the
        // part across and along it by up to 1e9 mm.
        for offset in [
            Vec3::new(0.0, 1e8, 0.0),
            Vec3::new(0.0, 1.2e8, 0.0),
            Vec3::new(-1.2e8, 0.0, 1.2e8),
            Vec3::new(3e8, -1e9, 7e8),
        ] {
            let moved = copy_and_transform_solid(
                &mut topo,
                source,
                &Mat4::translation(offset.x(), offset.y(), offset.z()),
            )
            .unwrap();
            assert!(validate_solid(&topo, moved).unwrap().is_valid());
            let exported = write_step(&topo, &[moved]).unwrap();
            let mut fresh = Topology::new();
            let report = read_step_with_report(&exported, &mut fresh)
                .unwrap_or_else(|error| panic!("{name} at {offset:?}: {error}"));
            assert!(report.diagnostics().is_empty());
            let solid = report.solids()[0];
            assert!(validate_solid(&fresh, solid).unwrap().is_valid());
            let volume = solid_volume(&fresh, solid, 0.01).unwrap();
            assert!((volume - 16.0 * PI).abs() < 1e-6 * 16.0 * PI, "{volume}");
        }
    }

    // The writer leaves out the lower nappe's pcurves, so read the ISO
    // lower-nappe file itself 1.2e8 mm up the axis: its explicit pcurves
    // must still lift, in centimetres and degrees.
    let mut topo = Topology::new();
    let report = read_step_with_report(&lower_at("1200000"), &mut topo).unwrap();
    assert!(report.diagnostics().is_empty());
    let pcurves = assert_cone_solid(
        &topo,
        report.solids()[0],
        Point3::new(10.0, 120_000_020.0, 30.0),
    );
    assert_eq!(pcurves.len(), 3);
}

#[test]
fn far_placed_upper_nappe_traces_follow_their_edges() {
    let mut topo = Topology::new();
    let source = read_step_with_report(UPPER, &mut topo).unwrap().solids()[0];
    let moved =
        copy_and_transform_solid(&mut topo, source, &Mat4::translation(0.0, 1.2e8, 0.0)).unwrap();
    let exported = write_step(&topo, &[moved]).unwrap();
    let mut fresh = Topology::new();
    let report = read_step_with_report(&exported, &mut fresh).unwrap();
    // The writer states the rim's pcurve; the seam's are derived.
    let pcurves = assert_cone_solid(
        &fresh,
        report.solids()[0],
        Point3::new(10.0, 120_000_020.0, 30.0),
    );
    assert!(matches!(pcurves.as_slice(), [Curve2D::Line(_)]));
}

#[test]
fn far_placed_traces_off_their_edges_still_refuse() {
    // Off by 2e-7 mm of axial height (2.5e-7 mm along the generator) and by
    // 1e-5 mm: both past the 1e-7 mm trace tolerance, while one rounding
    // of a coordinate 1.2e8 mm out is 1.5e-8 mm.
    let mut topo = Topology::new();
    let source = read_step_with_report(UPPER, &mut topo).unwrap().solids()[0];
    let moved =
        copy_and_transform_solid(&mut topo, source, &Mat4::translation(0.0, 1.2e8, 0.0)).unwrap();
    let exported = write_step(&topo, &[moved]).unwrap();
    let rim = "3.14159265358979312E0, 3.00000000000000000E0";
    assert_eq!(exported.matches(rim).count(), 1, "{exported}");
    for height in ["3.0000002E0", "3.00001E0"] {
        let off = exported.replace(rim, &format!("3.14159265358979312E0, {height}"));
        let error = read_step_with_report(&off, &mut Topology::new()).unwrap_err();
        assert!(
            matches!(&error, IoError::ParseError { reason } if reason.contains("PCURVE")),
            "{error:?}"
        );
    }
    // The lower nappe at the same placement, off by 2e-7 mm along the axis.
    let off = lower_at("1200000").replace("(0., -0.3)", "(0., -0.30000002)");
    let error = read_step_with_report(&off, &mut Topology::new()).unwrap_err();
    assert!(matches!(error, IoError::ParseError { .. }), "{error:?}");
}

#[test]
fn old_remus_affine_spline_rim_reopens_with_its_knots() {
    let mut topo = Topology::new();
    let report = read_step_with_report(SPLINE_3_2, &mut topo).unwrap();
    // Both seam lines and the B-spline rim are recovered from the old chart.
    assert_eq!(report.diagnostics().len(), 3);
    assert!(report.diagnostics().iter().any(|d| matches!(
        d,
        StepImportDiagnostic::LegacyConePcurve {
            pcurve_entity: 29,
            ..
        }
    )));
    let pcurves = assert_cone_solid(&topo, report.solids()[0], Point3::new(10.0, 20.0, 30.0));
    let knots: Vec<_> = pcurves
        .iter()
        .filter_map(|curve| match curve {
            Curve2D::Nurbs(nurbs) => Some(nurbs.knots().to_vec()),
            _ => None,
        })
        .collect();
    assert_eq!(pcurves.len(), 3);
    assert_eq!(knots, [vec![8.0, 8.0, 11.0, 11.0]]);

    // Written again in the ISO chart, it reopens as is, knots unchanged.
    let exported = write_step(&topo, report.solids()).unwrap();
    assert!(exported.lines().any(|line| {
        let parameters: Vec<_> = line
            .split("PARAMETER_VALUE(")
            .skip(1)
            .filter_map(|slot| slot.split_once(')')?.0.parse::<f64>().ok())
            .collect();
        parameters == [8.0, 11.0]
    }));
    let mut fresh = Topology::new();
    let report = read_step_with_report(&exported, &mut fresh).unwrap();
    assert!(report.diagnostics().is_empty());
    assert_cone_solid(&fresh, report.solids()[0], Point3::new(10.0, 20.0, 30.0));

    // A file the ISO chart reads stays on it under the old writer's header.
    let marked = exported.replace("'remus STEP', 'remus'", "'remus', 'remus'");
    assert_ne!(marked, exported);
    let report = read_step_with_report(&marked, &mut Topology::new()).unwrap();
    assert!(report.diagnostics().is_empty());
}

#[test]
fn old_remus_spline_rims_that_are_not_the_rim_refuse_atomically() {
    let spline = "#25 = B_SPLINE_CURVE_WITH_KNOTS('', 1, (#23, #24), .UNSPECIFIED., .F., .F., (2, 2), (8.00000000000000000E0, 1.10000000000000000E1), .UNSPECIFIED.);";
    assert!(SPLINE_3_2.contains(spline));
    let rim_end = "#24 = CARTESIAN_POINT('', (6.28318530717958623E0, 5.00000000000000000E0));";
    assert!(SPLINE_3_2.contains(rim_end));
    let with_rim = |replacement: &str| SPLINE_3_2.replace(spline, replacement);
    let off_rim_pole = "#78 = CARTESIAN_POINT('', (3.14159265358979312E0, 6.));";
    let cases = [
        // The old writer's header is the only provenance accepted.
        (
            "foreign header",
            SPLINE_3_2.replace("'remus', 'remus'", "'Foreign', 'Foreign'"),
        ),
        // Interior poles off the rim, though both end poles lie on it.
        (
            "quadratic",
            with_rim(&format!(
                "{off_rim_pole}\n#25 = B_SPLINE_CURVE_WITH_KNOTS('', 2, (#23, #78, #24), .UNSPECIFIED., .F., .F., (3, 3), (8., 11.), .UNSPECIFIED.);"
            )),
        ),
        (
            "polyline",
            with_rim(&format!(
                "{off_rim_pole}\n#25 = B_SPLINE_CURVE_WITH_KNOTS('', 1, (#23, #78, #24), .UNSPECIFIED., .F., .F., (2, 1, 2), (8., 9.5, 11.), .UNSPECIFIED.);"
            )),
        ),
        // Unequal weights: on the rim's segment but not affine in its knot.
        (
            "rational",
            with_rim(
                "#25 = ( BOUNDED_CURVE() B_SPLINE_CURVE(1, (#23, #24), .UNSPECIFIED., .F., .F.) B_SPLINE_CURVE_WITH_KNOTS((2, 2), (8., 11.), .UNSPECIFIED.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE((1., 2.)) REPRESENTATION_ITEM('') );",
            ),
        ),
        // Malformed knot multiplicities.
        (
            "malformed",
            with_rim(
                "#25 = B_SPLINE_CURVE_WITH_KNOTS('', 1, (#23, #24), .UNSPECIFIED., .F., .F., (1, 1), (8., 11.), .UNSPECIFIED.);",
            ),
        ),
        // Half a turn, a rim 0.001 mm too high, and a trim past the knots.
        (
            "half turn",
            SPLINE_3_2.replace(
                rim_end,
                "#24 = CARTESIAN_POINT('', (3.14159265358979312E0, 5.00000000000000000E0));",
            ),
        ),
        (
            "offset",
            SPLINE_3_2
                .replace(
                    "#23 = CARTESIAN_POINT('', (0., 5.00000000000000000E0));",
                    "#23 = CARTESIAN_POINT('', (0., 5.001));",
                )
                .replace(rim_end, "#24 = CARTESIAN_POINT('', (6.28318530717958623E0, 5.001));"),
        ),
        (
            "trim past knots",
            SPLINE_3_2.replace(
                "(PARAMETER_VALUE(8.00000000000000000E0)), (PARAMETER_VALUE(1.10000000000000000E1))",
                "(PARAMETER_VALUE(7.)), (PARAMETER_VALUE(1.10000000000000000E1))",
            ),
        ),
    ];
    let mut topo = Topology::new();
    let box_id = make_box(&mut topo, 1., 2., 3.).unwrap();
    let before = write_step(&topo, &[box_id]).unwrap();
    let counts = |topo: &Topology| {
        (
            topo.num_faces(),
            topo.num_edges(),
            topo.num_vertices(),
            topo.journal().len(),
        )
    };
    let counts_before = counts(&topo);
    for (name, input) in cases {
        assert_ne!(input, SPLINE_3_2, "{name}");
        let error = read_step_with_report(&input, &mut topo)
            .err()
            .unwrap_or_else(|| panic!("{name} was accepted"));
        assert!(
            matches!(error, IoError::ParseError { .. }),
            "{name}: {error:?}"
        );
        assert_eq!(counts(&topo), counts_before, "{name}");
        assert_eq!(write_step(&topo, &[box_id]).unwrap(), before, "{name}");
    }
    // Equal weights are the affine B-spline itself: the rational spelling
    // the refusal above reads binds once its weights agree.
    let equal = with_rim(
        "#25 = ( BOUNDED_CURVE() B_SPLINE_CURVE(1, (#23, #24), .UNSPECIFIED., .F., .F.) B_SPLINE_CURVE_WITH_KNOTS((2, 2), (8., 11.), .UNSPECIFIED.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE((2., 2.)) REPRESENTATION_ITEM('') );",
    );
    let mut topo = Topology::new();
    let report = read_step_with_report(&equal, &mut topo).unwrap();
    assert_eq!(report.diagnostics().len(), 3);
    assert_eq!(
        assert_cone_solid(&topo, report.solids()[0], Point3::new(10.0, 20.0, 30.0)).len(),
        3
    );
}

#[test]
fn old_remus_spline_rim_with_reversed_poles_binds_on_its_reversed_trim() {
    // The same trace with its poles swapped runs the rim the other way over
    // the same knots. Like a reversed line on a closed rim it binds on the
    // reversed trim, which must still follow the oriented edge.
    let reversed = SPLINE_3_2.replace("(#23, #24), .UNSPECIFIED.", "(#24, #23), .UNSPECIFIED.");
    assert_ne!(reversed, SPLINE_3_2);
    let mut topo = Topology::new();
    let report = read_step_with_report(&reversed, &mut topo).unwrap();
    assert_eq!(report.diagnostics().len(), 3);
    let pcurves = assert_cone_solid(&topo, report.solids()[0], Point3::new(10.0, 20.0, 30.0));
    assert_eq!(pcurves.len(), 3);
}
