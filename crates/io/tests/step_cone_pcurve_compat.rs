//! STEP cone pcurve compatibility after #2418 (#2244).
//!
//! - A Remus export of a cone placed far from the origin reopens: the lift
//!   certificate's rounding follows the part's size, not its placement.
//! - A 2026.3.2 export whose rim pcurve is a two-pole degree-one B-spline in
//!   the old apex chart reopens as the line it traces, with its knots kept
//!   and unit weights, whatever equal weights it was written with.
//! - That recovery is charged to the import budget before it is built, and
//!   only when it is used.
#![allow(clippy::expect_used, clippy::panic, clippy::unwrap_used)]

use std::f64::consts::PI;

use remus_io::IoError;
use remus_io::limits::ImportLimits;
use remus_io::step::{
    StepImportDiagnostic, StepReadResult, read_step_with_limits_and_report, read_step_with_report,
    write_step,
};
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

/// The 2026.3.2 export's rim B-spline (#25) and its trim (#26).
const RIM_SPLINE: &str = "#25 = B_SPLINE_CURVE_WITH_KNOTS('', 1, (#23, #24), .UNSPECIFIED., .F., .F., (2, 2), (8.00000000000000000E0, 1.10000000000000000E1), .UNSPECIFIED.);";
const RIM_TRIM: &str =
    "(PARAMETER_VALUE(8.00000000000000000E0)), (PARAMETER_VALUE(1.10000000000000000E1))";

/// The rim's B-spline pcurve.
fn rim_spline(pcurves: &[Curve2D]) -> &remus_math::curves2d::NurbsCurve2D {
    let mut splines = pcurves.iter().filter_map(|curve| match curve {
        Curve2D::Nurbs(nurbs) => Some(nurbs),
        _ => None,
    });
    let spline = splines.next().expect("a B-spline rim");
    assert!(splines.next().is_none());
    spline
}

#[test]
fn old_remus_spline_rims_with_extreme_equal_weights_trace_their_rim() {
    assert!(SPLINE_3_2.contains(RIM_SPLINE) && SPLINE_3_2.contains(RIM_TRIM));
    // Equal weights cancel, so each spelling is the affine rim. As stored,
    // weights at or below machine epsilon collapse the evaluator to the
    // first pole (#2430 review: 8 mm off the rim's far point), and the
    // largest overflow its weighted sums. Spans from 3 to 1e-3.
    for weight in [
        "1.E-18",
        "1.E-16",
        "2.3E-16",
        "1.E-300",
        "1.E300",
        "1.7976931348623157E308",
    ] {
        for (k1, trim_end) in [("11.", "1.10000000000000000E1"), ("8.001", "8.001")] {
            for poles in ["#23, #24", "#24, #23"] {
                let input = SPLINE_3_2
                    .replace(
                        RIM_SPLINE,
                        &format!(
                            "#25 = ( BOUNDED_CURVE() B_SPLINE_CURVE(1, ({poles}), .UNSPECIFIED., .F., .F.) B_SPLINE_CURVE_WITH_KNOTS((2, 2), (8., {k1}), .UNSPECIFIED.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE(({weight}, {weight})) REPRESENTATION_ITEM('') );"
                        ),
                    )
                    .replace(
                        RIM_TRIM,
                        &format!(
                            "(PARAMETER_VALUE(8.00000000000000000E0)), (PARAMETER_VALUE({trim_end}))"
                        ),
                    );
                let case = format!("{weight} on [8, {k1}] with ({poles})");
                let mut topo = Topology::new();
                let report = read_step_with_report(&input, &mut topo)
                    .unwrap_or_else(|error| panic!("{case}: {error}"));
                assert_eq!(report.diagnostics().len(), 3, "{case}");
                // The kept rim traces its oriented edge over the whole trim.
                let pcurves =
                    assert_cone_solid(&topo, report.solids()[0], Point3::new(10.0, 20.0, 30.0));
                let rim = rim_spline(&pcurves);
                let k1: f64 = k1.parse().unwrap();
                assert_eq!(rim.knots(), [8.0, 8.0, k1, k1], "{case}");
                assert_eq!(rim.weights(), [1.0, 1.0], "{case}");
            }
        }
    }
}

/// The file with `count` roots sharing its one shell, all in its shape
/// representation, so each binds its own copy of every face.
fn with_roots(input: &str, count: usize) -> String {
    let root_line = input
        .lines()
        .find(|line| line.contains("= MANIFOLD_SOLID_BREP("))
        .unwrap();
    let (root, body) = root_line.split_once(" = ").unwrap();
    let extra: Vec<_> = (1..count)
        .map(|index| format!("#{}", 9000 + index))
        .collect();
    let mut lines = vec![root_line.to_string()];
    lines.extend(extra.iter().map(|id| format!("{id} = {body}")));
    let listed = std::iter::once(root.to_string())
        .chain(extra.iter().cloned())
        .collect::<Vec<_>>()
        .join(", ");
    let output = input
        .replace(root_line, &lines.join("\n"))
        .replace(&format!("({root}),"), &format!("({listed}),"));
    assert_eq!(output.matches("MANIFOLD_SOLID_BREP(").count(), count);
    output
}

fn read_with_budget(
    input: &str,
    topo: &mut Topology,
    budget: usize,
) -> Result<StepReadResult, IoError> {
    read_step_with_limits_and_report(
        input,
        topo,
        ImportLimits {
            max_model_entities: budget,
            ..ImportLimits::default()
        },
    )
}

/// The least `max_model_entities` that reads `input`.
fn least_budget(input: &str) -> usize {
    let (mut low, mut high) = (1, 1000);
    assert!(read_with_budget(input, &mut Topology::new(), high).is_ok());
    while low < high {
        let middle = usize::midpoint(low, high);
        if read_with_budget(input, &mut Topology::new(), middle).is_ok() {
            high = middle;
        } else {
            low = middle + 1;
        }
    }
    low
}

/// `input` reads into a populated arena at `exact`; one short it refuses on
/// `resource` and leaves the arena as it was.
fn assert_exact_budget(name: &str, input: &str, exact: usize, resource: &str, solids: usize) {
    let mut topo = Topology::new();
    let box_id = make_box(&mut topo, 1., 2., 3.).unwrap();
    let cone = read_step_with_report(SPLINE_3_2, &mut topo)
        .unwrap()
        .solids()[0];
    let before = write_step(&topo, &[box_id, cone]).unwrap();
    let counts = |topo: &Topology| {
        (
            topo.num_faces(),
            topo.num_edges(),
            topo.num_vertices(),
            topo.journal().len(),
        )
    };
    let counts_before = counts(&topo);
    let error = read_with_budget(input, &mut topo, exact - 1)
        .err()
        .unwrap_or_else(|| panic!("{name} read one short of {exact}"));
    assert!(
        matches!(&error, IoError::LimitExceeded { resource: spent, limit, .. }
            if *spent == resource && *limit == exact - 1),
        "{name}: {error:?}"
    );
    assert_eq!(counts(&topo), counts_before, "{name}");
    assert_eq!(
        write_step(&topo, &[box_id, cone]).unwrap(),
        before,
        "{name}"
    );
    let report = read_with_budget(input, &mut topo, exact)
        .unwrap_or_else(|error| panic!("{name} at {exact}: {error}"));
    assert_eq!(report.solids().len(), solids, "{name}");
    for &solid in report.solids() {
        assert!(validate_solid(&topo, solid).unwrap().is_valid(), "{name}");
    }
}

#[test]
fn old_remus_spline_recovery_is_charged_before_it_is_built() {
    const GEOMETRY: &str = "STEP constructed geometry items";
    const ENTITIES: &str = "STEP entities";
    // The #2430 review's six roots under a budget of 100, which recovered
    // all six while charging only 72 of their 108 constructed items.
    let six = with_roots(SPLINE_3_2, 6);
    let error = read_with_budget(&six, &mut Topology::new(), 100).unwrap_err();
    assert!(
        matches!(&error, IoError::LimitExceeded { resource, limit: 100, .. } if *resource == GEOMETRY),
        "{error:?}"
    );
    // Each binding of the rim builds its two poles and four knots, copies
    // them into the kernel chart, and, refused there, builds the recovered
    // curve: 18 items, charged before each is built.
    assert_exact_budget("six roots", &six, 6 * 18, GEOMETRY, 6);
    assert_exact_budget(
        "twelve roots",
        &with_roots(SPLINE_3_2, 12),
        12 * 18,
        GEOMETRY,
        12,
    );

    // Written in the ISO chart, the standard binding takes the same rim and
    // the recovery is never built, under the old writer's header or not:
    // both need the same budget, short of the 18 items a root would take to
    // build it (their arena entities run out first).
    let mut topo = Topology::new();
    let report = read_step_with_report(SPLINE_3_2, &mut topo).unwrap();
    let iso = with_roots(&write_step(&topo, report.solids()).unwrap(), 12);
    let marked = iso.replace("'remus STEP', 'remus'", "'remus', 'remus'");
    assert_ne!(marked, iso);
    let exact = least_budget(&iso);
    assert!(exact < 12 * 18, "{exact}");
    assert_eq!(least_budget(&marked), exact);
    for (name, input) in [("ISO", &iso), ("ISO, old header", &marked)] {
        assert_exact_budget(name, input, exact, "STEP generated arena entities", 12);
        let report = read_with_budget(input, &mut Topology::new(), exact).unwrap();
        assert!(report.diagnostics().is_empty(), "{name}");
    }

    // One root of each is bound by its entity count, the line-traced ISO
    // fixtures too.
    for (name, input) in [
        ("2026.3.2", SPLINE_3_2),
        ("ISO upper", UPPER),
        ("ISO lower", LOWER),
    ] {
        let entities = input.lines().filter(|line| line.starts_with('#')).count();
        assert_exact_budget(name, input, entities, ENTITIES, 1);
    }
}
