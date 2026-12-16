//! Independent conical chart witnesses for #2244.
#![allow(clippy::expect_used, clippy::panic, clippy::unwrap_used)]

use std::f64::consts::PI;

use remus_io::IoError;
use remus_io::limits::ImportLimits;
use remus_io::step::{
    StepImportDiagnostic, read_step_with_limits_and_report, read_step_with_report, write_step,
};
use remus_math::vec::{Point2, Point3};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::make_box;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

const ISO: &str = include_str!("data/iso_cone_lower_nappe.step");

fn assert_cone_traces(topo: &Topology, solid: SolidId) {
    assert!(validate_solid(topo, solid).unwrap().is_valid());
    assert!((solid_volume(topo, solid, 0.01).unwrap() - 16.0 * PI).abs() < 1e-6);
    let mut cone_uses = 0;
    let mut seam_starts = Vec::<Point2>::new();
    for face in solid_faces(topo, solid).unwrap() {
        let face = topo.face(face).unwrap();
        let FaceSurface::Cone(cone) = face.surface() else {
            continue;
        };
        for &bound in face.boundary_loops() {
            for &use_id in topo.face_loop(bound).unwrap().coedges() {
                let coedge = topo.coedge(use_id).unwrap();
                let pcurve = coedge.pcurve().expect("the cone's explicit STEP pcurve");
                let edge = topo.edge(coedge.edge()).unwrap();
                let head = topo.vertex(edge.start()).unwrap().point();
                let tail = topo.vertex(edge.end()).unwrap().point();
                let (from, to) = if matches!(edge.curve(), EdgeCurve::Line) {
                    let apex = Point3::new(10., 20., 30.);
                    assert!((head - apex).length() < 1e-8 || (tail - apex).length() < 1e-8);
                    seam_starts.push(pcurve.evaluate(pcurve.t_start()));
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
                    let actual = cone.evaluate(uv.x(), uv.y());
                    let expected = edge.curve().evaluate_with_endpoints(
                        from + fraction * (to - from),
                        head,
                        tail,
                    );
                    assert!(
                        (actual - expected).length() < 1e-7,
                        "use {use_id:?} at {fraction}: {actual:?} vs {expected:?}"
                    );
                }
                cone_uses += 1;
            }
        }
    }
    assert_eq!(cone_uses, 3);
    assert_eq!(seam_starts.len(), 2);
    assert!(((seam_starts[0].x() - seam_starts[1].x()).abs() - 2.0 * PI).abs() < 1e-10);
}

#[test]
fn iso_axes_and_units_survive_export_and_reimport() {
    let mut topo = Topology::new();
    let imported = read_step_with_report(ISO, &mut topo).unwrap();
    assert!(imported.diagnostics().is_empty());
    let solid = imported.solids()[0];
    assert_cone_traces(&topo, solid);

    let exported = write_step(&topo, &[solid]).unwrap();
    assert!(exported.contains("'remus STEP', 'remus'"));
    // This chart has its STEP reference plane at the apex. Both input
    // bases anchored at the rim now have V = -3 mm (the kernel's V is -5).
    let rim_uv = exported
        .lines()
        .filter(|line| {
            let Some((_, uv)) = line.split_once("CARTESIAN_POINT('', (") else {
                return false;
            };
            let coords: Vec<_> = uv.trim_end_matches("));").split(", ").collect();
            coords.len() == 2 && (coords[1].parse::<f64>().unwrap() + 3.0).abs() < 1e-12
        })
        .count();
    assert_eq!(rim_uv, 3);
    let mut fresh = Topology::new();
    let reimported = read_step_with_report(&exported, &mut fresh).unwrap();
    assert!(reimported.diagnostics().is_empty());
    assert_cone_traces(&fresh, reimported.solids()[0]);
}

#[test]
fn iso_lower_nappe_uses_the_nonzero_reference_radius() {
    // Move the reference plane 3 mm above the apex. Its reference radius
    // is 4 mm, the rim's signed V becomes -6 mm, and the apex is at -3 mm.
    let input = ISO
        .replace(
            "#17 = AXIS2_PLACEMENT_3D('', #10,",
            "#65 = CARTESIAN_POINT('', (1., 2.3, 3.));\n#17 = AXIS2_PLACEMENT_3D('', #65,",
        )
        .replace(
            "#20 = CONICAL_SURFACE('', #17, 0.,",
            "#20 = CONICAL_SURFACE('', #17, 0.4,",
        )
        .replace("(0., -0.3)", "(0., -0.6)")
        .replace("(360., -0.3)", "(360., -0.6)");
    let mut topo = Topology::new();
    let report = read_step_with_report(&input, &mut topo).unwrap();
    assert_cone_traces(&topo, report.solids()[0]);
}

#[test]
fn iso_cone_chart_converts_spline_poles_without_reparameterizing_knots() {
    // Same axial ring, expressed as a degree-one STEP B-spline. Its trim
    // parameters are spline knots, independent of its angular coordinates.
    let input = ISO
        .replace("#36 = LINE('', #30, #34);",
            "#36 = B_SPLINE_CURVE_WITH_KNOTS('', 1, (#30,#31), .UNSPECIFIED., .F., .F., (2,2), (8.,11.), .UNSPECIFIED.);")
        .replace("PARAMETER_VALUE(0.)), (PARAMETER_VALUE(360.))",
            "PARAMETER_VALUE(8.)), (PARAMETER_VALUE(11.))");
    let mut topo = Topology::new();
    let report = read_step_with_report(&input, &mut topo).unwrap();
    assert_cone_traces(&topo, report.solids()[0]);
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
    assert_cone_traces(&fresh, report.solids()[0]);
}

fn old_export() -> String {
    // Simulate the old writer starting with the independently checked
    // axial file, in mm/radians. Every seam trim also uses generator length.
    let mut topo = Topology::new();
    let report = read_step_with_report(ISO, &mut topo).unwrap();
    let exported = write_step(&topo, report.solids()).unwrap();
    exported
        .lines()
        .map(|line| {
            let Some((head, coords)) = line.split_once("CARTESIAN_POINT('', (") else {
                if let Some((start, rest)) = line.rsplit_once("PARAMETER_VALUE(")
                    && let Some((parameter, end)) = rest.split_once(')')
                    && (parameter.parse::<f64>().unwrap() - 3.0).abs() < 1e-12
                {
                    return format!("{start}PARAMETER_VALUE(5.){end}");
                }
                return line.replace("'remus STEP', 'remus'", "'remus', 'remus'");
            };
            let Some((u, v)) = coords.trim_end_matches("));").split_once(", ") else {
                return line.to_owned();
            };
            let Ok(v) = v.parse::<f64>() else {
                return line.to_owned();
            };
            format!("{head}CARTESIAN_POINT('', ({u}, {:.15E}));", v * 5.0 / 3.0)
        })
        .collect::<Vec<_>>()
        .join("\n")
}

#[test]
fn old_remus_chart_requires_provenance_and_a_matching_edge() {
    let legacy = old_export();
    let mut topo = Topology::new();
    let report = read_step_with_report(&legacy, &mut topo).unwrap();
    assert_eq!(report.diagnostics().len(), 3);
    assert!(
        report
            .diagnostics()
            .iter()
            .all(|d| matches!(d, StepImportDiagnostic::LegacyConePcurve { .. }))
    );
    assert_cone_traces(&topo, report.solids()[0]);

    let foreign = legacy.replace("'remus', 'remus'", "'Foreign', 'Foreign'");
    assert!(matches!(
        read_step_with_report(&foreign, &mut Topology::new()),
        Err(IoError::ParseError { .. })
    ));
}

#[test]
fn malformed_and_over_budget_cone_pcurves_refuse_atomically() {
    let mut topo = Topology::new();
    let box_id = make_box(&mut topo, 1., 2., 3.).unwrap();
    let before = write_step(&topo, &[box_id]).unwrap();
    let counts = (
        topo.num_faces(),
        topo.num_edges(),
        topo.num_vertices(),
        topo.journal().len(),
    );
    let bad_height = ISO.replace("(0., -0.3)", "(0., -0.31)");
    let wrong_turns = ISO.replace("PARAMETER_VALUE(360.)", "PARAMETER_VALUE(720.)");
    let over_budget = ISO.replace(
        "#36 = LINE('', #30, #34);",
        "#36 = B_SPLINE_CURVE_WITH_KNOTS('', 1, (#30,#31), .UNSPECIFIED., .F., .F., (60,60), (0.,360.), .UNSPECIFIED.);"
    );
    for (input, limits) in [
        (bad_height.as_str(), ImportLimits::default()),
        (wrong_turns.as_str(), ImportLimits::default()),
        (
            over_budget.as_str(),
            ImportLimits {
                max_model_entities: 64,
                ..ImportLimits::default()
            },
        ),
    ] {
        let error = read_step_with_limits_and_report(input, &mut topo, limits).unwrap_err();
        if input == over_budget {
            assert!(matches!(error, IoError::LimitExceeded { .. }), "{error:?}");
        } else {
            assert!(matches!(error, IoError::ParseError { .. }), "{error:?}");
        }
        assert_eq!(
            (
                topo.num_faces(),
                topo.num_edges(),
                topo.num_vertices(),
                topo.journal().len()
            ),
            counts
        );
        assert_eq!(write_step(&topo, &[box_id]).unwrap(), before);
    }
}
