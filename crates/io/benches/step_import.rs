//! STEP import benchmarks for PERF-I01.
//!
//! Covers the shapes the borrowed-span parser must win on: a small writer
//! round-trip, the shipped NURBS-heavy hammer-holder fixture, a synthetic
//! repeated-entity file (indexing cost), a synthetic large rational control
//! net (attribute cost), malformed-input rejection cost, and untrimmed NURBS
//! endpoint recovery (the cost of large exported B-spline edges).

#![allow(missing_docs, clippy::expect_used, clippy::unwrap_used)]

use std::fmt::Write as _;

use criterion::{Criterion, criterion_group, criterion_main};
use remus_io::ImportLimits;
use remus_math::nurbs::{NurbsCurve, curve_knot_insert};
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::test_utils::make_unit_cube_non_manifold;

fn small_box_step() -> String {
    let mut topo = Topology::new();
    let solid = make_unit_cube_non_manifold(&mut topo);
    remus_io::step::write_step(&topo, &[solid]).expect("box writes")
}

/// 5k repeated `CARTESIAN_POINT` entities plus the minimal unit context,
/// exercising statement scanning and entity indexing without topology work.
fn repeated_entities_step(count: usize) -> String {
    let mut s = String::from(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('R'),'1');\nFILE_NAME('R','',(),(), '', '', '');\nFILE_SCHEMA(('CONFIG_CONTROL_DESIGN'));\nENDSEC;\nDATA;\n",
    );
    s.push_str("#1=GLOBAL_UNIT_ASSIGNED_CONTEXT((#2,#3));\n");
    s.push_str("#2=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\n");
    s.push_str("#3=(PLANE_ANGLE_UNIT()NAMED_UNIT(*)SI_UNIT($,.RADIAN.));\n");
    for i in 0..count {
        let id = 10 + i;
        let _ = writeln!(s, "#{id}=CARTESIAN_POINT('P{id}',({id}.0,0.0,0.0));");
    }
    s.push_str("ENDSEC;\nEND-ISO-10303-21;");
    s
}

/// One rational B-spline curve with a large control net and weight row,
/// exercising attribute splitting and typed-measure parsing.
fn large_rational_net_step(points: usize) -> String {
    let mut s = String::from(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('R'),'1');\nFILE_NAME('R','',(),(), '', '', '');\nFILE_SCHEMA(('CONFIG_CONTROL_DESIGN'));\nENDSEC;\nDATA;\n",
    );
    s.push_str("#1=GLOBAL_UNIT_ASSIGNED_CONTEXT((#2,#3));\n");
    s.push_str("#2=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\n");
    s.push_str("#3=(PLANE_ANGLE_UNIT()NAMED_UNIT(*)SI_UNIT($,.RADIAN.));\n");
    for i in 0..points {
        let id = 100 + i;
        let _ = writeln!(s, "#{id}=CARTESIAN_POINT('',({id}.0,0.0,0.0));");
    }
    let cps: Vec<String> = (0..points).map(|i| format!("#{}", 100 + i)).collect();
    let weights = vec!["1.0"; points].join(",");
    let knots = vec!["0.0"; points].join(",");
    let mults = vec!["1"; points].join(",");
    let _ = writeln!(
        s,
        "#50=(B_SPLINE_CURVE(3,({}),.UNSPECIFIED.,.F.,.F.)B_SPLINE_CURVE_WITH_KNOTS((3),({mults}),({knots}),.UNSPECIFIED.)RATIONAL_B_SPLINE_CURVE(({weights})));",
        cps.join(",")
    );
    s.push_str("ENDSEC;\nEND-ISO-10303-21;");
    s
}

/// The committed `shapr_untrimmed_nurbs_domain` prism with each Bezier edge
/// carrier knot-refined to `spans` equal spans: the same edges and vertices
/// (5e-7 off their carriers), so every edge still takes untrimmed endpoint
/// recovery, whose coarse sweep and Newton refinements scale with the span
/// count, as on large exported B-spline edges.
fn refined_untrimmed_nurbs_step(spans: usize) -> String {
    let source = include_str!("../tests/data/shapr_untrimmed_nurbs_domain.step");
    let point = |id: &str| -> Point3 {
        let prefix = format!("{id} = CARTESIAN_POINT('', (");
        let line = source
            .lines()
            .find(|line| line.starts_with(&prefix))
            .expect("carrier control point");
        let coordinates: Vec<f64> = line[prefix.len()..line.len() - 3]
            .split(", ")
            .map(|value| value.parse().expect("coordinate"))
            .collect();
        Point3::new(coordinates[0], coordinates[1], coordinates[2])
    };
    let mut next_id = 1_000_000;
    let mut out = String::new();
    for line in source.lines() {
        let Some((id, rest)) = line.split_once(" = B_SPLINE_CURVE_WITH_KNOTS('', 3, (") else {
            out.push_str(line);
            out.push('\n');
            continue;
        };
        let refs: Vec<&str> = rest[..rest.find(')').expect("control list")]
            .split(", ")
            .collect();
        let mut curve = NurbsCurve::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            refs.iter().map(|id| point(id)).collect(),
            vec![1.0; refs.len()],
        )
        .expect("Bezier carrier");
        for k in 1..spans {
            #[allow(clippy::cast_precision_loss)]
            let u = k as f64 / spans as f64;
            curve = curve_knot_insert(&curve, u, 1).expect("knot insertion");
        }
        let mut control_refs = Vec::new();
        for control in curve.control_points() {
            let _ = writeln!(
                out,
                "#{next_id} = CARTESIAN_POINT('', ({:.17E}, {:.17E}, {:.17E}));",
                control.x(),
                control.y(),
                control.z()
            );
            control_refs.push(format!("#{next_id}"));
            next_id += 1;
        }
        let mut multiplicities = vec!["4".to_owned()];
        multiplicities.extend((1..spans).map(|_| "1".to_owned()));
        multiplicities.push("4".to_owned());
        let mut knots = vec![format!("{:.17E}", 0.0)];
        knots.extend(
            curve.knots()[4..curve.knots().len() - 3]
                .iter()
                .map(|u| format!("{u:.17E}")),
        );
        let _ = writeln!(
            out,
            "{id} = B_SPLINE_CURVE_WITH_KNOTS('', 3, ({}), .UNSPECIFIED., .F., .F., ({}), ({}), .UNSPECIFIED.);",
            control_refs.join(", "),
            multiplicities.join(", "),
            knots.join(", ")
        );
    }
    out
}

fn bench_step_import(c: &mut Criterion) {
    let mut group = c.benchmark_group("step_import");

    let small = small_box_step();
    group.bench_function("small_box", |b| {
        b.iter(|| {
            let mut topo = Topology::new();
            let solids =
                remus_io::step::reader::read_step(&small, &mut topo).expect("small box imports");
            assert_eq!(solids.len(), 1);
        });
    });

    group.bench_function("hammer_holder", |b| {
        let data = include_str!("../tests/data/shapr3d_hammer_holder.step");
        b.iter(|| {
            let mut topo = Topology::new();
            let solids =
                remus_io::step::reader::read_step(data, &mut topo).expect("hammer holder imports");
            assert!(!solids.is_empty());
        });
    });

    let repeated = repeated_entities_step(5_000);
    group.bench_function("repeated_entities_5k", |b| {
        b.iter(|| {
            let mut topo = Topology::new();
            // No MANIFOLD_SOLID_BREP roots: measures scan + index + unit
            // resolution only, without topology construction.
            let solids =
                remus_io::step::reader::read_step(&repeated, &mut topo).expect("index runs");
            assert!(solids.is_empty());
        });
    });

    let rational = large_rational_net_step(2_000);
    group.bench_function("rational_net_2k", |b| {
        b.iter(|| {
            let mut topo = Topology::new();
            let solids =
                remus_io::step::reader::read_step(&rational, &mut topo).expect("index runs");
            assert!(solids.is_empty());
        });
    });

    let refined = refined_untrimmed_nurbs_step(64);
    group.bench_function("untrimmed_nurbs_recovery_64_spans", |b| {
        b.iter(|| {
            let mut topo = Topology::new();
            let result = remus_io::step::read_step_with_report(&refined, &mut topo)
                .expect("refined carriers import");
            assert_eq!(result.solids().len(), 1);
            assert_eq!(result.diagnostics().len(), 2, "both edges take recovery");
        });
    });

    // The committed MAMBO B1 seams: four exact-foot edges recover before
    // the off-carrier #253 refuses the import.
    let mambo = include_str!("../tests/data/mambo_b1_untrimmed_nurbs.step");
    group.bench_function("mambo_b1_untrimmed_nurbs", |b| {
        b.iter(|| {
            let mut topo = Topology::new();
            let error = remus_io::step::reader::read_step(mambo, &mut topo)
                .expect_err("off-carrier seam refuses");
            assert!(error.to_string().contains("EDGE_CURVE #253"));
        });
    });

    let malformed =
        "ISO-10303-21;DATA;#1=CARTESIAN_POINT('',(1.,2.,unterminated;ENDSEC;END-ISO-10303-21;";
    group.bench_function("malformed_rejection", |b| {
        b.iter(|| {
            let mut topo = Topology::new();
            let _ = remus_io::step::reader::read_step_with_limits(
                malformed,
                &mut topo,
                ImportLimits::default(),
            );
        });
    });

    group.finish();
}

criterion_group!(benches, bench_step_import);
criterion_main!(benches);
