//! The compatibility record in a file declared in inches.
//!
//! The public writer declares millimetres and refuses any other unit, so a
//! file in inches is written here through the internal writer with an inch
//! request (supports, tolerance and disclosure in inches) and its unit
//! declaration then replaced by the inch, as another exporter would write
//! it. The public reader converts the file to millimetres and recovers the
//! exact loops 25.4 times larger; the same text declared in millimetres
//! keeps both splines, because the record names the inch.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::TAU;

use remus_math::analytic_intersection::{
    PerpendicularCylinderSectionCurve, exact_perpendicular_cylinder_sections,
};
use remus_math::surfaces::CylindricalSurface;
use remus_math::traits::ParametricCurve;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::solid_edges;
use remus_topology::face::{Face, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

use super::super::super::compat::{CompatibilityRequest, LengthUnit, Refusal};
use super::super::super::compatibility::SectionRecoveryFailure;
use super::super::super::{StepImportDiagnostic, StepWriteOptions, read_step_with_report};
use super::super::write_bodies;

/// A closed bicylinder of radii `small < large` about the origin, axes `z`
/// (small) and `x` (large), every length in `scale` units.
fn bicylinder(topo: &mut Topology, small: f64, large: f64) -> SolidId {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let small = CylindricalSurface::with_ref_dir(origin, z, small, x).unwrap();
    let large = CylindricalSurface::with_ref_dir(origin, x, large, z).unwrap();
    let [positive, negative] = exact_perpendicular_cylinder_sections(&large, &small)
        .unwrap()
        .unwrap();
    let carrier = |section| {
        PerpendicularCylinderSectionCurve::from_section(&large, &small, section)
            .unwrap()
            .unwrap()
    };
    let (above, below) = (carrier(&positive), carrier(&negative));
    let seam_at = 0.3;
    let a = topo.add_vertex(Vertex::new(above.section().evaluate(seam_at), 1e-7));
    let b = topo.add_vertex(Vertex::new(below.section().evaluate(seam_at), 1e-7));
    let mut add_loop = |vertex, carrier: PerpendicularCylinderSectionCurve| {
        let mut edge = Edge::new(
            vertex,
            vertex,
            EdgeCurve::PerpendicularCylinderSection(Box::new(carrier)),
        );
        edge.set_trim(Some((seam_at, seam_at + TAU)));
        topo.add_edge(edge)
    };
    let (upper, lower) = (add_loop(a, above), add_loop(b, below));
    let seam = topo.add_edge(Edge::new(b, a, EdgeCurve::Line));
    let mut face = |edges: Vec<OrientedEdge>, surface: CylindricalSurface| {
        let wire = topo.add_wire(Wire::new(edges, true).unwrap());
        topo.add_face(Face::new(wire, vec![], FaceSurface::Cylinder(surface)))
    };
    let band = face(
        vec![
            OrientedEdge::new(lower, true),
            OrientedEdge::new(seam, true),
            OrientedEdge::new(upper, false),
            OrientedEdge::new(seam, false),
        ],
        small,
    );
    let cap_up = face(vec![OrientedEdge::new(upper, true)], large.clone());
    let cap_down = face(vec![OrientedEdge::new(lower, false)], large);
    let shell = topo.add_shell(Shell::new(vec![band, cap_up, cap_down]).unwrap());
    topo.add_solid(Solid::new(shell, vec![]))
}

fn sections(
    topo: &Topology,
    solid: SolidId,
) -> Vec<(PerpendicularCylinderSectionCurve, (f64, f64))> {
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter_map(|edge| {
            let edge = topo.edge(edge).unwrap();
            match edge.curve() {
                EdgeCurve::PerpendicularCylinderSection(curve) => {
                    Some(((**curve).clone(), edge.strict_domain().unwrap()))
                }
                EdgeCurve::Line
                | EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Circle(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_) => None,
            }
        })
        .collect()
}

/// The text written with an inch request, its millimetre declaration
/// replaced by the inch (a conversion-based unit of 25.4 mm).
fn inch_file(text: &str) -> String {
    let unit = text
        .lines()
        .find(|line| line.contains("SI_UNIT(.MILLI.,.METRE.)"))
        .unwrap();
    let unit_id: u64 = unit[1..unit.find(' ').unwrap()].parse().unwrap();
    let last: u64 = text
        .lines()
        .filter_map(|line| line.strip_prefix('#')?.split(' ').next()?.parse().ok())
        .max()
        .unwrap();
    let (millimetre, measure) = (last + 1, last + 2);
    text.replace(
        unit,
        &format!(
            "#{unit_id} = ( CONVERSION_BASED_UNIT('INCH',#{measure}) LENGTH_UNIT() NAMED_UNIT(#{millimetre}) );"
        ),
    )
    .replace(
        "ENDSEC;\nEND-ISO",
        &format!(
            "#{millimetre} = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n\
             #{measure} = LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#{millimetre});\n\
             ENDSEC;\nEND-ISO"
        ),
    )
}

fn written_in_inches(topo: &Topology, solid: SolidId) -> String {
    let request = CompatibilityRequest {
        tolerance: 1e-6,
        max_spans: 1024,
        unit: LengthUnit::INCH,
    };
    write_bodies(
        topo,
        &[solid],
        &[],
        &StepWriteOptions::default(),
        Some(&request),
    )
    .unwrap()
}

#[test]
fn a_file_in_inches_recovers_its_sections_in_millimetres() {
    let mut topo = Topology::new();
    let solid = bicylinder(&mut topo, 0.5, 0.625);
    let text = written_in_inches(&topo, solid);
    // The disclosure states its bound in the file's unit.
    assert_eq!(
        text.matches(" in (1 in = 25.4 mm) of the exact curve")
            .count(),
        2
    );

    let mut read = Topology::new();
    let report = read_step_with_report(&inch_file(&text), &mut read).unwrap();
    assert_eq!(report.solids().len(), 1, "{:?}", report.diagnostics());
    let recovered = report
        .diagnostics()
        .iter()
        .filter(|d| {
            matches!(
                d,
                StepImportDiagnostic::PerpendicularSectionRecovered { .. }
            )
        })
        .count();
    assert_eq!(recovered, 2, "{:?}", report.diagnostics());

    let written = sections(&topo, solid);
    let imported = sections(&read, report.solids()[0]);
    assert_eq!(imported.len(), 2);
    for (curve, trim) in &imported {
        let data = curve.data();
        assert!((data.large_radius - 0.625 * 25.4).abs() <= 1e-12);
        assert!((data.small_radius - 0.5 * 25.4).abs() <= 1e-12);
        // The loop is a written loop 25.4 times larger, sample by sample.
        let matched = written.iter().any(|(original, original_trim)| {
            original_trim == trim
                && (0..64).all(|i| {
                    let t = trim.0 + (trim.1 - trim.0) * f64::from(i) / 64.0;
                    let (p, q) = (curve.section().evaluate(t), original.section().evaluate(t));
                    (0..3).all(|k| (p.0[k] - 25.4 * q.0[k]).abs() <= 1e-12 * 25.4)
                })
        });
        assert!(matched, "{curve:?} {trim:?}");
    }
}

#[test]
fn a_record_in_inches_never_recovers_in_a_millimetre_file() {
    let mut topo = Topology::new();
    let solid = bicylinder(&mut topo, 0.5, 0.625);
    // The text as written still declares millimetres.
    let text = written_in_inches(&topo, solid);
    let mut read = Topology::new();
    let report = read_step_with_report(&text, &mut read).unwrap();
    assert_eq!(report.solids().len(), 1);
    let reasons: Vec<SectionRecoveryFailure> = report
        .diagnostics()
        .iter()
        .filter_map(|d| match d {
            StepImportDiagnostic::PerpendicularSectionKeptApproximate { reason, .. } => {
                Some(*reason)
            }
            _ => None,
        })
        .collect();
    assert_eq!(
        reasons,
        vec![SectionRecoveryFailure::Record(Refusal::UnitMismatch); 2]
    );
    assert!(sections(&read, report.solids()[0]).is_empty());
}
