//! Derived cylinder traces on real closed tees: every exterior patch of
//! both #2456 fixtures resized so the exterior junction is an exact unequal
//! perpendicular section, in both radius orders, then each section edge's
//! uses validated on both incident cylinders through the topology gate.
//! Legitimate rechartings of the walls keep every use; foreign or
//! unresolvable charts are refused, never skipped.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::FRAC_PI_2;

use remus_topology::validation::{
    CurveUseValidationError, validate_solid_pcurve_contracts, validate_solid_section_traces,
};

use super::*;

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);
const TOL: f64 = 1e-7;

/// The two #2456 fixtures.
const FIXTURES: [(&str, &str); 2] = [
    (
        "remus export",
        include_str!("../../../../io/tests/data/pipe-tee.step"),
    ),
    (
        "independent",
        include_str!("../../../../io/tests/data/pipe-tee-independent.step"),
    ),
];

/// The cylindrical faces of `solid` of `radius` along `axis` (either sign).
fn walls(topo: &Topology, solid: SolidId, radius: f64, axis: Vec3) -> Vec<FaceId> {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            let FaceSurface::Cylinder(c) = topo.face(face).unwrap().surface() else {
                return false;
            };
            (c.radius() - radius).abs() < 1e-9 && c.axis().cross(axis).length() < 1e-9
        })
        .collect()
}

fn section_edges(topo: &Topology, solid: SolidId) -> usize {
    let mut edges = BTreeSet::new();
    for face in solid_faces(topo, solid).unwrap() {
        for (edge, _) in topo
            .face_oriented_edges(face)
            .unwrap()
            .iter()
            .map(|o| (o.edge(), o.is_forward()))
        {
            if matches!(
                topo.edge(edge).unwrap().curve(),
                EdgeCurve::PerpendicularCylinderSection(_)
            ) {
                edges.insert(edge);
            }
        }
    }
    edges.len()
}

/// `c` carried by another chart: axis negated or not, origin `shift`
/// along the axis, reference turned by `turn`.
fn rechart(c: &CylindricalSurface, negate: bool, shift: f64, turn: f64) -> CylindricalSurface {
    let axis = if negate { -c.axis() } else { c.axis() };
    let reference = c.x_axis() * turn.cos() + c.y_axis() * turn.sin();
    CylindricalSurface::with_ref_dir(c.origin() + c.axis() * shift, axis, c.radius(), reference)
        .unwrap()
}

fn set_wall(topo: &mut Topology, face: FaceId, surface: CylindricalSurface) {
    topo.face_mut(face)
        .unwrap()
        .set_surface(FaceSurface::Cylinder(surface));
}

fn cylinder(topo: &Topology, face: FaceId) -> CylindricalSurface {
    let FaceSurface::Cylinder(c) = topo.face(face).unwrap().surface() else {
        panic!("a wall");
    };
    c.clone()
}

/// Both gates validate the tee's derived uses, the section gate counting
/// two per section edge (one on each support).
fn validated(topo: &Topology, solid: SolidId, case: &str) -> usize {
    let count = validate_solid_section_traces(topo, solid, TOL)
        .unwrap_or_else(|error| panic!("{case}: {error}"));
    validate_solid_pcurve_contracts(topo, solid, TOL, 8)
        .unwrap_or_else(|error| panic!("{case}: pcurve gate: {error}"));
    count
}

#[test]
fn every_resized_fixture_tee_validates_its_sections_on_both_cylinders() {
    let mut orders = [0_usize; 2];
    for (label, text) in FIXTURES {
        let mut source = Topology::new();
        let solid = remus_io::step::read_step_structure(text, &mut source)
            .unwrap()
            .solids[0];
        assert_eq!(
            validate_solid_section_traces(&source, solid, TOL).unwrap(),
            0
        );
        for axis in [X, Z] {
            for patch in walls(&source, solid, 15.0, axis) {
                for radius in [14.0, 20.0] {
                    let target = if axis == X {
                        (radius, 15.0)
                    } else {
                        (15.0, radius)
                    };
                    let case = format!("{label}, {patch:?}, {target:?}");
                    let mut topo = source.clone();
                    let result = resize_tee_exterior(&mut topo, solid, patch, radius)
                        .unwrap()
                        .unwrap_or_else(|| panic!("{case}: declined"));
                    let edges = section_edges(&topo, result);
                    assert!(edges > 0, "{case}: no section edge");
                    assert_eq!(validated(&topo, result, &case), 2 * edges, "{case}");
                    orders[usize::from(target.1 > target.0)] += 1;

                    let run = walls(&topo, result, target.0, X);
                    let branch = walls(&topo, result, target.1, Z);
                    assert_eq!((run.len(), branch.len()), (1, 1), "{case}");
                    let (run, branch) = (run[0], branch[0]);
                    let (run_chart, branch_chart) = (cylinder(&topo, run), cylinder(&topo, branch));

                    // Legitimate charts of the same supports: axes negated,
                    // origins moved along them, seams turned off the quarters.
                    for (negate, shift, turn) in [
                        (true, 0.0, 0.0),
                        (false, 8.0, 0.37),
                        (true, -2.5, 1.0 + FRAC_PI_2),
                    ] {
                        let mut charted = topo.clone();
                        set_wall(&mut charted, run, rechart(&run_chart, negate, shift, turn));
                        set_wall(
                            &mut charted,
                            branch,
                            rechart(&branch_chart, !negate, shift, -turn),
                        );
                        assert_eq!(
                            validated(&charted, result, &case),
                            2 * edges,
                            "{case} recharted {negate} {shift} {turn}"
                        );
                    }

                    // Foreign or unresolvable charts are refused.
                    let unit = run_chart.radius();
                    let foreign = [
                        (
                            run,
                            CylindricalSurface::with_ref_dir(
                                run_chart.origin(),
                                X,
                                unit.next_up(),
                                -Z,
                            )
                            .unwrap(),
                        ),
                        (
                            run,
                            CylindricalSurface::with_ref_dir(
                                run_chart.origin() + Z * 1e-9,
                                X,
                                unit,
                                -Z,
                            )
                            .unwrap(),
                        ),
                        (branch, rechart(&branch_chart, false, 2f64.powi(60), 0.0)),
                    ];
                    for (face, surface) in foreign {
                        let mut broken = topo.clone();
                        set_wall(&mut broken, face, surface);
                        let error =
                            validate_solid_section_traces(&broken, result, TOL).expect_err(&case);
                        assert!(
                            matches!(
                                error,
                                CurveUseValidationError::SameParameterProofUnavailable {
                                    pcurve_type: "derived_section_trace",
                                    ..
                                }
                            ),
                            "{case}: {error}"
                        );
                    }
                }
            }
        }
    }
    // Both radius orders, on both fixtures, from both walls.
    assert_eq!(orders, [10, 10]);
}
