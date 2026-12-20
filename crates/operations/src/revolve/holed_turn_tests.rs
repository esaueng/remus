//! Full turns of a rectangular annulus with a round hole: the hole is a
//! meridian, so it sweeps exact torus bands bounded by its rotated copies,
//! as in a partial turn. Revolving the chords between its split points
//! instead lost about two percent of the hole (the hole tangent to the
//! inner wall was reported 35 mm³ heavy in one placement).
//! Checked against Pappus, closed-form area and first moment, membership,
//! edge uses and carriers, with the hole tangent to either wall or the top
//! and clear of them, in aligned, rotated and remote placements.
#![allow(clippy::unwrap_used)]

use super::crossing_tests::{Seg, Sketch, line, profile, sketches};
use super::*;
use crate::classify::{PointClassification, classify_point};
use std::f64::consts::TAU;

/// The rectangle `[r0, r1] x [0, h]` with one round hole, clockwise from
/// its far side.
fn annulus(r0: f64, r1: f64, h: f64, centre: [f64; 2], radius: f64) -> Vec<Vec<Seg>> {
    annulus_from(r0, r1, h, Seg::Arc(centre, radius, 0., -TAU))
}

fn annulus_from(r0: f64, r1: f64, h: f64, hole: Seg) -> Vec<Vec<Seg>> {
    vec![
        vec![
            line([r0, 0.], [r1, 0.]),
            line([r1, 0.], [r1, h]),
            line([r1, h], [r0, h]),
            line([r0, h], [r0, 0.]),
        ],
        vec![hole],
    ]
}

fn close(got: f64, expected: f64, what: &str) {
    assert!(
        (got - expected).abs() <= 1e-9 * expected.abs(),
        "{what}: {got} against {expected}"
    );
}

/// Every face exact, the hole on torus bands bounded by circles, every
/// edge on each face it bounds and used once in each direction.
fn check_shell(t: &Topology, solid: SolidId, what: &str) {
    let shell = t.shell(t.solid(solid).unwrap().outer_shell()).unwrap();
    assert!(t.solid(solid).unwrap().inner_shells().is_empty(), "{what}");
    let mut senses = std::collections::BTreeMap::new();
    let mut tori = 0;
    for &fid in shell.faces() {
        let face = t.face(fid).unwrap();
        assert!(!matches!(face.surface(), FaceSurface::Nurbs(_)), "{what}");
        let torus = matches!(face.surface(), FaceSurface::Torus(_));
        tori += usize::from(torus);
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let wire = t.wire(wid).unwrap();
            remus_topology::validation::validate_wire_closed(wire, t).unwrap();
            for oe in wire.edges() {
                let edge = t.edge(oe.edge()).unwrap();
                if torus {
                    assert!(!matches!(edge.curve(), EdgeCurve::Line), "{what}: chord");
                }
                for point in crate::tessellate::sample_edge_fixed(t, oe.edge(), 5).unwrap() {
                    let residual = match face.surface() {
                        FaceSurface::Plane { normal, d } => {
                            (dot_normal_point(*normal, point) - d).abs()
                        }
                        surface => {
                            let (u, v) = surface.project_point(point).unwrap();
                            (surface.evaluate(u, v).unwrap() - point).length()
                        }
                    };
                    assert!(residual < 1e-9, "{what}: edge {residual} off its face");
                }
                let forward = oe.is_forward() != face.is_reversed();
                senses.entry(oe.edge()).or_insert([0, 0])[usize::from(forward)] += 1;
            }
        }
    }
    assert_eq!(tori, arc_segmentation(TAU).0, "{what}: torus bands");
    assert!(senses.values().all(|&pair| pair == [1, 1]), "{what}");
}

#[test]
fn holed_annulus_full_turns_are_exact() {
    // Four scales with r1 = 13 r0,
    // h = 12 r0 and a hole of radius 3 r0 centred at (4 r0, 6 r0).
    let reported = [
        1.346_027_321_072_293_7,
        0.871_892_319_625_847,
        0.976_773_830_343_878_7,
        1.372_112_250_309_495_8,
    ];
    let aligned = Sketch {
        origin: Point3::new(0., 0., 0.),
        x: Vec3::new(1., 0., 0.),
        y: Vec3::new(0., 0., 1.),
    };
    let mut placements = vec![aligned];
    placements.extend(sketches());
    for (p, s) in placements.iter().enumerate() {
        for &k in &reported {
            let (r0, r1, h, radius) = (k, 13. * k, 12. * k, 3. * k);
            // Tangent to the inner wall, clear, tangent to the outer wall
            // and to the top.
            for (centre, outer_contact) in [
                ([4. * k, 6. * k], false),
                ([6. * k, 5. * k], false),
                ([10. * k, 6. * k], true),
                ([6. * k, 9. * k], false),
            ] {
                // Drawn from the far side clockwise, and from the near side
                // (the inner contact) either way round.
                for (start, sweep) in [(0., -TAU), (PI, -TAU), (PI, TAU)] {
                    let what = format!(
                        "placement {p}, k {k}, centre {centre:?}, start {start}, sweep {sweep}"
                    );
                    let loops = annulus_from(r0, r1, h, Seg::Arc(centre, radius, start, sweep));
                    let mut t = Topology::new();
                    let face = profile(&mut t, s, &loops, false);
                    let solid = revolve(&mut t, face, s.origin, s.y, TAU).unwrap();
                    let report = crate::validate::validate_solid(&t, solid).unwrap();
                    assert!(report.is_valid(), "{what}: {report:?}");
                    check_shell(&t, solid, &what);

                    // Pappus for the rectangle less the disc.
                    let tube = PI * radius * radius;
                    let block = PI * (r1 * r1 - r0 * r0) * h;
                    let volume = block - TAU * centre[0] * tube;
                    let height = (block * h / 2. - TAU * centre[0] * tube * centre[1]) / volume;
                    let area = TAU * (r1 + r0) * h
                        + TAU * (r1 * r1 - r0 * r0)
                        + TAU * centre[0] * TAU * radius;
                    let props = crate::measure::mass_properties(&t, solid).unwrap();
                    close(props.mass, volume, &format!("{what}: mass"));
                    close(
                        crate::measure::solid_volume(&t, solid, 1e-3).unwrap(),
                        volume,
                        &format!("{what}: volume"),
                    );
                    let centroid = s.origin + s.y * height;
                    assert!(
                        (props.center - centroid).length() <= 1e-9 * r1,
                        "{what}: centroid {:?} against {centroid:?}",
                        props.center
                    );
                    close(
                        crate::measure::solid_surface_area(&t, solid, 1e-3).unwrap(),
                        area,
                        &format!("{what}: area"),
                    );

                    // Material beside the hole, the hole itself, the bore and
                    // the outside, on two meridians.
                    let probes = [
                        ([r0 + 0.25 * k, 2. * k], PointClassification::Inside),
                        ([r1 - 0.25 * k, h - 0.5 * k], PointClassification::Inside),
                        (centre, PointClassification::Outside),
                        ([0.5 * k, h / 2.], PointClassification::Outside),
                        ([r1 + 0.5 * k, h / 2.], PointClassification::Outside),
                    ];
                    let normal = s.x.cross(s.y);
                    for (q, expected) in probes {
                        for radial in [s.x, normal] {
                            let point = s.origin + radial * q[0] + s.y * q[1];
                            let got = classify_point(&t, solid, point, 1e-3, 1e-7).unwrap();
                            assert_eq!(got, expected, "{what}: {q:?}");
                        }
                    }
                    // Against the outer wall the display mesh welds the contact
                    // circle of the torus and the wall, as a half turn's does on
                    // main: it stays closed but not manifold there.
                    let mesh = crate::tessellate::tessellate_solid(&t, solid, 0.01 * k).unwrap();
                    if outer_contact {
                        assert_eq!(crate::tessellate::boundary_edge_count(&mesh), 0, "{what}");
                    } else {
                        assert!(crate::tessellate::is_watertight(&mesh), "{what}: mesh");
                    }

                    // A half turn keeps its own exact sweep.
                    let mut t = Topology::new();
                    let face = profile(&mut t, s, &loops, false);
                    let half = revolve(&mut t, face, s.origin, s.y, PI).unwrap();
                    assert!(
                        crate::validate::validate_solid(&t, half)
                            .unwrap()
                            .is_valid()
                    );
                    let mass = crate::measure::mass_properties(&t, half).unwrap().mass;
                    close(mass, volume / 2., &format!("{what}: half turn"));
                }
            }
        }
    }
}

/// A hole reaching a hair past the inner wall crosses the outline: the
/// full turn is invalid input and leaves the topology as it was.
#[test]
fn hole_past_the_inner_wall_stays_invalid() {
    let k = 1.346_027_321_072_293_7;
    for s in sketches() {
        let loops = annulus(k, 13. * k, 12. * k, [4. * k - 1e-4, 6. * k], 3. * k);
        let mut t = Topology::new();
        let face = profile(&mut t, &s, &loops, false);
        let before = format!("{t:?}");
        let slots = t.allocated_slot_count();
        let result = revolve(&mut t, face, s.origin, s.y, TAU);
        assert!(
            matches!(&result, Err(crate::OperationsError::InvalidInput { reason })
                if reason.starts_with("revolve profile")),
            "{result:?}"
        );
        assert_eq!(format!("{t:?}"), before);
        assert_eq!(t.allocated_slot_count(), slots);
    }
}

/// An outer meridian beside holes: a half disc clear of the axis with a
/// square hole and a round one. Its arc's rotated copies bound its torus
/// bands on every ring, where the chord sweep left straight edges.
#[test]
fn outer_meridian_with_holes_full_turn_is_exact() {
    for s in sketches() {
        for k in [1.584_083_807_111_453_8, 3.7] {
            let p = |x: f64, y: f64| [k * x, k * y];
            let loops = vec![
                vec![
                    Seg::Arc(p(6., 6.), 5. * k, -0.5 * PI, PI),
                    line(p(6., 11.), p(6., 1.)),
                ],
                vec![
                    line(p(7., 3.), p(7., 5.)),
                    line(p(7., 5.), p(9., 5.)),
                    line(p(9., 5.), p(9., 3.)),
                    line(p(9., 3.), p(7., 3.)),
                ],
                vec![Seg::Arc(p(8., 8.), k, 0., -TAU)],
            ];
            let what = format!("origin {:?}, k {k}", s.origin);
            let mut t = Topology::new();
            let face = profile(&mut t, &s, &loops, false);
            let solid = revolve(&mut t, face, s.origin, s.y, TAU).unwrap();
            let report = crate::validate::validate_solid(&t, solid).unwrap();
            assert!(report.is_valid(), "{what}: {report:?}");
            let shell = t.shell(t.solid(solid).unwrap().outer_shell()).unwrap();
            for &fid in shell.faces() {
                let face = t.face(fid).unwrap();
                assert!(!matches!(face.surface(), FaceSurface::Nurbs(_)), "{what}");
                if matches!(face.surface(), FaceSurface::Torus(_)) {
                    for oe in t.wire(face.outer_wire()).unwrap().edges() {
                        let edge = t.edge(oe.edge()).unwrap();
                        assert!(!matches!(edge.curve(), EdgeCurve::Line), "{what}: chord");
                    }
                }
            }
            // Pappus: half disc, less the square and the disc.
            let radius = 5. * k;
            let half = PI * radius * radius / 2. * (6. * k + 4. * radius / (3. * PI));
            let square = 4. * k * k * 8. * k;
            let disc = PI * k * k * 8. * k;
            let volume = TAU * (half - square - disc);
            let mass = crate::measure::mass_properties(&t, solid).unwrap().mass;
            close(mass, volume, &format!("{what}: mass"));
            // The semicircle has mean radius 6k + 2r/π. Include the
            // diameter and both hole perimeters in the swept area.
            let area = TAU * k * k * (30. * PI + 50. + 60. + 64. + 8. * TAU);
            close(
                crate::measure::solid_surface_area(&t, solid, 1e-3).unwrap(),
                area,
                &format!("{what}: area"),
            );
            close(
                crate::measure::solid_volume(&t, solid, 1e-3).unwrap(),
                volume,
                &format!("{what}: volume"),
            );
            let mesh = crate::tessellate::tessellate_solid(&t, solid, 1e-3 * k).unwrap();
            assert!(crate::tessellate::is_watertight(&mesh), "{what}: mesh");
            let enclosed: f64 = mesh
                .indices
                .chunks(3)
                .map(|tri| {
                    let [a, b, c] = [0, 1, 2].map(|i| mesh.positions[tri[i] as usize] - s.origin);
                    a.dot(b.cross(c)) / 6.
                })
                .sum();
            assert!(
                (enclosed - volume).abs() <= 1e-4 * volume,
                "{what}: mesh encloses {enclosed} against {volume}"
            );
        }
    }
}

/// A full circular wire has only one vertex. Its winding must come from
/// the meridian, even when the sketch plane is a bilinear patch.
#[test]
fn holed_bilinear_plane_uses_the_radial_chart_for_both_loops() {
    use super::crossing_tests::sketch_loop;
    use remus_math::nurbs::NurbsSurface;
    let s = Sketch {
        origin: Point3::new(0., 0., 0.),
        x: Vec3::new(1., 0., 0.),
        y: Vec3::new(0., 0., 1.),
    };
    // Moving the origin along the same axis leaves the winding unchanged,
    // even when the axial coordinates dwarf both profile diameters.
    for (z, radius) in [(0., 1.), (1e5, 1.), (-1e6, 1.), (0., 1e-4), (1e5, 1e-4)] {
        for outer in [-TAU, TAU] {
            for inner in [TAU, -TAU] {
                let mut t = Topology::new();
                let rim = sketch_loop(&mut t, &s, &[Seg::Arc([10., 0.], 3., 0., outer)], false);
                let hole =
                    sketch_loop(&mut t, &s, &[Seg::Arc([10., 0.], radius, 0., inner)], false);
                let poles = [6., 14.]
                    .into_iter()
                    .map(|x| vec![Point3::new(x, 0., -4.), Point3::new(x, 0., 4.)])
                    .collect();
                let plane = NurbsSurface::new(
                    1,
                    1,
                    vec![0., 0., 1., 1.],
                    vec![0., 0., 1., 1.],
                    poles,
                    vec![vec![1.; 2]; 2],
                )
                .unwrap();
                let face = t.add_face(Face::new(rim, vec![hole], FaceSurface::Nurbs(plane)));
                let solid = revolve(&mut t, face, Point3::new(0., 0., z), s.y, TAU).unwrap();
                let measured = crate::measure::mass_properties(&t, solid).unwrap();
                let expected = TAU * 10. * PI * (9. - radius * radius);
                assert!(
                    (measured.mass - expected).abs() < 1e-8,
                    "{z} {radius}: {}",
                    measured.mass
                );
                let bands = t
                    .shell(t.solid(solid).unwrap().outer_shell())
                    .unwrap()
                    .faces();
                assert_eq!(bands.len(), 2 * arc_segmentation(TAU).0);
                assert!(
                    bands
                        .iter()
                        .all(|&id| matches!(t.face(id).unwrap().surface(), FaceSurface::Torus(_)))
                );
                assert!(
                    crate::validate::validate_solid(&t, solid)
                        .unwrap()
                        .is_valid()
                );
            }
        }
    }
}
