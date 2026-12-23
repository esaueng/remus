//! Planar profiles whose boundaries cross themselves or each other are
//! invalid revolve input, for every turn, placement and scale; simple and
//! tangent profiles built the same way keep their outcome.
#![allow(clippy::unwrap_used)]
use super::*;
use remus_math::curves::Circle3D;
use std::f64::consts::TAU;

#[derive(Clone, Copy)]
pub(super) enum Seg {
    Line([f64; 2], [f64; 2]),
    Arc([f64; 2], f64, f64, f64),
}

/// The profile plane: `x` runs out from the axis, `y` along it.
pub(super) struct Sketch {
    pub(super) origin: Point3,
    pub(super) x: Vec3,
    pub(super) y: Vec3,
}

impl Sketch {
    fn at(&self, q: [f64; 2]) -> Point3 {
        self.origin + self.x * q[0] + self.y * q[1]
    }
}

/// One shared vertex per join; arcs on circles in the sketch plane, a
/// clockwise one on the mirrored circle so its trim still rises.
pub(super) fn sketch_loop(
    t: &mut Topology,
    s: &Sketch,
    segs: &[Seg],
    raw: bool,
) -> remus_topology::wire::WireId {
    let tol = Tolerance::new().linear;
    let spans: Vec<_> = segs
        .iter()
        .map(|&seg| match seg {
            Seg::Line(a, b) => (s.at(a), s.at(b), EdgeCurve::Line, None),
            Seg::Arc(c, r, start, sweep) => {
                let normal = s.x.cross(s.y);
                let (n, v, t0) = if sweep >= 0. {
                    (normal, s.y, start)
                } else {
                    (-normal, -s.y, -start)
                };
                let circle = Circle3D::with_axes(s.at(c), n, r, s.x, v).unwrap();
                let on = |a: f64| s.at([c[0] + r * a.cos(), c[1] + r * a.sin()]);
                let trim = Some((t0, t0 + sweep.abs()));
                (
                    on(start),
                    on(start + sweep),
                    EdgeCurve::Circle(circle),
                    trim,
                )
            }
        })
        .collect();
    let n = spans.len();
    for (i, span) in spans.iter().enumerate() {
        assert!(
            (span.1 - spans[(i + 1) % n].0).length() <= tol,
            "segments meet"
        );
    }
    let vertices: Vec<_> = spans
        .iter()
        .map(|span| t.add_vertex(Vertex::new(span.0, tol)))
        .collect();
    let edges = spans
        .into_iter()
        .enumerate()
        .map(|(i, (_, _, curve, trim))| {
            let mut edge =
                Edge::with_tolerance(vertices[i], vertices[(i + 1) % n], curve, trim.map(|_| tol));
            // A raw edge leaves its domain to the legacy reconstruction.
            edge.set_trim(if raw { None } else { trim });
            OrientedEdge::new(t.add_edge(edge), true)
        })
        .collect();
    t.add_wire(Wire::new(edges, true).unwrap())
}

pub(super) fn profile(t: &mut Topology, s: &Sketch, loops: &[Vec<Seg>], raw: bool) -> FaceId {
    let wires: Vec<_> = loops.iter().map(|l| sketch_loop(t, s, l, raw)).collect();
    let (normal, d) = remus_topology::builder::wire_plane(t, wires[0]).unwrap();
    t.add_face(Face::new(
        wires[0],
        wires[1..].to_vec(),
        FaceSurface::Plane { normal, d },
    ))
}

pub(super) fn line(a: [f64; 2], b: [f64; 2]) -> Seg {
    Seg::Line(a, b)
}

/// The square `[k, 5k] x [0, 4k]` with a clockwise round hole.
fn holed_square(k: f64, centre: [f64; 2], r: f64) -> Vec<Vec<Seg>> {
    let p = |x: f64, y: f64| [k * x, k * y];
    vec![
        vec![
            line(p(1., 0.), p(5., 0.)),
            line(p(5., 0.), p(5., 4.)),
            line(p(5., 4.), p(1., 4.)),
            line(p(1., 4.), p(1., 0.)),
        ],
        vec![Seg::Arc(centre, r, 0., -TAU)],
    ]
}

/// Three self-crossing profiles for full turns, each clear of the
/// axis by `k`: a half disc whose first line crosses its arc, arcs of one
/// circle retracing each other, and a square with a hole about its corner.
fn crossing(which: usize, k: f64) -> Vec<Vec<Seg>> {
    let p = |x: f64, y: f64| [k * x, k * y];
    match which {
        0 => vec![vec![
            line(p(1., 0.), p(1.3, 0.4)),
            line(p(1.3, 0.4), p(1.4, 0.)),
            Seg::Arc(p(1.2, 0.), 0.2 * k, 0., PI),
        ]],
        1 => vec![vec![
            Seg::Arc(p(2., 0.), k, 0., 1.2 * PI),
            Seg::Arc(p(2., 0.), k, 1.2 * PI, -0.4 * PI),
            Seg::Arc(p(2., 0.), k, 0.8 * PI, 1.2 * PI),
        ]],
        _ => holed_square(k, p(5., 4.), k),
    }
}

/// The same constructions with simple boundaries.
fn simple(which: usize, k: f64) -> Vec<Vec<Seg>> {
    let p = |x: f64, y: f64| [k * x, k * y];
    match which {
        0 => vec![vec![
            line(p(1., 0.), p(1.3, -0.4)),
            line(p(1.3, -0.4), p(1.4, 0.)),
            Seg::Arc(p(1.2, 0.), 0.2 * k, 0., PI),
        ]],
        1 => vec![vec![
            Seg::Arc(p(2., 0.), k, 0., 1.2 * PI),
            Seg::Arc(p(2., 0.), k, 1.2 * PI, 0.8 * PI),
        ]],
        _ => holed_square(k, p(3., 2.), k),
    }
}

pub(super) fn sketches() -> Vec<Sketch> {
    // Rotate a 3-4-5 basis out of plane, then try a distant axial placement.
    let x = Vec3::new(0.8, -0.6, 0.);
    let y = Vec3::new(0.48, 0.64, 0.6);
    vec![
        Sketch {
            origin: Point3::new(0., 0., 0.),
            x,
            y,
        },
        Sketch {
            origin: Point3::new(1e3, -2e3, 5e2),
            x: Vec3::new(1., 0., 0.),
            y: Vec3::new(0., 0., 1.),
        },
    ]
}

#[test]
fn crossing_profiles_are_invalid_and_leave_the_topology_unchanged() {
    let mut wrong = Vec::new();
    for s in sketches() {
        for which in 0..3 {
            for k in [1.584_083_807_111_453_8, 3.7] {
                for raw in [false, true] {
                    for angle in [TAU, PI] {
                        let mut t = Topology::new();
                        let face = profile(&mut t, &s, &crossing(which, k), raw);
                        let before = format!("{t:?}");
                        let slots = t.allocated_slot_count();
                        let result = revolve(&mut t, face, s.origin, s.y, angle);
                        if !matches!(&result, Err(crate::OperationsError::InvalidInput { reason })
                            if reason.starts_with("revolve profile"))
                            || format!("{t:?}") != before
                            || t.allocated_slot_count() != slots
                        {
                            wrong.push(format!(
                                "profile {which}, origin {:?}, k {k}, raw {raw}, angle {angle}: \
                                 {result:?}",
                                s.origin
                            ));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

#[test]
fn simple_and_tangent_profiles_still_revolve() {
    let mut wrong = Vec::new();
    for s in sketches() {
        for k in [1.584_083_807_111_453_8, 3.7] {
            let mut cases: Vec<_> = (0..3).map(|which| simple(which, k)).collect();
            // A hole tangent to the square's far side from inside.
            cases.push(holed_square(k, [4. * k, 2. * k], k));
            for (index, loops) in cases.iter().enumerate() {
                for raw in [false, true] {
                    let mut t = Topology::new();
                    let face = profile(&mut t, &s, loops, raw);
                    let solid = revolve(&mut t, face, s.origin, s.y, TAU);
                    if solid.is_err() {
                        wrong.push(format!(
                            "case {index}, origin {:?}, k {k}, raw {raw}: {solid:?}",
                            s.origin
                        ));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

#[test]
fn extrusion_keeps_its_own_crossing_errors() {
    let s = &sketches()[1];
    for which in 0..3 {
        let mut t = Topology::new();
        let face = profile(&mut t, s, &crossing(which, 2.), false);
        let result = crate::extrude::extrude_preserving_curves(&mut t, face, s.x.cross(s.y), 1.);
        assert!(
            matches!(&result, Err(crate::OperationsError::InvalidInput { reason })
                if reason.starts_with("extrude profile")),
            "profile {which}: {result:?}"
        );
    }
}

/// Bowties are the history entry's straight-edge domain: lines from
/// (2, -1) to (6, 1) to (3, 1) to (5.5, -1) have unequal lobes, so a nonzero
/// signed area; from (2, -1) to (6, 1) to (2, 1) to (6, -1) the lobes cancel,
/// and the history planner reads zero area. Both are invalid on both entry
/// points; the simple quadrilateral revolves on both.
#[test]
fn straight_crossing_profiles_are_invalid_on_both_entry_points() {
    let quad = |pts: [[f64; 2]; 4]| vec![(0..4).map(|i| line(pts[i], pts[(i + 1) % 4])).collect()];
    let cases = [
        (true, quad([[2., -1.], [6., 1.], [3., 1.], [5.5, -1.]])),
        (true, quad([[2., -1.], [6., 1.], [2., 1.], [6., -1.]])),
        (false, quad([[2., -1.], [5.5, -1.], [6., 1.], [3., 1.]])),
    ];
    for s in sketches() {
        for (crossed, loops) in &cases {
            for journaled in [false, true] {
                let mut t = Topology::new();
                let face = profile(&mut t, &s, loops, false);
                let before = format!("{t:?}");
                let slots = t.allocated_slot_count();
                let result = if journaled {
                    revolve_with_entity_evolution(&mut t, face, s.origin, s.y, TAU).map(|e| e.solid)
                } else {
                    revolve(&mut t, face, s.origin, s.y, TAU)
                };
                if *crossed {
                    assert!(
                        matches!(&result, Err(crate::OperationsError::InvalidInput { reason })
                            if reason.starts_with("revolve profile")),
                        "journaled {journaled}: {result:?}"
                    );
                    assert_eq!(format!("{t:?}"), before);
                    assert_eq!(t.allocated_slot_count(), slots);
                } else {
                    assert!(result.is_ok(), "journaled {journaled}: {result:?}");
                }
            }
        }
    }
}

/// Outside its declared domain (a partial turn, a curved or holed
/// profile) the history entry keeps its typed refusal, crossing or not.
#[test]
fn history_keeps_its_unsupported_refusal_outside_its_domain() {
    let quad = |pts: [[f64; 2]; 4]| vec![(0..4).map(|i| line(pts[i], pts[(i + 1) % 4])).collect()];
    let bowtie = quad([[2., -1.], [6., 1.], [2., 1.], [6., -1.]]);
    for s in sketches() {
        let mut cases = vec![(bowtie.clone(), PI)];
        cases.extend((0..3).map(|which| (crossing(which, 2.), TAU)));
        for (index, (loops, angle)) in cases.iter().enumerate() {
            let mut t = Topology::new();
            let face = profile(&mut t, &s, loops, false);
            let before = format!("{t:?}");
            let result = revolve_with_entity_evolution(&mut t, face, s.origin, s.y, *angle);
            assert!(
                matches!(&result, Err(crate::OperationsError::Unsupported { .. })),
                "case {index}: {result:?}"
            );
            assert_eq!(format!("{t:?}"), before, "case {index}");
        }
    }
}

/// The square `[k, 9k] x [0, 8k]` with clockwise round holes `(centre, r)`
/// in units of `k`.
fn square_with_holes(k: f64, holes: &[([f64; 2], f64)]) -> Vec<Vec<Seg>> {
    let p = |x: f64, y: f64| [k * x, k * y];
    let mut loops = vec![vec![
        line(p(1., 0.), p(9., 0.)),
        line(p(9., 0.), p(9., 8.)),
        line(p(9., 8.), p(1., 8.)),
        line(p(1., 8.), p(1., 0.)),
    ]];
    for &(c, r) in holes {
        loops.push(vec![Seg::Arc(p(c[0], c[1]), r * k, 0., -TAU)]);
    }
    loops
}

/// Two holes leave the nesting reader uncertified when one lies outside
/// the outline, one crosses it, or they cross each other: each profile is
/// proven invalid, for stored and raw (legacy) circle domains alike, and
/// the topology is left as it was. Holes nested in one another bound a
/// valid region the sweep does not support, and stay unsupported.
#[test]
fn invalid_hole_sets_are_invalid_and_nested_holes_stay_unsupported() {
    let invalid: [&[([f64; 2], f64)]; 3] = [
        &[([3., 2.], 1.), ([12., 4.], 1.)],
        &[([3., 2.], 1.), ([9., 5.], 1.)],
        &[([4., 4.], 1.), ([5.5, 4.], 1.)],
    ];
    let nested: &[([f64; 2], f64)] = &[([5., 4.], 3.), ([5., 4.], 1.)];
    let mut wrong = Vec::new();
    for s in sketches() {
        for k in [1.584_083_807_111_453_8, 3.7] {
            for raw in [false, true] {
                for angle in [TAU, PI] {
                    let cases = invalid.iter().map(|h| (true, *h)).chain([(false, nested)]);
                    for (index, (bad, holes)) in cases.enumerate() {
                        let mut t = Topology::new();
                        let face = profile(&mut t, &s, &square_with_holes(k, holes), raw);
                        let before = format!("{t:?}");
                        let slots = t.allocated_slot_count();
                        let result = revolve(&mut t, face, s.origin, s.y, angle);
                        let expected = if bad {
                            matches!(&result, Err(crate::OperationsError::InvalidInput { reason })
                                if reason.starts_with("revolve profile"))
                        } else {
                            matches!(&result, Err(crate::OperationsError::Unsupported { reason, .. })
                                if reason.contains("nested inner wires"))
                        };
                        if !expected
                            || format!("{t:?}") != before
                            || t.allocated_slot_count() != slots
                        {
                            wrong.push(format!(
                                "case {index}, origin {:?}, k {k}, raw {raw}, angle {angle}: \
                                 {result:?}",
                                s.origin
                            ));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

fn close(actual: f64, expected: f64, what: &str) {
    assert!(
        (actual - expected).abs() <= 1e-6 * expected.abs(),
        "{what}: {actual} against {expected}"
    );
}

/// Profiles that run along the axis pass the crossing check and revolve
/// into valid solids of their closed-form mass: a rectangle into a
/// cylinder (also on the history entry, and through a half turn) and a half
/// disc into a ball, for stored and raw arc domains. (A half turn of the
/// half disc chords its arc, so its caps are not checked here.)
#[test]
fn axis_contact_profiles_revolve_to_their_closed_form() {
    for s in sketches() {
        for k in [1.584_083_807_111_453_8, 3.7] {
            let p = |x: f64, y: f64| [k * x, k * y];
            let rectangle = vec![vec![
                line(p(0., 0.), p(2., 0.)),
                line(p(2., 0.), p(2., 3.)),
                line(p(2., 3.), p(0., 3.)),
                line(p(0., 3.), p(0., 0.)),
            ]];
            let half_disc = vec![vec![
                Seg::Arc(p(0., 0.), k, -0.5 * PI, PI),
                line(p(0., 1.), p(0., -1.)),
            ]];
            let cylinder = 12. * PI * k.powi(3);
            let ball = 4. / 3. * PI * k.powi(3);
            let cases = [
                (&rectangle, TAU, false, cylinder),
                (&rectangle, TAU, true, cylinder),
                (&rectangle, PI, false, 0.5 * cylinder),
                (&half_disc, TAU, false, ball),
            ];
            for (index, &(loops, angle, journaled, volume)) in cases.iter().enumerate() {
                for raw in [false, true] {
                    let what = format!("case {index}, origin {:?}, k {k}, raw {raw}", s.origin);
                    let mut t = Topology::new();
                    let face = profile(&mut t, &s, loops, raw);
                    let result = if journaled {
                        revolve_with_entity_evolution(&mut t, face, s.origin, s.y, angle)
                            .map(|e| e.solid)
                    } else {
                        revolve(&mut t, face, s.origin, s.y, angle)
                    };
                    assert!(result.is_ok(), "{what}: {result:?}");
                    let solid = result.unwrap();
                    let report = crate::validate::validate_solid(&t, solid).unwrap();
                    assert!(report.is_valid(), "{what}: {report:?}");
                    // The integrated mass: `solid_volume` reads the ball's
                    // rational faces short in the oblique frame.
                    let mass = crate::measure::mass_properties(&t, solid).unwrap().mass;
                    close(mass, volume, &what);
                }
            }
        }
    }
}
