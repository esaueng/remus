//! #2027: pcurves on closed surfaces, bound on the side their edge runs on.
//!
//! - On the seam of a closed B-spline surface a vertex has a UV on each
//!   side. Its projection gives either, so an edge that arrives from the
//!   other side was refused as a miss of the whole domain, or was given a
//!   trim that runs the wrong way round.
//! - A seam edge's two pcurves differ by the domain, and the standard does
//!   not say which of its uses each is for. They were handed out in loop
//!   order, also where that put both on the wrong side.
//! - A whole circle used backwards from two turns below its vertex's
//!   principal angle ends a turn further down, past the lifts that were
//!   tried, and was refused with an empty trim.
//!
//! The files this was found in are not committed. The fixtures are
//! hand-written tubes in the same entity pattern.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
#![allow(clippy::print_stdout)]

mod step_text;

use std::f64::consts::{PI, TAU};

use remus_io::limits::ImportLimits;
use remus_io::step::writer::write_step;
use remus_io::step::{read_step_with_limits, read_step_with_report};
use remus_math::mat::Mat4;
use remus_operations::measure::solid_volume;
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use step_text::Step;

const HEIGHT: f64 = 2.0;
/// Height of the profile's control polygon: each half, a cubic over
/// `(1, 0), (1, b), (-1, b), (-1, 0)`, encloses `1.2 b` with its chord.
const BULGE: f64 = 4.0 / 3.0;
const PROFILE: [[f64; 2]; 7] = [
    [1.0, 0.0],
    [1.0, BULGE],
    [-1.0, BULGE],
    [-1.0, 0.0],
    [-1.0, -BULGE],
    [1.0, -BULGE],
    [1.0, 0.0],
];

/// How a spline tube is written.
#[allow(clippy::struct_excessive_bools)]
#[derive(Clone, Copy, Debug)]
struct Tube {
    /// Each ring is one closed edge from the seam round to it, not two
    /// halves.
    whole: bool,
    /// The surface closes in `v`, not in `u`.
    in_v: bool,
    /// Edges are defined against the direction they are described in.
    backwards: bool,
    /// The seam's first pcurve is the one at the end of the domain, where
    /// the loop runs up it.
    end_first: bool,
    /// The seam's pcurves are B-splines of two poles, not lines.
    spline_sides: bool,
    /// The wall is written as the extrusion of its profile, closed in `u`.
    extruded: bool,
    /// The edges have no pcurves.
    bare: bool,
}

impl Tube {
    /// The vertices of an edge described from `from` to `to`, in the order
    /// it is defined.
    const fn ends(self, (from, to): (u64, u64)) -> (u64, u64) {
        if self.backwards {
            (to, from)
        } else {
            (from, to)
        }
    }

    /// The pcurves an edge is written with.
    const fn given(self, pcurves: &[u64]) -> &[u64] {
        if self.bare { &[] } else { pcurves }
    }
}

/// A tube of height [`HEIGHT`] over [`PROFILE`], whose wall is one closed
/// B-spline surface with a pcurve, a `LINE`, for each of its edge uses.
fn spline_tube(tube: Tube) -> String {
    let mut step = Step::default();
    let z = [0.0, HEIGHT];
    let at = |[x, y]: [f64; 2], z: f64| [x, y, z];
    let mut rows = Vec::new();
    if tube.in_v {
        for z in z {
            rows.push(PROFILE.map(|p| step.point(&at(p, z))).to_vec());
        }
    } else {
        for p in PROFILE {
            rows.push(z.map(|z| step.point(&at(p, z))).to_vec());
        }
    }
    let rows: Vec<_> = rows
        .iter()
        .map(|row| format!("({})", Step::refs(row)))
        .collect();
    let round = ("(4,3,4)", "(0.,0.5,1.)");
    let up = ("(2,2)", format!("(0.,{HEIGHT:?})"));
    let (degrees, knots) = if tube.in_v {
        ("1,3", format!("{},{},{},{}", up.0, round.0, up.1, round.1))
    } else {
        ("3,1", format!("{},{},{},{}", round.0, up.0, round.1, up.1))
    };
    let wall = if tube.extruded {
        let poles = PROFILE.map(|p| step.point(&at(p, 0.0)));
        let swept = step.add(&format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,{},{},.UNSPECIFIED.)",
            Step::refs(&poles),
            round.0,
            round.1
        ));
        let direction = step.direction(&[0.0, 0.0, 1.0]);
        let vector = step.add(&format!("VECTOR('',#{direction},1.)"));
        step.add(&format!(
            "SURFACE_OF_LINEAR_EXTRUSION('',#{swept},#{vector})"
        ))
    } else {
        step.add(&format!(
            "B_SPLINE_SURFACE_WITH_KNOTS('',{degrees},({}),.UNSPECIFIED.,.F.,.F.,.F.,{knots},.UNSPECIFIED.)",
            rows.join(",")
        ))
    };
    let uv = |round: f64, up: f64| if tube.in_v { [up, round] } else { [round, up] };

    let mut vertex = |p: [f64; 2], z: f64| {
        let point = step.point(&at(p, z));
        step.add(&format!("VERTEX_POINT('',#{point})"))
    };
    let on_seam = z.map(|z| vertex(PROFILE[0], z));
    let across = z.map(|z| vertex(PROFILE[3], z));
    // Each ring's edges, in order round the tube.
    let rings = [0, 1].map(|end| {
        let mut arc = |poles: &[[f64; 2]], knots: &str, start: f64, ends: (u64, u64)| {
            let poles: Vec<_> = poles.iter().map(|&p| step.point(&at(p, z[end]))).collect();
            let curve = step.add(&format!(
                "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,{knots},.UNSPECIFIED.)",
                Step::refs(&poles)
            ));
            let pcurve = step.pcurve(wall, uv(start, z[end]), uv(1.0, 0.0));
            step.edge(
                curve,
                tube.ends(ends),
                tube.given(&[pcurve]),
                !tube.backwards,
            )
        };
        let (seam, far) = (on_seam[end], across[end]);
        if tube.whole {
            vec![arc(&PROFILE, "(4,3,4),(0.,0.5,1.)", 0.0, (seam, seam))]
        } else {
            let half = "(4,4),(0.,1.)";
            vec![
                arc(&PROFILE[..4], half, 0.0, (seam, far)),
                arc(&PROFILE[3..], half, 0.5, (far, seam)),
            ]
        }
    });
    let mut sides = [1.0, 0.0].map(|side| {
        if !tube.spline_sides {
            return step.pcurve(wall, uv(side, 0.0), uv(0.0, 1.0));
        }
        let poles = z.map(|z| step.point(&uv(side, z)));
        let spline = step.add(&format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',1,({}),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,{HEIGHT:?}),.UNSPECIFIED.)",
            Step::refs(&poles)
        ));
        step.pcurve_of(wall, spline)
    });
    if !tube.end_first {
        sides.reverse();
    }
    let ruling = step.line(&at(PROFILE[0], 0.0), &[0.0, 0.0, 1.0]);
    let seam = step.edge(
        ruling,
        tube.ends((on_seam[0], on_seam[1])),
        tube.given(&sides),
        !tube.backwards,
    );

    let forward = !tube.backwards;
    let along = |ring: &[u64]| ring.iter().map(|&edge| (edge, forward)).collect::<Vec<_>>();
    let against = |ring: &[u64]| {
        let uses = ring.iter().rev().map(|&edge| (edge, !forward));
        uses.collect::<Vec<_>>()
    };
    let mut loop_uses = along(&rings[0]);
    loop_uses.push((seam, forward));
    loop_uses.extend(against(&rings[1]));
    loop_uses.push((seam, !forward));
    let (floor, roof) = (step.plane(0.0, -1.0), step.plane(HEIGHT, 1.0));
    let faces = [
        step.face(&loop_uses, wall, !tube.in_v),
        step.face(&against(&rings[0]), floor, true),
        step.face(&along(&rings[1]), roof, true),
    ];
    step.file(&faces)
}

fn import(step: &str) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let report = read_step_with_report(step, &mut topo).unwrap();
    assert_eq!(report.solids().len(), 1);
    assert!(
        report.diagnostics().is_empty(),
        "{:?}",
        report.diagnostics()
    );
    let solid = report.solids()[0];
    (topo, solid)
}

/// The one face of `solid` that is no plane.
fn wall(topo: &Topology, solid: SolidId) -> FaceId {
    let faces = solid_faces(topo, solid).unwrap();
    assert_eq!(faces.len(), 3);
    let mut walls = faces.into_iter().filter(|&face| {
        !matches!(
            topo.face(face).unwrap().surface(),
            FaceSurface::Plane { .. }
        )
    });
    let wall = walls.next().unwrap();
    assert!(walls.next().is_none());
    wall
}

/// Every use of the wall runs between its oriented vertices, and each starts
/// in UV where the one before it ends, up to whole periods of `period`.
fn assert_wall_joins(topo: &Topology, solid: SolidId, period: Option<f64>) {
    let face = topo.face(wall(topo, solid)).unwrap();
    let surface = face.surface();
    let loops = face.boundary_loops();
    assert_eq!(loops.len(), 1);
    let mut ends = Vec::new();
    for &id in topo.face_loop(loops[0]).unwrap().coedges() {
        let coedge = topo.coedge(id).unwrap();
        let edge = topo.edge(coedge.edge()).unwrap();
        let pcurve = coedge.pcurve().expect("stored pcurve");
        let (start, end) = if coedge.is_forward() {
            (edge.start(), edge.end())
        } else {
            (edge.end(), edge.start())
        };
        let uv = [pcurve.t_start(), pcurve.t_end()].map(|t| pcurve.evaluate(t));
        for (uv, vertex) in uv.into_iter().zip([start, end]) {
            let vertex = topo.vertex(vertex).unwrap();
            let gap = (surface.evaluate(uv.x(), uv.y()).unwrap() - vertex.point()).length();
            assert!(gap <= vertex.tolerance(), "{gap:e}");
        }
        assert!((uv[1] - uv[0]).length() > 0.4, "{uv:?}");
        ends.push(uv);
    }
    for (index, uv) in ends.iter().enumerate() {
        let mut gap = ends[(index + 1) % ends.len()][0] - uv[1];
        if let Some(period) = period {
            let turns = (gap.x() / period).round();
            gap -= remus_math::vec::Vec2::new(turns * period, 0.0);
        }
        assert!(gap.length() <= 1e-6, "use {index}: {gap:?} in {ends:?}");
    }
}

fn assert_solid(topo: &Topology, solid: SolidId, volume: f64) {
    let measured = solid_volume(topo, solid, 0.001).unwrap();
    assert!(
        (measured - volume).abs() <= 1e-3 * volume,
        "{measured} {volume}"
    );
}

fn assert_watertight(topo: &Topology, solid: SolidId) {
    let mesh = tessellate_solid(topo, solid, 0.01).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0);
    assert_eq!(non_manifold_edge_count(&mesh), 0);
}

/// Every way of writing the tube gives the wall one closed UV loop round its
/// domain, and the solid survives a write and a move.
///
/// The mesh of a wall that closes in `v` between split rings is open along
/// them with and without stored pcurves, so it is not asserted.
#[test]
fn a_closed_spline_wall_binds_each_use_on_its_own_side() {
    let volume = 2.4 * BULGE * HEIGHT;
    for bits in 0_u32..16 {
        let tube = Tube {
            whole: bits & 1 != 0,
            in_v: bits & 2 != 0,
            backwards: bits & 4 != 0,
            end_first: bits & 8 != 0,
            // Each with half of the layouts.
            spline_sides: bits.count_ones() % 2 == 1,
            extruded: false,
            bare: false,
        };
        println!("{tube:?}");
        let (mut topo, solid) = import(&spline_tube(tube));
        assert_wall_joins(&topo, solid, None);
        assert_solid(&topo, solid, volume);
        if tube.whole || !tube.in_v {
            assert_watertight(&topo, solid);
        }

        let (again, reread) = import(&write_step(&topo, &[solid]).unwrap());
        assert_wall_joins(&again, reread, None);
        assert_solid(&again, reread, volume);

        let moved = Mat4::translation(3.0, -4.0, 5.0) * Mat4::rotation_x(0.7);
        transform_solid(&mut topo, solid, &moved).unwrap();
        let (again, reread) = import(&write_step(&topo, &[solid]).unwrap());
        assert_wall_joins(&again, reread, None);
        assert_solid(&again, reread, volume);
    }
}

/// The fewest geometry items a budget has to allow for `step` to import.
fn geometry_items(step: &str) -> usize {
    (1..2000)
        .find(|&max_model_entities| {
            let limits = ImportLimits {
                max_model_entities,
                ..ImportLimits::default()
            };
            read_step_with_limits(step, &mut Topology::new(), limits).is_ok()
        })
        .unwrap()
}

/// Giving a seam's two uses each other's pcurves builds nothing: a file that
/// lists them the other way round needs no larger budget.
#[test]
fn exchanging_a_seams_pcurves_costs_no_geometry() {
    for whole in [false, true] {
        let [seated, exchanged] = [true, false].map(|end_first| {
            geometry_items(&spline_tube(Tube {
                whole,
                in_v: false,
                backwards: false,
                end_first,
                spline_sides: true,
                extruded: false,
                bare: false,
            }))
        });
        assert_eq!(seated, exchanged);
    }
}

/// The pcurves of an extruded spline cost as much as on the B-spline surface
/// it is read as: finding out how the file states its parameters builds, and
/// charges, nothing.
#[test]
fn pcurves_on_an_extruded_spline_cost_no_more_geometry() {
    let [stated, extruded] = [false, true].map(|extruded| {
        let [bare, given] = [true, false].map(|bare| {
            geometry_items(&spline_tube(Tube {
                whole: false,
                in_v: false,
                backwards: false,
                end_first: true,
                spline_sides: true,
                extruded,
                bare,
            }))
        });
        given - bare
    });
    assert_eq!(stated, extruded);
}

/// A cylinder of radius 1 whose rings are whole circles, each with a pcurve
/// that starts `turns` turns round, and whose vertices lie `off` radians
/// short of the seam.
fn cylinder(turns: f64, off: f64) -> String {
    let mut step = Step::default();
    let frame = step.placement([0.0; 3], [0.0, 0.0, 1.0]);
    let wall = step.add(&format!("CYLINDRICAL_SURFACE('',#{frame},1.)"));
    let (x, y) = ((-off).cos(), (-off).sin());
    let z = [0.0, HEIGHT];
    let vertices = z.map(|z| {
        let point = step.point(&[x, y, z]);
        step.add(&format!("VERTEX_POINT('',#{point})"))
    });
    let rings = [0, 1].map(|end| {
        let frame = step.placement([0.0, 0.0, z[end]], [0.0, 0.0, 1.0]);
        let circle = step.add(&format!("CIRCLE('',#{frame},1.)"));
        let pcurve = step.pcurve(wall, [turns * TAU, z[end]], [1.0, 0.0]);
        step.edge(circle, (vertices[end], vertices[end]), &[pcurve], true)
    });
    let ruling = step.line(&[x, y, 0.0], &[0.0, 0.0, 1.0]);
    let sides = [1.0, 0.0].map(|side| {
        let from = [(turns + side).mul_add(TAU, -off), 0.0];
        step.pcurve(wall, from, [0.0, 1.0])
    });
    let seam = step.edge(ruling, (vertices[0], vertices[1]), &sides, true);
    let (floor, roof) = (step.plane(0.0, -1.0), step.plane(HEIGHT, 1.0));
    let uses = [
        (rings[0], true),
        (seam, true),
        (rings[1], false),
        (seam, false),
    ];
    let faces = [
        step.face(&uses, wall, true),
        step.face(&[(rings[0], false)], floor, true),
        step.face(&[(rings[1], true)], roof, true),
    ];
    step.file(&faces)
}

/// Whole circles import with a whole turn's trim, whichever turn their
/// pcurve starts on and whichever side of the seam rounding puts the vertex.
#[test]
fn a_whole_circle_keeps_its_turn_on_every_lift() {
    for turns in [0.0, 1.0, -1.0, -2.0, 3.0, -7.0] {
        for off in [0.0, 1e-11, -1e-11] {
            println!("{turns} {off}");
            let (topo, solid) = import(&cylinder(turns, off));
            assert_wall_joins(&topo, solid, Some(TAU));
            assert_solid(&topo, solid, PI * HEIGHT);
            assert_watertight(&topo, solid);
            let (again, reread) = import(&write_step(&topo, &[solid]).unwrap());
            assert_wall_joins(&again, reread, Some(TAU));
            assert_solid(&again, reread, PI * HEIGHT);
        }
    }
}
