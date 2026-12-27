//! Spline pcurves of circles and ellipses on plane faces.
//!
//! Exporters state the 2D image of a planar arc as a rational quadratic
//! spline. It traces the arc at a speed of its own, and when it is the whole
//! conic both its ends sit on one vertex of the arc, so its ends alone do not
//! say which arc is meant. Import restates such a pcurve as the conic, in the
//! edge's own parameter.

#![allow(clippy::unwrap_used)]

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};
use std::fmt::Write as _;

use remus_io::step::{StepImportDiagnostic, read_step, read_step_with_report, write_step};
use remus_math::curves2d::Curve2D;
use remus_math::frame::Frame3;
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;
use remus_topology::validation::validate_boundary_authority;

const CAPS: &str = include_str!("data/periodic_bspline_cap_cylinder.step");

/// A sheet in the plane `z = 3`, bounded by one arc and its chord.
#[derive(Clone, Copy)]
struct Sheet {
    /// Semi-axes; equal ones are written as a `CIRCLE`.
    axes: (f64, f64),
    /// The conic's axis is the plane's normal, or opposite to it.
    upright: bool,
    /// Where the arc starts and how far it runs, in the conic's parameter.
    arc: (f64, f64),
    /// Whether the face's loop runs along the edge.
    forward: bool,
}

/// The conic's center in its plane, and the turn of its major axis there.
const CENTER: (f64, f64) = (5.0, -2.0);
const TURN: f64 = 0.4;

impl Sheet {
    /// The point of the conic at `t`, `out` times as far from its center.
    fn at(&self, t: f64, out: f64) -> (f64, f64) {
        let side = if self.upright { 1.0 } else { -1.0 };
        let (along, across) = (self.axes.0 * t.cos() * out, self.axes.1 * t.sin() * out);
        let (sin, cos) = TURN.sin_cos();
        (
            CENTER.0 + along * cos - side * across * sin,
            CENTER.1 + along * sin + side * across * cos,
        )
    }

    /// The arc of this conic from `from` over `sweep`, as exporters write it:
    /// quadratic pieces of a third of a turn at most, `lean` times their
    /// proper middle weight.
    fn spline(&self, from: f64, sweep: f64, lean: f64) -> String {
        let pieces = (sweep.abs() / (TAU / 3.0) - 1e-9).ceil().max(1.0);
        self.pieces(from, &vec![sweep / pieces; pieces as usize], lean)
    }

    /// One quadratic piece for each of `turns`.
    fn pieces(&self, from: f64, turns: &[f64], lean: f64) -> String {
        let (mut poles, mut weights) = (vec![self.at(from, 1.0)], vec![1.0]);
        let mut at = from;
        for turn in turns {
            let half = turn / 2.0;
            poles.push(self.at(at + half, 1.0 / half.cos()));
            poles.push(self.at(at + turn, 1.0));
            weights.extend([half.cos() * lean, 1.0]);
            at += turn;
        }
        quadratic(&poles, &weights, 2)
    }

    /// The file, with `pcurve` defining `#101`, or `#100` when untrimmed.
    fn step(&self, pcurve: &str) -> String {
        let (start, end) = (self.arc.0, self.arc.0 + self.arc.1);
        let ((sx, sy), (ex, ey)) = (self.at(start, 1.0), self.at(end, 1.0));
        let (sin, cos) = TURN.sin_cos();
        let up = if self.upright { "1." } else { "-1." };
        let (a, b) = self.axes;
        let conic = if (a - b).abs() > 0.0 {
            format!("ELLIPSE('',#30,{a:?},{b:?})")
        } else {
            format!("CIRCLE('',#30,{a:?})")
        };
        let used = if pcurve.contains("#101 =") { 101 } else { 100 };
        let (first, second) = if self.forward {
            (".T.", ".T.")
        } else {
            (".F.", ".F.")
        };
        let order = if self.forward { "#50,#51" } else { "#51,#50" };
        format!(
            "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('','',(''),(''),'','','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN {{ 1 0 10303 214 1 1 1 1 }}'));
ENDSEC;
DATA;
#1 = (LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));
#2 = (NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));
#3 = (NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT());
#4 = UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-7),#1,'distance_accuracy_value','');
#5 = (GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#4)) \
GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2,#3)) REPRESENTATION_CONTEXT('',''));
#6 = ADVANCED_BREP_SHAPE_REPRESENTATION('',(#7),#5);
#7 = MANIFOLD_SOLID_BREP('',#8);
#8 = CLOSED_SHELL('',(#9));
#9 = ADVANCED_FACE('',(#10),#20,.T.);
#10 = FACE_OUTER_BOUND('',#11,.T.);
#11 = EDGE_LOOP('',({order}));
#20 = PLANE('',#21);
#21 = AXIS2_PLACEMENT_3D('',#22,#23,#24);
#22 = CARTESIAN_POINT('',(0.,0.,3.));
#23 = DIRECTION('',(0.,0.,1.));
#24 = DIRECTION('',(1.,0.,0.));
#30 = AXIS2_PLACEMENT_3D('',#31,#32,#33);
#31 = CARTESIAN_POINT('',({:?},{:?},3.));
#32 = DIRECTION('',(0.,0.,{up}));
#33 = DIRECTION('',({cos:?},{sin:?},0.));
#34 = {conic};
#40 = CARTESIAN_POINT('',({sx:?},{sy:?},3.));
#41 = CARTESIAN_POINT('',({ex:?},{ey:?},3.));
#42 = VERTEX_POINT('',#40);
#43 = VERTEX_POINT('',#41);
#44 = EDGE_CURVE('',#42,#43,#45,.T.);
#45 = SURFACE_CURVE('',#34,(#46),.CURVE_3D.);
#46 = PCURVE('',#20,#47);
#47 = DEFINITIONAL_REPRESENTATION('',(#{used}),#48);
#48 = (GEOMETRIC_REPRESENTATION_CONTEXT(2) PARAMETRIC_REPRESENTATION_CONTEXT() \
REPRESENTATION_CONTEXT('2D SPACE',''));
#50 = ORIENTED_EDGE('',*,*,#44,{first});
#51 = ORIENTED_EDGE('',*,*,#52,{second});
#52 = EDGE_CURVE('',#43,#42,#53,.T.);
#53 = LINE('',#41,#54);
#54 = VECTOR('',#55,1.);
#55 = DIRECTION('',({:?},{:?},0.));
{pcurve}ENDSEC;
END-ISO-10303-21;
",
            CENTER.0,
            CENTER.1,
            sx - ex,
            sy - ey,
        )
    }

    /// The spline over `[low, high]` of its knots `0, 1, 2, …`.
    fn trimmed(spline: &str, low: f64, high: f64, along: bool) -> String {
        let (from, to, sense) = if along {
            (low, high, ".T.")
        } else {
            (high, low, ".F.")
        };
        format!(
            "{spline}#101 = TRIMMED_CURVE('',#100,(PARAMETER_VALUE({from:?})),\
             (PARAMETER_VALUE({to:?})),{sense},.PARAMETER.);\n"
        )
    }
}

/// The quadratic spline `#100`, each inner knot of which counts `inner`
/// times: two leave its pieces joined, three do not.
fn quadratic(poles: &[(f64, f64)], weights: &[f64], inner: usize) -> String {
    let mut text = String::new();
    for (k, (x, y)) in poles.iter().enumerate() {
        let _ = writeln!(text, "#{} = CARTESIAN_POINT('',({x:?},{y:?}));", 200 + k);
    }
    let list = |items: Vec<String>| items.join(",");
    let joints = (poles.len() - 3) / inner;
    let count = |k: usize| if k == 0 || k > joints { 3 } else { inner };
    let _ = writeln!(
        text,
        "#100 = ( BOUNDED_CURVE() B_SPLINE_CURVE(2,({}),.UNSPECIFIED.,.F.,.F.) \
         B_SPLINE_CURVE_WITH_KNOTS(({}),({}),.UNSPECIFIED.) CURVE() \
         GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE(({})) \
         REPRESENTATION_ITEM('') );",
        list((0..poles.len()).map(|k| format!("#{}", 200 + k)).collect()),
        list((0..=joints + 1).map(|k| count(k).to_string()).collect()),
        list((0..=joints + 1).map(|k| format!("{k}.")).collect()),
        list(weights.iter().map(|weight| format!("{weight:?}")).collect())
    );
    text
}

fn import(step: &str) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let solids = read_step(step, &mut topo).unwrap();
    assert_eq!(solids.len(), 1);
    (topo, solids[0])
}

/// What became of the pcurves of the conics on the solid's planes: the kind
/// of each, and the largest gap between it and its edge at equal fractions.
fn conics(topo: &Topology, solid: SolidId) -> Vec<(&'static str, f64)> {
    let mut found = Vec::new();
    for face_id in solid_faces(topo, solid).unwrap() {
        let FaceSurface::Plane { normal, d } = topo.face(face_id).unwrap().surface() else {
            continue;
        };
        let chart = Frame3::from_normal(Point3::new(0.0, 0.0, 0.0) + *normal * *d, *normal);
        let chart = chart.unwrap();
        for (edge_id, forward, pcurve) in topo.pcurves_for_face(face_id) {
            let edge = topo.edge(edge_id).unwrap();
            if !matches!(edge.curve(), EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_)) {
                continue;
            }
            let end = |vertex| topo.vertex(vertex).unwrap().point();
            let (start, stop) = (end(edge.start()), end(edge.end()));
            let (e0, e1) = edge.strict_domain().unwrap();
            let (e0, e1) = if forward { (e0, e1) } else { (e1, e0) };
            let (p0, p1) = (pcurve.t_start(), pcurve.t_end());
            let gap = (0..=64)
                .map(|k| f64::from(k) / 64.0)
                .map(|at| {
                    let uv = pcurve.evaluate((p1 - p0).mul_add(at, p0));
                    let on_edge = edge.curve().evaluate_with_endpoints(
                        (e1 - e0).mul_add(at, e0),
                        start,
                        stop,
                    );
                    (chart.origin + chart.x * uv.x() + chart.y * uv.y() - on_edge).length()
                })
                .fold(0.0, f64::max);
            let kind = match pcurve.curve() {
                Curve2D::Line(_) => "line",
                Curve2D::Circle(_) => "circle",
                Curve2D::Ellipse(_) => "ellipse",
                Curve2D::Nurbs(_) => "spline",
            };
            found.push((kind, gap));
        }
    }
    found
}

fn assert_exact(step: &str, count: usize, label: &str) {
    let (topo, solid) = import(step);
    let check = |topo: &Topology, solid, label: &str| {
        let found = conics(topo, solid);
        assert_eq!(found.len(), count, "{label}");
        for (kind, gap) in found {
            assert_ne!(kind, "spline", "{label}");
            assert!(gap <= 1e-9, "{label}: {gap}");
        }
    };
    check(&topo, solid, label);
    let again = import(&write_step(&topo, &[solid]).unwrap());
    check(&again.0, again.1, &format!("{label}, written and read"));
}

/// Every orientation of an open arc: a circle or an ellipse, whose axis runs
/// with or against the plane's, used along or against its edge, short, long
/// or across the conic's own zero.
fn sheets() -> Vec<Sheet> {
    let mut sheets = Vec::new();
    for axes in [(4.0, 4.0), (4.0, 1.5)] {
        for upright in [true, false] {
            for forward in [true, false] {
                for arc in [(0.3, 1.1), (2.0, 4.0), (5.5, 2.5), (FRAC_PI_2, PI)] {
                    sheets.push(Sheet {
                        axes,
                        upright,
                        arc,
                        forward,
                    });
                }
            }
        }
    }
    sheets
}

fn label(sheet: &Sheet, what: &str) -> String {
    format!(
        "{:?} from {:?}, upright {}, forward {}: {what}",
        sheet.axes, sheet.arc, sheet.upright, sheet.forward
    )
}

/// A closed circle's caps, as an exporter writes them, are certified.
#[test]
fn a_whole_circle_is_read_at_the_edges_speed() {
    assert_exact(CAPS, 2, "caps");
    let (topo, _) = import(CAPS);
    validate_boundary_authority(&topo).unwrap();
}

/// A spline of the arc alone, along it or against it.
#[test]
fn an_arc_is_read_at_the_edges_speed() {
    for sheet in sheets() {
        let (from, sweep) = sheet.arc;
        for (from, sweep) in [(from, sweep), (from + sweep, -sweep)] {
            let step = sheet.step(&sheet.spline(from, sweep, 1.0));
            assert_exact(&step, 1, &label(&sheet, "its own arc"));
        }
    }
}

/// A spline of the whole conic whose seam is a vertex of the arc: that
/// vertex is at both ends of it, one on the arc and one on the rest of the
/// conic.
#[test]
fn a_whole_conic_that_starts_on_the_arcs_vertex_gives_the_arc() {
    for sheet in sheets() {
        let (from, sweep) = sheet.arc;
        for (what, seam) in [("start", from), ("end", from + sweep), ("else", from - 0.2)] {
            for turn in [TAU, -TAU] {
                let step = sheet.step(&sheet.spline(seam, turn, 1.0));
                let label = label(&sheet, &format!("seam at {what}, turn {turn}"));
                assert_exact(&step, 1, &label);
            }
        }
    }
}

/// A stated trim is the arc it says. The arc's own is restated; the rest of
/// the conic between the same two vertices is not the edge, and stays.
#[test]
fn a_declared_trim_has_to_be_the_arc() {
    for sheet in sheets() {
        let (from, sweep) = sheet.arc;
        // One piece for each third of a turn, seam at the arc's start.
        let whole = sheet.spline(from, TAU, 1.0);
        let at = knot_of(sweep);
        for along in [true, false] {
            let own = Sheet::trimmed(&whole, 0.0, at, along);
            assert_exact(&sheet.step(&own), 1, &label(&sheet, "its trim"));
        }
        // The same trim of a spline that runs the other way round.
        let back = sheet.spline(from + sweep, -TAU, 1.0);
        let own = Sheet::trimmed(&back, 0.0, at, true);
        assert_exact(&sheet.step(&own), 1, &label(&sheet, "its trim, backwards"));
        let rest = Sheet::trimmed(&whole, at, 3.0, true);
        let (topo, solid) = import(&sheet.step(&rest));
        let found = conics(&topo, solid);
        assert_eq!(found[0].0, "spline", "{}", label(&sheet, "the rest"));
        assert!(found[0].1 > 1.0);
        // Nor is one that runs a whole turn more, to the same vertices.
        let round = sheet.spline(from, sweep + TAU, 1.0);
        let pieces = ((sweep + TAU) / (TAU / 3.0) - 1e-9).ceil();
        let round = Sheet::trimmed(&round, 0.0, pieces, true);
        let (topo, solid) = import(&sheet.step(&round));
        let found = conics(&topo, solid);
        assert_eq!(found[0].0, "spline", "{}", label(&sheet, "a turn more"));
        // Nor is a trim that runs on past the arc's end.
        let beyond = Sheet::trimmed(&whole, 0.0, 3.0, true);
        let refused = read_step(&sheet.step(&beyond), &mut Topology::new()).unwrap_err();
        assert!(refused.to_string().contains("declared range"), "{refused}");
    }
}

/// A trim stated by its points is held to them.
#[test]
fn a_trim_by_points_has_to_meet_them() {
    for sheet in sheets() {
        let (from, sweep) = sheet.arc;
        let by_points = |start: f64, end: f64| {
            let ((sx, sy), (ex, ey)) = (sheet.at(start, 1.0), sheet.at(end, 1.0));
            format!(
                "{}#110 = CARTESIAN_POINT('',({sx:?},{sy:?}));
#111 = CARTESIAN_POINT('',({ex:?},{ey:?}));
#101 = TRIMMED_CURVE('',#100,(#110),(#111),.T.,.CARTESIAN.);
",
                sheet.spline(from, sweep, 1.0)
            )
        };
        let (along, against) = ((from, from + sweep), (from + sweep, from));
        let (start, end) = if sheet.forward { along } else { against };
        import(&sheet.step(&by_points(start, end)));
        let short = sheet.step(&by_points(start, f64::midpoint(start, end)));
        let refused = read_step(&short, &mut Topology::new()).unwrap_err();
        assert!(refused.to_string().contains("Cartesian trim"), "{refused}");
    }
}

/// The parameter at which three rational pieces of a third of a turn each
/// have turned by `sweep`.
fn knot_of(sweep: f64) -> f64 {
    let third = TAU / 3.0;
    let piece = (sweep / third).floor();
    let past = sweep - piece * third;
    // On one piece the tangent of half the angle is a ratio of its two ends'
    // shares, `sin(past / 2) : sin((third - past) / 2)`.
    let (after, before) = ((past / 2.0).sin(), ((third - past) / 2.0).sin());
    piece + after / (after + before)
}

/// A curve through both vertices that is not the edge's conic stays as it is
/// written, however slight the difference.
#[test]
fn another_curve_through_the_vertices_stays() {
    for sheet in sheets() {
        let (from, sweep) = sheet.arc;
        for lean in [1.0 + 1e-6, 1.0 - 1e-6, 1.1] {
            let spline = sheet.spline(from, sweep, lean);
            let pieces = (sweep / (TAU / 3.0) - 1e-9).ceil();
            for spline in [Sheet::trimmed(&spline, 0.0, pieces, true), spline] {
                let (topo, solid) = import(&sheet.step(&spline));
                let found = conics(&topo, solid);
                assert_eq!(found[0].0, "spline", "{}", label(&sheet, "leaning"));
            }
            // Nor is a whole one, which passes one vertex only.
            for seam in [from, from - 0.2] {
                let whole = sheet.step(&sheet.spline(seam, TAU, lean));
                let mut topo = Topology::new();
                match read_step(&whole, &mut topo) {
                    Ok(solids) => assert_eq!(conics(&topo, solids[0])[0].0, "spline"),
                    Err(refused) => {
                        assert!(refused.to_string().contains("PCURVE #46"), "{refused}");
                    }
                }
            }
        }
    }
}

/// Nor is a curve of which only one piece, the first or the last, leaves the
/// conic.
#[test]
fn a_curve_that_leaves_the_conic_on_one_piece_stays() {
    for sheet in sheets() {
        let (from, sweep) = sheet.arc;
        let half = sweep / 2.0;
        let first = piece(&sheet, (from, from + half));
        let last = piece(&sheet, (from + half, from + sweep));
        let poles = [&first[..], &last[1..]].concat();
        let middle = (half / 2.0).cos();
        for (leans, off) in [([1.0, 1.0], false), ([1.1, 1.0], true), ([1.0, 1.1], true)] {
            let weights = [1.0, middle * leans[0], 1.0, middle * leans[1], 1.0];
            let step = sheet.step(&quadratic(&poles, &weights, 2));
            let (topo, solid) = import(&step);
            let stays = conics(&topo, solid)[0].0 == "spline";
            assert_eq!(stays, off, "{leans:?}, {}", label(&sheet, "one piece"));
        }
    }
}

/// A trace that runs past the arc and turns back is not the arc's.
#[test]
fn a_trace_that_turns_back_stays() {
    for sheet in sheets() {
        let (from, sweep) = sheet.arc;
        let turns = [sweep / 3.0, sweep / 3.0, sweep / 3.0 + 0.2, -0.2];
        let (topo, solid) = import(&sheet.step(&sheet.pieces(from, &turns, 1.0)));
        let found = conics(&topo, solid);
        assert_eq!(found[0].0, "spline", "{}", label(&sheet, "turning back"));
    }
}

/// Nor is one that does so within a single piece, by less than a piece of
/// that length leaves the conic.
#[test]
fn a_piece_that_turns_back_stays() {
    for sheet in sheets() {
        let (from, sweep) = sheet.arc;
        let (end, last) = (from + sweep, 5e-5);
        let half = (sweep - last) / 2.0;
        // Over half a turn takes another piece, which is not the point here.
        if sweep > 3.0 {
            continue;
        }
        let poles = [
            sheet.at(from, 1.0),
            sheet.at(from + half, 1.0 / half.cos()),
            sheet.at(end - last, 1.0),
            sheet.at(end + 3.0 * last, 1.0),
            sheet.at(end, 1.0),
        ];
        let step = sheet.step(&quadratic(&poles, &[1.0, half.cos(), 1.0, 1.0, 1.0], 2));
        let (topo, solid) = import(&step);
        let found = conics(&topo, solid);
        assert_eq!(found[0].0, "spline", "{}", label(&sheet, "a hook"));
    }
}

/// The quadratic piece of `sheet`'s conic between two parameters.
fn piece(sheet: &Sheet, (from, to): (f64, f64)) -> [(f64, f64); 3] {
    let half = (to - from) / 2.0;
    [
        sheet.at(from, 1.0),
        sheet.at(from + half, 1.0 / half.cos()),
        sheet.at(to, 1.0),
    ]
}

/// Between two pieces that share no pole a spline can jump, over part of the
/// arc or back over it, by little or by much, inside its trim or where the
/// trim ends. It is never taken for the arc: a spline whose ends are on the
/// vertices is read as it is written, and any other is refused.
#[test]
fn a_spline_with_a_break_is_not_the_arc() {
    for sheet in sheets() {
        let (from, sweep) = sheet.arc;
        let (half, to) = (sweep / 2.0, from + sweep);
        for jump in [0.0, 2e-8, -2e-8, 0.2, -0.2, PI] {
            for pieces in [
                // The pieces turn as far as the arc.
                [(from, from + half), (from + half + jump, to + jump)],
                // They start and end where it does.
                [(from, from + half), (from + half + jump, to)],
                // The first is the arc, and the second is beyond the trim.
                [(from, to), (to + jump, to + jump + 0.5)],
            ] {
                // One piece turns by less than half a turn.
                if pieces.iter().any(|(a, b)| b - a > 3.1) {
                    continue;
                }
                let weights = pieces.map(|(a, b)| [1.0, ((b - a) / 2.0).cos(), 1.0]);
                let poles = pieces.map(|ends| piece(&sheet, ends)).concat();
                let spline = quadratic(&poles, &weights.concat(), 3);
                for spline in [
                    Sheet::trimmed(&spline, 0.0, 1.0, true),
                    Sheet::trimmed(&spline, 0.0, 2.0, true),
                    spline,
                ] {
                    let mut topo = Topology::new();
                    match read_step(&sheet.step(&spline), &mut topo) {
                        Ok(solids) => assert_eq!(conics(&topo, solids[0])[0].0, "spline"),
                        Err(refused) => {
                            assert!(refused.to_string().contains("PCURVE #46"), "{refused}");
                        }
                    }
                }
            }
        }
    }
}

/// Pieces that go back over the one before add up: each of these does by less
/// than the tolerance, and one is the arc, but not two of them.
#[test]
fn a_trace_that_goes_back_little_by_little_stays() {
    for sheet in sheets().into_iter().filter(|sheet| sheet.axes.1 > 3.9) {
        let (from, sweep) = sheet.arc;
        // Along the arc and against it.
        for (from, sweep) in [(from, sweep), (from + sweep, -sweep)] {
            let read = |back: &[f64]| {
                let pieces = (sweep.abs() / 2.0).ceil();
                let on = vec![sweep / pieces; pieces as usize];
                let back = back.iter().map(|turn| turn * sweep.signum());
                let back: Vec<f64> = back.collect();
                let gone: f64 = back.iter().sum();
                let turns = [on, back, vec![-gone]].concat();
                let (topo, solid) = import(&sheet.step(&sheet.pieces(from, &turns, 1.0)));
                conics(&topo, solid)[0].0
            };
            // 6e-8 mm each.
            assert_eq!(read(&[-1.5e-8]), "circle", "{}", label(&sheet, "one"));
            assert_eq!(read(&[-1.5e-8; 2]), "spline", "{}", label(&sheet, "two"));
            // Nor with a stretch forward between them.
            let apart = [-1.5e-8, 0.1, -1.5e-8];
            assert_eq!(read(&apart), "spline", "{}", label(&sheet, "apart"));
        }
    }
}

/// So does what separates the vertex from the arc.
#[test]
fn a_trace_that_goes_back_and_a_vertex_off_the_arc_add_up() {
    for sheet in sheets().into_iter().filter(|sheet| sheet.axes.1 > 3.9) {
        let (from, sweep) = sheet.arc;
        let read = |back: f64, out: f64| {
            let half = sweep / 2.0;
            let turns = [half, -back, half + back];
            let step = sheet.step(&sheet.pieces(from, &turns, 1.0));
            let vertex =
                |(x, y): (f64, f64)| format!("#40 = CARTESIAN_POINT('',({x:?},{y:?},3.));");
            let own = vertex(sheet.at(from, 1.0));
            assert_eq!(step.matches(&own).count(), 1);
            let (topo, solid) = import(&step.replace(&own, &vertex(sheet.at(from, 1.0 + out))));
            conics(&topo, solid)[0].0
        };
        // 6e-8 mm, and as much.
        let off = 1.5e-8;
        assert_eq!(read(off, 0.0), "circle", "{}", label(&sheet, "back"));
        assert_eq!(read(0.0, off), "circle", "{}", label(&sheet, "vertex"));
        assert_eq!(read(off, off), "spline", "{}", label(&sheet, "both"));
    }
}

/// What a trace starts short of the arc and what it then goes back add up
/// too, whether a trim is declared or not.
#[test]
fn a_trace_that_starts_early_and_goes_back_stays() {
    for sheet in sheets().into_iter().filter(|sheet| sheet.axes.1 > 3.9) {
        let (from, sweep) = sheet.arc;
        let read = |early: f64, back: f64| {
            let pieces = (sweep / 2.0 + 0.05).ceil();
            let on = (sweep + early + back) / pieces;
            let turns = [vec![-back], vec![on; pieces as usize]].concat();
            let spline = sheet.pieces(from - early, &turns, 1.0);
            [Sheet::trimmed(&spline, 0.0, pieces + 1.0, true), spline].map(|spline| {
                let (topo, solid) = import(&sheet.step(&spline));
                conics(&topo, solid)[0].0
            })
        };
        // 6e-8 mm each.
        let one = 1.5e-8;
        assert_eq!(read(one, 0.0), ["circle"; 2], "{}", label(&sheet, "early"));
        assert_eq!(read(0.0, one), ["circle"; 2], "{}", label(&sheet, "back"));
        let [declared, _] = read(one, one);
        assert_eq!(declared, "spline", "{}", label(&sheet, "both"));
    }
}

/// So do what it is off along the arc and what it is off across it, each of
/// which an end may be on its own.
#[test]
fn a_trace_off_along_the_arc_and_across_it_stays() {
    for sheet in sheets().into_iter().filter(|sheet| sheet.axes.1 > 3.9) {
        let (from, sweep) = sheet.arc;
        let read = |along: f64, across: f64| {
            let wide = 4.0 * (1.0 + across);
            let spline = Sheet {
                axes: (wide, wide),
                ..sheet
            }
            .spline(from + along, sweep, 1.0);
            let pieces = (sweep / (TAU / 3.0) - 1e-9).ceil();
            let step = sheet.step(&Sheet::trimmed(&spline, 0.0, pieces, true));
            let (topo, solid) = import(&step);
            conics(&topo, solid)[0].0
        };
        // 8e-8 mm, and 4e-8 mm.
        let (along, across) = (2e-8, 1e-8);
        assert_eq!(read(along, 0.0), "circle", "{}", label(&sheet, "along"));
        assert_eq!(read(0.0, across), "circle", "{}", label(&sheet, "across"));
        assert_eq!(read(along, across), "spline", "{}", label(&sheet, "both"));
        // 8e-8 mm across is as near as that along.
        assert_eq!(read(0.0, 2e-8), "circle", "{}", label(&sheet, "wide"));
    }
}

/// Knots that go down by a rounding are read, but the pieces between them
/// are not in order, and what they trace is not worked out.
#[test]
fn a_spline_whose_knots_go_down_is_not_the_arc() {
    for sheet in sheets().into_iter().filter(|sheet| sheet.axes.1 > 3.9) {
        let (from, _) = sheet.arc;
        let spline = sheet.pieces(from, &[0.3; 3], 1.0);
        let written = "((3,2,2,3),(0.,1.,2.,3.),";
        assert!(spline.contains(written));
        for (knots, kind) in [
            ("((3,1,1,1,1,3),(0.,1.,1.,2.,2.,3.),", "circle"),
            (
                "((3,1,1,1,1,3),(0.,1.0000000000000002,1.,2.,2.,3.),",
                "spline",
            ),
        ] {
            let sheet = Sheet {
                arc: (from, 0.9),
                ..sheet
            };
            let step = sheet.step(&spline.replace(written, knots));
            let (topo, solid) = import(&step);
            assert_eq!(conics(&topo, solid)[0].0, kind, "{knots}");
        }
    }
}

/// Weights count against each other only, and those whose products leave the
/// range of the arithmetic prove nothing: an arc short of the edge's is not
/// taken for it, however they are scaled.
#[test]
fn an_arc_short_of_the_edges_is_refused_with_any_weights() {
    for forward in [true, false] {
        let sheet = Sheet {
            axes: (4.0, 4.0),
            upright: true,
            arc: (0.0, FRAC_PI_2 / 2.0),
            forward,
        };
        let read = |sweep: f64, size: f64| {
            let weights = [1.0, (sweep / 2.0).cos(), 1.0].map(|weight| weight * size);
            let spline = quadratic(&piece(&sheet, (0.0, sweep)), &weights, 2);
            read_step(&sheet.step(&spline), &mut Topology::new())
        };
        for size in [1e-20, 1.0, 1e20] {
            assert!(read(sheet.arc.1, size).is_ok(), "{size:e}");
        }
        for size in [2e-162, 1e-161, 1.0, 1e160] {
            for short in (1..60).map(|k| f64::from(k).mul_add(-1e-3, sheet.arc.1)) {
                assert!(read(short, size).is_err(), "{size:e}: {short} is read");
            }
        }
    }
}

/// Nor is another curve taken for the arc, or one that ends off its vertex,
/// where the squares of the weights overflow or lose their digits.
#[test]
fn another_curve_stays_with_any_weights() {
    for forward in [true, false] {
        let sheet = Sheet {
            axes: (4.0, 4.0),
            upright: true,
            arc: (0.0, FRAC_PI_2),
            forward,
        };
        let taken = |out: [f64; 3], weights: [f64; 3]| {
            let half = FRAC_PI_2 / 2.0;
            let poles = [
                sheet.at(0.0, out[0]),
                sheet.at(half, out[1] / half.cos()),
                sheet.at(FRAC_PI_2, out[2]),
            ];
            let spline = quadratic(&poles, &weights, 2);
            [Sheet::trimmed(&spline, 0.0, 1.0, true), spline].map(|spline| {
                let mut topo = Topology::new();
                read_step(&sheet.step(&spline), &mut topo)
                    .is_ok_and(|solids| conics(&topo, solids[0])[0].0 == "circle")
            })
        };
        let middle = FRAC_PI_4.cos();
        for size in [1.0, 1e154, 1e160, 3.15e-162, 1e-161, 2e-154, 1e-320] {
            let weights = |middle: f64| [size, middle * size, size];
            assert_eq!(taken([1.0; 3], weights(0.8)), [false; 2], "{size:e}");
            assert_eq!(taken([1.02; 3], weights(middle)), [false; 2], "{size:e}");
        }
        assert_eq!(taken([1.0; 3], [1.0, middle, 1.0]), [true; 2]);
        // The same arc at another speed, whose weights are uneven.
        let uneven = |ratio: f64| [1.0, middle * ratio, ratio * ratio];
        assert_eq!(taken([1.0; 3], uneven(0.1)), [true; 2]);
        // Next to the others the last pole's 1e-4 mm are lost to rounding.
        let off = [1.0, 1.0, 1.0 + 2.5e-5];
        let light = [1.0, 2.0_f64.powi(-40), 2.0_f64.powi(-79)];
        assert_eq!(taken(off, light), [false; 2]);
    }
}

/// The spline's own ends are held to the vertices as those of any pcurve
/// are: what separates them does not add up from several allowances.
#[test]
fn a_spline_that_ends_off_its_vertices_is_refused_as_before() {
    for sheet in sheets().into_iter().filter(|sheet| sheet.axes.1 > 3.9) {
        let (from, sweep) = sheet.arc;
        // 8e-8 mm along the arc, twice that, and 8e-8 mm across it.
        let (near, wide) = (2e-8, 1.0 + 2e-8);
        let trimmed = |start: f64, sweep: f64, out: f64| {
            let spline = Sheet {
                axes: (4.0 * out, 4.0 * out),
                ..sheet
            }
            .spline(start, sweep, 1.0);
            let pieces = (sweep / (TAU / 3.0) - 1e-9).ceil();
            [Sheet::trimmed(&spline, 0.0, pieces, true), spline]
        };
        for spline in trimmed(from + near, sweep, 1.0) {
            let step = sheet.step(&spline);
            assert_exact(&step, 1, &label(&sheet, "near"));
        }
        for spline in trimmed(from + near, sweep - 3.0 * near, 1.0)
            .into_iter()
            .chain(trimmed(from + near, sweep, wide))
            // Neither allowance is used up, but the two together are.
            .chain(trimmed(from + 2.45e-8, sweep, 1.0 + 0.9e-8))
        {
            let refused = read_step(&sheet.step(&spline), &mut Topology::new()).unwrap_err();
            assert!(refused.to_string().contains("PCURVE #46"), "{refused}");
        }
        let [long, _] = trimmed(from + near, sweep + near, 1.0);
        let refused = read_step(&sheet.step(&long), &mut Topology::new()).unwrap_err();
        assert!(refused.to_string().contains("declared range"), "{refused}");
    }
}

/// An arc hinged out of the plane on its two vertices has the same image
/// there to well within the tolerance, but does not lie in it.
#[test]
fn an_arc_that_leaves_the_plane_keeps_its_spline() {
    for sheet in sheets() {
        let half_turn = Sheet {
            arc: (0.0, PI),
            ..sheet
        };
        let step = half_turn.step(&half_turn.spline(0.0, PI, 1.0));
        assert_exact(&step, 1, &label(&half_turn, "flat"));
        let up = if sheet.upright { 1.0 } else { -1.0 };
        let (sin, cos) = TURN.sin_cos();
        // Turned about the major axis, on which both vertices lie.
        let tilt = 1e-6;
        let flat = format!("#32 = DIRECTION('',(0.,0.,{}.));", up as i32);
        assert!(step.contains(&flat));
        let tilted = format!(
            "#32 = DIRECTION('',({:?},{:?},{up:?}));",
            sin * tilt,
            -cos * tilt
        );
        let (topo, solid) = import(&step.replace(&flat, &tilted));
        let found = conics(&topo, solid);
        assert_eq!(found[0].0, "spline", "{}", label(&half_turn, "tilted"));
    }
}

/// Restating the pcurve does not excuse a conic that misses its vertex: past
/// the uncertainty the file declares it is refused, and within it the vertex
/// moves onto the conic, which is disclosed.
#[test]
fn a_conic_that_misses_its_vertex_is_refused_or_disclosed() {
    for sheet in sheets() {
        let (from, sweep) = sheet.arc;
        let step = sheet.step(&sheet.spline(from, sweep, 1.0));
        let (x, y) = sheet.at(from, 1.0);
        let (off_x, off_y) = sheet.at(from, 1.0 + 1e-6);
        let vertex = |x: f64, y: f64| format!("#40 = CARTESIAN_POINT('',({x:?},{y:?},3.));");
        assert!(step.contains(&vertex(x, y)) && step.contains("LENGTH_MEASURE(1.E-7)"));
        let off = step.replace(&vertex(x, y), &vertex(off_x, off_y));
        let refused = read_step(&off, &mut Topology::new()).unwrap_err();
        assert!(
            refused.to_string().contains("misses its carrier"),
            "{refused}"
        );

        let coarse = off.replace("LENGTH_MEASURE(1.E-7)", "LENGTH_MEASURE(1.E-4)");
        let mut topo = Topology::new();
        let result = read_step_with_report(&coarse, &mut topo).unwrap();
        let moves: Vec<f64> = result
            .diagnostics()
            .iter()
            .filter_map(|diagnostic| match diagnostic {
                StepImportDiagnostic::VertexMovedToCarrierCorner { moved_mm, .. } => {
                    Some(*moved_mm)
                }
                _ => None,
            })
            .collect();
        assert_eq!(moves.len(), 1, "{:?}", result.diagnostics());
        assert!((1e-7..1e-4).contains(&moves[0]), "{moves:?}");
    }
}
