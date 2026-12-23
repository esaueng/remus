//! Chamfers whose section never changes, on faces no other engine takes:
//! along straight edges between a plane and a cylinder's side or between two
//! cylinders, and round whole circles where spheres, cones and planes of a
//! turned part meet (conformance families `half-cylinder-straight-distances`,
//! `bored-ball-upper-rim`, `turned-rim` and `analytic-pairs`).
//!
//! The parts and their oracle are those of `fillet_section_round.rs`. A cut
//! is worked out by hand here as it is drawn: the straight line between the
//! points of the two sides that lie the asked distances from the corner, each
//! measured straight.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, missing_docs)]

mod section_support;

use std::f64::consts::PI;

use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::OperationsError;
use remus_operations::blend_ops::{BlendResult, chamfer_v2};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::chamfer::{chamfer, chamfer_asymmetric, chamfer_distances};
use remus_operations::classify::{PointClassification, classify_points};
use remus_operations::distance::point_to_face;
use remus_operations::measure::mass_properties;
use remus_operations::primitives::make_box;
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{edge_to_face_map, solid_edges, solid_faces};
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;
use remus_topology::topology::live_state;

use section_support::{
    Case, Kind, P, Probing, Seg, arc, assert_sound, built, check_blend, edge_at, lifted, line, on,
    placements, polygon,
};

impl Seg {
    /// The piece without its first or last points nearer than `span` to that
    /// end, measured straight.
    fn without(&self, span: f64, first: bool) -> Self {
        match *self {
            Self::Line(a, b) => {
                let f = span / (b.0 - a.0).hypot(b.1 - a.1);
                if first {
                    Self::Line(self.at(f), b)
                } else {
                    Self::Line(a, self.at(1.0 - f))
                }
            }
            Self::Arc { c, r, start, sweep } => {
                let turn = 2.0 * (span / (2.0 * r)).asin() * sweep.signum();
                Self::Arc {
                    c,
                    r,
                    start: if first { start + turn } else { start },
                    sweep: sweep - turn,
                }
            }
        }
    }
}

/// `outline` with the corner after its piece `index` cut: `before` along that
/// piece and `after` along the next.
fn cut(outline: &[Seg], index: usize, before: f64, after: f64) -> Vec<Seg> {
    let next = (index + 1) % outline.len();
    let mut left = outline.to_vec();
    left[index] = left[index].without(before, false);
    left[next] = left[next].without(after, true);
    let bevel = line(left[index].at(1.0), left[next].at(0.0));
    left.insert(index + 1, bevel);
    left
}

/// The distances in the order `edge`'s faces take them: `near` is a point of
/// the face that takes the first of `spans`.
fn ordered(
    topo: &Topology,
    solid: SolidId,
    edge: EdgeId,
    near: Point3,
    spans: (f64, f64),
) -> (f64, f64) {
    let faces = &edge_to_face_map(topo, solid).unwrap()[&edge.index()];
    let away = |i: usize| point_to_face(topo, near, faces[i]).unwrap().distance;
    if away(0) < away(1) {
        spans
    } else {
        (spans.1, spans.0)
    }
}

/// Cut the corner after piece `index` of the first loop by `spans`, either
/// way round, and hold the result to the outline cut by hand.
fn check(name: &'static str, kind: Kind, before: &[Vec<Seg>], index: usize, spans: (f64, f64)) {
    let swapped = (spans.0.to_bits() != spans.1.to_bits()).then_some((spans.1, spans.0));
    for spans in std::iter::once(spans).chain(swapped) {
        let mut after = before.to_vec();
        after[0] = cut(&before[0], index, spans.0, spans.1);
        let corner = before[0][index].at(1.0);
        let beside = before[0][index].at(0.5);
        let expected = after.clone();
        let case = Case {
            name,
            kind,
            before: before.to_vec(),
            picks: vec![corner],
            after,
        };
        check_blend(
            &case,
            Probing::Thinned,
            |topo, base, picks, (scale, matrix)| {
                let near = matrix.mul_point(lifted(kind, beside, scale, 0.37, 1.1));
                let spans = ordered(topo, base, picks[0], near, spans);
                chamfer_both(topo, base, picks, spans, scale)
            },
            |_, _, _| false,
        );
        assert_eq!(expected[0].len(), before[0].len() + 1);
    }
}

/// The cut by `spans` at `scale`, through every entry, which must agree. The
/// largest parts, slow to measure on the planar chamfer's way in, take one.
fn chamfer_both(
    topo: &mut Topology,
    base: SolidId,
    picks: &[EdgeId],
    spans: (f64, f64),
    scale: f64,
) -> Result<BlendResult, OperationsError> {
    let (d1, d2) = (spans.0 * scale, spans.1 * scale);
    let result = chamfer_v2(topo, base, picks, d1, d2)?;
    if scale > 1.0 {
        return Ok(result);
    }
    let plain = if d1.to_bits() == d2.to_bits() {
        chamfer(topo, base, picks, d1)?
    } else {
        chamfer_asymmetric(topo, base, picks, d1, d2)?
    };
    let mass = |solid| mass_properties(topo, solid).unwrap().mass;
    let (a, b) = (mass(result.solid), mass(plain));
    assert!((a - b).abs() <= 1e-6 * a, "the entries disagree: {a} {b}");
    Ok(result)
}

/// Half a disc of radius `r` on its flat side.
fn half_disc(r: f64) -> Vec<Seg> {
    vec![
        line((-r, 0.0), (r, 0.0)),
        Seg::Arc {
            c: (0.0, 0.0),
            r,
            start: 0.0,
            sweep: PI,
        },
    ]
}

/// The sharp edge between a flat and a cylinder's side: the distance along
/// the side is its chord's, up to nearly the whole half turn.
#[test]
fn a_half_cylinders_edges_are_cut_by_straight_distances() {
    for spans in [(1.0, 1.0), (3.0, 1.2), (5.5, 2.7), (0.4, 7.0)] {
        check("half cylinder", Kind::Prism, &[half_disc(4.0)], 0, spans);
    }
    // Both at once.
    let before = half_disc(4.0);
    let after = cut(&cut(&before, 0, 1.5, 1.5), 2, 1.5, 1.5);
    check_blend(
        &Case {
            name: "both edges of a half cylinder",
            kind: Kind::Prism,
            before: vec![before],
            picks: vec![(4.0, 0.0), (-4.0, 0.0)],
            after: vec![after],
        },
        Probing::Thinned,
        |topo, base, picks, (scale, _)| chamfer_both(topo, base, picks, (1.5, 1.5), scale),
        |_, _, _| false,
    );
}

/// A tip between two cylinders, the notch where two such sides meet from
/// outside, and the foot of a half-round rib on a slab, which is filled.
#[test]
fn edges_between_curved_sides_are_cut_and_filled() {
    let (tip, far) = ((0.0, 3.0), (0.0, -3.0));
    let lens = vec![arc((-4.0, 0.0), far, tip), arc((4.0, 0.0), tip, far)];
    check(
        "lens",
        Kind::Prism,
        std::slice::from_ref(&lens),
        0,
        (1.0, 2.0),
    );

    // Two lobes meeting in a groove at the top.
    let lobes = vec![
        line((-4.0, -5.0), (8.0, -5.0)),
        line((8.0, -5.0), (8.0, 0.0)),
        arc_about((5.0, 0.0), 3.0, 0.0, PI),
        arc_about((-1.0, 0.0), 3.0, 0.0, PI),
        line((-4.0, 0.0), (-4.0, -5.0)),
    ];
    check("lobes", Kind::Prism, &[lobes], 2, (1.3, 0.7));

    let rib = vec![
        line((-6.0, -2.0), (6.0, -2.0)),
        line((6.0, -2.0), (6.0, 0.0)),
        line((6.0, 0.0), (2.5, 0.0)),
        arc_about((0.0, 0.0), 2.5, 0.0, PI),
        line((-2.5, 0.0), (-6.0, 0.0)),
        line((-6.0, 0.0), (-6.0, -2.0)),
    ];
    check("rib", Kind::Prism, &[rib], 2, (1.0, 1.6));
}

fn arc_about(c: P, r: f64, start: f64, sweep: f64) -> Seg {
    Seg::Arc { c, r, start, sweep }
}

/// A ball of radius 5 bored at 2: the rim between sphere and bore, and with a
/// flat instead, countersunk, and cut off by a cone.
#[test]
fn turned_rims_are_cut_to_cones() {
    let z = 21.0_f64.sqrt();
    let ball = vec![
        arc((0.0, 0.0), (2.0, -z), (2.0, z)),
        line((2.0, z), (2.0, -z)),
    ];
    for spans in [(1.0, 1.0), (3.5, 0.6)] {
        check(
            "bored ball",
            Kind::Turned,
            std::slice::from_ref(&ball),
            0,
            spans,
        );
    }
    // A sphere's zone between a flat and a cone, standing on a bore.
    let zone = vec![
        line((1.0, 0.0), (5.0, 0.0)),
        arc((0.0, 0.0), (5.0, 0.0), (3.0, 4.0)),
        line((3.0, 4.0), (1.0, 4.5)),
        line((1.0, 4.5), (1.0, 0.0)),
    ];
    check(
        "flat to sphere",
        Kind::Turned,
        std::slice::from_ref(&zone),
        0,
        (1.0, 2.0),
    );
    check("sphere to cone", Kind::Turned, &[zone], 1, (1.5, 0.8));

    // A ball standing in a plate's dished top: the foot is filled.
    let ball = 13.0_f64.sqrt();
    let stand = vec![
        line((1.0, -2.0), (7.0, -2.0)),
        line((7.0, -2.0), (7.0, 1.0)),
        line((7.0, 1.0), (3.0, 0.0)),
        arc((0.0, 2.0), (3.0, 0.0), on((0.0, 2.0), ball, 1.2)),
        line(on((0.0, 2.0), ball, 1.2), (1.0, 6.0)),
        line((1.0, 6.0), (1.0, -2.0)),
    ];
    check("ball in a dish", Kind::Turned, &[stand], 2, (1.2, 0.9));
}

/// Cuts of equal cones turned about the axis are flat rings and cylinders,
/// facing every way.
#[test]
fn turned_cuts_square_to_the_axis_or_along_it() {
    let part = vec![
        line((2.0, 0.0), (8.0, 0.0)),
        // Out to a ridge, and in to a groove.
        line((8.0, 0.0), (10.0, 2.0)),
        line((10.0, 2.0), (8.0, 4.0)),
        line((8.0, 4.0), (10.0, 6.0)),
        line((10.0, 6.0), (10.0, 8.0)),
        // Up to a ridge, and down to a groove.
        line((10.0, 8.0), (8.0, 10.0)),
        line((8.0, 10.0), (6.0, 8.0)),
        line((6.0, 8.0), (4.0, 10.0)),
        line((4.0, 10.0), (4.0, 8.0)),
        // The bore's own groove and ridge.
        line((4.0, 8.0), (5.0, 7.0)),
        line((5.0, 7.0), (4.0, 6.0)),
        line((4.0, 6.0), (2.0, 4.0)),
        line((2.0, 4.0), (4.0, 2.0)),
        line((4.0, 2.0), (2.0, 0.0)),
    ];
    let named = [
        (1, "ridge"),
        (2, "groove"),
        (5, "top ridge"),
        (6, "top groove"),
        (9, "groove of the bore"),
        (11, "ridge of the bore"),
    ];
    for (index, name) in named {
        check(
            name,
            Kind::Turned,
            std::slice::from_ref(&part),
            index,
            (0.6, 0.6),
        );
    }
    check("leaning", Kind::Turned, &[part], 11, (0.6, 0.9));
}

/// The band's own surface: a chamfer is never fitted, and a cut square to the
/// axis is a plane.
#[test]
fn bands_lie_on_the_surface_they_sweep() {
    let z = 21.0_f64.sqrt();
    let ball = vec![
        arc((0.0, 0.0), (2.0, -z), (2.0, z)),
        line((2.0, z), (2.0, -z)),
    ];
    let ridge = polygon(&[(2.0, 0.0), (8.0, 0.0), (5.0, 3.0), (2.0, 3.0)]);
    let spire = polygon(&[(2.0, 0.0), (8.0, 0.0), (5.0, 3.0)]);
    for (outline, kind, pick, want) in [
        (ball, Kind::Turned, (2.0, z), "cone"),
        (half_disc(4.0), Kind::Prism, (4.0, 0.0), "plane"),
        (spire, Kind::Turned, (5.0, 3.0), "plane"),
        (ridge, Kind::Turned, (5.0, 3.0), "cone"),
    ] {
        let mut topo = Topology::new();
        let base = built(&mut topo, &[outline], kind, 1.0);
        let edge = edge_at(&topo, base, lifted(kind, pick, 1.0, 0.4, 0.3));
        let result = chamfer_v2(&mut topo, base, &[edge], 0.5, 0.5).unwrap();
        let made: Vec<_> = result
            .face_origins
            .unwrap()
            .created
            .iter()
            .map(|&(face, _)| match topo.face(face).unwrap().surface() {
                FaceSurface::Plane { .. } => "plane",
                FaceSurface::Cone(_) => "cone",
                _ => "other",
            })
            .collect();
        assert_eq!(made, [want]);
    }
}

struct Refused {
    name: &'static str,
    kind: Kind,
    loops: Vec<Vec<Seg>>,
    pick: P,
    beside: P,
    /// Along the side `beside` lies on, and along the other.
    spans: (f64, f64),
}

/// Refused through every entry at every size and placement, the arena as it
/// was.
fn assert_refused(case: &Refused) {
    for scale in [1e-2, 1.0, 1e2] {
        for (place, matrix, _) in placements(scale) {
            let label = format!("{} at {scale}, {place}", case.name);
            let mut topo = Topology::new();
            let base = built(&mut topo, &case.loops, case.kind, scale);
            transform_solid(&mut topo, base, &matrix).unwrap();
            let at = |p: P| matrix.mul_point(lifted(case.kind, p, scale, 0.37, 1.1));
            let edge = edge_at(&topo, base, at(case.pick));
            let (d1, d2) = ordered(&topo, base, edge, at(case.beside), case.spans);
            let (d1, d2) = (d1 * scale, d2 * scale);
            let before = live_state(&topo);
            assert!(
                chamfer_v2(&mut topo, base, &[edge], d1, d2).is_err(),
                "{label}: built"
            );
            assert!(
                chamfer_asymmetric(&mut topo, base, &[edge], d1, d2).is_err(),
                "{label}: built"
            );
            assert_eq!(live_state(&topo), before, "{label}: changed");
        }
    }
}

/// A wall that bends back from the corner, as the inside of a pipe does.
fn hollowed() -> Vec<Seg> {
    vec![
        line((-3.0, 3.0), (-3.0, 6.0)),
        line((-3.0, 6.0), (6.0, 6.0)),
        line((6.0, 6.0), (6.0, 0.0)),
        line((6.0, 0.0), (0.0, 0.0)),
        arc((-3.0, 0.0), (0.0, 0.0), (-3.0, 3.0)),
    ]
    .into_iter()
    .map(|seg| match seg {
        // Drawn clockwise above; walked the other way.
        Seg::Line(a, b) => Seg::Line(b, a),
        Seg::Arc { c, r, start, sweep } => Seg::Arc {
            c,
            r,
            start: start + sweep,
            sweep: -sweep,
        },
    })
    .rev()
    .collect()
}

/// A cut that takes a side whole, leaves the material between its ends, or
/// runs into a hole, a bore or a void refuses, and just short of that builds.
#[test]
fn a_cut_that_does_not_fit_refuses_and_changes_nothing() {
    let refused = |name, kind, loops: &[Vec<Seg>], pick, beside, spans| {
        assert_refused(&Refused {
            name,
            kind,
            loops: loops.to_vec(),
            pick,
            beside,
            spans,
        });
    };
    let half = [half_disc(4.0)];
    let (pick, flat) = ((4.0, 0.0), (0.0, 0.0));
    refused("past the flat", Kind::Prism, &half, pick, flat, (8.5, 1.0));
    refused("past the side", Kind::Prism, &half, pick, flat, (1.0, 8.5));

    // The chord to a side that bends back runs through the air beside it.
    let hollow = [hollowed()];
    let corner = hollow[0]
        .iter()
        .position(|seg| {
            let end = seg.at(1.0);
            end.0.hypot(end.1) < 1e-9
        })
        .unwrap();
    let floor = (3.0, 0.0);
    refused(
        "out in the air",
        Kind::Prism,
        &hollow,
        (0.0, 0.0),
        floor,
        (1.0, 2.5),
    );
    let first_is_floor = (hollow[0][corner].at(0.5).0 - floor.0).abs() < 1e-9;
    let spans = if first_is_floor {
        (1.0, 1.5)
    } else {
        (1.5, 1.0)
    };
    check("hollowed", Kind::Prism, &hollow, corner, spans);

    // A round hole beside the corner of a half cylinder, reached or not.
    let bored = |x: f64| {
        let hole = [PI, 0.0].map(|start| arc_about((x, 0.6), 0.3, start, -PI));
        [half_disc(4.0), hole.to_vec()]
    };
    refused(
        "into a hole",
        Kind::Prism,
        &bored(2.6),
        pick,
        flat,
        (2.0, 2.0),
    );
    check("beside a hole", Kind::Prism, &bored(1.0), 0, (2.0, 2.0));

    // A groove turned inside a bored ball, under its rim.
    let z = 21.0_f64.sqrt();
    let ball = |low: f64| {
        vec![
            arc((0.0, 0.0), (2.0, -z), (2.0, z)),
            line((2.0, z), (2.0, low + 0.4)),
            line((2.0, low + 0.4), (3.2, low + 0.4)),
            line((3.2, low + 0.4), (3.2, low)),
            line((3.2, low), (2.0, low)),
            line((2.0, low), (2.0, -z)),
        ]
    };
    let (rim, side) = ((2.0, z), (5.0, 0.0));
    refused(
        "into a groove",
        Kind::Turned,
        &[ball(3.0)],
        rim,
        side,
        (3.2, 1.0),
    );
    check("over a groove", Kind::Turned, &[ball(1.0)], 0, (1.5, 1.0));
}

/// A void in the material: kept where the cut clears it, and refused where
/// the cut would open it.
#[test]
fn a_cavity_is_kept_or_stops_the_cut() {
    let bowed = [vec![
        line((0.0, 0.0), (6.0, 0.0)),
        arc((4.0, 2.0), (6.0, 0.0), (6.0, 4.0)),
        line((6.0, 4.0), (0.0, 4.0)),
        line((0.0, 4.0), (0.0, 0.0)),
    ]];
    for (x, fits) in [(2.0, true), (5.4, false)] {
        let mut topo = Topology::new();
        let base = built(&mut topo, &bowed, Kind::Prism, 1.0);
        let tool = make_box(&mut topo, 0.2, 0.2, 0.2).unwrap();
        transform_solid(&mut topo, tool, &Mat4::translation(x, 0.3, 1.0)).unwrap();
        let hollow = boolean(&mut topo, BooleanOp::Cut, base, tool).unwrap();
        assert_eq!(topo.solid(hollow).unwrap().inner_shells().len(), 1);
        let edge = edge_at(&topo, hollow, Point3::new(6.0, 0.0, 1.3));
        let before = live_state(&topo);
        let result = chamfer_v2(&mut topo, hollow, &[edge], 1.5, 1.5);
        if fits {
            let result = result.unwrap();
            assert_sound(&topo, result.solid, "hollow", 1.0);
            assert_eq!(topo.solid(result.solid).unwrap().inner_shells().len(), 1);
            let inside = Point3::new(x + 0.1, 0.4, 1.1);
            let read = classify_points(&topo, result.solid, &[inside], 1e-3, 1e-9).unwrap();
            assert_eq!(read[0], PointClassification::Outside);
            assert_eq!(
                solid_faces(&topo, result.solid).unwrap().len(),
                solid_faces(&topo, hollow).unwrap().len() + 1
            );
        } else {
            assert!(result.is_err());
            assert_eq!(live_state(&topo), before);
        }
    }
}

/// The live entities of `topo`, and everything else a caller can see.
fn seen(topo: &Topology) -> ([usize; 4], String) {
    let counts = [
        topo.num_faces(),
        topo.num_edges(),
        topo.num_vertices(),
        topo.num_solids(),
    ];
    (counts, live_state(topo))
}

type Entry = fn(&mut Topology, SolidId, &[EdgeId], (f64, f64)) -> Result<(), OperationsError>;

const THROUGH_V2: Entry =
    |topo, solid, edges, (d1, d2)| chamfer_v2(topo, solid, edges, d1, d2).map(drop);

/// `edges` refuse at `spans` through every planar entry, and through
/// `others`, and leave nothing behind.
fn assert_leaves_nothing(
    source: &Topology,
    solid: SolidId,
    edges: &[EdgeId],
    spans: (f64, f64),
    others: &[(&'static str, Entry)],
) {
    let planar: [(&str, Entry); 3] = [
        ("chamfer_asymmetric", |topo, solid, edges, (d1, d2)| {
            chamfer_asymmetric(topo, solid, edges, d1, d2).map(drop)
        }),
        ("chamfer", |topo, solid, edges, (d1, _)| {
            chamfer(topo, solid, edges, d1).map(drop)
        }),
        ("chamfer_distances", |topo, solid, edges, (d1, _)| {
            chamfer_distances(topo, solid, edges, &vec![d1; edges.len()]).map(drop)
        }),
    ];
    let before = seen(source);
    for &(name, entry) in planar.iter().chain(others) {
        let mut topo = source.clone();
        assert!(
            entry(&mut topo, solid, edges, spans).is_err(),
            "{name}: built"
        );
        assert_eq!(seen(&topo), before, "{name}: left something behind");
    }
}

/// The upper rim of a stadium's prism fits as a whole outline, and is built
/// before the lower edge named with it, which is none, is reached.
#[test]
fn an_outline_built_before_the_selection_refuses_leaves_nothing() {
    let stadium = vec![
        line((-4.0, -3.0), (4.0, -3.0)),
        arc_about((4.0, 0.0), 3.0, -PI / 2.0, PI),
        line((4.0, 3.0), (-4.0, 3.0)),
        arc_about((-4.0, 0.0), 3.0, PI / 2.0, PI),
    ];
    let mut topo = Topology::new();
    let solid = built(&mut topo, &[stadium], Kind::Prism, 1.0);
    let zs = |edge: EdgeId| {
        let edge = topo.edge(edge).unwrap();
        [edge.start(), edge.end()].map(|v| topo.vertex(v).unwrap().point().z())
    };
    let edges = solid_edges(&topo, solid).unwrap();
    let height = edges.iter().flat_map(|&e| zs(e)).fold(0.0, f64::max);
    let on_level = |level: f64| {
        let level = move |z: f64| (z - level).abs() < 1e-9;
        edges
            .iter()
            .copied()
            .filter(|&e| zs(e).into_iter().all(level))
            .collect::<Vec<_>>()
    };
    let upper = on_level(height);
    assert_eq!(upper.len(), 4);
    // The rim alone fits.
    chamfer_asymmetric(&mut topo.clone(), solid, &upper, 1.0, 0.7).unwrap();
    let lower = on_level(0.0)
        .into_iter()
        .find(|&e| matches!(topo.edge(e).unwrap().curve(), EdgeCurve::Line))
        .unwrap();
    let mut named = upper;
    named.push(lower);
    assert_leaves_nothing(&topo, solid, &named, (1.0, 0.7), &[]);
}

/// The cut across a frustum's top all but reaches the axis, too near it for a
/// cone's own chart: found out only once the cut of the base is built.
#[test]
fn a_section_cut_that_gives_up_half_built_leaves_nothing() {
    let frustum = polygon(&[(0.0, 0.0), (5.0, 0.0), (1.0, 4.0), (0.0, 4.0)]);
    let mut topo = Topology::new();
    let solid = built(&mut topo, &[frustum], Kind::Turned, 1.0);
    let at = |p: P| edge_at(&topo, solid, lifted(Kind::Turned, p, 1.0, 0.0, 1.1));
    let (base, top) = (at((5.0, 0.0)), at((1.0, 4.0)));
    chamfer(&mut topo.clone(), solid, &[base, top], 0.9).unwrap();
    let d = 1.0 - 5e-7;
    chamfer(&mut topo.clone(), solid, &[base], d).unwrap();
    for named in [[base, top], [top, base]] {
        assert_leaves_nothing(&topo, solid, &named, (d, d), &[("chamfer_v2", THROUGH_V2)]);
    }
}
