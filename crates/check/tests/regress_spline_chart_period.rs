//! A cylinder wall with slots, drawn on spline charts of any period.
//!
//! A closed spline carrier was read as one that closes after `2π`, whatever
//! its knots run over. On a chart 25 or 12 539 wide the slots were removed
//! again in every turn of `2π`, so the wall came out too small, or the reading
//! ran out of refinement or of cells and was refused.

#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::f64::consts::{FRAC_PI_2, SQRT_2, TAU};

use remus_check::properties::PropertiesOptions;
use remus_check::properties::face_integrator::{
    integrate_face, integrate_face_area, integrate_face_with_options,
};
use remus_math::curves::Circle3D;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::surfaces::CylindricalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire, WireId};

const RADIUS: f64 = 1.3;
const HEIGHT: f64 = 2.9;

/// Angles and heights of a patch of the wall.
#[derive(Clone, Copy)]
struct Patch {
    angles: [f64; 2],
    heights: [f64; 2],
}

impl Patch {
    fn area(self) -> f64 {
        let [a, b] = self.angles;
        let [low, high] = self.heights;
        RADIUS * (b - a) * (high - low)
    }

    /// The patch's outline, counter-clockwise seen from outside, or the other
    /// way round for a hole.
    fn wire(self, topo: &mut Topology, hole: bool) -> WireId {
        let [a, b] = self.angles;
        let at = |angle: f64, z: f64| {
            let (sin, cos) = angle.sin_cos();
            Point3::new(RADIUS * cos, RADIUS * sin, z)
        };
        let corners = self
            .heights
            .map(|z| [a, b].map(|angle| topo.add_vertex(Vertex::new(at(angle, z), 1e-7))));
        let [low, high] = [0, 1].map(|k| {
            let centre = Point3::new(0.0, 0.0, self.heights[k]);
            let up = Vec3::new(0.0, 0.0, 1.0);
            let ahead = Vec3::new(1.0, 0.0, 0.0);
            let circle = Circle3D::new_with_ref(centre, up, RADIUS, ahead).unwrap();
            let mut arc = Edge::new(corners[k][0], corners[k][1], EdgeCurve::Circle(circle));
            arc.set_trim(Some((a, b)));
            topo.add_edge(arc)
        });
        let [first, last] =
            [0, 1].map(|k| topo.add_edge(Edge::new(corners[0][k], corners[1][k], EdgeCurve::Line)));
        let mut around = vec![(low, true), (last, true), (high, false), (first, false)];
        if hole {
            around.reverse();
        }
        let runs = around
            .into_iter()
            .map(|(edge, forward)| OrientedEdge::new(edge, forward != hole))
            .collect();
        topo.add_wire(Wire::new(runs, true).unwrap())
    }
}

/// The wall as a rational spline whose parameter round the axis runs over
/// `[0, period]`: `u`, or `v` on an `exchanged` one, whose normal then points
/// to the axis.
fn carrier(period: f64, exchanged: bool) -> NurbsSurface {
    let axis = Vec3::new(0.0, 0.0, 1.0);
    let ahead = Vec3::new(1.0, 0.0, 0.0);
    let origin = Point3::new(0.0, 0.0, 0.0);
    let wall = CylindricalSurface::with_ref_dir(origin, axis, RADIUS, ahead)
        .unwrap()
        .to_nurbs(0.0, HEIGHT)
        .unwrap();
    let end = wall.domain_u().1;
    let round = wall.knots_u().iter().map(|k| k / end * period).collect();
    let (along, net, weights) = (wall.knots_v(), wall.control_points(), wall.weights());
    if exchanged {
        let columns = 0..net[0].len();
        NurbsSurface::new(
            wall.degree_v(),
            wall.degree_u(),
            along.to_vec(),
            round,
            columns
                .clone()
                .map(|j| net.iter().map(|row| row[j]).collect())
                .collect(),
            columns
                .map(|j| weights.iter().map(|row| row[j]).collect())
                .collect(),
        )
    } else {
        NurbsSurface::new(
            wall.degree_u(),
            wall.degree_v(),
            round,
            along.to_vec(),
            net.to_vec(),
            weights.to_vec(),
        )
    }
    .unwrap()
}

fn face(topo: &mut Topology, chart: (f64, bool), wall: Patch, slots: &[Patch]) -> FaceId {
    let (period, exchanged) = chart;
    let outline = wall.wire(topo, false);
    let holes = slots.iter().map(|slot| slot.wire(topo, true)).collect();
    let surface = FaceSurface::Nurbs(carrier(period, exchanged));
    topo.add_face(if exchanged {
        Face::new_reversed(outline, holes, surface)
    } else {
        Face::new(outline, holes, surface)
    })
}

#[test]
fn a_slotted_wall_reads_the_same_on_a_chart_of_any_period() {
    let layout = |angles: [f64; 2], from: f64, step: f64, count: u32, width: f64| {
        let slots: Vec<Patch> = (0..count)
            .map(|j| {
                let a = f64::from(j).mul_add(step, from);
                Patch {
                    angles: [a, a + width],
                    heights: [0.4, 1.9],
                }
            })
            .collect();
        let wall = Patch {
            angles,
            heights: [0.13, 2.66],
        };
        (wall, slots)
    };
    // The first three walls keep off the seam; it runs through the last two,
    // beside their slots and through one.
    let mut narrow = layout([0.12, 5.95], 0.74, FRAC_PI_2, 4, 0.27);
    for slot in &mut narrow.1 {
        slot.heights = [0.8, 0.801];
    }
    let layouts = [
        narrow,
        layout([0.12, 5.95], 0.5, 1.1, 5, 0.6),
        layout([0.12, 5.95], 1.0, 0.0, 1, 4.1),
        layout([5.0, 7.5], 5.2, 1.4, 2, 0.6),
        layout([1.0, 6.9], 1.4, 2.4, 3, 0.55),
    ];
    let periods = [0.01, 1.0, 4.0, TAU, 7.0, 25.2, 100.0, 12_539.3];
    for (layout, (wall, slots)) in layouts.iter().enumerate() {
        let want = wall.area() - slots.iter().map(|slot| slot.area()).sum::<f64>();
        for chart in periods.iter().flat_map(|&p| [(p, false), (p, true)]) {
            let mut topo = Topology::new();
            let face = face(&mut topo, chart, *wall, slots);
            let adaptive = |adaptive_eps: f64, max_depth: usize| {
                let options = PropertiesOptions {
                    gauss_order: 8,
                    adaptive_eps,
                    max_depth,
                };
                integrate_face_with_options(&topo, face, &options)
            };
            let fixed = integrate_face(&topo, face, 8);
            for (what, read) in [
                ("fixed", fixed),
                ("adaptive", adaptive(1e-6, 8)),
                ("fine", adaptive(1e-11, 12)),
            ] {
                let what = format!("layout {layout}, chart {chart:?}, {what}");
                let read = read.unwrap_or_else(|error| unreachable!("{what}: {error}"));
                let off = (read.area - want).abs();
                assert!(off < 1e-8, "{what}: {} for {want}", read.area);
                let off = (read.volume - want * RADIUS / 3.0).abs();
                assert!(off < 1e-8, "{what}: volume {}", read.volume);
            }
            let area = integrate_face_area(&topo, face, 8).unwrap();
            assert!((area - want).abs() < 1e-8, "chart {chart:?}: {area}");
        }
    }
}

/// The same wall, run over its last quarter at another pace.
fn uneven_carrier(period: f64, exchanged: bool) -> NurbsSurface {
    let even = carrier(period, exchanged);
    let paced = |k: usize| [SQRT_2, 2.0].get(k.wrapping_sub(7)).copied();
    let weights = even.weights().iter().enumerate().map(|(row, weights)| {
        let round = |column: usize| if exchanged { column } else { row };
        let paced = |(column, w)| paced(round(column)).unwrap_or(1.0) * w;
        weights.iter().enumerate().map(paced).collect()
    });
    NurbsSurface::new(
        even.degree_u(),
        even.degree_v(),
        even.knots_u().to_vec(),
        even.knots_v().to_vec(),
        even.control_points().to_vec(),
        weights.collect(),
    )
    .unwrap()
}

/// A wall that ends on the seam, one all round but for a sliver, and two the
/// seam runs through, inside the slot of one, on charts that run over their
/// last quarter at another pace. The slotted wall is read on a chart of any
/// period, `2π` written with a few digits included: not the rest of the
/// cylinder, nor the slot again a turn on, nor the wall past the end of the
/// spline.
#[test]
fn a_wall_up_to_the_seam_reads_the_same_on_a_chart_of_any_period() {
    let layouts = [
        ([-1.0, 0.0], [-0.75, -0.5]),
        ([0.0002, TAU - 0.0003], [0.0004, 0.08]),
        ([-1.0, 1.5], [-0.2, 0.2]),
        ([-2.0, 2.5], [0.4, 0.9]),
    ];
    // As a file may spell them.
    #[allow(clippy::approx_constant)]
    let rounded = [6.283_185_307, 6.2832, 6.283, 6.287];
    let periods = [0.01, 1.0, TAU, 7.0, 25.2, 12_539.3];
    for (angles, slot) in layouts {
        let wall = Patch {
            angles,
            heights: [0.13, 0.66],
        };
        let slot = Patch {
            angles: slot,
            heights: [0.23, 0.43],
        };
        let want = wall.area() - slot.area();
        let charts = periods.into_iter().chain(rounded);
        for (period, exchanged) in charts.flat_map(|p| [(p, false), (p, true)]) {
            let mut topo = Topology::new();
            let id = face(&mut topo, (period, exchanged), wall, &[slot]);
            let uneven = FaceSurface::Nurbs(uneven_carrier(period, exchanged));
            topo.face_mut(id).unwrap().set_surface(uneven);
            let options = PropertiesOptions {
                gauss_order: 8,
                adaptive_eps: 1e-9,
                max_depth: 12,
            };
            for read in [
                integrate_face(&topo, id, 8),
                integrate_face_with_options(&topo, id, &options),
            ] {
                let what = format!("angles {angles:?}, chart {period} {exchanged}: {read:?}");
                let read = read.unwrap_or_else(|_| unreachable!("{what}"));
                assert!((read.area - want).abs() < 1e-7, "{what} for {want}");
                let off = (read.volume - want * RADIUS / 3.0).abs();
                assert!(off < 1e-7, "{what} for {want}");
            }
            let area = integrate_face_area(&topo, id, 8).unwrap();
            assert!(
                (area - want).abs() < 1e-7,
                "chart {period} {exchanged}: {area}"
            );
        }
    }
}

/// A wall all round but for a gap, whose rims are splines that run over their
/// first three quarters in a sliver of their parameter: two neighbouring
/// samples lie more than half a turn apart, and the boundary still keeps off
/// the seam between them. No line across the wall tells which way it runs, so
/// it is read as projected: on a chart narrower than a turn nothing moves it.
#[test]
fn a_rim_sampled_once_in_half_a_turn_does_not_cross_the_seam() {
    let wall = Patch {
        angles: [0.057_224, 6.167_427],
        heights: [0.13, 0.66],
    };
    let slot = Patch {
        angles: [0.4, 0.8],
        heights: [0.23, 0.43],
    };
    let want = wall.area() - slot.area();
    let rim = |z: f64| {
        let [a, b] = wall.angles;
        let quarter = (b - a) / 4.0;
        let middle = (0.5 * quarter).cos();
        let at = |k: u32| {
            let on = k.is_multiple_of(2);
            let (sin, cos) = (0.5 * quarter).mul_add(f64::from(k), a).sin_cos();
            let r = if on { RADIUS } else { RADIUS / middle };
            (
                Point3::new(r * cos, r * sin, z),
                if on { 1.0 } else { middle },
            )
        };
        let (poles, weights) = (0..=8).map(at).unzip();
        let ends = [0.0, 1.0e-4, 2.0e-4, 3.0e-4, 1.0];
        let mut knots = vec![0.0];
        knots.extend(ends.iter().flat_map(|&t| [t, t]));
        knots.push(1.0);
        NurbsCurve::new(2, knots, poles, weights).unwrap()
    };
    for period in [0.01, 1.0, 3.0] {
        for (uneven, exchanged) in [(false, false), (true, false), (false, true), (true, true)] {
            let make = if uneven { uneven_carrier } else { carrier };
            let carrier = make(period, exchanged);
            let mut topo = Topology::new();
            let id = face(&mut topo, (period, exchanged), wall, &[slot]);
            topo.face_mut(id)
                .unwrap()
                .set_surface(FaceSurface::Nurbs(carrier));
            let outer = topo.face(id).unwrap().outer_wire();
            let uses = topo.wire(outer).unwrap().edges().to_vec();
            for (rim, used) in wall.heights.map(rim).into_iter().zip([uses[0], uses[2]]) {
                let edge = topo.edge_mut(used.edge()).unwrap();
                edge.set_curve(EdgeCurve::NurbsCurve(rim));
                edge.set_trim(Some((0.0, 1.0)));
            }
            let options = PropertiesOptions {
                gauss_order: 8,
                adaptive_eps: 1e-9,
                max_depth: 12,
            };
            let reads = [
                integrate_face(&topo, id, 8).unwrap().area,
                integrate_face_with_options(&topo, id, &options)
                    .unwrap()
                    .area,
                integrate_face_area(&topo, id, 8).unwrap(),
            ];
            for area in reads {
                let what = format!("chart {period} {exchanged}, uneven {uneven}");
                assert!((area - want).abs() < 1e-7, "{what}: {area} for {want}");
            }
        }
    }
}
