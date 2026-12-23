//! A cone swept through less than a turn: its wall comes to the apex along one
//! ruling and leaves it along another. The apex has no angle of its own, and
//! the one its projection answers once counted among the angles the wall
//! covers, so the wall seemed to reach round to the cone's own first ruling.
//!
//! Oracle: whether a point lies in the sector is read from its height, its
//! distance from the axis and its longitude.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_4, TAU};

use remus_math::curves::{Circle3D, Ellipse3D};
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::surfaces::ConicalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

/// The cone of radius 1 and height 1 about `z`, its base at `z = 0`, over
/// `sweep` from longitude `from`, its rim cut into `arcs`. The cone's own
/// first angle lies at longitude `frame`. Its wall comes with it.
pub fn pointed_sector(from: f64, sweep: f64, arcs: u32, frame: f64) -> (Topology, SolidId, FaceId) {
    let mut topo = Topology::new();
    let up = Vec3::new(0.0, 0.0, 1.0);
    let origin = Point3::new(0.0, 0.0, 0.0);
    let circle = Circle3D::new(origin, up, 1.0).unwrap();
    let at = |longitude: f64| Point3::new(longitude.cos(), longitude.sin(), 0.0);
    let apex = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 1.0), 1e-7));
    let foot = topo.add_vertex(Vertex::new(origin, 1e-7));
    let step = sweep / f64::from(arcs);
    let rim: Vec<_> = (0..=arcs)
        .map(|i| topo.add_vertex(Vertex::new(at(f64::from(i).mul_add(step, from)), 1e-7)))
        .collect();
    let mut wall = Vec::new();
    for (i, ends) in (0..arcs).zip(rim.windows(2)) {
        let mut arc = Edge::new(ends[0], ends[1], EdgeCurve::Circle(circle.clone()));
        let start = circle.project(at(f64::from(i).mul_add(step, from)));
        arc.set_trim(Some((start, start + step)));
        wall.push(topo.add_edge(arc));
    }
    let base = wall.clone();
    let mut line = |a, b| topo.add_edge(Edge::new(a, b, EdgeCurve::Line));
    let (first, last) = (rim[0], rim[rim.len() - 1]);
    let (rising, falling) = (line(last, apex), line(apex, first));
    let (outward, inward, height) = (line(foot, first), line(last, foot), line(foot, apex));
    wall.extend([rising, falling]);
    let reference = at(frame) - origin;
    let cone = ConicalSurface::with_ref_dir(Point3::new(0.0, 0.0, 1.0), -up, FRAC_PI_4, reference);
    let side = |longitude: f64, outward: f64| FaceSurface::Plane {
        normal: Vec3::new(-longitude.sin(), longitude.cos(), 0.0) * outward,
        d: 0.0,
    };
    let base_uses = std::iter::once((inward, false))
        .chain(base.iter().rev().map(|&arc| (arc, false)))
        .chain([(outward, false)]);
    let faces = [
        (
            FaceSurface::Cone(cone.unwrap()),
            wall.iter().map(|&edge| (edge, true)).collect::<Vec<_>>(),
        ),
        (
            FaceSurface::Plane {
                normal: -up,
                d: 0.0,
            },
            base_uses.collect(),
        ),
        (
            side(from, -1.0),
            vec![(outward, true), (falling, false), (height, false)],
        ),
        (
            side(from + sweep, 1.0),
            vec![(height, true), (rising, false), (inward, true)],
        ),
    ]
    .map(|(surface, uses)| {
        let uses = uses
            .into_iter()
            .map(|(edge, on)| OrientedEdge::new(edge, on));
        let wire = topo.add_wire(Wire::new(uses.collect(), true).unwrap());
        topo.add_face(Face::new(wire, Vec::new(), surface))
    });
    let shell = topo.add_shell(Shell::new(faces.to_vec()).unwrap());
    let solid = topo.add_solid(Solid::new(shell, Vec::new()));
    (topo, solid, faces[0])
}

/// The sweeps, first rulings and frames the tests of this layout run over.
pub fn layouts() -> impl Iterator<Item = (f64, f64, u32, f64)> {
    let sweeps = [(0.4, 1), (1.2, 1), (1.5, 2), (2.6, 2), (4.4, 3), (5.9, 4)];
    sweeps.into_iter().flat_map(|(sweep, arcs)| {
        (0..5).flat_map(move |turn| {
            (0..7).map(move |frame| {
                let from = f64::from(turn).mul_add(TAU / 5.0, 0.3);
                (from, sweep, arcs, f64::from(frame) * TAU / 7.0)
            })
        })
    })
}

#[test]
fn a_pointed_sector_holds_what_its_closed_form_does() {
    for (from, sweep, arcs, frame) in layouts() {
        let (topo, solid, _) = pointed_sector(from, sweep, arcs, frame);
        for i in 0..48 {
            for (radius, height) in [(0.3, 0.55), (0.62, 0.21), (0.8, 0.35), (0.12, 0.79)] {
                let along = TAU * (f64::from(i) + 0.37) / 48.0;
                // Clear of the two sides.
                if [0.0, sweep, TAU]
                    .iter()
                    .any(|side| (along - side).abs() < 0.05)
                {
                    continue;
                }
                let longitude = from + along;
                let p = Point3::new(radius * longitude.cos(), radius * longitude.sin(), height);
                let votes = super::ray_cast_inside_votes(&topo, solid, p).unwrap();
                let inside = along < sweep && radius < 1.0 - height;
                assert_eq!(
                    votes >= 2,
                    inside,
                    "{sweep} from {from} in {arcs}, frame {frame}: {votes} votes at {along}, \
                     {radius} out and {height} up"
                );
            }
        }
    }
}

/// How a wall with a spline rim is written.
#[derive(Clone, Copy, Debug)]
struct Written {
    /// A vertex for each ruling at the apex, and an edge of no length between.
    doubled_apex: bool,
    /// Every spline from its last pole to its first, over a falling trim.
    falling: bool,
    /// Every rim edge from its far end to its near one.
    backwards: bool,
}

const WRITTEN: [Written; 8] = {
    let mut all = [Written {
        doubled_apex: false,
        falling: false,
        backwards: false,
    }; 8];
    let mut i = 0;
    while i < 8 {
        all[i] = Written {
            doubled_apex: i & 1 != 0,
            falling: i & 2 != 0,
            backwards: i & 4 != 0,
        };
        i += 1;
    }
    all
};

/// An arc of the unit circle at `z = 0`, its speed at the end `pace` squared
/// times slower than at the start.
fn uneven(from: f64, to: f64, pace: f64) -> NurbsCurve {
    let (half, middle) = ((to - from) / 2.0, f64::midpoint(from, to));
    let at = |out: f64, angle: f64| Point3::new(out * angle.cos(), out * angle.sin(), 0.0);
    let poles = [at(1.0, from), at(half.cos().recip(), middle), at(1.0, to)];
    let weights = [1.0, pace * half.cos(), pace * pace];
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    NurbsCurve::new(2, knots, poles.to_vec(), weights.to_vec()).unwrap()
}

/// [`pointed_sector`] from longitude `from`, its rim a chain of arcs, each
/// given by its turn and the pace of its spline, or a circle without one.
fn sector_with_rim(
    from: f64,
    arcs: &[(f64, Option<f64>)],
    frame: f64,
    written: Written,
) -> (Topology, SolidId, FaceId) {
    let count = u32::try_from(arcs.len()).unwrap();
    let sweep = arcs.iter().map(|arc| arc.0).sum();
    let (mut topo, solid, wall) = pointed_sector(from, sweep, count, frame);
    let outer = topo.face(wall).unwrap().outer_wire();
    let uses = topo.wire(outer).unwrap().edges().to_vec();
    // The rim's inner corners, moved to where the arcs meet.
    let mut start = from;
    let mut rim = Vec::new();
    for (i, &(turn, pace)) in arcs.iter().enumerate() {
        let end = start + turn;
        let old = topo.edge(uses[i].edge()).unwrap().clone();
        if i + 1 < arcs.len() {
            let corner = Point3::new(end.cos(), end.sin(), 0.0);
            topo.vertex_mut(old.end()).unwrap().set_point(corner);
        }
        let (curve, trim) = match (pace, old.curve()) {
            (None, EdgeCurve::Circle(circle)) => {
                let on = circle.project(Point3::new(start.cos(), start.sin(), 0.0));
                (old.curve().clone(), (on, on + turn))
            }
            (pace, _) => {
                let pace = pace.unwrap();
                if written.falling {
                    let curve = uneven(end, start, pace.recip());
                    (EdgeCurve::NurbsCurve(curve), (1.0, 0.0))
                } else {
                    let curve = uneven(start, end, pace);
                    (EdgeCurve::NurbsCurve(curve), (0.0, 1.0))
                }
            }
        };
        rim.push((old.start(), old.end(), curve, trim));
        start = end;
    }
    let rim: Vec<_> = rim
        .into_iter()
        .map(|(a, b, curve, trim)| {
            let back = written.backwards;
            let mut edge = if back {
                Edge::new(b, a, curve)
            } else {
                Edge::new(a, b, curve)
            };
            edge.set_trim(Some(if back { (trim.1, trim.0) } else { trim }));
            topo.add_edge(edge)
        })
        .collect();
    let faces = topo
        .shell(topo.solid(solid).unwrap().outer_shell())
        .unwrap();
    let faces = faces.faces().to_vec();
    let (falling, second) = (
        uses[arcs.len() + 1],
        topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 1.0), 1e-7)),
    );
    let parted = written.doubled_apex.then(|| {
        let ruling = topo.edge(falling.edge()).unwrap().clone();
        let apart = Edge::new(ruling.start(), second, EdgeCurve::Line);
        let ruling = Edge::new(second, ruling.end(), EdgeCurve::Line);
        (topo.add_edge(apart), topo.add_edge(ruling))
    });
    let built: Vec<_> = faces
        .iter()
        .map(|&face| {
            let data = topo.face(face).unwrap().clone();
            let old = topo.wire(data.outer_wire()).unwrap().edges().to_vec();
            let mut new = Vec::new();
            for oe in old {
                if let Some(i) = uses[..arcs.len()]
                    .iter()
                    .position(|u| u.edge() == oe.edge())
                {
                    new.push(OrientedEdge::new(
                        rim[i],
                        oe.is_forward() != written.backwards,
                    ));
                } else if let Some((apart, ruling)) = parted.filter(|_| oe.edge() == falling.edge())
                {
                    let both = [(apart, true), (ruling, true)];
                    let both = both.map(|(edge, _)| OrientedEdge::new(edge, oe.is_forward()));
                    if oe.is_forward() {
                        new.extend(both);
                    } else {
                        new.extend(both.into_iter().rev());
                    }
                } else {
                    new.push(oe);
                }
            }
            let wire = topo.add_wire(Wire::new(new, true).unwrap());
            topo.add_face(Face::new(wire, Vec::new(), data.surface().clone()))
        })
        .collect();
    let shell = topo.add_shell(Shell::new(built.clone()).unwrap());
    let solid = topo.add_solid(Solid::new(shell, Vec::new()));
    let wall = built[faces.iter().position(|&f| f == wall).unwrap()];
    (topo, solid, wall)
}

/// The rims of the sectors below: chains whose samples leave a wider gap on
/// the wall than the wedge the cone has lost, among others.
fn rims() -> Vec<Vec<(f64, Option<f64>)>> {
    let turn = |degrees: f64, pace: f64| (degrees.to_radians(), Some(pace));
    let arc = |degrees: f64| (degrees.to_radians(), None);
    vec![
        vec![turn(120.0, 30.0), arc(60.0), arc(60.0), arc(55.0)],
        vec![arc(60.0), turn(120.0, 30.0), arc(115.0)],
        vec![turn(120.0, 30.0), turn(120.0, 1.0 / 30.0), turn(55.0, 5.0)],
        vec![turn(150.0, 40.0), turn(150.0, 40.0)],
        vec![turn(100.0, 12.0)],
        vec![
            turn(20.0, 30.0),
            turn(150.0, 0.02),
            arc(5.0),
            turn(140.0, 60.0),
        ],
        vec![turn(119.0, 1e3), turn(119.0, 1e-3), turn(119.0, 1e3)],
    ]
}

/// The gap comes from what the rim turns through, however it runs along it.
#[test]
fn a_sector_with_an_uneven_rim_holds_what_its_closed_form_does() {
    let mut hidden = 0;
    for rim in rims() {
        let sweep: f64 = rim.iter().map(|arc| arc.0).sum();
        for written in WRITTEN {
            for (from, frame) in [(-55.0_f64, 0.0), (17.0, 2.0), (200.0, 4.5)] {
                let from = from.to_radians();
                let label = format!("{rim:?} from {from}, frame {frame}, {written:?}");
                let (topo, solid, wall) = sector_with_rim(from, &rim, frame, written);
                let face = topo.face(wall).unwrap();
                let FaceSurface::Cone(cone) = face.surface() else {
                    panic!("no cone");
                };
                let gap = crate::pointed_sector::pointed_sector_gap(&topo, face, cone);
                let (opens, shuts) = gap.unwrap_or_else(|| panic!("{label}: not read"));
                let angle = |longitude: f64| {
                    let p = Point3::new(longitude.cos(), longitude.sin(), 0.0);
                    cone.project_point(p).0
                };
                // The cone's axis points down, so its angles run the other way.
                for (got, want) in [(opens, from), (shuts, from + sweep)] {
                    let apart = (got - angle(want) + 1.0).rem_euclid(TAU) - 1.0;
                    assert!(apart.abs() < 1e-9, "{label}: {got} for {want}");
                }
                // Where the samples would have put the gap.
                let samples = super::ray_cast::wire_polygon(&topo, face.outer_wire()).unwrap();
                let off_apex = samples.iter().filter(|p| p.z() < 0.9);
                let samples: Vec<_> = off_apex.map(|&p| cone.project_point(p).0).collect();
                let seen = super::largest_u_gap(&samples).unwrap();
                hidden += u32::from((seen.0 - opens).abs() > 1e-6);
                let geoms = super::RayCastGeoms::new(&topo, solid).unwrap();
                for i in 0..36 {
                    let along = TAU * (f64::from(i) + 0.37) / 36.0;
                    if [0.0, sweep, TAU].iter().any(|s| (along - s).abs() < 0.03) {
                        continue;
                    }
                    for (radius, height) in [(0.55, 0.27), (0.3, 0.55), (0.62, 0.41)] {
                        let longitude = from + along;
                        let (sin, cos) = longitude.sin_cos();
                        let p = Point3::new(radius * cos, radius * sin, height);
                        let votes = super::ray_cast_inside_votes_cached(&geoms, p).unwrap();
                        let inside = along < sweep && radius < 1.0 - height;
                        assert_eq!(votes >= 2, inside, "{label}: {votes} votes at {p:?}");
                    }
                }
            }
        }
    }
    assert!(hidden > 50, "{hidden} rims leave their samples a wider gap");
}

/// Rims whose turn is in doubt give no gap, and the samples are read as for
/// any other wall: one that leaves the rim's height, one that runs past its
/// ruling and back, one that ends off its vertex, and weights that cannot be
/// blended.
#[test]
fn a_rim_in_doubt_gives_no_gap() {
    let plain = WRITTEN[0];
    let arcs = [(2.0, Some(1.0)), (1.5, None)];
    let gap = |change: &dyn Fn(&mut Edge)| {
        let (mut topo, _, wall) = sector_with_rim(0.3, &arcs, 0.0, plain);
        let outer = topo.face(wall).unwrap().outer_wire();
        let first = topo.wire(outer).unwrap().edges()[0].edge();
        change(topo.edge_mut(first).unwrap());
        let face = topo.face(wall).unwrap();
        let FaceSurface::Cone(cone) = face.surface() else {
            panic!("no cone");
        };
        crate::pointed_sector::pointed_sector_gap(&topo, face, cone)
    };
    let with = |curve: NurbsCurve| {
        let ends = curve.domain();
        gap(&move |edge: &mut Edge| {
            edge.set_curve(EdgeCurve::NurbsCurve(curve.clone()));
            edge.set_trim(Some(ends));
        })
    };
    assert!(gap(&|_| ()).is_some());
    let rim = uneven(0.3, 2.3, 1.0);
    let bent = |lift: f64, weights: [f64; 3]| {
        let mut poles = rim.control_points().to_vec();
        poles[1] = poles[1] + Vec3::new(0.0, 0.0, lift);
        NurbsCurve::new(2, rim.knots().to_vec(), poles, weights.to_vec()).unwrap()
    };
    let weights = [1.0, 1.0_f64.cos(), 1.0];
    assert!(with(bent(0.0, weights)).is_some());
    assert!(with(bent(0.1, weights)).is_none(), "leaves its height");
    let light = weights.map(|w| w * 1e-120);
    assert!(with(bent(0.0, light)).is_none(), "too light to blend");
    assert!(
        with(bent(0.0, [1.0, 1e12, 1e24])).is_none(),
        "too far apart to blend"
    );
    assert!(with(uneven(0.3, 2.2, 1.0)).is_none(), "ends off its vertex");
    // Back from the start by 0.4, then on to the end.
    let (back, on) = (uneven(0.3, -0.1, 1.0), uneven(-0.1, 2.3, 1.0));
    let joined = [back.control_points(), &on.control_points()[1..]].concat();
    let weights = [back.weights(), &on.weights()[1..]].concat();
    let knots = vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0];
    let there_and_back = NurbsCurve::new(2, knots, joined, weights).unwrap();
    assert!(with(there_and_back).is_none(), "runs past its ruling");
    let circle = Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0);
    let ellipse = Ellipse3D::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        1.0 + 1e-9,
        1.0,
    );
    let (circle, ellipse) = (circle.unwrap(), ellipse.unwrap());
    let at = |t: f64| Point3::new(t.cos(), t.sin(), 0.0);
    let from = circle.project(at(0.3));
    let circled = |turn: f64| {
        let curve = EdgeCurve::Circle(circle.clone());
        gap(&move |edge: &mut Edge| {
            edge.set_curve(curve.clone());
            edge.set_trim(Some((from, from + turn)));
        })
    };
    assert!(circled(2.0).is_some());
    assert!(circled(2.0 - TAU).is_none(), "round the other way");
    let from = ellipse.project(at(0.3));
    let elliptic = gap(&move |edge: &mut Edge| {
        edge.set_curve(EdgeCurve::Ellipse(ellipse.clone()));
        edge.set_trim(Some((from, from + 2.0)));
    });
    assert!(elliptic.is_none(), "an ellipse");
}

/// Three samples along one arc of 340 degrees stand 85 degrees apart. The gap is
/// the 20 degrees between the two rulings all the same, wherever the cone's
/// own first angle lies. A wall with a third ruling, with a seam or with no
/// sample to tell its side is not read.
#[test]
fn a_wall_between_two_rulings_has_its_gap_from_them() {
    use crate::pointed_sector::gap_between_rulings;
    let sweep = 340.0_f64.to_radians();
    for frame in [0.0, 1.3, 3.1, 6.1] {
        let (mut topo, _, wall) = pointed_sector(0.4, sweep, 1, frame);
        let FaceSurface::Cone(cone) = topo.face(wall).unwrap().surface().clone() else {
            unreachable!()
        };
        let at = |along: f64| {
            let turn = 0.4 + along * sweep;
            cone.project_point(Point3::new(turn.cos(), turn.sin(), 0.0))
                .0
        };
        let rim = [0.0, 0.25, 0.5, 0.75, 1.0].map(at);
        let read = |topo: &Topology, samples: &[f64]| {
            gap_between_rulings(topo, topo.face(wall).unwrap(), &cone, samples)
        };
        let wide = super::largest_u_gap(&rim).unwrap();
        assert!((wide.1 - wide.0).rem_euclid(TAU) > 1.4, "frame {frame}");
        // The cone's axis points down, so its angles run the other way.
        let (opens, shuts) = read(&topo, &rim).unwrap();
        let near = |a: f64, b: f64| (a - b).rem_euclid(TAU).min((b - a).rem_euclid(TAU)) < 1e-9;
        assert!(
            near(opens, at(0.0)) && near(shuts, at(1.0)),
            "frame {frame}"
        );
        assert_eq!(read(&topo, &[at(0.0), at(1.0)]), None, "no sample");
        assert_eq!(
            read(&topo, &[&rim[..], &[at(1.03)]].concat()),
            None,
            "one on either side"
        );

        let outer = topo.face(wall).unwrap().outer_wire();
        let uses = topo.wire(outer).unwrap().edges().to_vec();
        let ruling = uses[1].edge();
        let (seam, corner) = (
            OrientedEdge::new(ruling, false),
            Point3::new(0.4_f64.cos(), 0.4_f64.sin(), 0.0),
        );
        let inside = topo.add_vertex(Vertex::new(
            Point3::new(-corner.x(), -corner.y(), 0.0),
            1e-7,
        ));
        let apex = topo.edge(ruling).unwrap().end();
        let third = topo.add_edge(Edge::new(inside, apex, EdgeCurve::Line));
        for extra in [seam, OrientedEdge::new(third, true)] {
            let edges = [&uses[..], &[extra]].concat();
            let other = topo.add_wire(Wire::new(edges, true).unwrap());
            let other = Face::new(other, vec![], FaceSurface::Cone(cone.clone()));
            let gap = gap_between_rulings(&topo, &other, &cone, &rim);
            assert_eq!(gap, None, "a seam or a third ruling");
        }
    }
}
