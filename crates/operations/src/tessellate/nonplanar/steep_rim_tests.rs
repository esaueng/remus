//! The structured band over a wall whose rim climbs almost along a ruling:
//! the join of the two rims must not fold there. The rims are given sample by
//! sample, so the walls stand at full size whatever a boolean fits.
#![allow(
    clippy::unwrap_used,
    clippy::cast_precision_loss,
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss
)]

use std::cell::Cell;
use std::collections::BTreeSet;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_math::det_hash::DetHashMap;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::surfaces::CylindricalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

use super::{
    BandOutcome, Facing, RimJoin, StalledRims, TriangleMesh, join_rims, revolution_band_shared,
    tessellate_band_face_local,
};
use crate::tessellate::edge_census;

const R: f64 = 10.0;

/// One turn of a rim, as `(angle, height)` samples in order.
type Rim = Vec<(f64, f64)>;

fn flat(n: usize, phase: f64, height: f64) -> Rim {
    (0..n)
        .map(|k| (phase + TAU * k as f64 / n as f64, height))
        .collect()
}

/// A rim at height 20 with half a round hole, 0.3 either way of angle 1, taken
/// out of the wall under it (`dip` 3) or left standing on it (`dip` -3).
fn half_hole(dip: f64) -> Rim {
    let m = 64;
    let mut rim: Rim = (0..=m)
        .map(|k| {
            let a = PI * f64::from(k) / f64::from(m) - FRAC_PI_2;
            (0.3_f64.mul_add(a.sin(), 1.0), dip.mul_add(-a.cos(), 20.0))
        })
        .collect();
    let rest = TAU - 0.6;
    rim.extend((1..20).map(|k| (1.3 + rest * f64::from(k) / 20.0, 20.0)));
    rim
}

/// A wall between two rims, and the pool of their samples.
struct Wall {
    topo: Topology,
    face: Face,
    mesh: TriangleMesh,
    pool: DetHashMap<usize, Vec<u32>>,
}

/// The band between two rims, and its outcome.
fn band(rims: [&Rim; 2], stalled: StalledRims) -> (BandOutcome, TriangleMesh) {
    let mut wall = wall(rims);
    let outcome =
        revolution_band_shared(&wall.topo, &wall.face, &wall.pool, &mut wall.mesh, stalled);
    (outcome.unwrap(), wall.mesh)
}

fn wall(rims: [&Rim; 2]) -> Wall {
    let mut topo = Topology::new();
    let mut mesh = TriangleMesh::default();
    let mut pool = DetHashMap::default();
    let mut edges = Vec::new();
    for rim in rims {
        let first = u32::try_from(mesh.positions.len()).unwrap();
        for &(u, v) in rim {
            mesh.positions
                .push(Point3::new(R * u.cos(), R * u.sin(), v));
            mesh.normals.push(Vec3::new(0.0, 0.0, 0.0));
        }
        // Four fitted pieces, a quarter turn each, each its own samples'
        // polyline.
        let n = rim.len();
        let ends = [0.0, 0.25, 0.5, 0.75, 1.0]
            .map(|part| rim.partition_point(|&(u, _)| u < TAU.mul_add(part, rim[0].0) - 1e-9));
        let id = |k: usize| first + u32::try_from(k % n).unwrap();
        let corners = [0, 1, 2, 3]
            .map(|k| topo.add_vertex(Vertex::new(mesh.positions[id(ends[k]) as usize], 1e-7)));
        for k in 0..4 {
            let ids: Vec<u32> = (ends[k]..=ends[k + 1]).map(id).collect();
            let points: Vec<Point3> = ids.iter().map(|&i| mesh.positions[i as usize]).collect();
            let last = points.len() - 1;
            let mut knots = vec![0.0];
            knots.extend((0..=last).map(|i| i as f64));
            knots.push(last as f64);
            let curve = NurbsCurve::new(1, knots, points, vec![1.0; last + 1]).unwrap();
            let mut edge = Edge::new(
                corners[k],
                corners[(k + 1) % 4],
                EdgeCurve::NurbsCurve(curve),
            );
            edge.set_trim(Some((0.0, last as f64)));
            let edge = topo.add_edge(edge);
            pool.insert(edge.index(), ids);
            edges.push((edge, corners[0]));
        }
    }
    let seam = topo.add_edge(Edge::new(edges[0].1, edges[4].1, EdgeCurve::Line));
    let mut uses: Vec<_> = edges[..4]
        .iter()
        .map(|&(edge, _)| OrientedEdge::new(edge, true))
        .collect();
    uses.push(OrientedEdge::new(seam, true));
    uses.extend(
        edges[4..]
            .iter()
            .rev()
            .map(|&(edge, _)| OrientedEdge::new(edge, false)),
    );
    uses.push(OrientedEdge::new(seam, false));
    let wire = topo.add_wire(Wire::new(uses, true).unwrap());
    let wall = CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), R);
    let face = Face::new(wire, vec![], FaceSurface::Cylinder(wall.unwrap()));
    Wall {
        topo,
        face,
        mesh,
        pool,
    }
}

/// Closed but for its two rims, every sample of both used; and whether every
/// triangle faces out, by its area in the unrolled wall.
fn assert_joined(what: &str, mesh: &TriangleMesh) -> bool {
    let samples = mesh.positions.len();
    let census = edge_census(mesh);
    assert_eq!(
        (census.boundary_edges, census.non_manifold_edges),
        (samples, 0),
        "{what}: open inside its rims"
    );
    assert_eq!(mesh.indices.len(), 3 * samples, "{what}");
    mesh.indices.chunks_exact(3).all(|tri| {
        let [a, b, c] = [0, 1, 2].map(|k| mesh.positions[tri[k] as usize]);
        let wrap = |p: Point3| {
            let u = p.y().atan2(p.x()) - a.y().atan2(a.x());
            (u + PI).rem_euclid(TAU) - PI
        };
        let (ub, uc) = (wrap(b), wrap(c));
        let reach = ub.max(uc).max(0.0) - ub.min(uc).min(0.0);
        assert!(reach < 1.1, "{what}: a triangle {reach} round");
        // The join reads chords, `sin u` for `u`: short by `u^3 / 6` at most.
        let short = reach.powi(3) / 6.0 * 25.0;
        ub * (c.z() - a.z()) - uc * (b.z() - a.z()) > -short
    })
}

#[test]
fn a_rim_that_climbs_beside_a_ruling_joins_without_a_fold() {
    for step in 0..60 {
        let phase = TAU / 12.0 * f64::from(step) / 60.0;
        for (height, dip) in [(0.0, 3.0), (0.0, -3.0), (40.0, 3.0), (40.0, -3.0)] {
            let (far, rim) = (flat(12, phase, height), half_hole(dip));
            for rims in [[&far, &rim], [&rim, &far]] {
                let what = format!("phase {phase} height {height} dip {dip}");
                let (outcome, mesh) = band(rims, StalledRims::Decline);
                assert_eq!(outcome, BandOutcome::Meshed, "{what}");
                assert!(assert_joined(&what, &mesh), "{what}: folded");
            }
        }
    }
}

/// The mesh of the wall alone, which samples the rims itself.
#[test]
fn a_wall_meshed_alone_is_wound_alike() {
    for step in 0..60 {
        let phase = TAU / 12.0 * f64::from(step) / 60.0;
        for (height, dip) in [(0.0, 3.0), (0.0, -3.0), (40.0, 3.0), (40.0, -3.0)] {
            let (far, rim) = (flat(12, phase, height), half_hole(dip));
            for rims in [[&far, &rim], [&rim, &far]] {
                let what = format!("alone, phase {phase} height {height} dip {dip}");
                let wall = wall(rims);
                let alone = tessellate_band_face_local(&wall.topo, &wall.face, 10.0, 3.0);
                assert_joined(&what, &alone.unwrap().unwrap().mesh);
            }
        }
    }
}

/// A rim at height 20 with a tab `width` wide standing on it at angle `u`: the
/// shape gives `(part of the width, height above the rim)`.
fn tab(u: f64, width: f64, shape: &[(f64, f64)]) -> Rim {
    let mut rim: Rim = shape
        .iter()
        .map(|&(part, up)| (width.mul_add(part, u), 20.0 + up))
        .collect();
    let rest = TAU - width;
    rim.extend((1..20).map(|k| (u + width + rest * f64::from(k) / 20.0, 20.0)));
    rim
}

/// Up one side of a tab narrower than a step of the far rim, that rim must have
/// gone on, down the other it must not have: the tab is filled from its own
/// samples, and no sample is added.
#[test]
fn a_tab_within_one_step_of_the_far_rim_is_filled_from_its_own_samples() {
    let round: Vec<_> = (0..=24)
        .map(|k| {
            let a = PI * f64::from(k) / 24.0;
            (0.5 * (1.0 - a.cos()), a.sin())
        })
        .collect();
    let square = vec![(0.0, 0.0), (0.01, 5.0), (0.99, 5.0), (1.0, 0.0)];
    let mut stepped = vec![(0.0, 0.0), (0.01, 2.0), (0.3, 2.0), (0.31, 5.0)];
    stepped.extend([(0.7, 5.0), (0.71, 1.0), (0.99, 1.0), (1.0, 0.0)]);
    for (name, shape) in [("round", round), ("square", square), ("stepped", stepped)] {
        for width in [0.004, 0.1, 0.4] {
            for step in 0..48 {
                let phase = TAU / 12.0 * f64::from(step) / 48.0;
                // Astride the chart's own seam too, where the join starts.
                for u in [1.0, -0.3 * width, -0.5 * width, -0.8 * width] {
                    for height in [0.0, 60.0] {
                        let (far, rim) = (flat(12, phase, height), tab(u, width, &shape));
                        let mirrored: Rim = rim.iter().map(|&(u, v)| (u, 40.0 - v)).collect();
                        let rim = if height > 0.0 { mirrored } else { rim };
                        for rims in [[&far, &rim], [&rim, &far]] {
                            let what =
                                format!("{name} {width} at {u}, phase {phase} height {height}");
                            let (outcome, mesh) = band(rims, StalledRims::Decline);
                            assert_eq!(outcome, BandOutcome::Meshed, "{what}");
                            assert!(assert_joined(&what, &mesh), "{what}: folded");
                        }
                    }
                }
            }
        }
    }
}

/// A slot down to the far rim but for 1, then a tab, `n` samples to each
/// climb, all within one step of the far rim: up from the slot's foot that rim
/// must have gone on, down the tab it must not have.
fn slot_and_tab(n: usize) -> Rim {
    let corners: Rim = vec![
        (1.0, 20.0),
        (1.001, 1.0),
        (1.05, 1.0),
        (1.051, 25.0),
        (1.1, 25.0),
        (1.101, 20.0),
    ];
    let mut rim = Rim::new();
    for run in corners.windows(2) {
        let (from, to) = (run[0], run[1]);
        rim.extend((0..n).map(|k| {
            let part = k as f64 / n as f64;
            (
                (to.0 - from.0).mul_add(part, from.0),
                (to.1 - from.1).mul_add(part, from.1),
            )
        }));
    }
    rim.extend((0..8).map(|k| (1.101 + (TAU - 0.101) * f64::from(k) / 8.0, 20.0)));
    rim
}

#[test]
fn a_slot_beside_a_tab_within_one_step_of_the_far_rim_is_joined() {
    for n in [1, 2, 7, 40] {
        let rim = slot_and_tab(n);
        for step in 0..12 {
            let far = flat(12, TAU / 144.0 * f64::from(step), 0.0);
            for rims in [[&far, &rim], [&rim, &far]] {
                let what = format!("slot and tab, {n} a climb, phase {step}");
                let (outcome, mesh) = band(rims, StalledRims::Decline);
                assert_eq!(outcome, BandOutcome::Meshed, "{what}");
                assert!(assert_joined(&what, &mesh), "{what}: folded");
            }
        }
    }
}

/// Two rims in the unrolled wall, sample `k` of the lower one at vertex `k` and
/// the upper one's after them.
struct Strip {
    at: Rim,
    lower: usize,
}

impl Strip {
    fn new(lower: &Rim, upper: &Rim) -> Self {
        Self {
            at: [&lower[..], upper].concat(),
            lower: lower.len(),
        }
    }

    /// A triangle that reaches less than half way round, laid flat.
    fn facing(&self, tri: [u32; 3]) -> Facing {
        let around = self.at[tri[0] as usize].0;
        let flat = |id: u32| {
            let (u, v) = self.at[id as usize];
            Point3::new((u - around + PI).rem_euclid(TAU) - PI, v, 0.0)
        };
        Facing::of(tri.map(flat), Vec3::new(0.0, 0.0, 1.0))
    }

    /// The join, and how often it asked which way a triangle faces.
    fn join(&self) -> (RimJoin, usize) {
        let asked = Cell::new(0);
        let ids = 0..u32::try_from(self.at.len()).unwrap();
        let samples: Vec<_> = self.at.iter().map(|s| s.0).zip(ids).collect();
        let (lower, upper) = samples.split_at(self.lower);
        let join = join_rims(&lower.to_vec(), &upper.to_vec(), |tri| {
            asked.set(asked.get() + 1);
            self.facing(tri)
        });
        (join, asked.get())
    }

    /// Twice the area between the rims.
    fn area(&self) -> f64 {
        let under = |rim: &[(f64, f64)]| -> f64 {
            (0..rim.len())
                .map(|k| {
                    let (a, b) = (rim[k], rim[(k + 1) % rim.len()]);
                    (b.0 - a.0).rem_euclid(TAU) * (a.1 + b.1)
                })
                .sum()
        };
        under(&self.at[self.lower..]) - under(&self.at[..self.lower])
    }
}

/// Whatever the rims, their join covers the strip between them once.
#[test]
fn any_two_rims_apart_are_joined_without_a_fold() {
    let mut state = 7_u64;
    let mut random = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1);
        (state >> 40) as f64 / (1_u64 << 24) as f64
    };
    let mut reordered = 0;
    for case in 0..4000 {
        let mut rim = |floor: f64| -> Rim {
            // Clusters of samples, some level with one another, between
            // others spread round.
            let mut angles: Vec<f64> = (0..6)
                .map(|k| TAU / 6.0 * (f64::from(k) + random()))
                .collect();
            for _ in 0..3 {
                let (at, width) = (TAU * random(), 0.3 * random().powi(3));
                angles.extend((0..(8.0 * random()) as usize).map(|_| at + width * random()));
            }
            // On a grid the two rims share, so some stand at one angle, and
            // no climb is steeper than the band allows.
            let grid = f64::from(1 << 20);
            let steps: BTreeSet<u32> = angles
                .iter()
                .map(|u| (u.rem_euclid(TAU) / TAU * grid) as u32 % (1 << 20))
                .collect();
            steps
                .into_iter()
                .map(|k| {
                    let height = (8.0 * random()).floor();
                    (TAU * f64::from(k) / grid, floor + height)
                })
                .collect()
        };
        let strip = Strip::new(&rim(0.0), &rim(8.0));
        let (join, _) = strip.join();
        let triangles = match join {
            RimJoin::ByAngle(triangles) => triangles,
            RimJoin::Reordered { triangles, folded } => {
                reordered += 1;
                assert!(!folded, "case {case}");
                triangles
            }
        };
        assert_eq!(triangles.len(), strip.at.len(), "case {case}");
        let covered: f64 = triangles
            .iter()
            .map(|&tri| strip.facing(tri).out.abs())
            .sum();
        let area = strip.area();
        assert!(
            (covered - area).abs() < 1e-9 * area,
            "case {case}: {covered} {area}"
        );
    }
    assert!(reordered > 1000, "{reordered}");
}

/// A rim that climbs and falls in ever more samples within one step of the far
/// rim costs the join a few looks at each, not a search of the rest.
#[test]
fn scaling_the_join_looks_at_each_sample_a_few_times() {
    // The rim starts and ends on top of a tab, whose climb is the last of the
    // turn.
    let cut_tab = |n: usize| -> Rim {
        let climb = |k: usize| k as f64 / n as f64;
        let mut rim: Rim = (0..=n)
            .map(|k| (0.05 + 0.001 * climb(k), 25.0 - 5.0 * climb(k)))
            .collect();
        rim.extend((1..12).map(|k| (0.051 + 6.23 * f64::from(k) / 12.0, 20.0)));
        rim.extend((1..=n).map(|k| (TAU - 0.001 * (1.0 - climb(k)) - 1e-9, 20.0 + 5.0 * climb(k))));
        rim
    };
    for n in [250, 1000, 4000] {
        for rim in [slot_and_tab(n), cut_tab(n)] {
            let far = flat(12, TAU / 12.0 - 0.01, 0.0);
            let under: Rim = rim.iter().map(|&(u, v)| (u, 40.0 - v)).collect();
            let over: Rim = far.iter().map(|&(u, _)| (u, 40.0)).collect();
            for strip in [Strip::new(&far, &rim), Strip::new(&under, &over)] {
                let (join, asked) = strip.join();
                assert!(
                    matches!(join, RimJoin::Reordered { folded: false, .. }),
                    "{n}"
                );
                assert!(
                    asked <= 4 * strip.at.len(),
                    "{n}: {asked} for {}",
                    strip.at.len()
                );
            }
        }
    }
}
