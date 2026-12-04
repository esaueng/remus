//! The reach certificate that lets [`intersect_line_nurbs_with_grid`] skip a
//! line no knot span comes near, against the grid and completion passes it
//! skips ([`solve_line_nurbs`], unchanged).
//!
//! Every line here is solved both ways and the hits compared bit for bit: a
//! certified line must be one the passes return nothing for. The lines
//! include random ones about the surface, lines parallel to a flat patch and
//! beside its edge at multiples of the solver's reach, and the same lines
//! with their origins slid far along them; the surfaces include a flat
//! patch, a many-span bicubic and a rational quarter cylinder, scaled and
//! moved far from the origin. The review's reproducers (coordinates near
//! `f64::MAX`, slightly decreasing knots, negative weights) must decline and
//! keep their hits.

#![allow(clippy::unwrap_used, clippy::cast_precision_loss)]

use crate::nurbs::surface::NurbsSurface;
use crate::vec::{Point3, Vec3};

use super::{
    IntersectionPoint, LineQuery, LineSurfaceSeedGrid, intersect_line_nurbs_with_grid,
    line_hit_reach, solve_line_nurbs, subdivision,
};

/// Placement of a fixture: uniform scale, then translation.
#[derive(Clone, Copy)]
struct Placement {
    scale: f64,
    offset: Vec3,
}

impl Placement {
    fn apply(self, p: Point3) -> Point3 {
        Point3::new(
            p.x().mul_add(self.scale, self.offset.x()),
            p.y().mul_add(self.scale, self.offset.y()),
            p.z().mul_add(self.scale, self.offset.z()),
        )
    }
}

fn clamped_uniform(n_ctrl: usize, degree: usize) -> Vec<f64> {
    let spans = n_ctrl - degree;
    let mut knots = vec![0.0; degree + 1];
    knots.extend((1..spans).map(|k| k as f64 / spans as f64));
    knots.extend(vec![1.0; degree + 1]);
    knots
}

/// Bilinear patch on `z = 0` over `[0, 1]²`.
fn flat(place: Placement) -> NurbsSurface {
    let corner = |x: f64, y: f64| place.apply(Point3::new(x, y, 0.0));
    NurbsSurface::new(
        1,
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        vec![
            vec![corner(0.0, 0.0), corner(0.0, 1.0)],
            vec![corner(1.0, 0.0), corner(1.0, 1.0)],
        ],
        vec![vec![1.0; 2]; 2],
    )
    .unwrap()
}

/// Bicubic wave of 15 × 17 control points (12 × 14 spans) over `[0, 14]×[0, 16]`.
fn wave(place: Placement) -> NurbsSurface {
    let (nu, nv) = (15, 17);
    let control_points = (0..nu)
        .map(|i| {
            (0..nv)
                .map(|j| {
                    let (x, y) = (i as f64, j as f64);
                    place.apply(Point3::new(x, y, 0.8 * (0.9 * x).sin() * (0.6 * y).cos()))
                })
                .collect()
        })
        .collect();
    NurbsSurface::new(
        3,
        3,
        clamped_uniform(nu, 3),
        clamped_uniform(nv, 3),
        control_points,
        vec![vec![1.0; nv]; nu],
    )
    .unwrap()
}

/// Exact quarter cylinder of radius 1 about `z`, height 2 (rational, `u`
/// around, `v` along).
fn quarter_cylinder(place: Placement) -> NurbsSurface {
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let ring = [(1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
    let control_points = ring
        .iter()
        .map(|&(x, y)| {
            [0.0, 2.0]
                .iter()
                .map(|&z| place.apply(Point3::new(x, y, z)))
                .collect()
        })
        .collect();
    NurbsSurface::new(
        2,
        1,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        control_points,
        vec![vec![1.0, 1.0], vec![w, w], vec![1.0, 1.0]],
    )
    .unwrap()
}

/// `SplitMix64`, for reproducible random lines.
struct Rng(u64);

impl Rng {
    fn next_f64(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^= z >> 31;
        (z >> 11) as f64 / (1_u64 << 53) as f64
    }

    fn symmetric(&mut self) -> f64 {
        2.0_f64.mul_add(self.next_f64(), -1.0)
    }
}

fn bits(hits: &[IntersectionPoint]) -> Vec<[u64; 7]> {
    hits.iter()
        .map(|h| {
            [
                h.point.x().to_bits(),
                h.point.y().to_bits(),
                h.point.z().to_bits(),
                h.param1.0.to_bits(),
                h.param1.1.to_bits(),
                h.param2.0.to_bits(),
                h.param2.1.to_bits(),
            ]
        })
        .collect()
}

/// Tally of one fixture's lines.
#[derive(Default, Debug)]
struct Tally {
    lines: usize,
    certified: usize,
    with_hits: usize,
}

/// Solve `origin + t·dir` with and without the certificate; they must agree
/// bit for bit. Returns whether the certificate held.
fn check_line(
    surface: &NurbsSurface,
    grid: &LineSurfaceSeedGrid,
    origin: Point3,
    dir: Vec3,
    tally: &mut Tally,
) -> bool {
    let line = LineQuery {
        origin,
        direction: dir,
        dir_len_sq: dir.dot(dir),
    };
    let certified = subdivision::line_misses_surface(surface, &grid.hull, line);
    let full = solve_line_nurbs(surface, grid, line);
    let public = intersect_line_nurbs_with_grid(surface, grid, origin, dir).unwrap();
    assert_eq!(
        bits(&public),
        bits(&full),
        "origin {origin:?}, dir {dir:?}, certified {certified}"
    );
    if certified {
        assert!(
            full.is_empty(),
            "certified line has hits: {origin:?} {dir:?}"
        );
    }
    tally.lines += 1;
    tally.certified += usize::from(certified);
    tally.with_hits += usize::from(!full.is_empty());
    certified
}

fn placements() -> Vec<Placement> {
    let mut out = Vec::new();
    for scale in [1e-3, 1.0, 1e4] {
        for offset in [Vec3::new(0.0, 0.0, 0.0), Vec3::new(1e6, -2e6, 5e5)] {
            out.push(Placement { scale, offset });
        }
    }
    out
}

/// Random lines through a box twice the surface's control-point box, each
/// also with its origin slid far along it.
fn random_lines(surface: &NurbsSurface, place: Placement, seed: u64, tally: &mut Tally) {
    let grid = LineSurfaceSeedGrid::for_surface(surface, 20);
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for row in surface.control_points() {
        for p in row {
            for axis in 0..3 {
                lo[axis] = lo[axis].min(p.0[axis]);
                hi[axis] = hi[axis].max(p.0[axis]);
            }
        }
    }
    let mut rng = Rng(seed);
    for _ in 0..300 {
        let mut at = [0.0; 3];
        for axis in 0..3 {
            let (c, h) = (
                0.5 * (lo[axis] + hi[axis]),
                (hi[axis] - lo[axis]).max(place.scale),
            );
            at[axis] = rng.symmetric().mul_add(h, c);
        }
        let dir = Vec3::new(rng.symmetric(), rng.symmetric(), rng.symmetric());
        if dir.dot(dir) < 1e-6 {
            continue;
        }
        let origin = Point3::new(at[0], at[1], at[2]);
        check_line(surface, &grid, origin, dir, tally);
        let slide = 1e3 * place.scale.max(1.0);
        check_line(surface, &grid, origin + dir * slide, dir, tally);
    }
}

#[test]
fn certified_lines_match_the_full_solver_bit_for_bit() {
    let mut totals = Tally::default();
    for (k, place) in placements().into_iter().enumerate() {
        let fixtures = [flat(place), wave(place), quarter_cylinder(place)];
        for (f, surface) in fixtures.iter().enumerate() {
            let mut tally = Tally::default();
            random_lines(surface, place, 0x5eed_0000 + (k * 8 + f) as u64, &mut tally);
            // Each fixture sees both outcomes: lines the certificate skips and
            // lines that cross the surface.
            assert!(tally.certified > 0, "fixture {f} at {k}: {tally:?}");
            assert!(tally.with_hits > 0, "fixture {f} at {k}: {tally:?}");
            totals.lines += tally.lines;
            totals.certified += tally.certified;
            totals.with_hits += tally.with_hits;
        }
    }
    assert!(totals.certified * 4 > totals.lines, "{totals:?}");
}

/// Lines parallel to a flat patch and beside its edge, at multiples of the
/// solver's reach: never certified within reach, always certified well
/// beyond it, and identical to the full solver throughout.
#[test]
fn near_misses_at_the_reach_boundary() {
    for place in placements() {
        let surface = flat(place);
        let grid = LineSurfaceSeedGrid::for_surface(&surface, 20);
        let magnitude = surface
            .control_points()
            .iter()
            .flatten()
            .flat_map(|p| p.0)
            .fold(0.0_f64, |m, c| m.max(c.abs()));
        let mut tally = Tally::default();
        for far in [1.0, 1e5, 1e10] {
            let along = far * place.scale.max(1.0);
            for multiple in [0.0, 0.25, 0.5, 0.9, 1.0, 1.1, 2.0, 4.0, 4.5, 8.0, 100.0] {
                // Above the patch, along x and along a diagonal.
                for dir in [Vec3::new(1.0, 0.0, 0.0), Vec3::new(1.0, 1.0, 0.0)] {
                    let centre = place.apply(Point3::new(0.5, 0.5, 0.0));
                    let start = centre - dir * along;
                    let reach = line_hit_reach(magnitude, start);
                    let origin = start + Vec3::new(0.0, 0.0, multiple * reach);
                    let certified = check_line(&surface, &grid, origin, dir, &mut tally);
                    if multiple <= 1.0 {
                        assert!(!certified, "certified within reach: {multiple} × {reach}");
                    }
                    if multiple >= 8.0 {
                        assert!(certified, "not certified at {multiple} × {reach}");
                    }
                }
                // In the patch's plane, beside the edge `y = 1`, along x.
                let dir = Vec3::new(1.0, 0.0, 0.0);
                let start = place.apply(Point3::new(0.5, 1.0, 0.0)) - dir * along;
                let reach = line_hit_reach(magnitude, start);
                let origin = start + Vec3::new(0.0, multiple * reach, 0.0);
                let certified = check_line(&surface, &grid, origin, dir, &mut tally);
                if multiple <= 1.0 {
                    assert!(!certified, "certified within reach of the edge: {multiple}");
                }
                if multiple >= 8.0 {
                    assert!(certified, "not certified beside the edge at {multiple}");
                }
            }
        }
        assert!(tally.with_hits > 0, "{tally:?}");
    }
}

/// Lines crossing the surface are never certified, and a hull that does not
/// index the surface certifies nothing.
#[test]
fn crossing_lines_and_foreign_grids_are_never_certified() {
    let place = Placement {
        scale: 1.0,
        offset: Vec3::new(0.0, 0.0, 0.0),
    };
    let surface = wave(place);
    let grid = LineSurfaceSeedGrid::for_surface(&surface, 20);
    let mut tally = Tally::default();
    let mut rng = Rng(7);
    for _ in 0..200 {
        let (u, v) = (rng.next_f64(), rng.next_f64());
        let on = surface.evaluate(u, v);
        let dir = Vec3::new(0.2 * rng.symmetric(), 0.2 * rng.symmetric(), 1.0);
        assert!(!check_line(
            &surface,
            &grid,
            on - dir * 5.0,
            dir,
            &mut tally
        ));
    }
    assert_eq!(tally.with_hits, tally.lines, "{tally:?}");

    let foreign = LineSurfaceSeedGrid::for_surface(&flat(place), 20);
    let far_line = LineQuery {
        origin: Point3::new(0.0, 0.0, 1e3),
        direction: Vec3::new(1.0, 0.0, 0.0),
        dir_len_sq: 1.0,
    };
    assert!(!subdivision::line_misses_surface(
        &surface,
        &foreign.hull,
        far_line
    ));
    assert!(subdivision::line_misses_surface(
        &surface, &grid.hull, far_line
    ));
}

/// Solve one line both ways on `surface` (11 seed samples) and require hits
/// and no certificate: the review's reproductions of a certificate that
/// dropped real hits.
fn assert_hits_kept(surface: &NurbsSurface, origin: Point3, dir: Vec3) {
    let grid = LineSurfaceSeedGrid::for_surface(surface, 11);
    let mut tally = Tally::default();
    assert!(!check_line(surface, &grid, origin, dir, &mut tally));
    assert_eq!(tally.with_hits, 1, "{tally:?}");
}

/// A degree-(1, 1) strip of rows each duplicated across `v`.
fn ruled_rows(knots_u: Vec<f64>, rows: &[Point3]) -> NurbsSurface {
    NurbsSurface::new(
        1,
        1,
        knots_u,
        vec![0.0, 0.0, 1.0, 1.0],
        rows.iter().map(|&p| vec![p, p]).collect(),
        vec![vec![1.0; 2]; rows.len()],
    )
    .unwrap()
}

/// Near `f64::MAX` the slab test's `lo − o` overflowed to `−∞` and dropped
/// the block holding the hit (review of #2160, finding 1).
#[test]
fn slab_overflow_near_max_declines() {
    let b = 221.0 / 128.0 * 2.0_f64.powi(1023);
    let a = 63.0 / 32.0 * 2.0_f64.powi(1023);
    let mut rows = vec![Point3::new(-b, -b / 4.0, 0.0)];
    rows.extend([Point3::new(-b, -b / 4.0, 1e300); 4]);
    rows.push(Point3::new(a, a, 1e300));
    let surface = ruled_rows(vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 5.0], &rows);
    assert_hits_kept(
        &surface,
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(17.0 / 16.0, 17.0 / 64.0, 0.0),
    );
}

/// The same scale: a plane distance overflowed to `−∞` and its sign test
/// cleared the span holding the hit (review of #2160, finding 2).
#[test]
fn plane_distance_overflow_near_max_declines() {
    let b = 221.0 / 128.0 * 2.0_f64.powi(1023);
    let a = 63.0 / 32.0 * 2.0_f64.powi(1023);
    let surface = ruled_rows(
        vec![0.0, 0.0, 1.0, 1.0],
        &[Point3::new(-b, -b / 4.0, 0.0), Point3::new(a, a, 1e300)],
    );
    assert_hits_kept(
        &surface,
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(17.0 / 16.0, 17.0 / 64.0, 0.0),
    );
}

/// The constructor accepts a knot a few ulps below its predecessor; the
/// basis then turns negative and the surface leaves its control hull
/// (review of #2160, finding 3).
#[test]
fn decreasing_knots_decline() {
    let delta = 2.0_f64.powi(-51);
    let row = |y: f64, z: f64| vec![Point3::new(0.0, y, z), Point3::new(1.0, y, z)];
    let surface = NurbsSurface::new(
        2,
        1,
        vec![0.0, delta / 2.0, 0.0, delta, delta, delta],
        vec![0.0, 0.0, 1.0, 1.0],
        vec![row(0.0, 0.0), row(0.0, 1.0), row(1.0, 1.0)],
        vec![vec![1.0; 2]; 3],
    )
    .unwrap();
    assert!(surface.evaluate(0.0, 0.5).z() < -0.5);
    assert_hits_kept(
        &surface,
        Point3::new(0.0, 0.0, -1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
}

/// Deserialization skips the constructor's weight check; a negative weight
/// takes the surface out of its control hull (review of #2160, finding 4).
#[cfg(feature = "serde")]
#[test]
fn deserialized_negative_weights_decline() {
    let row = |z: f64| vec![Point3::new(0.0, 0.0, z), Point3::new(1.0, 0.0, z)];
    let valid = NurbsSurface::new(
        2,
        1,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        vec![row(0.0), row(1.0), row(0.0)],
        vec![vec![1.0; 2], vec![0.5; 2], vec![1.0; 2]],
    )
    .unwrap();
    let mut json = serde_json::to_value(&valid).unwrap();
    json["weights"] = serde_json::json!([[1.0, 1.0], [-0.5, -0.5], [1.0, 1.0]]);
    let surface: NurbsSurface = serde_json::from_value(json).unwrap();
    assert!(surface.evaluate(0.5, 0.5).z() < -0.5);
    assert_hits_kept(
        &surface,
        Point3::new(0.0, 0.0, -1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
}

/// The per-call range check: an origin or a direction too large for the
/// certificate's arithmetic declines, on an ordinary patch far from the line.
#[test]
fn out_of_range_lines_decline() {
    let place = Placement {
        scale: 1.0,
        offset: Vec3::new(0.0, 0.0, 0.0),
    };
    let surface = flat(place);
    let grid = LineSurfaceSeedGrid::for_surface(&surface, 20);
    let query = |origin: Point3, direction: Vec3| LineQuery {
        origin,
        direction,
        dir_len_sq: direction.dot(direction),
    };
    let miss = |origin, direction| {
        subdivision::line_misses_surface(&surface, &grid.hull, query(origin, direction))
    };
    let above = Point3::new(0.5, 0.5, 10.0);
    assert!(miss(above, Vec3::new(1.0, 0.0, 0.0)));
    assert!(!miss(above, Vec3::new(2.0_f64.powi(251), 0.0, 0.0)));
    assert!(!miss(
        Point3::new(0.5, 2.0_f64.powi(501), 10.0),
        Vec3::new(0.0, 1.0, 0.0)
    ));
    assert!(!miss(
        Point3::new(f64::NAN, 0.5, 10.0),
        Vec3::new(1.0, 0.0, 0.0)
    ));
}
