//! Differential oracle for grid key enumeration, membership and chain ordering.

use super::*;
use crate::det_hash::DetHashMap;

struct LegacyGrid {
    width: f64,
    cells: DetHashMap<(i64, i64, i64), Vec<usize>>,
}

impl LegacyGrid {
    /// Build the grid, skipping points with a non-finite coordinate (they
    /// never connect, exactly as in the all-pairs comparison).
    fn build(points: &[IntersectionPoint], width: f64) -> Self {
        let mut cells: DetHashMap<(i64, i64, i64), Vec<usize>> = DetHashMap::default();
        for (i, p) in points.iter().enumerate() {
            if let Some(key) = cell_key(p.point, width) {
                cells.entry(key).or_default().push(i);
            }
        }
        Self { width, cells }
    }

    /// The cell holding a bare position, if finite.
    fn cell_of_point(&self, p: Point3) -> Option<(i64, i64, i64)> {
        cell_key(p, self.width)
    }

    /// Members of a cell in ascending index order, if the cell is occupied.
    fn members_of(&self, key: (i64, i64, i64)) -> Option<&[usize]> {
        self.cells.get(&key).map(Vec::as_slice)
    }

    /// The 27 cells around `home`, skipping key arithmetic overflow
    /// (saturating indices already share their cell, so nothing is lost).
    /// Returns the filled prefix; overflow-deduplicated slots are omitted so
    /// no pair is ever tested twice.
    fn neighborhood(home: (i64, i64, i64)) -> ([(i64, i64, i64); 27], usize) {
        let mut keys = [(0i64, 0i64, 0i64); 27];
        let mut count = 0;
        for dx in -1i64..=1 {
            for dy in -1i64..=1 {
                for dz in -1i64..=1 {
                    let key = (
                        home.0.checked_add(dx).unwrap_or(home.0),
                        home.1.checked_add(dy).unwrap_or(home.1),
                        home.2.checked_add(dz).unwrap_or(home.2),
                    );
                    // Deduplicate the saturated fallback so pairs are tested once.
                    if !keys[..count].contains(&key) {
                        keys[count] = key;
                        count += 1;
                    }
                }
            }
        }
        (keys, count)
    }
}

fn legacy_adjacency(
    points: &[IntersectionPoint],
    threshold: f64,
    width: f64,
    n: usize,
) -> Vec<Vec<usize>> {
    let grid = LegacyGrid::build(points, width);

    // Build adjacency through the grid: for each point, test the points in
    // its 27-cell neighborhood with the same distance expression the
    // all-pairs scan used. A within-threshold pair is at most one true cell
    // apart per axis (crossing two exact-width boundaries needs twice the
    // width, which exceeds the threshold), so the neighborhood always
    // contains it. Per-list sorting restores index order for discovery.
    let threshold_sq = threshold * threshold;
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n];
    for (i, p) in points.iter().enumerate() {
        let Some(home) = grid.cell_of_point(p.point) else {
            continue; // Non-finite coordinate: isolated, as in the scan.
        };
        let (keys, count) = LegacyGrid::neighborhood(home);
        for key in keys.iter().take(count) {
            let Some(members) = grid.members_of(*key) else {
                continue;
            };
            for &j in members {
                if j <= i {
                    continue;
                }
                let d = p.point - points[j].point;
                if d.x().mul_add(d.x(), d.y().mul_add(d.y(), d.z() * d.z())) < threshold_sq {
                    adj[i].push(j);
                    adj[j].push(i);
                }
            }
        }
    }
    for list in &mut adj {
        // hot: 4,096+ calls in one criterion --test + native perf pass.
        #[allow(clippy::disallowed_methods)]
        list.sort_unstable();
    }

    adj
}

fn sample(x: f64, y: f64, z: f64, index: u32) -> IntersectionPoint {
    IntersectionPoint {
        point: Point3::new(x, y, z),
        param1: (f64::from(index), -0.0),
        param2: (
            f64::from_bits(0x7ff8_0000_0000_0000 + u64::from(index)),
            0.0,
        ),
    }
}

fn bits(p: &IntersectionPoint) -> [u64; 7] {
    [
        p.point.x(),
        p.point.y(),
        p.point.z(),
        p.param1.0,
        p.param1.1,
        p.param2.0,
        p.param2.1,
    ]
    .map(f64::to_bits)
}

#[test]
fn neighborhood_matches_legacy_at_every_saturated_axis_combination() {
    let axes = [i64::MIN, i64::MIN + 1, -1, 0, 1, i64::MAX - 1, i64::MAX];
    for x in axes {
        for y in axes {
            for z in axes {
                let home = (x, y, z);
                let (old, old_len) = LegacyGrid::neighborhood(home);
                let (new, new_len) = ChainGrid::neighborhood(home);
                assert_eq!(new[..new_len], old[..old_len]);
            }
        }
    }
}

#[test]
fn chains_match_legacy_grid_on_lines_ties_nonfinite_and_saturated_cells() {
    let cases = [
        (2048, 1.1, 2.0, 0),
        (512, 1.1, 2.0, 1),
        (256, -1.1, 2.0, 2),
        (256, 0.25, 0.25, 3),
    ];
    for (n, threshold, width, case) in cases {
        let points: Vec<_> = (0..n)
            .map(|i| {
                let shift = f64::from((i * 541) % n);
                let (x, y, z) = match case {
                    0 => (f64::from(i), 0.0, -0.0),
                    1 => (shift - 256.0, 0.0, 0.0),
                    2 => (shift % 12.0, (shift / 12.0).floor() % 4.0, 0.0),
                    _ => match i % 7 {
                        0 => (f64::MAX, shift / 64.0, 0.0),
                        1 => (-f64::MAX, shift / 64.0, 0.0),
                        2 => (f64::NAN, shift, 0.0),
                        3 => (shift, f64::INFINITY, 0.0),
                        _ => (shift / 64.0, 0.0, 0.0),
                    },
                };
                sample(x, y, z, i)
            })
            .collect();
        let old_grid = LegacyGrid::build(&points, width);
        let new_grid = ChainGrid::build(&points, width);
        assert_eq!(old_grid.cells.len(), new_grid.cells.len());
        for (&key, members) in &old_grid.cells {
            assert_eq!(new_grid.members_of(key), Some(members.as_slice()));
        }
        let old = chain_from_adjacency(
            &points,
            &legacy_adjacency(&points, threshold, width, points.len()),
            Some(&new_grid),
        );
        let new = chain_intersection_points(&points, threshold);
        let fingerprints = |chains: Vec<Vec<IntersectionPoint>>| {
            chains
                .iter()
                .map(|c| c.iter().map(bits).collect::<Vec<_>>())
                .collect::<Vec<_>>()
        };
        assert_eq!(fingerprints(new), fingerprints(old), "case {case}");
    }
}

/// The all-pairs scan path (the verbatim pre-grid adjacency and the linear
/// nearest-point walk), as `chain_intersection_points` runs it below the
/// grid threshold.
fn scan_chains(points: &[IntersectionPoint], threshold: f64) -> Vec<Vec<IntersectionPoint>> {
    let n = points.len();
    let threshold_sq = threshold * threshold;
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n];
    for i in 0..n {
        for j in (i + 1)..n {
            let d = points[i].point - points[j].point;
            if d.x().mul_add(d.x(), d.y().mul_add(d.y(), d.z() * d.z())) < threshold_sq {
                adj[i].push(j);
                adj[j].push(i);
            }
        }
    }
    chain_from_adjacency(points, &adj, None)
}

/// The grid threshold moved from 256 to 48 points: every size it now
/// sends to the grid gives the scan path's chains bit for bit, on random
/// clouds, tight clusters, exact duplicates (distance ties), lattices whose
/// spacing equals the threshold, and three scales.
#[test]
fn grid_chains_match_the_scan_path_from_the_threshold_up() {
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    let mut next = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        #[allow(clippy::cast_precision_loss)]
        let unit = (state >> 11) as f64 / (1u64 << 53) as f64;
        unit
    };
    let mut cases = 0;
    for n in [48, 49, 64, 100, 177, 255] {
        // These sizes took the scan path before the threshold moved: each
        // must now take the grid path, or the comparison is the scan against
        // itself.
        assert!(
            n >= GRID_THRESHOLD,
            "{n} points no longer reach the grid path"
        );
        for scale in [1e-3, 1.0, 1e4] {
            for family in 0..4 {
                let points: Vec<_> = (0..n)
                    .map(|i| {
                        #[allow(clippy::cast_possible_truncation)]
                        let index = i as u32;
                        let (x, y, z) = match family {
                            // A random cloud.
                            0 => (next() * 10.0, next() * 10.0, next() * 10.0),
                            // Tight clusters around a few centres.
                            1 => {
                                let c = f64::from(index % 5) * 3.0;
                                (c + next() * 0.4, next() * 0.4, c - next() * 0.4)
                            }
                            // Exact duplicates: distance ties everywhere.
                            2 => (f64::from(index % 7), f64::from(index % 3), 0.0),
                            // A lattice spaced exactly one threshold apart.
                            _ => (
                                f64::from(index % 9),
                                f64::from((index / 9) % 9),
                                f64::from(index / 81),
                            ),
                        };
                        sample(x * scale, y * scale, z * scale, index)
                    })
                    .collect();
                for threshold in [0.5, 1.0, 1.7] {
                    let threshold = threshold * scale;
                    let fingerprints = |chains: Vec<Vec<IntersectionPoint>>| {
                        chains
                            .iter()
                            .map(|c| c.iter().map(bits).collect::<Vec<_>>())
                            .collect::<Vec<_>>()
                    };
                    assert_eq!(
                        fingerprints(chain_intersection_points(&points, threshold)),
                        fingerprints(scan_chains(&points, threshold)),
                        "n {n}, scale {scale}, family {family}, threshold {threshold}"
                    );
                    cases += 1;
                }
            }
        }
    }
    assert!(cases >= 200, "{cases}");
}

/// A 48-point branched chain whose walk ends with one jump 34 cells away
/// (review of #2192): the rings stop at a few scans' work and the scan
/// answers, instead of sweeping the whole `RING_CAP` cube (274,625 cells):
/// no step spends more than its budget.
#[test]
fn a_far_jump_in_a_small_component_hands_over_to_the_scan() {
    let mut points = vec![sample(0.0, 1.6, 0.0, 0), sample(0.0, 0.0, 0.0, 1)];
    for k in 1..=45 {
        points.push(sample(1.5 * f64::from(k), 0.0, 0.0, k + 1));
    }
    points.push(sample(-1.75, 0.0, 0.0, 47));
    assert_eq!(points.len(), 48);
    assert!(points.len() >= GRID_THRESHOLD);
    RING_CELLS_VISITED.with(|c| c.set(0));
    let chains = chain_intersection_points(&points, 1.9);
    let visited = RING_CELLS_VISITED.with(std::cell::Cell::get);
    let fingerprints = |chains: Vec<Vec<IntersectionPoint>>| {
        chains
            .iter()
            .map(|c| c.iter().map(bits).collect::<Vec<_>>())
            .collect::<Vec<_>>()
    };
    assert_eq!(
        fingerprints(chains),
        fingerprints(scan_chains(&points, 1.9))
    );
    // No step builds more rings than four scans of the component would cost.
    assert!(
        visited <= 4 * points.len(),
        "ring cells visited in one step: {visited}"
    );
}
