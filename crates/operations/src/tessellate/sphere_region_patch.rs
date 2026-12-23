//! Fill for a trimmed sphere face with any number of boundary loops, charted
//! from a point of the sphere the face does not hold.
//!
//! The constrained `(u, v)` mesher takes no sphere face with inner wires, and
//! the independent mesh it falls back to ignores them. Nor could that chart
//! bound every such face: a loop that winds the polar axis unwraps to an open
//! curve, a face that holds a pole need not lie inside any of its loops there,
//! and which wire is stored as the outer one is a matter of convention.
//!
//! Every trimmed sphere face misses some of the sphere, though. Projecting
//! stereographically from a point it misses maps the closed face one to one
//! onto a bounded planar region with holes, whatever the frame. The stored
//! wires keep the face on their left as seen against the carrier's outward
//! normal, inner wires too, so a point is off the face exactly when some loop
//! runs counter-clockwise in the chart projected from it; with one such loop,
//! that loop is the region's outer polygon and the others are its holes.
//!
//! All loops are constrained with the shared edge-pool vertices verbatim, and
//! only face-local interior points are added, on rings about the point
//! opposite the projection point. Those are evenly spaced on the sphere
//! however far out in the chart they lie, so a face that covers all but a
//! small hole costs no more points than its area calls for. The result is
//! kept only when its triangles use every boundary segment once in the wire's
//! direction and every other edge once each way, all face outward, and cover
//! the solid angle the loops themselves bound.

use remus_math::compact_sort::CompactSort;
use remus_math::det_hash::{DetHashMap, DetHashSet};
use remus_math::surfaces::SphericalSurface;
use remus_math::vec::{Point2, Point3, Vec3};

use super::edge_sampling::segments_for_chord_deviation_a;
use super::nonplanar::{MAX_INTERIOR_GRID_POINTS, point_in_polygon_2d};
use super::sphere_pole_patch::{PoleChart, triangulate_charted_loops};
use super::{PointMergeMap, TriangleMesh};

/// A boundary sample or chord this close to the polar axis (in radians, or in
/// the sweep of its azimuth) has no reliable azimuth.
const AXIS_CLEARANCE: f64 = 1e-6;

/// The projection point must stay this far (radians) from every loop. Nearer,
/// the chart stretches the loop beside it without bound.
const MIN_CLEARANCE: f64 = 1e-6;

/// Projection points tried, clearest first, before the face is declined. A
/// loop passing close to another can chart to crossing chords from one point
/// and to clear ones from the next.
const MAX_PROJECTIONS: usize = 6;

/// Segments of one loop beside which projection points are looked for.
const PROBES_PER_LOOP: usize = 8;

/// Most projection points considered for one face.
const MAX_CANDIDATES: usize = 512;

/// Interior points nearer a boundary chord than this fraction of the ring
/// spacing are left out: they would squash a triangle onto the chord.
const CLEARANCE_FRACTION: f64 = 0.35;

/// Solid angle past which a face is clearly more than a hemisphere: one whose
/// loop samples a great circle bounds a hemisphere give or take rounding.
const WIDE_SIDE: f64 = 1.01 * std::f64::consts::TAU;

/// Whether the face left of a single loop holds a pole of the stored frame,
/// so that the `(u, v)` chart cannot bound it: the loop winds the axis, or it
/// parts neither pole from the face. `None` when the loop meets the axis.
pub(super) fn holds_a_pole(
    sphere: &SphericalSurface,
    boundary: &[u32],
    positions: &[Point3],
) -> Option<bool> {
    let directions = loop_directions(sphere, &[boundary], positions)?;
    let axis = sphere.z_axis();
    let e1 = sphere.x_axis();
    let e2 = axis.cross(e1);
    let mut turn = 0.0;
    for (a, b) in segments(&directions[0]) {
        let (ax, ay) = (a.dot(e1), a.dot(e2));
        let (bx, by) = (b.dot(e1), b.dot(e2));
        if ax.hypot(ay) <= AXIS_CLEARANCE {
            return None;
        }
        let step = ax.mul_add(by, -(ay * bx)).atan2(ax.mul_add(bx, ay * by));
        if step.abs() >= std::f64::consts::PI - AXIS_CLEARANCE {
            return None;
        }
        turn += step;
    }
    // A loop that winds parts the poles; one that does not has both on the
    // same side, and one of them speaks for both.
    Some(
        turn.abs() > std::f64::consts::PI
            || matches!(
                outer_loop(&chart_loops(&PoleChart::new(-axis, e1), &directions)?),
                Outer::None
            ),
    )
}

/// Whether the face left of a single loop is clearly more than a hemisphere.
pub(super) fn bounds_wide_side(
    sphere: &SphericalSurface,
    boundary: &[u32],
    positions: &[Point3],
) -> bool {
    let Some(directions) = loop_directions(sphere, &[boundary], positions) else {
        return false;
    };
    let ring = &directions[0];
    // Seen from the loop's own middle; from its axis where it has none (a
    // great circle).
    let zero = Vec3::new(0.0, 0.0, 0.0);
    let middle = ring.iter().fold(zero, |sum, &d| sum + d);
    #[allow(clippy::cast_precision_loss)]
    let from = if middle.length() > 0.1 * ring.len() as f64 {
        middle
    } else {
        segments(ring).fold(zero, |sum, (a, b)| sum + a.cross(b))
    };
    let Ok(from) = from.normalize() else {
        return false;
    };
    let angle: f64 = segments(ring).map(|(a, b)| solid_angle(from, a, b)).sum();
    // A loop that runs out and back along itself bounds nothing, not all.
    let whole = 2.0 * std::f64::consts::TAU;
    (WIDE_SIDE..whole - 1e-12).contains(&angle.rem_euclid(whole))
}

/// Fill a sphere face from its boundary loops.
///
/// Each loop holds ordered global vertex ids (no closing duplicate) in the
/// stored traversal of its wire. Triangles are wound along the carrier's
/// outward normal; the caller flips them for a reversed face.
///
/// Returns `false`, with the mesh and the merge map as they were, when no
/// point clear of every loop lies off the face, or the triangulation from none
/// of the points tried passes the checks above.
pub(super) fn fill_sphere_region_patch(
    sphere: &SphericalSurface,
    loops: &[Vec<u32>],
    deflection: f64,
    angular_tol: f64,
    merged: &mut TriangleMesh,
    point_to_global: &mut PointMergeMap,
) -> bool {
    #[cfg(test)]
    if !test_hooks::enter() {
        return false;
    }
    let radius = sphere.radius();
    if !radius.is_finite() || radius <= 0.0 {
        return false;
    }
    let Some(directions) = loop_directions(sphere, loops, &merged.positions) else {
        return false;
    };
    let halves =
        segments_for_chord_deviation_a(radius, std::f64::consts::PI, deflection, angular_tol, true)
            .max(2);
    // A cell of a `spacing` square lattice has its corners half the target
    // angle from its middle, so no interior triangle sags past the target.
    #[allow(clippy::cast_precision_loss)]
    let spacing = std::f64::consts::PI / halves as f64 * std::f64::consts::FRAC_1_SQRT_2;
    if !spacing.is_finite() || spacing <= 0.0 {
        return false;
    }

    let saved = (
        merged.positions.len(),
        merged.normals.len(),
        merged.indices.len(),
    );
    for from in projection_points(&directions) {
        if fill_from(
            sphere,
            loops,
            &directions,
            from,
            spacing,
            merged,
            point_to_global,
        ) {
            return true;
        }
        if merged.positions.len() > saved.0 {
            merged.positions.truncate(saved.0);
            merged.normals.truncate(saved.1);
            #[allow(clippy::cast_possible_truncation)]
            point_to_global.retain(|_, gid| *gid < saved.0 as u32);
        }
        merged.indices.truncate(saved.2);
    }
    false
}

/// One attempt of [`fill_sphere_region_patch`], projecting from `from`.
fn fill_from(
    sphere: &SphericalSurface,
    loops: &[Vec<u32>],
    directions: &[Vec<Vec3>],
    from: Vec3,
    spacing: f64,
    merged: &mut TriangleMesh,
    point_to_global: &mut PointMergeMap,
) -> bool {
    let Some(chart) = chart_from(from) else {
        return false;
    };
    let Some(mut charted) = chart_loops(&chart, directions) else {
        return false;
    };
    let Outer::One(outer) = outer_loop(&charted) else {
        return false;
    };
    let Some(interior) = ring_points(&chart, directions, &charted, spacing) else {
        return false;
    };
    let (mut low, mut high) = (Point2::new(0.0, 0.0), Point2::new(0.0, 0.0));
    for p in charted.iter().flatten() {
        low = Point2::new(low.x().min(p.x()), low.y().min(p.y()));
        high = Point2::new(high.x().max(p.x()), high.y().max(p.y()));
    }
    let mut input = vec![(std::mem::take(&mut charted[outer]), loops[outer].as_slice())];
    input.extend(
        charted
            .into_iter()
            .zip(loops)
            .enumerate()
            .filter(|&(i, _)| i != outer)
            .map(|(_, (points, ids))| (points, ids.as_slice())),
    );
    let Some(region) = triangulate_charted_loops(&input, &interior, (low, high)) else {
        return false;
    };
    let first = merged.indices.len();
    region.emit(
        &chart,
        sphere.center(),
        sphere.radius(),
        merged,
        point_to_global,
    );
    covers_region(
        sphere.center(),
        -from,
        loops,
        &merged.positions,
        &merged.indices[first..],
    )
}

/// The chart projected from the unit direction `from`.
fn chart_from(from: Vec3) -> Option<PoleChart> {
    let pole = -from;
    let least = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ]
    .into_iter()
    .min_by(|a, b| a.dot(pole).abs().total_cmp(&b.dot(pole).abs()))?;
    Some(PoleChart::new(pole, pole.cross(least).normalize().ok()?))
}

/// Unit directions of every loop's samples from the sphere's centre, or
/// `None` when a loop has fewer than three samples or one at the centre.
fn loop_directions<L: AsRef<[u32]>>(
    sphere: &SphericalSurface,
    loops: &[L],
    positions: &[Point3],
) -> Option<Vec<Vec<Vec3>>> {
    loops
        .iter()
        .map(|ids| {
            let ids = ids.as_ref();
            if ids.len() < 3 {
                return None;
            }
            ids.iter()
                .map(|&gid| {
                    let offset = *positions.get(gid as usize)? - sphere.center();
                    offset.normalize().ok()
                })
                .collect()
        })
        .collect()
}

/// A loop's segments, the closing one included.
fn segments<T: Copy>(ring: &[T]) -> impl Iterator<Item = (T, T)> + '_ {
    ring.iter()
        .zip(ring.iter().cycle().skip(1))
        .map(|(&a, &b)| (a, b))
}

fn chart_loops(chart: &PoleChart, directions: &[Vec<Vec3>]) -> Option<Vec<Vec<Point2>>> {
    directions
        .iter()
        .map(|ring| {
            ring.iter()
                .map(|&d| chart.project_near_infinity(d))
                .collect()
        })
        .collect()
}

/// The loops that run counter-clockwise in a chart: those with its projection
/// point on their right, off the face.
enum Outer {
    /// The projection point is on the face.
    None,
    One(usize),
    /// No region lies left of every loop, as seen from here.
    Several,
}

fn outer_loop(charted: &[Vec<Point2>]) -> Outer {
    let mut outer = Outer::None;
    for (i, ring) in charted.iter().enumerate() {
        // About the loop's own first sample, so a small loop far out in the
        // chart keeps its digits.
        let base = ring[0];
        let twice_area: f64 = segments(ring)
            .map(|(a, b)| {
                let (a, b) = (a - base, b - base);
                a.x().mul_add(b.y(), -(a.y() * b.x()))
            })
            .sum();
        if twice_area > 0.0 {
            match outer {
                Outer::None => outer = Outer::One(i),
                Outer::One(_) | Outer::Several => return Outer::Several,
            }
        }
    }
    outer
}

/// Points off the face to project from, clearest of the loops first.
///
/// Looked for on the right of every loop: at its middle, opposite it, and at
/// halving distances beside its segments. The loops' own sides are read again
/// in each point's chart, so a candidate that landed on the face is dropped.
fn projection_points(directions: &[Vec<Vec3>]) -> Vec<Vec3> {
    let mut candidates: Vec<Vec3> = Vec::new();
    let probes = (MAX_CANDIDATES / directions.len().max(1)).clamp(1, PROBES_PER_LOOP);
    for ring in directions {
        let area = segments(ring).fold(Vec3::new(0.0, 0.0, 0.0), |sum, (a, b)| sum + a.cross(b));
        if let Ok(left) = area.normalize() {
            candidates.push(-left);
        }
        let extent = ring
            .iter()
            .map(|&d| (d - ring[0]).length())
            .fold(0.0, f64::max);
        for k in 0..probes {
            let i = k * ring.len() / probes;
            let (a, b) = (ring[i], ring[(i + 1) % ring.len()]);
            let (Ok(middle), Ok(left)) = ((a + b).normalize(), a.cross(b).normalize()) else {
                continue;
            };
            for halving in [0.5, 0.25, 0.125, 0.03125] {
                if let Ok(point) = (middle - left * (extent * halving)).normalize() {
                    candidates.push(point);
                }
            }
        }
        if candidates.len() >= MAX_CANDIDATES {
            break;
        }
    }
    let mut clear: Vec<(f64, Vec3)> = candidates
        .into_iter()
        .filter_map(|point| {
            let clearance = directions
                .iter()
                .flat_map(|ring| segments(ring))
                .map(|(a, b)| distance_to_chord(point, a, b))
                .fold(f64::INFINITY, f64::min);
            (clearance >= MIN_CLEARANCE).then_some((clearance, point))
        })
        .collect();
    clear.compact_sort_by(|a, b| b.0.total_cmp(&a.0));
    clear
        .into_iter()
        .map(|(_, point)| point)
        .filter(|&point| {
            chart_from(point)
                .and_then(|chart| chart_loops(&chart, directions))
                .is_some_and(|charted| matches!(outer_loop(&charted), Outer::One(_)))
        })
        .take(MAX_PROJECTIONS)
        .collect()
}

/// Distance of a unit direction from the great-circle arc `ab`, read as the
/// chord to the arc's point over the nearest point of `ab`'s own chord.
fn distance_to_chord(p: Vec3, a: Vec3, b: Vec3) -> f64 {
    let along = b - a;
    let length_sq = along.length_squared();
    let t = if length_sq > 0.0 {
        ((p - a).dot(along) / length_sq).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let nearest = a + along * t;
    (p - nearest.normalize().unwrap_or(nearest)).length()
}

/// A ring's crossing with a boundary chord: its azimuth, and whether the face
/// begins there (going counter-clockwise) or ends.
type Crossing = (f64, bool);

/// Face-local points on rings about the chart's pole, `spacing` apart along
/// the sphere in both directions, inside the charted face and clear of its
/// boundary. `None` past the work limit.
fn ring_points(
    chart: &PoleChart,
    directions: &[Vec<Vec3>],
    charted: &[Vec<Point2>],
    spacing: f64,
) -> Option<Vec<Point2>> {
    // The rings' chart radii are `tan(theta / 2)` of their polar angles.
    let ring_radius = |k: usize| {
        #[allow(clippy::cast_precision_loss)]
        let theta = spacing * k as f64;
        (0.5 * theta).tan()
    };
    let farthest = charted
        .iter()
        .flatten()
        .map(|p| p.x().hypot(p.y()))
        .fold(0.0, f64::max);
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let ring_count = (2.0 * farthest.atan() / spacing).floor() as usize + 1;
    if ring_count > MAX_INTERIOR_GRID_POINTS {
        return None;
    }

    // Each chord is split where it comes nearest the pole, so each half runs
    // one way through the rings it spans; half-open spans count a ring
    // through a shared vertex once.
    let mut crossings: Vec<Vec<Crossing>> = vec![Vec::new(); ring_count];
    let mut total = 0_usize;
    let mut cross = |a: Point2, b: Point2, ra: f64, rb: f64| -> Option<()> {
        let outward = ra < rb;
        let (lo, hi) = if outward { (ra, rb) } else { (rb, ra) };
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let ring_at = |r: f64| (2.0 * r.atan() / spacing).floor().max(0.0) as usize;
        let along = b - a;
        let from_pole = a - Point2::new(0.0, 0.0);
        let (ab, bb) = (from_pole.dot(along), along.dot(along));
        for k in ring_at(lo).saturating_sub(1)..=ring_at(hi) + 1 {
            let radius = ring_radius(k);
            if k == 0 || k >= ring_count || !(lo <= radius && radius < hi) {
                continue;
            }
            // `|a + t (b - a)| = radius` on a half with no turning point: the
            // root on the outward branch when `|.|` grows along it.
            let root = ab
                .mul_add(ab, -(bb * radius.mul_add(-radius, ra * ra)))
                .max(0.0)
                .sqrt();
            let t = if outward { root - ab } else { -root - ab } / bb;
            let p = a + along * t.clamp(0.0, 1.0);
            total += 1;
            if total > MAX_INTERIOR_GRID_POINTS {
                return None;
            }
            // The face is on the chord's left: past it going counter-clockwise
            // where the chord runs outward.
            crossings[k].push((p.y().atan2(p.x()), outward));
        }
        Some(())
    };
    for ring in charted {
        for (a, b) in segments(ring) {
            let along = b - a;
            let length_sq = along.dot(along);
            let (ra, rb) = (a.x().hypot(a.y()), b.x().hypot(b.y()));
            let t = -(a - Point2::new(0.0, 0.0)).dot(along) / length_sq;
            if t > 0.0 && t < 1.0 {
                let foot = a + along * t;
                let rf = foot.x().hypot(foot.y()).min(ra).min(rb);
                cross(a, foot, ra, rf)?;
                cross(foot, b, rf, rb)?;
            } else if length_sq > 0.0 {
                cross(a, b, ra, rb)?;
            }
        }
    }

    let near = NearChords::new(directions, spacing, CLEARANCE_FRACTION * spacing);
    let mut points = Vec::new();
    let mut add = |x: f64, y: f64| -> Option<()> {
        let point = Point2::new(x, y);
        if !near.holds(chart.direction(point)) {
            if points.len() >= MAX_INTERIOR_GRID_POINTS {
                return None;
            }
            points.push(point);
        }
        Some(())
    };
    let polygons: Vec<Vec<(f64, f64)>> = charted
        .iter()
        .map(|ring| ring.iter().map(|p| (p.x(), p.y())).collect())
        .collect();
    let on_face = |p: Point2| {
        // Holes run clockwise, so the even-odd count over all loops reads
        // the region between them.
        polygons
            .iter()
            .filter(|ring| point_in_polygon_2d(ring, p))
            .count()
            % 2
            == 1
    };
    if on_face(Point2::new(0.0, 0.0)) {
        add(0.0, 0.0)?;
    }
    for (k, found) in crossings.iter_mut().enumerate().skip(1) {
        let radius = ring_radius(k);
        #[allow(clippy::cast_precision_loss)]
        let circumference = std::f64::consts::TAU * (spacing * k as f64).sin();
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let count = (circumference / spacing).ceil().max(3.0) as usize;
        #[allow(clippy::cast_precision_loss)]
        let step = std::f64::consts::TAU / count as f64;
        // Every other ring half a step on, for near-equilateral triangles.
        let shift = if k % 2 == 1 { 0.5 } else { 0.0 };
        let mut fill = |from: f64, to: f64| -> Option<()> {
            #[allow(clippy::cast_possible_truncation)]
            let (first, last) = (
                (from / step - shift).ceil() as i64,
                (to / step - shift).floor() as i64,
            );
            for i in first..=last {
                #[allow(clippy::cast_precision_loss)]
                let (sin, cos) = ((i as f64 + shift) * step).sin_cos();
                add(radius * cos, radius * sin)?;
            }
            Some(())
        };
        if found.is_empty() {
            if on_face(Point2::new(radius, 0.0)) {
                fill(0.0, step.mul_add(-0.5, std::f64::consts::TAU))?;
            }
            continue;
        }
        found.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
        for i in 0..found.len() {
            let (from, enters) = found[i];
            let (mut to, enters_next) = found[(i + 1) % found.len()];
            if i + 1 == found.len() {
                to += std::f64::consts::TAU;
            }
            if enters && !enters_next {
                fill(from, to)?;
            }
        }
    }
    Some(points)
}

/// The boundary chords near a direction, looked up in a grid of cells one
/// ring spacing wide.
struct NearChords {
    chords: Vec<(Vec3, Vec3)>,
    cells: DetHashMap<[i64; 3], Vec<u32>>,
    cell: f64,
    clearance: f64,
}

impl NearChords {
    fn new(directions: &[Vec<Vec3>], cell: f64, clearance: f64) -> Self {
        let chords: Vec<(Vec3, Vec3)> = directions.iter().flat_map(|ring| segments(ring)).collect();
        let mut near = Self {
            chords,
            cells: DetHashMap::default(),
            cell,
            clearance,
        };
        for (i, &(a, b)) in near.chords.iter().enumerate() {
            // The arc bulges off its chord by less than the squared chord.
            let pad = clearance + 0.25 * (b - a).length_squared();
            let low = near.key(
                Vec3::new(a.x().min(b.x()), a.y().min(b.y()), a.z().min(b.z()))
                    - Vec3::new(pad, pad, pad),
            );
            let high = near.key(
                Vec3::new(a.x().max(b.x()), a.y().max(b.y()), a.z().max(b.z()))
                    + Vec3::new(pad, pad, pad),
            );
            for x in low[0]..=high[0] {
                for y in low[1]..=high[1] {
                    for z in low[2]..=high[2] {
                        #[allow(clippy::cast_possible_truncation)]
                        near.cells.entry([x, y, z]).or_default().push(i as u32);
                    }
                }
            }
        }
        near
    }

    fn key(&self, d: Vec3) -> [i64; 3] {
        #[allow(clippy::cast_possible_truncation)]
        [d.x(), d.y(), d.z()].map(|c| (c / self.cell).floor() as i64)
    }

    /// Whether `d` lies within the clearance of a chord.
    fn holds(&self, d: Vec3) -> bool {
        self.cells.get(&self.key(d)).is_some_and(|chords| {
            chords.iter().any(|&i| {
                let (a, b) = self.chords[i as usize];
                distance_to_chord(d, a, b) < self.clearance
            })
        })
    }
}

/// Whether `triangles` cover the region left of every loop exactly once: each
/// boundary segment used once, in the loop's direction, every other edge once
/// each way, every triangle facing out from `center`, and their solid angles
/// adding up to the one the loops bound as seen from `inside`, the direction
/// opposite the point the region was projected from.
fn covers_region(
    center: Point3,
    inside: Vec3,
    loops: &[Vec<u32>],
    positions: &[Point3],
    triangles: &[u32],
) -> bool {
    let mut open: DetHashSet<(u32, u32)> = DetHashSet::default();
    let mut covered = 0.0;
    for t in triangles.chunks_exact(3) {
        let [a, b, c] = [t[0], t[1], t[2]].map(|id| positions[id as usize]);
        let facing = remus_math::filtered::filtered_orient3d(a, b, c, center);
        if !facing.is_finite() || facing <= 0.0 {
            return false;
        }
        covered += solid_angle(a - center, b - center, c - center);
        for edge in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
            if !open.insert(edge) {
                return false;
            }
        }
    }
    let mut bounded = 0.0;
    for ring in loops {
        for (a, b) in segments(ring) {
            // Closing the segment from the far side pairs it like any other
            // edge.
            if !open.insert((b, a)) {
                return false;
            }
            bounded += solid_angle(
                inside,
                positions[a as usize] - center,
                positions[b as usize] - center,
            );
        }
    }
    open.iter().all(|&(a, b)| open.contains(&(b, a)))
        && (covered - bounded).abs() <= 1e-6 * bounded.abs() + 1e-12
}

/// Signed solid angle of the triangle with corners along `a`, `b` and `c`,
/// positive when they run counter-clockwise seen from outside.
fn solid_angle(a: Vec3, b: Vec3, c: Vec3) -> f64 {
    let (la, lb, lc) = (a.length(), b.length(), c.length());
    let denominator = (la * lb).mul_add(lc, a.dot(b) * lc) + b.dot(c).mul_add(la, c.dot(a) * lb);
    2.0 * a.dot(b.cross(c)).atan2(denominator)
}

/// Turn the fill off, and count the faces that reach it (tests).
#[cfg(test)]
pub(super) mod test_hooks {
    use std::cell::Cell;

    thread_local! {
        static OFF: Cell<bool> = const { Cell::new(false) };
        static REACHED: Cell<usize> = const { Cell::new(0) };
    }

    pub(super) fn enter() -> bool {
        REACHED.set(REACHED.get() + 1);
        !OFF.get()
    }

    /// Run `f` with the fill declining every face, as before it existed.
    pub(in crate::tessellate) fn without_fill<T>(f: impl FnOnce() -> T) -> T {
        OFF.set(true);
        let result = f();
        OFF.set(false);
        result
    }

    /// Run `f` and count the faces that reached the fill.
    pub(in crate::tessellate) fn counting<T>(f: impl FnOnce() -> T) -> (T, usize) {
        let before = REACHED.get();
        let result = f();
        (result, REACHED.get() - before)
    }
}
