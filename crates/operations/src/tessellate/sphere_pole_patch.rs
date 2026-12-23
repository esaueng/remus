//! Structured fill for a trimmed sphere patch whose single boundary loop
//! winds once around the sphere's polar axis (the patch contains a pole).
//!
//! The parametric (u, v) chart cannot bound such a patch: its loop unwraps to
//! an open curve spanning a full u period, and the chord that closes it in
//! the CDT encloses the region between the curve and that chord instead of
//! the region between the curve and the pole row. That region is the
//! patch's complement within the hemisphere, wound so its shared edges run
//! the same direction as the neighbour's (B40: a cone–sphere fuse meshed the
//! retained sphere cap as the removed lens, leaving every section segment
//! one-sided at fine deflection and cancelled away by coincident-triangle
//! removal at coarse deflection).
//!
//! A loop winding once around the axis separates the two poles (Jordan curve
//! on the sphere). The patch therefore contains exactly one of them and
//! excludes the other, so stereographic projection from the excluded pole
//! maps the closed patch one-to-one onto a bounded planar region around the
//! origin. The loop is constrained verbatim in that chart. Only face-local
//! interior points pass through the inverse chart, so every shared boundary
//! vertex keeps its pool id. Chart coordinates use the unit direction of
//! each boundary sample, so a fitted section edge that sits slightly off the
//! sphere still charts to the right direction. No distance gate is applied.
//! The parametric CDT this path replaces accepts the same samples without
//! one.

use remus_math::compact_sort::CompactSort;
use remus_math::det_hash::{DetHashMap, DetHashSet};
use remus_math::surfaces::SphericalSurface;
use remus_math::vec::{Point2, Point3, Vec2, Vec3};

use super::PointMergeMap;
use super::edge_sampling::segments_for_chord_deviation_a;
use super::nonplanar::validate_interior_grid_size;
use super::{MERGE_GRID, TriangleMesh, point_merge_key};

/// A boundary sample closer than this (radians, as `1 - cos`) to either pole
/// has no reliable azimuth, so the winding cannot be certified.
const POLE_CLEARANCE_COS: f64 = 1e-9;

/// A loop whose samples all sit within this spread of one latitude (as the
/// sine of the latitude, i.e. `direction · axis`) is a level ring, such as a
/// primitive hemisphere's equator. The parametric CDT declines those on its
/// own negligible-height guard, and the established latitude-cap and sweep
/// paths mesh them; this path leaves them there.
const LEVEL_RING_SPREAD: f64 = 1e-8;

/// The loop's azimuth winding must be this close to one full turn.
const WINDING_TOL: f64 = 1e-6;

/// Interior grid points closer than this fraction of the grid step to any
/// boundary chord are skipped. A point on or numerically at a constraint
/// would split the shared boundary with a face-local vertex that the
/// neighbouring face never sees.
const CLEARANCE_FRACTION: f64 = 0.25;

/// Fill a sphere patch bounded by one loop that winds once around the
/// sphere's polar axis.
///
/// `boundary` holds the loop as ordered global vertex ids (no closing
/// duplicate) in the face wire's stored traversal. That traversal keeps the
/// patch on its left as seen against the carrier's outward normal, so a
/// positive winding about `+z_axis` encloses the `+z_axis` pole, the same rule
/// the latitude-cap filler applies. Triangles are wound along the carrier's
/// outward normal; the caller flips them for a reversed face.
///
/// Returns `false` without emitting anything unless the loop certifiably
/// winds exactly once around the axis, keeps clear of both poles, is not a
/// level ring at one latitude, and charts to a simple polygon whose
/// constrained triangulation succeeds.
#[allow(clippy::too_many_lines)]
pub(super) fn fill_sphere_pole_winding_patch(
    sphere: &SphericalSurface,
    boundary: &[u32],
    deflection: f64,
    angular_tol: f64,
    merged: &mut TriangleMesh,
    point_to_global: &mut PointMergeMap,
) -> bool {
    let n = boundary.len();
    let radius = sphere.radius();
    if n < 3 || !radius.is_finite() || radius <= 0.0 {
        return false;
    }
    // A loop that passes one vertex twice is not a simple polygon.
    let mut seen: DetHashSet<u32> = DetHashSet::default();
    if !boundary.iter().all(|&gid| seen.insert(gid)) {
        return false;
    }
    let center = sphere.center();
    let axis = sphere.z_axis();
    let e1 = sphere.x_axis();
    // Right-handed with `axis` by construction, whatever the frame's own
    // handedness.
    let e2 = axis.cross(e1);

    let mut directions: Vec<Vec3> = Vec::with_capacity(n);
    for &gid in boundary {
        let Some(&point) = merged.positions.get(gid as usize) else {
            return false;
        };
        let offset = point - center;
        let length = offset.length();
        if !length.is_finite() || length <= 0.0 {
            return false;
        }
        let direction = offset * (1.0 / length);
        if 1.0 - direction.dot(axis).abs() <= POLE_CLEARANCE_COS {
            return false;
        }
        directions.push(direction);
    }
    let (level_lo, level_hi) = directions
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), d| {
            (lo.min(d.dot(axis)), hi.max(d.dot(axis)))
        });
    if level_hi - level_lo <= LEVEL_RING_SPREAD {
        return false;
    }

    // Signed azimuth winding about `axis`. Each step must stay well under a
    // half turn, or the unwrap cannot tell which way the loop went.
    let azimuth = |d: Vec3| d.dot(e2).atan2(d.dot(e1));
    let mut total = 0.0;
    for i in 0..n {
        let a = azimuth(directions[i]);
        let b = azimuth(directions[(i + 1) % n]);
        let mut step = b - a;
        if step > std::f64::consts::PI {
            step -= std::f64::consts::TAU;
        } else if step <= -std::f64::consts::PI {
            step += std::f64::consts::TAU;
        }
        if step.abs() > std::f64::consts::FRAC_PI_2 {
            return false;
        }
        total += step;
    }
    let turns = total / std::f64::consts::TAU;
    let sign = if (turns - 1.0).abs() <= WINDING_TOL {
        1.0
    } else if (turns + 1.0).abs() <= WINDING_TOL {
        -1.0
    } else {
        return false;
    };

    // Chart centred on the enclosed pole, projected from the excluded one.
    let chart = PoleChart::new(axis * sign, e1);

    let mut projected: Vec<Point2> = Vec::with_capacity(n);
    for &d in &directions {
        let Some(point) = chart.project(d) else {
            return false;
        };
        projected.push(point);
    }
    let (x_min, x_max, y_min, y_max) = projected.iter().fold(
        (
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
        ),
        |(x_lo, x_hi, y_lo, y_hi), p| {
            (
                x_lo.min(p.x()),
                x_hi.max(p.x()),
                y_lo.min(p.y()),
                y_hi.max(p.y()),
            )
        },
    );
    // The enclosed pole charts to the origin, which must lie strictly inside
    // the charted loop's box.
    if !(x_min < 0.0 && x_max > 0.0 && y_min < 0.0 && y_max > 0.0) {
        return false;
    }

    // Stereographic arc length is `2 r / (1 + rho^2)` per chart unit, at most
    // `2 r` (at the pole). A chart step of half the target angle therefore
    // keeps every interior spacing at or under the target arc everywhere.
    let angular_segments =
        segments_for_chord_deviation_a(radius, std::f64::consts::PI, deflection, angular_tol, true)
            .max(2);
    #[allow(clippy::cast_precision_loss)]
    let step = std::f64::consts::PI / angular_segments as f64 * 0.5;
    if !step.is_finite() || step <= 0.0 {
        return false;
    }
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let n_x = ((x_max - x_min) / step).ceil().max(2.0) as usize;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let n_y = ((y_max - y_min) / step).ceil().max(2.0) as usize;
    if validate_interior_grid_size(n_x, n_y).is_err() {
        return false;
    }

    let bounds = (
        Point2::new(x_min - step, y_min - step),
        Point2::new(x_max + step, y_max + step),
    );
    let interior = interior_grid_points(&projected, (x_min, y_min), step, n_x, n_y);
    let shared = boundary
        .iter()
        .map(|&gid| ChartVertex::Shared(gid))
        .collect();
    let Some(mut mesh) = ChartMesh::new(&[(projected, shared)], bounds, interior.len()) else {
        return false;
    };
    if mesh.add_interior(&interior).is_none() {
        return false;
    }
    let triangles = mesh.triangles();
    if triangles.is_empty() {
        return false;
    }
    mesh.emit(&triangles, &chart, center, radius, merged, point_to_global);
    true
}

/// Stereographic chart of the unit sphere centred on `pole`, projected from
/// `-pole`. `(c1, c2, pole)` is right-handed, so a counter-clockwise chart
/// triangle maps to a triangle wound along the outward normal.
pub(super) struct PoleChart {
    pole: Vec3,
    c1: Vec3,
    c2: Vec3,
}

impl PoleChart {
    /// The chart about the unit vector `pole`, its first axis along the unit
    /// vector `c1` square to it.
    pub(super) fn new(pole: Vec3, c1: Vec3) -> Self {
        Self {
            pole,
            c1,
            c2: pole.cross(c1),
        }
    }

    fn project(&self, d: Vec3) -> Option<Point2> {
        self.project_over(d, 1.0 + d.dot(self.pole))
    }

    /// [`Self::project`] for a direction that may lie near the projection
    /// point, where `1 + d . pole` loses its digits.
    pub(super) fn project_near_infinity(&self, d: Vec3) -> Option<Point2> {
        self.project_over(d, 0.5 * (d + self.pole).length_squared())
    }

    fn project_over(&self, d: Vec3, denominator: f64) -> Option<Point2> {
        if !denominator.is_finite() || denominator <= 1e-12 {
            return None;
        }
        let point = Point2::new(d.dot(self.c1) / denominator, d.dot(self.c2) / denominator);
        (point.x().is_finite() && point.y().is_finite()).then_some(point)
    }

    /// The chart's image of the vector `t` tangent to the sphere at `d`, up to
    /// a positive factor.
    pub(super) fn push(&self, d: Vec3, t: Vec3) -> Vec2 {
        // `1 + d . pole`, kept to its digits near the projection point.
        let w = 0.5 * (d + self.pole).length_squared();
        let along = t.dot(self.pole);
        Vec2::new(
            t.dot(self.c1).mul_add(w, -(d.dot(self.c1) * along)),
            t.dot(self.c2).mul_add(w, -(d.dot(self.c2) * along)),
        )
    }

    /// The unit direction a chart point stands for.
    pub(super) fn direction(&self, p: Point2) -> Vec3 {
        let radial_sq = p.x().mul_add(p.x(), p.y() * p.y());
        let denominator = 1.0 + radial_sq;
        self.c1 * (2.0 * p.x() / denominator)
            + self.c2 * (2.0 * p.y() / denominator)
            + self.pole * ((1.0 - radial_sq) / denominator)
    }
}

/// What a vertex of a [`ChartMesh`] stands for.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum ChartVertex {
    /// A face-local point of the sphere.
    Interior,
    /// A boundary sample, by its shared vertex id.
    Shared(u32),
    /// A point off the face that bends the boundary between two samples away
    /// from it, taken out again before the triangles are used.
    Tip,
}

/// A triangulation of the region of a chart left of every loop given to it.
pub(super) struct ChartMesh {
    cdt: remus_math::cdt::Cdt,
    /// By CDT vertex id; vertices past the end are interior.
    roles: Vec<ChartVertex>,
    /// The loops' segments, as CDT vertex ids.
    pub(super) boundary: Vec<(usize, usize)>,
}

impl ChartMesh {
    /// Constrain every loop, given as its charted vertices and what each one
    /// stands for, run with the region on its left. `bounds` hold every
    /// point there will be, `room` of them besides the loops'.
    ///
    /// Returns `None` when two samples of different shared vertices chart to
    /// one CDT vertex or a constraint cannot be recovered.
    pub(super) fn new(
        loops: &[(Vec<Point2>, Vec<ChartVertex>)],
        bounds: (Point2, Point2),
        room: usize,
    ) -> Option<Self> {
        let samples: usize = loops.iter().map(|(points, _)| points.len()).sum();
        let mut mesh = Self {
            cdt: remus_math::cdt::Cdt::with_capacity(bounds, samples + room),
            roles: Vec::new(),
            boundary: Vec::with_capacity(samples),
        };
        for (points, roles) in loops {
            let ids = mesh.cdt.insert_points_hilbert(points).ok()?;
            let max_id = ids.iter().copied().max().unwrap_or(2);
            if mesh.roles.len() <= max_id {
                mesh.roles.resize(max_id + 1, ChartVertex::Interior);
            }
            for (&id, &role) in ids.iter().zip(roles) {
                // Two boundary samples charting to one CDT vertex are one
                // shared vertex the boundary passes twice, or the loops touch
                // in the chart only: not a region the shared vertices bound.
                let before = std::mem::replace(&mut mesh.roles[id], role);
                if before != ChartVertex::Interior && (before != role || role == ChartVertex::Tip) {
                    return None;
                }
            }
            let first = mesh.boundary.len();
            mesh.boundary
                .extend((0..ids.len()).map(|i| (ids[i], ids[(i + 1) % ids.len()])));
            for &(a, b) in &mesh.boundary[first..] {
                mesh.cdt.insert_constraint(a, b).ok()?;
            }
        }
        Some(mesh)
    }

    pub(super) fn add_interior(&mut self, points: &[Point2]) -> Option<()> {
        self.cdt.insert_points_hilbert(points).ok().map(|_| ())
    }

    pub(super) fn vertices(&self) -> &[Point2] {
        self.cdt.vertices()
    }

    pub(super) fn role(&self, vertex: usize) -> ChartVertex {
        self.roles
            .get(vertex)
            .copied()
            .unwrap_or(ChartVertex::Interior)
    }

    /// The region's triangles, counter-clockwise in the chart, which is
    /// outward on the sphere. Empty when the loops do not close one off.
    pub(super) fn triangles(&self) -> Vec<[usize; 3]> {
        let vertices = self.cdt.vertices();
        let mut triangles = self.cdt.triangles_left_of(&self.boundary);
        triangles.retain(|&[a, b, c]| {
            let (pa, pb, pc) = (vertices[a], vertices[b], vertices[c]);
            let area =
                (pb.x() - pa.x()).mul_add(pc.y() - pa.y(), -(pb.y() - pa.y()) * (pc.x() - pa.x()));
            area.is_finite() && area.abs() >= f64::MIN_POSITIVE
        });
        triangles
    }

    /// Append `triangles` to `merged`: boundary samples by their shared ids,
    /// interior points as face-local vertices on the sphere.
    pub(super) fn emit(
        &self,
        triangles: &[[usize; 3]],
        chart: &PoleChart,
        center: Point3,
        radius: f64,
        merged: &mut TriangleMesh,
        point_to_global: &mut PointMergeMap,
    ) {
        let vertices = self.cdt.vertices();
        let mut global_ids: Vec<Option<u32>> = vec![None; vertices.len()];
        let mut resolve = |index: usize, merged: &mut TriangleMesh| -> u32 {
            if let ChartVertex::Shared(id) = self.role(index) {
                return id;
            }
            if let Some(id) = global_ids[index] {
                return id;
            }
            let normal = chart.direction(vertices[index]);
            let point: Point3 = center + normal * radius;
            let key = point_merge_key(point, MERGE_GRID);
            let id = *point_to_global.entry(key).or_insert_with(|| {
                #[allow(clippy::cast_possible_truncation)]
                let id = merged.positions.len() as u32;
                merged.positions.push(point);
                merged.normals.push(normal);
                id
            });
            global_ids[index] = Some(id);
            id
        };
        for &[a, b, c] in triangles {
            let ga = resolve(a, merged);
            let gb = resolve(b, merged);
            let gc = resolve(c, merged);
            if ga == gb || gb == gc || ga == gc {
                continue;
            }
            merged.indices.extend_from_slice(&[ga, gb, gc]);
        }
    }
}

/// Interior grid points of the charted loop: strictly inside (even–odd
/// scanline) and at least `CLEARANCE_FRACTION * step` from every boundary
/// chord. Work is `O(rows * boundary + candidates * local chords)`, so a
/// dense rim does not multiply against a dense grid.
fn interior_grid_points(
    polygon: &[Point2],
    origin: (f64, f64),
    step: f64,
    n_x: usize,
    n_y: usize,
) -> Vec<Point2> {
    let n = polygon.len();
    let clearance = CLEARANCE_FRACTION * step;
    let cell_of = |value: f64, low: f64, count: usize| -> usize {
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let cell = ((value - low) / step).floor().max(0.0) as usize;
        cell.min(count)
    };

    // Bucket every chord by the grid cells its clearance-padded box touches.
    let mut buckets: DetHashMap<(usize, usize), Vec<usize>> = DetHashMap::default();
    for i in 0..n {
        let (a, b) = (polygon[i], polygon[(i + 1) % n]);
        let (lo_x, hi_x) = (a.x().min(b.x()) - clearance, a.x().max(b.x()) + clearance);
        let (lo_y, hi_y) = (a.y().min(b.y()) - clearance, a.y().max(b.y()) + clearance);
        for cx in cell_of(lo_x, origin.0, n_x)..=cell_of(hi_x, origin.0, n_x) {
            for cy in cell_of(lo_y, origin.1, n_y)..=cell_of(hi_y, origin.1, n_y) {
                buckets.entry((cx, cy)).or_default().push(i);
            }
        }
    }
    let near_boundary = |p: Point2, cx: usize, cy: usize| -> bool {
        buckets.get(&(cx, cy)).is_some_and(|chords| {
            chords.iter().any(|&i| {
                let (a, b) = (polygon[i], polygon[(i + 1) % n]);
                let ab = b - a;
                let length_sq = ab.dot(ab);
                let t = if length_sq > 0.0 {
                    ((p - a).dot(ab) / length_sq).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                (p - (a + ab * t)).length() < clearance
            })
        })
    };

    let mut points = Vec::new();
    let mut crossings: Vec<f64> = Vec::new();
    for iy in 1..n_y {
        #[allow(clippy::cast_precision_loss)]
        let y = origin.1 + step * iy as f64;
        crossings.clear();
        for i in 0..n {
            let (a, b) = (polygon[i], polygon[(i + 1) % n]);
            // Half-open rule: a vertex exactly on the scanline counts once.
            if (a.y() <= y) != (b.y() <= y) {
                let t = (y - a.y()) / (b.y() - a.y());
                crossings.push(t.mul_add(b.x() - a.x(), a.x()));
            }
        }
        crossings.compact_sort_by(f64::total_cmp);
        for span in crossings.chunks_exact(2) {
            let (left, right) = (span[0], span[1]);
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let first = (((left - origin.0) / step).floor().max(0.0) as usize + 1).max(1);
            for ix in first..n_x {
                #[allow(clippy::cast_precision_loss)]
                let x = origin.0 + step * ix as f64;
                if x >= right {
                    break;
                }
                if x <= left {
                    continue;
                }
                let p = Point2::new(x, y);
                if !near_boundary(p, cell_of(x, origin.0, n_x), cell_of(y, origin.1, n_y)) {
                    points.push(p);
                }
            }
        }
    }
    points
}
