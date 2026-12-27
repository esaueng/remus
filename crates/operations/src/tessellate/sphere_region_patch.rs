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
//! A shell may wind every one of its wires the other way round, and its faces'
//! loops are then turned first ([`is_stored_turned`]). Several loops bound one
//! region only, so loops that disagree about it are no such shell's: the face
//! is wrong, and closing it would hide that.
//!
//! All loops are constrained with the shared edge-pool vertices verbatim, and
//! only face-local interior points are added, on rings about the point
//! opposite the projection point. Those are evenly spaced on the sphere
//! however far out in the chart they lie, so a face that covers all but a
//! small hole costs no more points than its area calls for.
//!
//! A straight segment of the chart is not the great-circle arc between its
//! ends: beside a neck narrower than the difference, the segments of two loops
//! can cross in the chart where the loops keep apart on the sphere. Such a
//! face is charted again with the segments bent off it past their arcs, and
//! the bends are taken out of the triangulation on the sphere itself.
//!
//! The result is kept only when its triangles use every boundary segment once
//! in the wire's direction and every other edge once each way, all face
//! outward, cover the solid angle the loops themselves bound, and stay within
//! the deflection of the sphere, or no farther from it than their own boundary
//! segments, whose samples are not the face's to add to. Beside a segment that
//! sags well past the deflection (a straight edge between two points of the
//! sphere) the triangles come back to it step by step ([`allowances`]).

use std::collections::VecDeque;

use remus_math::compact_sort::CompactSort;
use remus_math::det_hash::{DetHashMap, DetHashSet};
use remus_math::surfaces::SphericalSurface;
use remus_math::vec::{Point2, Point3, Vec3};
use remus_topology::Topology;
use remus_topology::face::FaceId;

use super::edge_sampling::segments_for_chord_deviation_a;
use super::nonplanar::{MAX_INTERIOR_GRID_POINTS, point_in_polygon_2d};
use super::sphere_pole_patch::{ChartMesh, ChartVertex, PoleChart};
use super::{BodyShells, PointMergeMap, TriangleMesh};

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

/// Most projection points considered for one face, and fewest: as many as keep
/// their distances to every segment within [`CANDIDATE_WORK`].
const MAX_CANDIDATES: usize = 512;
const MIN_CANDIDATES: usize = 24;
const CANDIDATE_WORK: usize = 400_000;

/// Most passes of [`refine`].
const MAX_REFINEMENTS: usize = 10;

/// How far a triangle may sag beside one that a coarse boundary segment holds
/// off the sphere, as a share of what that one may.
///
/// The segment's triangle has a side at least half as long as the segment,
/// which sags a quarter as far, and the triangle across that side sags at
/// least as far as the side does, so a share of a quarter is the least that
/// can be met. Refinement splits sides at their middles, not where that would
/// be, and settles at 0.57 to 0.65 beside rims of three to five segments.
const EASING: f64 = 0.75;

/// Most triangles round a tip: a bent segment sees only what lies beside it.
const MAX_FAN: usize = 160;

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

/// Whether a face's loops are stored with the face on their right: nothing
/// fixes how a shell winds its wires, only that all its faces' run alike. Loops
/// that claim to hold more than one region, or a lone one that claims more than
/// a hemisphere, are read against the face's neighbours in `body`.
pub(super) fn is_stored_turned(
    topo: &Topology,
    face: FaceId,
    sphere: &SphericalSurface,
    loops: &[Vec<u32>],
    positions: &[Point3],
    body: &BodyShells,
) -> bool {
    let doubtful = match loops {
        [] => false,
        [boundary] => bounds_wide_side(sphere, boundary, positions),
        _ => loop_directions(sphere, loops, positions)
            .is_some_and(|directions| runs_left(loops, &directions) == Some(false)),
    };
    doubtful && matches!(body.winds_left(topo, face), Ok(false))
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
/// Returns `false`, with the mesh and the merge map as they were, when the
/// face needs more points than the work limit, its loops run round no common
/// region, no point clear of every loop
/// lies off the face, or the triangulation from none of the points tried
/// passes the checks above.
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
    if runs_left(loops, &directions) != Some(true) {
        return false;
    }
    // A point of the lattice stands for a cell's area.
    #[allow(clippy::cast_precision_loss)]
    if bounded_angle(&directions) > MAX_INTERIOR_GRID_POINTS as f64 * spacing * spacing {
        return false;
    }

    let region = Region {
        sphere,
        loops,
        directions: &directions,
        spacing,
        deflection,
    };
    let saved = (
        merged.positions.len(),
        merged.normals.len(),
        merged.indices.len(),
    );
    for from in projection_points(&directions) {
        for bent in [false, true] {
            if region.fill_from(from, bent, merged, point_to_global) {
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
    }
    false
}

/// Whether every one of several loops runs with the others on its left, as
/// loops of one region must; `Some(false)` when every one has them on its
/// right, `None` when they disagree or one holds every sample of the next.
/// A loop alone runs as it is stored.
fn runs_left(loops: &[Vec<u32>], directions: &[Vec<Vec3>]) -> Option<bool> {
    let count = loops.len();
    let mut all = None;
    for i in 0..count {
        let other = (i + 1) % count;
        if other == i {
            return Some(true);
        }
        // Seen from a point of another loop, the region holds the far point.
        let held: DetHashSet<u32> = loops[i].iter().copied().collect();
        let from = loops[other].iter().position(|gid| !held.contains(gid))?;
        let chart = chart_from(directions[other][from])?;
        let charted = chart_loops(&chart, std::slice::from_ref(&directions[i]))?;
        let left = twice_area(&charted[0]) < 0.0;
        if all.is_some_and(|others| others != left) {
            return None;
        }
        all = Some(left);
    }
    all
}

/// The solid angle left of every loop.
fn bounded_angle(directions: &[Vec<Vec3>]) -> f64 {
    let from = directions[0][0];
    let angle: f64 = directions
        .iter()
        .flat_map(|ring| segments(ring))
        .map(|(a, b)| solid_angle(from, a, b))
        .sum();
    let whole = 2.0 * std::f64::consts::TAU;
    let angle = angle.rem_euclid(whole);
    // Rounding below nothing is nothing, not all.
    if angle > whole - 1e-9 { 0.0 } else { angle }
}

/// A face to fill, its loops run with it on their left.
struct Region<'a> {
    sphere: &'a SphericalSurface,
    loops: &'a [Vec<u32>],
    directions: &'a [Vec<Vec3>],
    spacing: f64,
    deflection: f64,
}

impl Region<'_> {
    /// One attempt of [`fill_sphere_region_patch`], projecting from `from`,
    /// with the boundary's segments straight in the chart or `bent` off the
    /// face.
    fn fill_from(
        &self,
        from: Vec3,
        bent: bool,
        merged: &mut TriangleMesh,
        point_to_global: &mut PointMergeMap,
    ) -> bool {
        let Some(chart) = chart_from(from) else {
            return false;
        };
        let Some(charted) = chart_loops(&chart, self.directions) else {
            return false;
        };
        if !matches!(outer_loop(&charted), Outer::One) {
            return false;
        }
        let outline: Vec<(Vec<Point2>, Vec<ChartVertex>)> = charted
            .iter()
            .zip(self.directions)
            .zip(self.loops)
            .map(|((points, ring), ids)| outline(&chart, points, ring, ids, bent))
            .collect();
        if bent
            && !outline
                .iter()
                .any(|(_, roles)| roles.contains(&ChartVertex::Tip))
        {
            return false;
        }
        let (mut low, mut high) = (Point2::new(0.0, 0.0), Point2::new(0.0, 0.0));
        for p in outline.iter().flat_map(|(points, _)| points) {
            if !p.x().is_finite() || !p.y().is_finite() {
                return false;
            }
            low = Point2::new(low.x().min(p.x()), low.y().min(p.y()));
            high = Point2::new(high.x().max(p.x()), high.y().max(p.y()));
        }
        // The boundary first: loops that cross here cost no more than that.
        let Some(mut mesh) = ChartMesh::new(&outline, (low, high), 0) else {
            return false;
        };
        let Some(interior) = ring_points(&chart, self.directions, &charted, self.spacing) else {
            return false;
        };
        if mesh.add_interior(&interior).is_none() {
            return false;
        }
        let Some(triangles) = self.refine(&chart, &mut mesh, &merged.positions) else {
            return false;
        };
        let (own, first) = (merged.positions.len(), merged.indices.len());
        mesh.emit(
            &triangles,
            &chart,
            self.sphere.center(),
            self.sphere.radius(),
            merged,
            point_to_global,
        );
        covers_region(
            self.sphere.center(),
            -from,
            self.loops,
            &merged.positions,
            own,
            &merged.indices[first..],
        )
    }

    /// The region's triangles, its tips taken out, with points added on the
    /// longest side inside the face of every triangle that sags farther than
    /// its share of [`allowances`]. `None` when some still does.
    fn refine(
        &self,
        chart: &PoleChart,
        mesh: &mut ChartMesh,
        positions: &[Point3],
    ) -> Option<Vec<[usize; 3]>> {
        let (center, radius) = (self.sphere.center(), self.sphere.radius());
        let mut points: Vec<Point3> = Vec::new();
        let mut boundary: DetHashSet<(usize, usize)> = DetHashSet::default();
        // The boundary's segments between shared samples, tips passed over.
        let shared = |mesh: &ChartMesh, v: usize| mesh.role(v) != ChartVertex::Tip;
        let after: DetHashMap<usize, usize> = mesh
            .boundary
            .iter()
            .filter(|&&(tip, _)| !shared(mesh, tip))
            .copied()
            .collect();
        for &(a, b) in &mesh.boundary {
            if shared(mesh, a) {
                boundary.insert((a, after.get(&b).copied().unwrap_or(b)));
            }
        }
        // A sample may stand off the sphere by its edge's own fit.
        let mut within = self.deflection;
        for ring in self.loops {
            for &gid in ring {
                let off = (positions[gid as usize] - center).length() - radius;
                within = within.max(self.deflection + off.abs());
            }
        }
        within += 1e-12 * radius;
        for _ in 0..MAX_REFINEMENTS {
            #[cfg(test)]
            test_hooks::pass();
            for v in points.len()..mesh.vertices().len() {
                points.push(match mesh.role(v) {
                    ChartVertex::Shared(gid) => positions[gid as usize],
                    ChartVertex::Interior | ChartVertex::Tip => {
                        center + chart.direction(mesh.vertices()[v]) * radius
                    }
                });
            }
            let triangles = without_tips(mesh, mesh.triangles(), &points, center)?;
            if triangles.is_empty() {
                return None;
            }
            let mut split: DetHashSet<(usize, usize)> = DetHashSet::default();
            let mut allowed: Option<Vec<f64>> = None;
            for (i, &t) in triangles.iter().enumerate() {
                let sag = radius - nearest_to_origin(t.map(|v| points[v] - center));
                if sag <= within {
                    continue;
                }
                let allowed = allowed.get_or_insert_with(|| {
                    allowances(&triangles, &boundary, within, |a, b| {
                        radius - nearest_on_chord(points[a] - center, points[b] - center)
                    })
                });
                if sag > allowed[i] {
                    split.insert(longest_inside(t, &boundary, &points)?);
                }
            }
            if split.is_empty() {
                return Some(triangles);
            }
            let vertices = mesh.vertices();
            let added: Vec<Point2> = split
                .iter()
                .map(|&(a, b)| {
                    // As far from either end on the sphere.
                    let (a, b) = (vertices[a], vertices[b]);
                    let stretch = |p: Point2| p.x().mul_add(p.x(), p.y().mul_add(p.y(), 1.0));
                    let (sa, sb) = (stretch(a).sqrt(), stretch(b).sqrt());
                    a + (b - a) * (sa / (sa + sb))
                })
                .collect();
            if vertices.len() + added.len() > 2 * MAX_INTERIOR_GRID_POINTS {
                return None;
            }
            mesh.add_interior(&added)?;
        }
        None
    }
}

/// How far each triangle may sag: `within`, or as far as the boundary segments
/// it stands on do by `sag_of`, or [`EASING`] times what a triangle beside it
/// may.
///
/// Holding the triangles beside a coarse segment's own to `within` would never
/// end: splitting their sides only makes new ones that sag as far.
fn allowances(
    triangles: &[[usize; 3]],
    boundary: &DetHashSet<(usize, usize)>,
    within: f64,
    sag_of: impl Fn(usize, usize) -> f64,
) -> Vec<f64> {
    let mut allowed = vec![within; triangles.len()];
    let mut coarse: VecDeque<usize> = VecDeque::new();
    for (i, &t) in triangles.iter().enumerate() {
        for (a, b) in sides(t).filter(|side| boundary.contains(side)) {
            allowed[i] = allowed[i].max(sag_of(a, b) * (1.0 + 1e-9));
        }
        if EASING * allowed[i] > within {
            coarse.push_back(i);
        }
    }
    if coarse.is_empty() {
        return allowed;
    }
    let holder: DetHashMap<(usize, usize), usize> = triangles
        .iter()
        .enumerate()
        .flat_map(|(i, &t)| sides(t).map(move |side| (side, i)))
        .collect();
    while let Some(i) = coarse.pop_front() {
        let eased = EASING * allowed[i];
        if eased <= within {
            continue;
        }
        for (a, b) in sides(triangles[i]) {
            if let Some(&beside) = holder.get(&(b, a))
                && allowed[beside] < eased
            {
                allowed[beside] = eased;
                coarse.push_back(beside);
            }
        }
    }
    allowed
}

/// The longest side of a triangle that is no boundary segment, its ends in
/// ascending order.
fn longest_inside(
    t: [usize; 3],
    boundary: &DetHashSet<(usize, usize)>,
    points: &[Point3],
) -> Option<(usize, usize)> {
    let mut longest: Option<(f64, (usize, usize))> = None;
    for (a, b) in sides(t).filter(|side| !boundary.contains(side)) {
        let length = (points[b] - points[a]).length_squared();
        if longest.is_none_or(|(most, _)| length > most) {
            longest = Some((length, (a.min(b), a.max(b))));
        }
    }
    Some(longest?.1)
}

fn sides([a, b, c]: [usize; 3]) -> impl Iterator<Item = (usize, usize)> {
    [(a, b), (b, c), (c, a)].into_iter()
}

/// A loop as the chart's triangulation takes it: its samples, and where `bent`
/// a tip between two of them wherever their great-circle arc runs off the face
/// side of their chord. The tip stands where the arc's tangents at both ends
/// meet, so nothing on the arc or its face side lies past the bend.
fn outline(
    chart: &PoleChart,
    points: &[Point2],
    ring: &[Vec3],
    ids: &[u32],
    bent: bool,
) -> (Vec<Point2>, Vec<ChartVertex>) {
    let mut outline = Vec::with_capacity(points.len() * 2);
    let mut roles = Vec::with_capacity(points.len() * 2);
    for (i, ((a, b), (da, db))) in segments(points).zip(segments(ring)).enumerate() {
        outline.push(a);
        roles.push(ChartVertex::Shared(ids[i]));
        if !bent {
            continue;
        }
        let along = b - a;
        let tangent = chart.push(da, db - da * da.dot(db));
        let turn =
            (along.x().mul_add(tangent.y(), -(along.y() * tangent.x()))).atan2(along.dot(tangent));
        // Negative: to the right, away from the face.
        let rise = -0.5 * turn.tan();
        if turn > -1.5 && rise * along.length() > MIN_CLEARANCE {
            let middle = a + along * 0.5;
            outline.push(Point2::new(
                along.y().mul_add(rise, middle.x()),
                along.x().mul_add(-rise, middle.y()),
            ));
            roles.push(ChartVertex::Tip);
        }
    }
    (outline, roles)
}

/// `triangles` with every tip taken out: the triangles round each make way for
/// ones between the corners they leave, cut off on the sphere itself. `None`
/// when a tip is not where it was put or the corners do not triangulate.
fn without_tips(
    mesh: &ChartMesh,
    triangles: Vec<[usize; 3]>,
    points: &[Point3],
    center: Point3,
) -> Option<Vec<[usize; 3]>> {
    let is_tip = |v: usize| mesh.role(v) == ChartVertex::Tip;
    let tips: Vec<(usize, usize, usize)> = segments(&mesh.boundary)
        .filter(|&((_, v), (w, _))| v == w && is_tip(v))
        .map(|((from, tip), (_, to))| (from, tip, to))
        .collect();
    if tips.is_empty() {
        return Some(triangles);
    }
    let (mut round, mut kept): (Vec<_>, Vec<_>) = triangles
        .into_iter()
        .partition(|t| t.iter().any(|&v| is_tip(v)));
    let mut uses: DetHashMap<usize, Vec<usize>> = DetHashMap::default();
    let file = |uses: &mut DetHashMap<usize, Vec<usize>>, i: usize, t: [usize; 3]| {
        for v in t.into_iter().filter(|&v| is_tip(v)) {
            uses.entry(v).or_default().push(i);
        }
    };
    for (i, &t) in round.iter().enumerate() {
        file(&mut uses, i, t);
    }
    let mut gone: DetHashSet<usize> = DetHashSet::default();
    for (from, tip, to) in tips {
        // The corners round the tip, from the segment's end back to its start.
        let mut next: DetHashMap<usize, usize> = DetHashMap::default();
        for i in uses.remove(&tip)? {
            let t = round[i];
            if t.iter().any(|v| gone.contains(v)) {
                continue;
            }
            let k = t.iter().position(|&v| v == tip)?;
            next.insert(t[(k + 1) % 3], t[(k + 2) % 3]);
        }
        let mut corners = vec![to];
        let mut at = to;
        while at != from {
            at = next.remove(&at)?;
            corners.push(at);
            if corners.len() > MAX_FAN {
                return None;
            }
        }
        if !next.is_empty() {
            return None;
        }
        gone.insert(tip);
        // Alone on its segment, its one triangle was all it cut off.
        if corners.len() == 2 {
            continue;
        }
        for t in cut_ears(corners, points, center)? {
            if t.iter().any(|&v| is_tip(v)) {
                file(&mut uses, round.len(), t);
                round.push(t);
            } else {
                kept.push(t);
            }
        }
    }
    Some(kept)
}

/// Triangles between the corners of a polygon on the sphere run with its
/// inside on the left, cut off one ear at a time, the one with the smallest
/// circumcircle first.
fn cut_ears(mut corners: Vec<usize>, points: &[Point3], center: Point3) -> Option<Vec<[usize; 3]>> {
    let left = |a: usize, b: usize, c: usize| {
        remus_math::filtered::filtered_orient3d(points[a], points[b], points[c], center) > 0.0
    };
    let mut triangles = Vec::with_capacity(corners.len());
    while corners.len() > 3 {
        let n = corners.len();
        let mut best: Option<(f64, usize)> = None;
        for i in 0..n {
            let [a, b, c] = [corners[(i + n - 1) % n], corners[i], corners[(i + 1) % n]];
            if !left(a, b, c) {
                continue;
            }
            let (ab, bc, ca) = (
                points[b] - points[a],
                points[c] - points[b],
                points[a] - points[c],
            );
            let size = ab.length_squared() * bc.length_squared() * ca.length_squared()
                / ab.cross(bc).length_squared();
            if best.is_some_and(|(least, _)| least <= size) {
                continue;
            }
            let holds = |v: usize| {
                ![a, b, c].contains(&v) && !left(b, a, v) && !left(c, b, v) && !left(a, c, v)
            };
            if !corners.iter().any(|&v| holds(v)) {
                best = Some((size, i));
            }
        }
        let (_, i) = best?;
        triangles.push([corners[(i + n - 1) % n], corners[i], corners[(i + 1) % n]]);
        corners.remove(i);
    }
    triangles.push([corners[0], corners[1], corners[2]]);
    Some(triangles)
}

/// Distance of the origin from the triangle with the given corners.
fn nearest_to_origin([a, b, c]: [Vec3; 3]) -> f64 {
    let normal = (b - a).cross(c - a);
    let area_sq = normal.length_squared();
    if area_sq > 0.0 {
        let foot = normal * (normal.dot(a) / area_sq);
        let inside = |p: Vec3, q: Vec3| (q - p).cross(foot - p).dot(normal) >= 0.0;
        if inside(a, b) && inside(b, c) && inside(c, a) {
            return foot.length();
        }
    }
    [(a, b), (b, c), (c, a)]
        .into_iter()
        .map(|(p, q)| nearest_on_chord(p, q))
        .fold(f64::INFINITY, f64::min)
}

/// Distance of the origin from the chord between two points. Its middle where
/// both are as far off, and lower where an edge's fit leaves one farther.
fn nearest_on_chord(p: Vec3, q: Vec3) -> f64 {
    let along = q - p;
    let length_sq = along.length_squared();
    let t = if length_sq > 0.0 {
        (-p.dot(along) / length_sq).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (p + along * t).length()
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
    One,
    /// No region lies left of every loop, as seen from here.
    Several,
}

fn outer_loop(charted: &[Vec<Point2>]) -> Outer {
    match charted.iter().filter(|ring| twice_area(ring) > 0.0).count() {
        0 => Outer::None,
        1 => Outer::One,
        _ => Outer::Several,
    }
}

/// Twice a charted loop's signed area, about its own first sample, so a small
/// loop far out in the chart keeps its digits.
fn twice_area(ring: &[Point2]) -> f64 {
    segments(ring)
        .map(|(a, b)| {
            let (a, b) = (a - ring[0], b - ring[0]);
            a.x().mul_add(b.y(), -(a.y() * b.x()))
        })
        .sum()
}

/// Points off the face to project from, clearest of the loops first.
///
/// Looked for on the right of every loop: at its middle, opposite it, and at
/// halving distances beside its segments. The loops' own sides are read again
/// in each point's chart, so a candidate that landed on the face is dropped.
fn projection_points(directions: &[Vec<Vec3>]) -> Vec<Vec3> {
    let mut candidates: Vec<Vec3> = Vec::new();
    let samples: usize = directions.iter().map(Vec::len).sum();
    let most = (CANDIDATE_WORK / samples.max(1)).clamp(MIN_CANDIDATES, MAX_CANDIDATES);
    let probes = (most / directions.len().max(1)).clamp(1, PROBES_PER_LOOP);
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
        if candidates.len() >= most {
            break;
        }
    }
    #[cfg(test)]
    test_hooks::spend(candidates.len() * samples);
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
                .is_some_and(|charted| matches!(outer_loop(&charted), Outer::One))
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
        #[cfg(test)]
        test_hooks::spend(charted.iter().map(Vec::len).sum());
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
/// opposite the point the region was projected from. The region's own points
/// are the ones from `own` on.
fn covers_region(
    center: Point3,
    inside: Vec3,
    loops: &[Vec<u32>],
    positions: &[Point3],
    own: usize,
    triangles: &[u32],
) -> bool {
    let mut covered = 0.0;
    for t in triangles.chunks_exact(3) {
        let [a, b, c] = [t[0], t[1], t[2]].map(|id| positions[id as usize]);
        let facing = remus_math::filtered::filtered_orient3d(a, b, c, center);
        if !facing.is_finite() || facing <= 0.0 {
            return false;
        }
        covered += solid_angle(a - center, b - center, c - center);
    }
    // Closing each segment from the far side pairs it like any other edge.
    let mut edges: Vec<(u32, u32)> = Vec::with_capacity(triangles.len());
    for t in triangles.chunks_exact(3) {
        edges.extend([(t[0], t[1]), (t[1], t[2]), (t[2], t[0])]);
    }
    let mut bounded = 0.0;
    for ring in loops {
        for (a, b) in segments(ring) {
            edges.push((b, a));
            bounded += solid_angle(
                inside,
                positions[a as usize] - center,
                positions[b as usize] - center,
            );
        }
    }
    pairs_up(&edges, own, positions.len())
        && (covered - bounded).abs() <= 1e-6 * bounded.abs() + 1e-12
}

/// Whether every directed edge appears once and its opposite once too, among
/// `points` points, most of them from `own` on.
fn pairs_up(edges: &[(u32, u32)], own: usize, points: usize) -> bool {
    // Edges filed by their start: the own points in place, the few others
    // after them as they come.
    let mut others: DetHashMap<u32, usize> = DetHashMap::default();
    let mut slot = |id: u32| {
        let at = id as usize;
        if at >= own {
            at - own
        } else {
            let next = points - own + others.len();
            *others.entry(id).or_insert(next)
        }
    };
    let filed: Vec<(usize, usize)> = edges.iter().map(|&(a, b)| (slot(a), slot(b))).collect();
    let mut first = vec![0_usize; points - own + others.len() + 1];
    for &(a, _) in &filed {
        first[a + 1] += 1;
    }
    for i in 1..first.len() {
        first[i] += first[i - 1];
    }
    let mut free = first.clone();
    let mut ends = vec![0_usize; filed.len()];
    for &(a, b) in &filed {
        ends[free[a]] = b;
        free[a] += 1;
    }
    let count = |a: usize, b: usize| {
        ends[first[a]..first[a + 1]]
            .iter()
            .filter(|&&end| end == b)
            .count()
    };
    filed
        .iter()
        .all(|&(a, b)| count(a, b) == 1 && count(b, a) == 1)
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
        static SPENT: Cell<usize> = const { Cell::new(0) };
        static PASSES: Cell<usize> = const { Cell::new(0) };
    }

    /// Count tests of a point against boundary segments.
    pub(super) fn spend(tests: usize) {
        SPENT.set(SPENT.get() + tests);
    }

    /// Run `f` and count the segments its points were tested against.
    pub(in crate::tessellate) fn spending<T>(f: impl FnOnce() -> T) -> (T, usize) {
        let before = SPENT.get();
        let result = f();
        (result, SPENT.get() - before)
    }

    pub(super) fn pass() {
        PASSES.set(PASSES.get() + 1);
    }

    /// Run `f` and count the passes of refinement it took.
    pub(in crate::tessellate) fn refining<T>(f: impl FnOnce() -> T) -> (T, usize) {
        let before = PASSES.get();
        let result = f();
        (result, PASSES.get() - before)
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
