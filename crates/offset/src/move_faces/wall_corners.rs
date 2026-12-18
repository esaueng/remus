//! Hidden block corners and planes against the cylinder walls they sit in.
//!
//! A block fused with a boss absorbs every part of its faces that falls
//! inside the boss: the faces stop where they meet the wall, and a vertical
//! edge where two of them met (a block corner) may lie wholly inside the
//! boss, with no trace in the B-rep. A topology-preserving edit reads the
//! absorbed material as the extension of the planes around the wall: each
//! planar face parallel to the wall's axis continues into the boss, to where
//! it meets the next. So in a section across the axis the hidden block
//! boundary is made of the lines of those planes, and of their crossings.
//!
//! The rebuild keeps every face, edge and vertex, so the edit is correct
//! only while none of that hidden boundary comes out of the wall (or an
//! exposed corner goes into it). In the section the wall is a circle of
//! radius `r` and each plane a line; as the edit runs (the radius changes,
//! or planes translate) two events can change which of them the circle
//! meets:
//!
//! - **A corner crosses the circle.** The crossing point of two lines is a
//!   block corner; once it passes the circle the result needs a corner edge
//!   the source lacks (shrinking the boss past an absorbed corner, or moving
//!   a face until the corner leaves the boss), or loses one it has (growing
//!   over an exposed corner). Every other way a line can meet the circle in a
//!   new place reduces to this one: a slid side vertex runs along its line,
//!   and the far crossing of an off-axis side plane (the line's second point
//!   on the circle) enters the block exactly where it reaches another line,
//!   at their corner, since only those lines bound the block inside the swept
//!   band (every other source edge and face is certified clear of it first).
//!   Growing the wall over an exposed corner is the same event; that corner
//!   is a source edge, which the sweep's clearance check refuses first.
//! - **A plane stops cutting the circle, or starts to.** A plane that cuts
//!   the wall has a hidden chord inside it; when the plane leaves the
//!   cylinder (a face moved past the boss, the boss detaching) or only
//!   touches it, that chord comes out with no corner to see it.
//!
//! The planes read are those of the planar faces that border the wall or
//! border a face that does (a seam chamfer stands between the block face and
//! the wall), at heights the wall shares, except rims: planes so nearly
//! across the axis that over the region they can meet (twice the reach of
//! their face or the wall from the axis) their height changes by no more
//! than the linear tolerance. Every other plane, however steep, is a side. A
//! plane parallel to the axis is one line of the section. A plane that is
//! not (a drafted face) cuts each height in a line of its own; it is read at
//! the middle of the shared heights, and every reading is widened by how far
//! the other heights' lines lie from that one, so it refuses unless every
//! height keeps its side, and is a limit only when every height crosses.
//!
//! Each reading is taken in the wall's frame and carries a forward bound on
//! its rounding (`γₖ` times the magnitudes each product adds, so a plane far
//! from the origin, or nearly across the axis, carries the bound it
//! deserves), and every decision is widened by it too. A plane that cannot
//! be told a rim or a side within its bound refuses as unproven whenever
//! the edit changes anything beside the wall. A plane counts as moved when
//! the edit changes its coefficients at all, never by its middle line
//! alone. For a corner moving along a
//! straight path the distance from the axis is convex, so the test is exact
//! on the path's segment; a resize keeps every corner fixed and sweeps the
//! radius.
//!
//! - A corner inside the wall in the source is a hidden block corner, a
//!   proven one only when the two faces meet there as a block's do: each
//!   leaves the crossing into the other's material (a convex corner), and a
//!   cap across the axis (the block's top or bottom) borders the wall and
//!   both faces, so they bound one region of material beside the wall. One
//!   that reaches the wall or passes it is then a proven topology change
//!   ([`RefusalKind::Limit`]); so is a corner on the wall in the source (a
//!   wall tangent to a block face at its corner) that leaves it, and one
//!   that moves inside keeps the topology the source already has. Any other
//!   crossing of two planes inside the wall (two plates buried in a boss) is
//!   the same B-rep as a body with a corner there (an L-shaped body whose arm
//!   runs on inside the boss), so it refuses as [`RefusalKind::Unproven`].
//! - A face's plane runs on into the wall only until it meets the next: a
//!   crossing it reaches only past a proven corner with a third plane (one
//!   proven as above, present at every height the crossing is read, and
//!   itself the first crossing along both its lines from their faces)
//!   bounds no material and is not read, before and after the edit. The
//!   plane of a seam chamfer beside the wall on the block's far side
//!   crosses a moved block face there, beyond the block's hidden corner
//!   (esaueng/remus#2448). "First" is proven over the whole edit: no other
//!   plane's line may meet either line between the corner and the wall on
//!   the face's side at either end or at any instant between (each
//!   crossing moves along a straight path, so that is decided exactly),
//!   and a plane read only within its bounds (drafted, turned, or too
//!   nearly parallel to tell apart) proves nothing, so the crossing is
//!   read.
//! - A corner outside the wall bounds material only where its two faces
//!   meet: the crossing of two seam chamfers' planes beyond the wall is no
//!   corner and is not read. A real edge reaching into the wall may be a
//!   blend a fresh construction would solve again, so it is
//!   [`RefusalKind::Unproven`],
//!   as is a path that only grazes the wall within the tolerance, or
//!   heights that only touch.
//! - A plane that cut the wall and no longer does, or only touches it, or
//!   one that comes to cut it, is a [`RefusalKind::Limit`] when its chord
//!   lies within the faces around the wall; a plane tangent to the wall in
//!   the source (a blend band's support) hides no chord and is not read.
//!
//! Callers run this certificate after every other check, so inputs that
//! refuse for another reason keep that reason.

use std::collections::{BTreeMap, BTreeSet};

use remus_math::{tolerance::Tolerance, vec::Vec3};
use remus_topology::{
    Topology,
    edge::EdgeCurve,
    face::{FaceId, FaceSurface},
};

use crate::{OffsetError, RefusalKind};

/// What an edit changes about the walls and planes.
pub(super) enum Motion<'a> {
    /// The wall `wall` takes radius `radius` about the same axis.
    Resize { wall: FaceId, radius: f64 },
    /// Planar faces move to new planes `(normal, d)` with `normal · p = d`,
    /// keyed by face index; every other face stays.
    Planes(&'a BTreeMap<usize, (Vec3, f64)>),
}

/// A plane's line in a wall's section: `normal · q = offset`, `normal` a
/// unit 2D vector and `q` measured from the axis. A plane not exactly
/// parallel to the axis (a drafted face) cuts each height in a parallel
/// line of its own: `offset` is read at one height and `slope` is how far
/// the line moves per unit height.
///
/// Each reading carries forward bounds on its rounding: `error` on
/// `offset`, `slope_error` on `slope`, and `turn` on the direction of
/// `normal` (in radians), so every decision can be widened by them.
#[derive(Clone, Copy)]
struct Line {
    normal: [f64; 2],
    offset: f64,
    slope: f64,
    error: f64,
    slope_error: f64,
    turn: f64,
}

impl Line {
    /// The line at height `w`.
    fn at(self, w: f64) -> Self {
        let rise = self.slope * w;
        Self {
            offset: self.offset - rise,
            error: self.slope_error.mul_add(
                w.abs(),
                gamma(2.0).mul_add(self.offset.abs() + rise.abs(), self.error),
            ),
            ..self
        }
    }
}

/// `γₖ = k·u / (1 − k·u)`, the relative bound on `k` rounded operations.
fn gamma(k: f64) -> f64 {
    let unit = 0.5 * f64::EPSILON;
    k * unit / k.mul_add(-unit, 1.0)
}

struct SectionPlane {
    face: FaceId,
    /// The lines at the middle of the heights the plane shares with the wall.
    before: Line,
    after: Line,
    /// How far, at most, the plane's line at any of those heights lies from
    /// the middle one (zero for a plane parallel to the axis).
    drift: f64,
    /// Bound on the rounding in the middle lines' offsets, over the shared
    /// heights, before and after.
    error: f64,
    /// Bound on the rounding in the lines' directions (radians).
    turn: f64,
    /// The edit moves or replaces the face's plane.
    moved: bool,
    /// Outer bounds for possible overlap, including untrimmed circle extrema.
    heights: [f64; 2],
    /// Heights witnessed by vertices on the connected face.
    vertex_heights: [f64; 2],
    /// `-1` when the face's material lies on the side `normal` points to.
    outward: f64,
    /// The face's boundary vertices in the section.
    points: Vec<[f64; 2]>,
}

/// Wall frame: origin on the axis, `u`, `v` across it, `w` along it.
struct Frame {
    origin: remus_math::vec::Point3,
    u: Vec3,
    v: Vec3,
    w: Vec3,
}

impl Frame {
    /// Bound on how far the computed frame is from orthonormal: zero for a
    /// frame of coordinate axes, which is exact.
    // Exact comparisons: only exact coordinate axes are exact.
    #[allow(clippy::float_cmp)]
    fn error(&self) -> f64 {
        let exact = [self.u, self.v, self.w]
            .iter()
            .all(|axis| axis.0.iter().all(|&c| c == 0.0 || c.abs() == 1.0));
        if exact { 0.0 } else { gamma(16.0) }
    }

    /// The point's coordinates `[u, v, w]` about the wall's origin.
    fn local(&self, point: remus_math::vec::Point3) -> [f64; 3] {
        let delta = point - self.origin;
        [delta.dot(self.u), delta.dot(self.v), delta.dot(self.w)]
    }
}

/// A face's plane as the certificate reads it.
enum Reading {
    /// Not a side plane (not planar, or a rim).
    Skip,
    /// A side plane, before and after, with its face's outward sign and
    /// whether the edit changes it.
    Plane(Line, Line, f64, bool),
    /// A source plane that cannot be read.
    Unread,
}

/// How a plane cuts a wall's section.
enum Section {
    /// Across the axis so nearly that over the region it can meet (its
    /// face's reach from the axis, and the wall's) its height changes by no
    /// more than the linear tolerance: a rim or cap plane, which only bounds
    /// the heights.
    Rim,
    /// A plane certainly not across the axis, however steep: a line at each
    /// height.
    Side(Line),
    /// A plane that cannot be read: not finite, or too close to across the
    /// axis to tell a rim from a side within the rounding bounds.
    Unreadable,
}

impl Frame {
    /// The plane `normal · p = d` in the section, read over a region within
    /// `reach` of the axis.
    ///
    /// Every product is taken in the wall's frame, and the rounding of each
    /// is bounded (`γₖ` times the sum of the magnitudes it adds), so a plane
    /// far from the origin, or nearly across the axis, carries the bound its
    /// reading deserves.
    fn line(&self, normal: Vec3, d: f64, tolerance: Tolerance, reach: f64) -> Section {
        let length = normal.length();
        if !(length > f64::EPSILON && length.is_finite() && d.is_finite() && reach.is_finite()) {
            return Section::Unreadable;
        }
        let unit = normal * (1.0 / length);
        let frame = self.error();
        let component = |axis: Vec3| {
            let magnitude: f64 = unit.0.iter().zip(axis.0).map(|(n, a)| (n * a).abs()).sum();
            (unit.dot(axis), gamma(10.0).mul_add(magnitude, frame))
        };
        let (pu, pu_error) = component(self.u);
        let (pv, pv_error) = component(self.v);
        let (along, along_error) = component(self.w);
        let scale = pu.hypot(pv);
        let scale_error = gamma(2.0).mul_add(scale, pu_error + pv_error + frame);
        // A rim: its height changes by at most the linear tolerance over the
        // region (`|n × axis| · reach`), whatever the rounding.
        if (scale + scale_error) * reach <= tolerance.linear {
            return Section::Rim;
        }
        let low = scale - scale_error;
        if low <= 0.0 {
            return Section::Unreadable;
        }
        // `n̂ · p = d / |n|` at `p = origin + q + w·axis` reads
        // `scale · (direction · q) = d / |n| − n̂ · origin − along · w`.
        let origin = self.origin.0;
        let at_origin: f64 = unit.0.iter().zip(origin).map(|(n, o)| n * o).sum();
        let at_origin_size: f64 = unit.0.iter().zip(origin).map(|(n, o)| (n * o).abs()).sum();
        let local = d / length - at_origin;
        let local_error = gamma(12.0) * ((d / length).abs() + at_origin_size);
        let offset = local / scale;
        let slope = along / scale;
        let line = Line {
            normal: [pu / scale, pv / scale],
            offset,
            slope,
            error: offset.abs().mul_add(scale_error, local_error) / low
                + gamma(2.0).mul_add(offset.abs(), frame * reach),
            slope_error: slope.abs().mul_add(scale_error, along_error) / low
                + gamma(2.0) * slope.abs(),
            turn: 2.0f64.mul_add(scale_error, pu_error + pv_error) / low,
        };
        if [
            line.offset,
            line.slope,
            line.error,
            line.slope_error,
            line.turn,
        ]
        .iter()
        .all(|value| value.is_finite())
        {
            Section::Side(line)
        } else {
            Section::Unreadable
        }
    }
}

/// The face's extent along the axis, or `None` when an edge's is unknown.
fn heights(topo: &Topology, face: FaceId, frame: &Frame) -> Result<Option<[f64; 2]>, OffsetError> {
    let mut range = [f64::INFINITY, f64::NEG_INFINITY];
    let mut include = |w: f64| {
        range[0] = range[0].min(w);
        range[1] = range[1].max(w);
    };
    for edge_id in remus_topology::explorer::face_edges(topo, face)? {
        let edge = topo.edge(edge_id)?;
        for vertex in [edge.start(), edge.end()] {
            include((topo.vertex(vertex)?.point() - frame.origin).dot(frame.w));
        }
        match edge.curve() {
            EdgeCurve::Line => {}
            EdgeCurve::Circle(circle) => {
                let along = circle.normal().dot(frame.w);
                let reach = circle.radius() * (1.0 - along * along).max(0.0).sqrt();
                let level = (circle.center() - frame.origin).dot(frame.w);
                include(level - reach);
                include(level + reach);
            }
            EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return Ok(None),
        }
    }
    Ok((range[0] <= range[1]).then_some(range))
}

/// Record the section coordinates and return the vertex height span.
fn section_points(
    topo: &Topology,
    face: FaceId,
    frame: &Frame,
    points: &mut Vec<[f64; 2]>,
) -> Result<[f64; 2], OffsetError> {
    let mut range = [f64::INFINITY, f64::NEG_INFINITY];
    for vertex in remus_topology::explorer::face_vertices(topo, face)? {
        let delta = topo.vertex(vertex)?.point() - frame.origin;
        points.push([delta.dot(frame.u), delta.dot(frame.v)]);
        let height = delta.dot(frame.w);
        range[0] = range[0].min(height);
        range[1] = range[1].max(height);
    }
    Ok(range)
}

/// The crossing of two lines, if they are not parallel, with the sine of
/// the angle between them (moving either line by `e` moves the crossing by
/// at most `e / |sine|`).
fn corner(first: Line, second: Line, tolerance: Tolerance) -> Option<([f64; 2], f64)> {
    let [a, b] = first.normal;
    let [c, d] = second.normal;
    let det = a.mul_add(d, -(b * c));
    if det.abs() <= tolerance.angular {
        return None;
    }
    Some((
        [
            first.offset.mul_add(d, -(b * second.offset)) / det,
            a.mul_add(second.offset, -(c * first.offset)) / det,
        ],
        det.abs(),
    ))
}

/// The direction along `plane`'s line, away from `point`, in which the
/// face's boundary lies, or `None` when it lies on both sides.
fn ray_from(plane: &SectionPlane, point: [f64; 2], tolerance: f64) -> Option<[f64; 2]> {
    let along = [-plane.before.normal[1], plane.before.normal[0]];
    let (lo, hi) = plane
        .points
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), q| {
            let s = (q[0] - point[0]).mul_add(along[0], (q[1] - point[1]) * along[1]);
            (lo.min(s), hi.max(s))
        });
    if lo >= -tolerance && hi > tolerance {
        Some(along)
    } else if hi <= tolerance && lo < -tolerance {
        Some([-along[0], -along[1]])
    } else {
        None
    }
}

/// Whether the two faces meet at `point` as the faces of one convex block
/// corner would: each face leaves it along its own line, and each leaves
/// into the other's material. Only then is the crossing of their planes a
/// corner the source reads as material; where the faces' material lies
/// either side of it (two plates whose planes cross inside a boss), the
/// source is the same B-rep as an L-shaped block's buried inner corner, and
/// nothing tells the two apart.
fn convex_corner(
    first: &SectionPlane,
    second: &SectionPlane,
    point: [f64; 2],
    tolerance: f64,
) -> bool {
    let (Some(first_ray), Some(second_ray)) = (
        ray_from(first, point, tolerance),
        ray_from(second, point, tolerance),
    ) else {
        return false;
    };
    let into = |plane: &SectionPlane, ray: [f64; 2]| {
        -plane.outward * plane.before.normal[0].mul_add(ray[0], plane.before.normal[1] * ray[1])
    };
    into(first, second_ray) > tolerance && into(second, first_ray) > tolerance
}

/// Least distance of the segment `from → to` from the origin.
fn segment_reach(from: [f64; 2], to: [f64; 2]) -> f64 {
    let (du, dv) = (to[0] - from[0], to[1] - from[1]);
    let length_squared = du.mul_add(du, dv * dv);
    let t = if length_squared > 0.0 {
        (-from[0].mul_add(du, from[1] * dv) / length_squared).clamp(0.0, 1.0)
    } else {
        0.0
    };
    t.mul_add(du, from[0]).hypot(t.mul_add(dv, from[1]))
}

/// How `g(t) = distance(t) − radius(t)` behaves over the edit, from its end
/// values and its least value (it is convex in `t`). `None` when the point
/// or plane keeps its side of the wall: clear of `margin` throughout, or
/// touching in the source and ending inside, which the source's topology
/// already reads as inside (a block corner on a tangent wall is one of the
/// wall's vertices).
///
/// With `drift > 0` the values are read on the middle line of a drafted
/// plane, and every height's own values lie within `drift` of them. It is
/// then `None` only when every height keeps its side, and a `Limit` only
/// when every height crosses.
fn crossing(start: f64, end: f64, least: f64, margin: f64, drift: f64) -> Option<RefusalKind> {
    if drift > 0.0 {
        let wide = margin + drift;
        return if (start < -wide && end < -wide) || (start > wide && end > wide && least > wide) {
            None
        } else if (start < -wide && end > wide) || (start > wide && (end < -wide || least < -wide))
        {
            Some(RefusalKind::Limit)
        } else {
            Some(RefusalKind::Unproven)
        };
    }
    if start.abs() <= margin {
        (end >= -margin).then_some(RefusalKind::Limit)
    } else if start < 0.0 {
        // Inside throughout unless it ends on or past the wall.
        (end >= -margin).then_some(RefusalKind::Limit)
    } else if end <= margin || least < -margin {
        Some(RefusalKind::Limit)
    } else if least <= margin {
        // Only grazes the wall within the tolerance.
        Some(RefusalKind::Unproven)
    } else {
        None
    }
}

fn refusal(kind: RefusalKind, face: FaceId, reason: &str) -> OffsetError {
    OffsetError::TopologyChange {
        kind,
        face: Some(face),
        edge: None,
        reason: reason.into(),
    }
}

/// The wall's radius before and after the edit.
#[derive(Clone, Copy)]
struct Radii {
    before: f64,
    after: f64,
}

/// How the faces of a pair stand to each other in the source.
#[derive(Clone, Copy)]
struct Bond {
    /// The two faces share an edge.
    meet: bool,
    /// One planar face across the axis borders the wall and both faces (a
    /// block's top or bottom): at that height the two faces bound one
    /// region of material beside the wall, as a block's faces at its corner
    /// do. Two plates whose planes cross inside a boss share no such face.
    cap: bool,
}

/// The crossing of two planes' lines before and after the edit, with the
/// bounds every decision about it is widened by.
#[derive(Clone, Copy)]
struct Crossing {
    from: [f64; 2],
    to: [f64; 2],
    /// How far a drafted plane's line at another height moves the crossing.
    drift: f64,
    /// Bound on the rounding in `from` and `to`.
    error: f64,
}

impl Crossing {
    /// The crossing of `first`'s and `second`'s lines, or `None` when they
    /// are parallel before or after.
    fn of(
        first: &SectionPlane,
        second: &SectionPlane,
        radii: Radii,
        tolerance: Tolerance,
    ) -> Option<Self> {
        let (from, sine_before) = corner(first.before, second.before, tolerance)?;
        let (to, sine_after) = corner(first.after, second.after, tolerance)?;
        let sine = sine_before.min(sine_after);
        let radius = radii.before.max(radii.after);
        let reach = from[0].hypot(from[1]).max(to[0].hypot(to[1]));
        // Drafted planes move the crossing with the height; rounding in
        // either line's offset or direction moves it too, by at most these.
        let drift = (first.drift + second.drift) / sine;
        let offsets = first.before.offset.abs()
            + first.after.offset.abs()
            + second.before.offset.abs()
            + second.after.offset.abs();
        let error = (first.turn + second.turn).mul_add(reach, first.error + second.error) / sine
            + gamma(16.0) * (offsets / sine + reach + radius);
        Some(Self {
            from,
            to,
            drift,
            error,
        })
    }
}

/// Whether the crossing of `first`'s and `second`'s planes meets the wall
/// over the edit, with the refusal it calls for.
///
/// A crossing inside the wall is a proven corner (a `Limit` when it comes
/// out) only for a convex block corner whose faces share a cap with the
/// wall. Otherwise the same B-rep may hide a corner or not (two plates
/// buried in a boss, or an L-shaped body whose arm runs on inside it), so a
/// crossing is `Unproven`.
fn corner_event(
    first: &SectionPlane,
    second: &SectionPlane,
    radii: Radii,
    bond: Bond,
    tolerance: Tolerance,
) -> Option<(RefusalKind, &'static str)> {
    let margin = 4.0 * tolerance.linear;
    let Crossing {
        from,
        to,
        drift,
        error,
    } = Crossing::of(first, second, radii, tolerance)?;
    let radius = radii.before.max(radii.after);
    let exact = drift == 0.0 && error <= 0.25 * margin;
    let widen = if exact { 0.0 } else { drift + error };
    let start = from[0].hypot(from[1]) - radii.before;
    let end = to[0].hypot(to[1]) - radii.after;
    let least = segment_reach(from, to) - radius;
    let mut kind = crossing(start, end, least, margin, widen)?;
    if start > margin + widen {
        // Outside the wall the lines bound material only where the faces
        // meet: where they do not, the crossing (of two seam chamfers'
        // planes, say) is no corner of the body. Where they do, the edge
        // reaches into the wall, which may be a blend a fresh construction
        // would solve again.
        if !bond.meet {
            return None;
        }
        kind = RefusalKind::Unproven;
    } else if kind == RefusalKind::Limit
        && !(bond.cap && convex_corner(first, second, from, 10.0 * tolerance.linear))
    {
        // Not proven a corner of the body's material.
        kind = RefusalKind::Unproven;
    }
    Some((
        kind,
        // Every reason starts with `crate::error::WALL_CORNER_REASON`.
        if start < -margin {
            "a block corner hidden in a cylinder wall would cross it: the edit needs an edge the source does not have"
        } else if start <= margin {
            "a block corner on a cylinder wall would leave it: the edit needs an edge the source does not have"
        } else {
            "a block corner would cross a cylinder wall it stands outside"
        },
    ))
}

/// Where a third line's crossing with `line` lies against the hidden part
/// of `line` between a crossing on it and the wall, over the whole edit.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Between {
    /// Proven to lie there at no instant of the edit: at every instant it
    /// is beyond the crossing or outside the wall, each by every bound.
    Never,
    /// Not proven either way: it may lie there at some instant, or a
    /// reading it needs cannot be taken.
    Possibly,
    /// Proven to lie there throughout the edit, clear of the crossing and
    /// of the wall by every bound.
    Surely,
}

/// The part of `[0, 1]` where `a + (b − a)·t > c`, as `[lo, hi]`.
fn above(a: f64, b: f64, c: f64) -> Option<[f64; 2]> {
    match (a > c, b > c) {
        (true, true) => Some([0.0, 1.0]),
        (false, false) => None,
        (start, _) => {
            let t = ((c - a) / (b - a)).clamp(0.0, 1.0);
            Some(if start { [0.0, t] } else { [t, 1.0] })
        }
    }
}

/// Where `other`'s line meets the hidden part of `line` that runs from
/// `at` (a crossing on `line`) towards `line`'s face, inside the wall, at
/// any instant of the edit (see [`Between`]).
///
/// `line`'s face lies outside the wall on one side of `at`, so going from
/// `at` towards it the line runs inside the wall (a chord) until it leaves
/// the wall, and only after that reaches the face: a point of the line on
/// the face's side of `at` and inside the wall is between the two. A
/// crossing on the face's own boundary (a seam chamfer sharing its edge)
/// lies outside the wall, so it is never read there.
///
/// Only planes moved by a translation (or not at all) and parallel to the
/// axis are read: every crossing then moves along a straight path as the
/// edit runs, its distance along `line` from `at` changes linearly, and so
/// does the wall's radius under a resize (which moves no plane). Whether
/// the crossing is on the face's side of `at` is then decided on the part
/// of the edit where it is, and its distance from the axis (convex along a
/// straight path) on that part: it is `Never` only when no instant has it
/// both on that side and inside the wall within the bounds. Anything else
/// that cannot be read is `Possibly`.
fn crosses_between(
    line: &SectionPlane,
    at: &Crossing,
    other: &SectionPlane,
    radii: Radii,
    tolerance: Tolerance,
) -> Between {
    // Exact comparisons: only an unchanged direction keeps every crossing
    // on a straight path and the face on one side.
    #[allow(clippy::float_cmp)]
    let translated =
        |plane: &SectionPlane| plane.drift == 0.0 && plane.before.normal == plane.after.normal;
    if !(translated(line) && translated(other) && at.drift == 0.0) {
        return Between::Possibly;
    }
    let ray = 10.0 * tolerance.linear;
    let (Some(along), Some(along_after)) =
        (ray_from(line, at.from, ray), ray_from(line, at.to, ray))
    else {
        return Between::Possibly;
    };
    // Exact comparison: both are `±` the same unit direction.
    #[allow(clippy::float_cmp)]
    if along != along_after {
        return Between::Possibly;
    }
    let margin = 4.0 * tolerance.linear;
    let radius = radii.before.max(radii.after);
    let Some(cut) = Crossing::of(line, other, radii, tolerance) else {
        return parallel(line, other, radius, tolerance);
    };
    let distance = |point: [f64; 2], q: [f64; 2]| {
        (q[0] - point[0]).mul_add(along[0], (q[1] - point[1]) * along[1])
    };
    let s = [distance(at.from, cut.from), distance(at.to, cut.to)];
    let inside = [
        radii.before - cut.from[0].hypot(cut.from[1]),
        radii.after - cut.to[0].hypot(cut.to[1]),
    ];
    let near = margin + at.error + cut.error;
    let edge = margin + cut.error;
    // A reading that is not finite proves nothing either way.
    if !s
        .iter()
        .chain(&inside)
        .chain(&[near, edge])
        .all(|value| value.is_finite())
    {
        return Between::Possibly;
    }
    if s.iter().all(|&s| s > near) && inside.iter().all(|&inside| inside > edge) {
        return Between::Surely;
    }
    // The instants at which the crossing may be on the face's side of `at`.
    let Some([lo, hi]) = above(s[0], s[1], -near) else {
        return Between::Never;
    };
    // Widened past the rounding in the instants.
    let (lo, hi) = ((lo - 1e-9).max(0.0), (hi + 1e-9).min(1.0));
    let point = |t: f64| {
        [
            t.mul_add(cut.to[0] - cut.from[0], cut.from[0]),
            t.mul_add(cut.to[1] - cut.from[1], cut.from[1]),
        ]
    };
    // Nearest the axis over those instants, against the wider wall (a
    // resize moves no crossing; a translation keeps the radius).
    if radius - segment_reach(point(lo), point(hi)) > -edge {
        Between::Possibly
    } else {
        Between::Never
    }
}

/// [`crosses_between`] for an `other` too nearly parallel to `line` for
/// their crossing to be read: `Never` only when the two lines stay apart by
/// every bound over the whole wall section, before and after (both
/// translate, so the gap changes linearly between), else `Possibly`.
fn parallel(
    line: &SectionPlane,
    other: &SectionPlane,
    radius: f64,
    tolerance: Tolerance,
) -> Between {
    let margin = 4.0 * tolerance.linear;
    // Bounds on both readings, over every height.
    let turn = line.turn + other.turn;
    let error = margin + line.error + other.error;
    let apart = [(line.before, other.before), (line.after, other.after)].map(|(first, second)| {
        // `second`'s reading at the foot of the axis on `first`; along the
        // line within the wall it changes by at most `sine · radius`.
        let foot = [
            first.normal[0] * first.offset,
            first.normal[1] * first.offset,
        ];
        let gap = second.normal[0].mul_add(foot[0], second.normal[1] * foot[1]) - second.offset;
        let sine = first.normal[0]
            .mul_add(second.normal[1], -(first.normal[1] * second.normal[0]))
            .abs();
        let reach = first.offset.abs() + radius;
        let slack =
            (turn + sine).mul_add(reach, error) + gamma(16.0) * (second.offset.abs() + reach);
        if gap > slack {
            1.0
        } else if gap < -slack {
            -1.0
        } else {
            0.0
        }
    });
    // Exact comparison: the signs are exactly ±1 or 0.
    #[allow(clippy::float_cmp)]
    let never = apart[0] != 0.0 && apart[0] == apart[1];
    if never {
        Between::Never
    } else {
        Between::Possibly
    }
}

/// Whether the crossing of `first`'s and `second`'s lines lies beyond a
/// proven hidden corner on one of them, before and after the edit and at
/// every instant between.
///
/// The module reads each face's plane as running on into the wall until it
/// meets the next. A crossing that one line only reaches after it has met
/// another line at a proven block corner lies on no hidden face: past that
/// corner the plane bounds no material. The proven corner is a convex
/// corner sharing a cap with the wall, surely between the crossing and the
/// face throughout the edit, present at every height `span` the crossing
/// is read over, and proven the first crossing along both its lines from
/// their faces: every other plane's line is proven to meet neither line
/// between the corner and its face, inside the wall, at any instant of the
/// edit ([`Between::Never`]), so a nearer competitor at either end or
/// anywhere along the path, or one that cannot be read, keeps the crossing
/// read. The crossing of a block face with the plane of a seam chamfer
/// standing beside the wall on the block's far side is such a point,
/// beyond the block's hidden corner. The proven corner is read as its own
/// pair.
///
/// `first` and `second` index `planes`.
fn beyond_hidden_corner(
    planes: &[SectionPlane],
    first: usize,
    second: usize,
    span: [f64; 2],
    radii: Radii,
    bond_of: &impl Fn(&SectionPlane, &SectionPlane) -> Bond,
    tolerance: Tolerance,
) -> bool {
    let Some(at) = Crossing::of(&planes[first], &planes[second], radii, tolerance) else {
        return false;
    };
    // The lines `line` and `other` cross first along both from their faces.
    let first_along_both = |line: usize, other: usize, corner: &Crossing| {
        [(line, other), (other, line)]
            .iter()
            .all(|&(along, partner)| {
                (0..planes.len()).all(|third| {
                    third == along
                        || third == partner
                        || crosses_between(&planes[along], corner, &planes[third], radii, tolerance)
                            == Between::Never
                })
            })
    };
    let covers = |plane: &SectionPlane| {
        // Unknown reach and the full circle of a trimmed arc can both
        // widen the overlap scan. Neither proves the face reaches that far.
        plane.heights.iter().all(|h| h.is_finite())
            && plane.heights[0] <= span[0] + tolerance.linear
            && plane.heights[1] >= span[1] - tolerance.linear
            && plane.vertex_heights[0] <= span[0] + tolerance.linear
            && plane.vertex_heights[1] >= span[1] - tolerance.linear
    };
    [(first, second), (second, first)]
        .iter()
        .any(|&(line, partner)| {
            (0..planes.len()).any(|third| {
                if third == line || third == partner {
                    return false;
                }
                let (along, other) = (&planes[line], &planes[third]);
                if !covers(other)
                    || crosses_between(along, &at, other, radii, tolerance) != Between::Surely
                {
                    return false;
                }
                let Some(corner) = Crossing::of(along, other, radii, tolerance) else {
                    return false;
                };
                bond_of(along, other).cap
                    && convex_corner(along, other, corner.from, 10.0 * tolerance.linear)
                    && first_along_both(line, third, &corner)
            })
        })
}

/// Refuse an edit under which a hidden block corner or plane crosses a
/// cylinder wall it borders (see the module docs).
///
/// `edge_faces` maps every source edge to the faces it bounds.
#[allow(clippy::too_many_lines)]
pub(super) fn certify<V: std::ops::Deref<Target = [FaceId]>>(
    topo: &Topology,
    edge_faces: &BTreeMap<usize, V>,
    motion: &Motion<'_>,
    tolerance: Tolerance,
) -> Result<(), OffsetError> {
    let margin = 4.0 * tolerance.linear;
    let mut neighbors: BTreeMap<usize, (FaceId, BTreeSet<usize>)> = BTreeMap::new();
    let mut faces: BTreeMap<usize, FaceId> = BTreeMap::new();
    for adjacent in edge_faces.values() {
        for &face in adjacent.iter() {
            faces.insert(face.index(), face);
            let entry = neighbors
                .entry(face.index())
                .or_insert_with(|| (face, BTreeSet::new()));
            entry.1.extend(
                adjacent
                    .iter()
                    .map(|other| other.index())
                    .filter(|&other| other != face.index()),
            );
        }
    }
    let moved = |face: FaceId| match motion {
        Motion::Planes(planes) => planes.get(&face.index()).copied(),
        Motion::Resize { .. } => None,
    };
    let walls: Vec<FaceId> = match motion {
        Motion::Resize { wall, .. } => vec![*wall],
        Motion::Planes(planes) if planes.is_empty() => Vec::new(),
        Motion::Planes(_) => faces
            .values()
            .copied()
            .filter(|&face| {
                topo.face(face)
                    .is_ok_and(|data| matches!(data.surface(), FaceSurface::Cylinder(_)))
            })
            .collect(),
    };

    for wall in walls {
        let FaceSurface::Cylinder(cylinder) = topo.face(wall)?.surface() else {
            continue;
        };
        let w = cylinder.axis().normalize()?;
        let u = cylinder.x_axis().normalize()?;
        let frame = Frame {
            origin: cylinder.origin(),
            u,
            v: w.cross(u),
            w,
        };
        let radius_before = cylinder.radius();
        let radius_after = match motion {
            Motion::Resize { radius, .. } => *radius,
            Motion::Planes(_) => radius_before,
        };
        let Some(wall_heights) = heights(topo, wall, &frame)? else {
            continue;
        };

        let radius_most = radius_before.max(radius_after);
        // How far from the axis a face reaches, with the wall: the region a
        // plane is read over.
        let reach = |face: FaceId| -> Result<f64, OffsetError> {
            let mut far = radius_most;
            for vertex in remus_topology::explorer::face_vertices(topo, face)? {
                let [x, y, _] = frame.local(topo.vertex(vertex)?.point());
                far = far.max(x.hypot(y));
            }
            // Two points of the region lie within `2·far` of each other.
            Ok(2.0 * far * (1.0 + gamma(4.0)))
        };
        // How a face's plane reads in the section, before and after.
        let read = |face: FaceId| -> Result<Reading, OffsetError> {
            let data = topo.face(face)?;
            let FaceSurface::Plane { normal, d } = data.surface() else {
                return Ok(Reading::Skip);
            };
            let outward = if data.is_reversed() { -1.0 } else { 1.0 };
            let reach = reach(face)?;
            let replaced = moved(face);
            // Any change to the plane at all, not only to its middle line.
            #[allow(clippy::float_cmp)]
            let moves = replaced.is_some_and(|(n, e)| n != *normal || e != *d);
            let before = frame.line(*normal, *d, tolerance, reach);
            let after = replaced.map(|(normal, d)| frame.line(normal, d, tolerance, reach));
            match (before, after) {
                // A cap in the source (its height within the linear
                // tolerance over its whole region) is no side support: a
                // tilt re-limits only the heights the faces span (a bored
                // cap replaced by a tilted plane, its rim an ellipse), which
                // the rebuild's own checks read. No hidden corner moves.
                (Section::Rim, _) => Ok(Reading::Skip),
                (Section::Side(before), None) => Ok(Reading::Plane(before, before, outward, false)),
                (Section::Side(before), Some(Section::Side(after))) => {
                    Ok(Reading::Plane(before, after, outward, moves))
                }
                (Section::Unreadable, None) => Ok(Reading::Unread),
                // A side plane turning across the axis, or a moved plane that
                // cannot be read, is never skipped.
                _ => Err(refusal(
                    RefusalKind::Unproven,
                    face,
                    "a moved face cannot be read against the cylinder wall beside it",
                )),
            }
        };
        let mut ring: BTreeSet<usize> = BTreeSet::new();
        let first: Vec<usize> = neighbors
            .get(&wall.index())
            .map(|(_, set)| set.iter().copied().collect())
            .unwrap_or_default();
        for &index in &first {
            let Some(&face) = faces.get(&index) else {
                continue;
            };
            if matches!(read(face)?, Reading::Skip) {
                continue;
            }
            ring.insert(index);
            if let Some((_, second)) = neighbors.get(&index) {
                ring.extend(
                    second
                        .iter()
                        .copied()
                        .filter(|&other| other != wall.index()),
                );
            }
        }
        // The planar faces across the axis that border the wall.
        let mut caps = BTreeSet::new();
        for &index in &first {
            let Some(&face) = faces.get(&index) else {
                continue;
            };
            if let FaceSurface::Plane { normal, d } = topo.face(face)?.surface()
                && matches!(
                    frame.line(*normal, *d, tolerance, reach(face)?),
                    Section::Rim
                )
            {
                caps.insert(index);
            }
        }
        let mut planes = Vec::new();
        let mut span_points = Vec::new();
        let mut unread = None;
        for index in ring {
            let Some(&face) = faces.get(&index) else {
                continue;
            };
            let (before, after, outward, moves) = match read(face)? {
                Reading::Skip => continue,
                Reading::Unread => {
                    unread.get_or_insert(face);
                    continue;
                }
                Reading::Plane(before, after, outward, moves) => (before, after, outward, moves),
            };
            // An edge of unknown reach: the face may span any height.
            let face_heights =
                heights(topo, face, &frame)?.unwrap_or([f64::NEG_INFINITY, f64::INFINITY]);
            let lo = face_heights[0].max(wall_heights[0]);
            let hi = face_heights[1].min(wall_heights[1]);
            if hi - lo < -tolerance.linear {
                continue;
            }
            // A drafted plane is read at the middle of the shared heights,
            // every other height's line within `drift` of it.
            let middle = 0.5 * (lo + hi);
            let half = 0.5 * (hi - lo).max(0.0);
            let drift = before.slope.abs().max(after.slope.abs()) * half;
            let (before, after) = (before.at(middle), after.at(middle));
            let error = before
                .slope_error
                .max(after.slope_error)
                .mul_add(half, before.error.max(after.error));
            let finite = |value: f64| {
                if value.is_finite() {
                    value
                } else {
                    f64::INFINITY
                }
            };
            let mut points = Vec::new();
            let vertex_heights = section_points(topo, face, &frame, &mut points)?;
            span_points.extend_from_slice(&points);
            planes.push(SectionPlane {
                face,
                before,
                after,
                drift: finite(drift),
                error: finite(error),
                turn: before.turn.max(after.turn),
                moved: moves,
                heights: face_heights,
                vertex_heights,
                outward,
                points,
            });
        }
        // Exact comparisons: any change at all moves the plane or the wall.
        #[allow(clippy::float_cmp)]
        let resized = radius_after != radius_before;
        let changes = |plane: &SectionPlane| resized || plane.moved;
        // A plane that cannot be read decides nothing: refuse whenever the
        // edit could move anything it bounds.
        if let Some(face) = unread
            && (resized || planes.iter().any(|plane| plane.moved))
        {
            return Err(refusal(
                RefusalKind::Unproven,
                face,
                "a face beside a cylinder wall cannot be read against it within the rounding bounds",
            ));
        }
        // The heights the wall and the planes all share, as `[lo, hi]`.
        let span = |planes: &[&SectionPlane]| {
            let lo = planes
                .iter()
                .map(|plane| plane.heights[0])
                .fold(wall_heights[0], f64::max);
            let hi = planes
                .iter()
                .map(|plane| plane.heights[1])
                .fold(wall_heights[1], f64::min);
            [lo, hi]
        };
        let shared = |planes: &[&SectionPlane]| {
            let [lo, hi] = span(planes);
            hi - lo
        };
        // A plane that stops cutting the wall, starts to, or only touches.
        for plane in planes.iter().filter(|plane| changes(plane)) {
            let start = plane.before.offset.abs() - radius_before;
            let end = plane.after.offset.abs() - radius_after;
            let error = gamma(4.0).mul_add(
                plane.before.offset.abs().max(plane.after.offset.abs()) + radius_most,
                plane.error,
            );
            let exact = plane.drift == 0.0 && error <= 0.25 * margin;
            let widen = if exact { 0.0 } else { plane.drift + error };
            // A plane tangent to the wall hides no chord: it is a blend
            // band's support, or the wall only touches the block.
            if exact && start.abs() <= margin {
                continue;
            }
            let least = if plane.before.offset.signum() == plane.after.offset.signum()
                && plane.before.offset.abs().min(plane.after.offset.abs()) > widen
            {
                start.min(end)
            } else {
                -radius_most
            };
            let Some(mut kind) = crossing(start, end, least, margin, widen) else {
                continue;
            };
            // Only a chord inside the material around the wall is hidden
            // block face: read it at whichever end the plane cuts.
            let chord_in_span = [(plane.before, radius_before), (plane.after, radius_after)]
                .into_iter()
                .any(|(line, radius)| {
                    let near = (line.offset.abs() - widen).max(0.0);
                    let half = radius.mul_add(radius, -(near * near));
                    if half < 0.0 {
                        return false;
                    }
                    let half = half.sqrt();
                    let along = [-line.normal[1], line.normal[0]];
                    let (lo, hi) = span_points.iter().fold(
                        (f64::INFINITY, f64::NEG_INFINITY),
                        |(lo, hi), point| {
                            let s = point[0].mul_add(along[0], point[1] * along[1]);
                            (lo.min(s), hi.max(s))
                        },
                    );
                    half.min(hi) - (-half).max(lo) > tolerance.linear
                });
            if !chord_in_span {
                continue;
            }
            let overlap = shared(&[plane]);
            if overlap < -tolerance.linear {
                continue;
            }
            if overlap <= tolerance.linear {
                kind = RefusalKind::Unproven;
            }
            return Err(refusal(
                kind,
                plane.face,
                if start < 0.0 {
                    "face would no longer cut the cylinder wall its hidden part lies in"
                } else {
                    "face would cut into a cylinder wall it did not cut"
                },
            ));
        }

        // A block corner that crosses the wall.
        let around = |face: FaceId| neighbors.get(&face.index()).map(|(_, set)| set);
        let bond_of = |first: &SectionPlane, second: &SectionPlane| Bond {
            meet: around(first.face).is_some_and(|set| set.contains(&second.face.index())),
            cap: match (around(wall), around(first.face), around(second.face)) {
                (Some(wall_set), Some(first_set), Some(second_set)) => wall_set
                    .iter()
                    .filter(|index| first_set.contains(index) && second_set.contains(index))
                    .any(|index| caps.contains(index)),
                _ => false,
            },
        };
        let walls = Radii {
            before: radius_before,
            after: radius_after,
        };
        for (index, first) in planes.iter().enumerate() {
            for (offset, second) in planes[index + 1..].iter().enumerate() {
                if !(changes(first) || changes(second)) {
                    continue;
                }
                let overlap = shared(&[first, second]);
                if overlap < -tolerance.linear {
                    continue;
                }
                if let Some((mut kind, reason)) =
                    corner_event(first, second, walls, bond_of(first, second), tolerance)
                {
                    let second_index = index + 1 + offset;
                    if beyond_hidden_corner(
                        &planes,
                        index,
                        second_index,
                        span(&[first, second]),
                        walls,
                        &bond_of,
                        tolerance,
                    ) {
                        continue;
                    }
                    if overlap <= tolerance.linear {
                        kind = RefusalKind::Unproven;
                    }
                    return Err(refusal(kind, first.face, reason));
                }
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]
    use super::*;

    /// A face on `normal · q = offset` (material on the side `normal`
    /// points away from) whose boundary runs through `points`.
    fn plane(normal: [f64; 2], offset: f64, points: &[[f64; 2]]) -> SectionPlane {
        let line = Line {
            normal,
            offset,
            slope: 0.0,
            error: 0.0,
            slope_error: 0.0,
            turn: 0.0,
        };
        let mut topo = Topology::new();
        SectionPlane {
            face: remus_topology::test_utils::make_unit_square_face(&mut topo),
            before: line,
            after: line,
            drift: 0.0,
            error: 0.0,
            turn: 0.0,
            moved: false,
            heights: [0.0, 10.0],
            vertex_heights: [0.0, 10.0],
            outward: 1.0,
            points: points.to_vec(),
        }
    }

    /// Review finding 3: plates `[0, 12] × [4, 4.2]` and `[−3.2, −3] × [0, 12]`
    /// on an r6 boss about the origin, shrunk to r4.8. The planes `x = −3.2`
    /// and `y = 4.2` cross 5.28 from the axis, inside the band, where neither
    /// plate's material meets the other's: no convex corner, so a refusal
    /// there is unproven, never a limit (the certificate read it as a limit).
    /// The block corner of the first finding, read the same way, stays one.
    #[test]
    fn only_a_convex_block_corner_is_a_limit() {
        let tolerance = Tolerance::new();
        let shrink = Radii {
            before: 6.0,
            after: 4.8,
        };
        // The plates meet nowhere and share no cap; a block's faces at its
        // corner share its top.
        let apart = Bond {
            meet: false,
            cap: false,
        };
        let capped = Bond {
            meet: false,
            cap: true,
        };
        // The faces' boundaries outside the r6 wall.
        let plate_top = plane([0.0, 1.0], 4.2, &[[4.29, 4.2], [12.0, 4.2]]);
        let plate_bottom = plane([0.0, -1.0], -4.0, &[[4.47, 4.0], [12.0, 4.0]]);
        let other_left = plane([-1.0, 0.0], 3.2, &[[-3.2, 5.08], [-3.2, 12.0]]);
        let other_right = plane([1.0, 0.0], -3.0, &[[-3.0, 5.17], [-3.0, 12.0]]);
        for (first, second) in [
            (&plate_top, &other_left),
            (&plate_top, &other_right),
            (&plate_bottom, &other_left),
            (&plate_bottom, &other_right),
        ] {
            let event = corner_event(first, second, shrink, apart, tolerance);
            assert!(
                event.is_none_or(|(kind, _)| kind == RefusalKind::Unproven),
                "{:?}",
                event.map(|(kind, _)| kind)
            );
        }
        // The reported crossing, and the convex-looking one beside it.
        for (first, second) in [(&plate_top, &other_left), (&plate_bottom, &other_left)] {
            assert_eq!(
                corner_event(first, second, shrink, apart, tolerance).map(|(kind, _)| kind),
                Some(RefusalKind::Unproven)
            );
        }

        // The block `[0, 64] × [0, 36]` about a boss axis at (59.75, 3.25),
        // in the boss's frame: its corner 5.35 out, shrunk from r8.5 to r5.
        let right = plane([1.0, 0.0], 4.25, &[[4.25, 7.36], [4.25, 32.75]]);
        let front = plane([0.0, -1.0], 3.25, &[[-59.75, -3.25], [-7.65, -3.25]]);
        let corner_shrink = Radii {
            before: 8.5,
            after: 5.0,
        };
        assert_eq!(
            corner_event(&right, &front, corner_shrink, capped, tolerance).map(|(kind, _)| kind),
            Some(RefusalKind::Limit)
        );
        // Without the cap it is no proven corner.
        assert_eq!(
            corner_event(&right, &front, corner_shrink, apart, tolerance).map(|(kind, _)| kind),
            Some(RefusalKind::Unproven)
        );
    }

    /// esaueng/remus#2448: the direct-edit qualifier's seed 69 rung 3,
    /// shrunk. A block `[0, 32] × [0, 44]` fused with an r9 boss at
    /// (3, −1), both seams chamfered 2, read in the boss's frame
    /// (`u = y + 1`, `v = 3 − x`): `y_min` is `u = 1`, `x_min` is `v = 3`,
    /// and they meet at the hidden block corner (1, 3). The `x_min` seam's
    /// chamfer plane crosses `y_min` at (1, 8.937), 0.007 inside the wall,
    /// on the far side of the hidden corner. Moving `y_min` out by 0.25
    /// carries that crossing out of the wall, which the certificate read as
    /// a hidden block corner crossing it: a limit, though the part rebuilt
    /// fresh keeps every face. It lies past the block's corner, so it is no
    /// corner of the body.
    #[test]
    fn a_crossing_beyond_the_hidden_corner_is_no_corner() {
        let tolerance = Tolerance::new();
        let radii = Radii {
            before: 9.0,
            after: 9.0,
        };
        let moved = |mut plane: SectionPlane, offset: f64| {
            plane.after.offset = offset;
            plane.moved = true;
            plane
        };
        let y_min = moved(
            plane(
                [-1.0, 0.0],
                -1.0,
                &[[1.0, -29.0], [1.0, -10.944_271_909_999_16]],
            ),
            -0.75,
        );
        let x_min = plane(
            [0.0, 1.0],
            3.0,
            &[[10.485_281_374_238_57, 3.0], [45.0, 3.0]],
        );
        let mut chamfer = plane(
            [-0.530_575_177_716_834_9, -0.847_637_883_055_464_3],
            -8.106_143_677_714_04,
            &[
                [7.615_435_799_431_166, 4.796_367_123_640_786_5],
                [10.485_281_374_238_571, 3.0],
            ],
        );
        chamfer.outward = -1.0;
        let capped = |_: &SectionPlane, _: &SectionPlane| Bond {
            meet: false,
            cap: true,
        };
        // The certificate's reading before the fix: a limit.
        assert_eq!(
            corner_event(&y_min, &chamfer, radii, capped(&y_min, &chamfer), tolerance)
                .map(|(kind, _)| kind),
            Some(RefusalKind::Limit)
        );
        // The hidden block corner stays inside the wall.
        assert!(corner_event(&y_min, &x_min, radii, capped(&y_min, &x_min), tolerance).is_none());
        let planes = [y_min, x_min, chamfer];
        assert!(beyond_hidden_corner(
            &planes, 0, 2, SPAN, radii, &capped, tolerance
        ));
        assert!(beyond_hidden_corner(
            &planes, 2, 0, SPAN, radii, &capped, tolerance
        ));
        // The proven corner itself is no crossing past another.
        assert!(!beyond_hidden_corner(
            &planes, 0, 1, SPAN, radii, &capped, tolerance
        ));

        // Without the block face there is no nearer corner to prove it.
        let alone = [planes[0].clone_for_test(), planes[2].clone_for_test()];
        assert!(!beyond_hidden_corner(
            &alone, 0, 1, SPAN, radii, &capped, tolerance
        ));
        // Nor when the nearer crossing is not proven a block corner.
        let apart = |_: &SectionPlane, _: &SectionPlane| Bond {
            meet: false,
            cap: false,
        };
        assert!(!beyond_hidden_corner(
            &planes, 0, 2, SPAN, radii, &apart, tolerance
        ));
        // Nor when the nearer corner leaves the wall too: moving `y_min` out
        // by 10 carries the block corner (1, 3) to (−9, 3), past r9.
        let far = moved(
            plane(
                [-1.0, 0.0],
                -1.0,
                &[[1.0, -29.0], [1.0, -10.944_271_909_999_16]],
            ),
            9.0,
        );
        let planes = [far, planes[1].clone_for_test(), planes[2].clone_for_test()];
        assert!(!beyond_hidden_corner(
            &planes, 0, 2, SPAN, radii, &capped, tolerance
        ));
        assert_eq!(
            corner_event(
                &planes[0],
                &planes[1],
                radii,
                capped(&planes[0], &planes[1]),
                tolerance
            )
            .map(|(kind, _)| kind),
            Some(RefusalKind::Limit)
        );
    }

    /// The heights every fixture plane spans.
    const SPAN: [f64; 2] = [0.0, 10.0];

    /// The seed 69 section of [`a_crossing_beyond_the_hidden_corner_is_no_corner`]
    /// with `y_min` moving from `u = from` to `u = to`: `y_min`, `x_min` and
    /// the `x_min` seam's chamfer.
    fn seed_69(from: f64, to: f64) -> Vec<SectionPlane> {
        let mut y_min = plane(
            [-1.0, 0.0],
            -from,
            &[[from, -29.0], [from, -10.944_271_909_999_16]],
        );
        y_min.after.offset = -to;
        y_min.moved = true;
        let x_min = plane(
            [0.0, 1.0],
            3.0,
            &[[10.485_281_374_238_57, 3.0], [45.0, 3.0]],
        );
        let mut chamfer = plane(
            [-0.530_575_177_716_834_9, -0.847_637_883_055_464_3],
            -8.106_143_677_714_04,
            &[
                [7.615_435_799_431_166, 4.796_367_123_640_786_5],
                [10.485_281_374_238_571, 3.0],
            ],
        );
        chamfer.outward = -1.0;
        vec![y_min, x_min, chamfer]
    }

    /// A stationary face on the line through `(1, a)` and `(0, a + k)`
    /// (`v = a + k·(1 − u)`), its boundary outside the r9 wall.
    fn competitor(a: f64, k: f64, points: &[[f64; 2]]) -> SectionPlane {
        let length = k.hypot(1.0);
        plane([k / length, 1.0 / length], (a + k) / length, points)
    }

    /// Review of #2486: the exemption must prove the hidden corner the
    /// nearest crossing along both its lines at every instant of the edit.
    /// A stationary fourth plane `v = 20·(1 − u)` cuts `y_min` at (1, 0) in
    /// the source, between the visible face and the corner (1, 3), and at
    /// (0.75, 5) after the move, past the corner (0.75, 3); it cuts `x_min`
    /// at `u = 0.85`, behind the corner before the move and in front of it
    /// after. The certificate read a crossing that left the hidden part at
    /// either end as clear, so it proved the corner first and dropped the
    /// limit. Each case is checked with the move run both ways, and a
    /// competitor that is between only in the middle of the move, or that
    /// cannot be read, keeps the crossing read too. Competitors proven
    /// clear (far away, parallel and apart) keep the exemption.
    #[test]
    fn a_nearer_crossing_at_any_instant_keeps_the_crossing_read() {
        let tolerance = Tolerance::new();
        let radii = Radii {
            before: 9.0,
            after: 9.0,
        };
        let capped = |_: &SectionPlane, _: &SectionPlane| Bond {
            meet: false,
            cap: true,
        };
        let fourth = || competitor(0.0, 20.0, &[[1.45, -9.0], [2.0, -20.0]]);
        // A competitor between only mid-move: `v = 4 − 80·(1 − u)` cuts
        // `y_min` at (1, 4), past the corner, and at (0.75, −16), outside
        // the wall, but at (0.875, −6) halfway, inside it and between.
        let middle = || competitor(4.0, -80.0, &[[0.7, -20.0], [0.74, -16.8]]);
        for (from, to) in [(1.0, 0.75), (0.75, 1.0)] {
            let planes = seed_69(from, to);
            // Without a competitor the exemption stands either way round.
            assert!(beyond_hidden_corner(
                &planes, 0, 2, SPAN, radii, &capped, tolerance
            ));
            assert!(beyond_hidden_corner(
                &planes, 2, 0, SPAN, radii, &capped, tolerance
            ));
            let corner = Crossing::of(&planes[0], &planes[1], radii, tolerance).unwrap();
            for (name, extra) in [("fourth", fourth()), ("middle", middle())] {
                // Between the face and the corner along `y_min` at some
                // instant: not proven clear.
                assert_eq!(
                    crosses_between(&planes[0], &corner, &extra, radii, tolerance),
                    Between::Possibly,
                    "{name} along y_min, {from} → {to}"
                );
                let mut with = seed_69(from, to);
                with.push(extra);
                assert!(
                    !beyond_hidden_corner(&with, 0, 2, SPAN, radii, &capped, tolerance),
                    "{name}, {from} → {to}"
                );
                assert!(
                    !beyond_hidden_corner(&with, 2, 0, SPAN, radii, &capped, tolerance),
                    "{name}, {from} → {to}"
                );
            }
            // Along `x_min` the fourth plane's crossing at `u = 0.85` lies
            // behind the corner at one end and in front of it at the other.
            assert_eq!(
                crosses_between(&planes[1], &corner, &fourth(), radii, tolerance),
                Between::Possibly,
                "fourth along x_min, {from} → {to}"
            );
        }

        let planes = seed_69(1.0, 0.75);
        let corner = Crossing::of(&planes[0], &planes[1], radii, tolerance).unwrap();
        // Clear competitors keep the exemption: a far face across the
        // section, and a face parallel to `y_min` beside it, past the
        // corner along `x_min` (one 0.5 on the other side would cut
        // `x_min` at (1.5, 3), nearer its face, and keep the crossing read).
        let far = plane([0.0, 1.0], -50.0, &[[0.0, -50.0], [10.0, -50.0]]);
        let beside = plane([-1.0, 0.0], -0.5, &[[0.5, -29.0], [0.5, -12.0]]);
        for clear in [far, beside] {
            assert_eq!(
                crosses_between(&planes[0], &corner, &clear, radii, tolerance),
                Between::Never
            );
            let mut with = seed_69(1.0, 0.75);
            with.push(clear);
            assert!(beyond_hidden_corner(
                &with, 0, 2, SPAN, radii, &capped, tolerance
            ));
        }
        // Ambiguous readings are no proof: the far face drafted, or a face
        // on `y_min`'s own plane.
        let mut drafted = plane([0.0, 1.0], -50.0, &[[0.0, -50.0], [10.0, -50.0]]);
        drafted.drift = 0.1;
        let mut coplanar = plane([-1.0, 0.0], -1.0, &[[1.0, 12.0], [1.0, 29.0]]);
        coplanar.after.offset = -0.75;
        coplanar.moved = true;
        for unread in [drafted, coplanar] {
            assert_eq!(
                crosses_between(&planes[0], &corner, &unread, radii, tolerance),
                Between::Possibly
            );
            let mut with = seed_69(1.0, 0.75);
            with.push(unread);
            assert!(!beyond_hidden_corner(
                &with, 0, 2, SPAN, radii, &capped, tolerance
            ));
        }
        // A proven corner only at some of the crossing's heights proves
        // nothing at the others.
        let mut short = seed_69(1.0, 0.75);
        short[1].heights = [0.0, 5.0];
        assert!(!beyond_hidden_corner(
            &short, 0, 2, SPAN, radii, &capped, tolerance
        ));
    }

    #[test]
    fn unknown_corner_heights_cannot_prove_coverage() {
        let radii = Radii {
            before: 9.0,
            after: 9.0,
        };
        let capped = |_: &SectionPlane, _: &SectionPlane| Bond {
            meet: false,
            cap: true,
        };
        for (from, to) in [(1.0, 0.75), (0.75, 1.0)] {
            let mut planes = seed_69(from, to);
            let exempt = |planes: &[SectionPlane]| {
                beyond_hidden_corner(planes, 0, 2, SPAN, radii, &capped, Tolerance::new())
            };
            assert!(exempt(&planes));
            // The overlap scan uses an unbounded interval for an unreadable edge.
            planes[1].heights = [f64::NEG_INFINITY, f64::INFINITY];
            assert!(!exempt(&planes));
            // A short arc may have its entire carrier circle in the scan.
            planes[1].heights = [-5.0, 15.0];
            planes[1].vertex_heights = [0.0, 5.0];
            assert!(!exempt(&planes));
        }
    }

    impl SectionPlane {
        fn clone_for_test(&self) -> Self {
            Self {
                face: self.face,
                before: self.before,
                after: self.after,
                drift: self.drift,
                error: self.error,
                turn: self.turn,
                moved: self.moved,
                heights: self.heights,
                vertex_heights: self.vertex_heights,
                outward: self.outward,
                points: self.points.clone(),
            }
        }
    }

    use remus_math::surfaces::CylindricalSurface;
    use remus_math::vec::Point3;
    use remus_topology::edge::Edge;
    use remus_topology::face::Face;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    /// A face bounded by the polygon `points`, on `surface`.
    fn polygon(topo: &mut Topology, points: &[[f64; 3]], surface: FaceSurface) -> FaceId {
        let vertices: Vec<_> = points
            .iter()
            .map(|&[x, y, z]| topo.add_vertex(Vertex::new(Point3::new(x, y, z), 1e-7)))
            .collect();
        let edges = (0..vertices.len())
            .map(|index| {
                let edge = Edge::new(
                    vertices[index],
                    vertices[(index + 1) % vertices.len()],
                    EdgeCurve::Line,
                );
                OrientedEdge::new(topo.add_edge(edge), true)
            })
            .collect();
        let wire = topo.add_wire(Wire::new(edges, true).unwrap());
        topo.add_face(Face::new(wire, vec![], surface))
    }

    /// A quarter of a vertical wall of `radius` about `center`, over
    /// `heights`, beside the plane faces `sides`: what the certificate reads.
    fn wall_beside(
        topo: &mut Topology,
        center: [f64; 3],
        radius: f64,
        heights: [f64; 2],
        sides: &[FaceId],
    ) -> (FaceId, BTreeMap<usize, Vec<FaceId>>) {
        let [x, y, z] = center;
        let carrier = CylindricalSurface::with_ref_dir(
            Point3::new(x, y, z),
            Vec3::new(0.0, 0.0, 1.0),
            radius,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let wall = polygon(
            topo,
            &[
                [x + radius, y, heights[0]],
                [x, y + radius, heights[0]],
                [x, y + radius, heights[1]],
                [x + radius, y, heights[1]],
            ],
            FaceSurface::Cylinder(carrier),
        );
        let edge_faces = sides
            .iter()
            .enumerate()
            .map(|(index, &side)| (index, vec![wall, side]))
            .collect();
        (wall, edge_faces)
    }

    fn refuses(
        topo: &Topology,
        edge_faces: &BTreeMap<usize, Vec<FaceId>>,
        moved: FaceId,
        plane: (Vec3, f64),
    ) -> Option<RefusalKind> {
        let planes = BTreeMap::from([(moved.index(), plane)]);
        match certify(topo, edge_faces, &Motion::Planes(&planes), Tolerance::new()) {
            Ok(()) => None,
            Err(OffsetError::TopologyChange { kind, .. }) => Some(kind),
            Err(other) => panic!("unexpected {other}"),
        }
    }

    /// Review re-check 3, finding 1: the steep-draft regression with its
    /// widths and slope scaled by 2²⁰. The plane's tilt, 9.54e-13, is below
    /// the angular tolerance, but over a region a billion wide its height
    /// changes by far more than the linear one: a side plane, moved to start
    /// at x = 734 003 200, past the boss's edge at 629 145 600.
    #[test]
    fn a_tilt_below_the_angular_tolerance_is_no_rim_over_a_wide_region() {
        let scale = 1_048_576.0;
        let slope = 1e6 * scale;
        let top = 1e-4;
        let mut topo = Topology::new();
        let left = polygon(
            &mut topo,
            &[
                [0.0, 200.0 * scale, 0.0],
                [0.0, 3400.0 * scale, 0.0],
                [slope * top, 3400.0 * scale, top],
                [slope * top, 200.0 * scale, top],
            ],
            FaceSurface::Plane {
                normal: Vec3::new(1.0, 0.0, -slope),
                d: 0.0,
            },
        );
        let (_, edge_faces) = wall_beside(
            &mut topo,
            [-400.0 * scale, 1000.0 * scale, 0.0],
            1000.0 * scale,
            [0.0, top],
            &[left],
        );
        let moved = (Vec3::new(1.0, 0.0, -slope), 700.0 * scale);
        assert!(refuses(&topo, &edge_faces, left, moved).is_some());
    }

    /// Finding 2: `x = 2²⁰ z` replaced by `x = 2²² z` beside an r1700 boss
    /// at x = −1000, over z ∈ [−2⁻¹², 2⁻¹²]. The middle line is the same,
    /// but the drift grows from 256 to 1024 and near the top the plane no
    /// longer cuts the boss: the replacement is a change.
    #[test]
    fn a_replacement_with_the_same_middle_line_is_a_change() {
        let height = 2f64.powi(-12);
        let mut topo = Topology::new();
        let left = polygon(
            &mut topo,
            &[
                [-256.0, -2000.0, -height],
                [-256.0, 2000.0, -height],
                [256.0, 2000.0, height],
                [256.0, -2000.0, height],
            ],
            FaceSurface::Plane {
                normal: Vec3::new(1.0, 0.0, -1_048_576.0),
                d: 0.0,
            },
        );
        let (_, edge_faces) = wall_beside(
            &mut topo,
            [-1000.0, 0.0, 0.0],
            1700.0,
            [-height, height],
            &[left],
        );
        let replaced = (Vec3::new(1.0, 0.0, -4_194_304.0), 0.0);
        assert_eq!(
            refuses(&topo, &edge_faces, left, replaced),
            Some(RefusalKind::Unproven)
        );
    }

    /// Finding 3: a wall about (−32768, 0, 2³⁰), r280000, over a height of
    /// 2⁻²², beside the plane −2⁻³⁹ x + z = 2³⁰ moved to d = 2³⁰ − 2⁻²².
    /// Exactly, the moved plane reaches 294 912 from the axis at the top,
    /// past the wall; read with `normal · origin` rounded, the plane seems to
    /// stop at 262 144. The rounding bound makes the reading undecided.
    #[test]
    fn rounding_far_from_the_origin_widens_the_reading() {
        let base = 2f64.powi(30);
        let height = 2f64.powi(-22);
        let tilt = 2f64.powi(-39);
        let mut topo = Topology::new();
        let side = polygon(
            &mut topo,
            &[
                [0.0, -300_000.0, base],
                [0.0, 300_000.0, base],
                [131_072.0, 300_000.0, base + height],
                [131_072.0, -300_000.0, base + height],
            ],
            FaceSurface::Plane {
                normal: Vec3::new(-tilt, 0.0, 1.0),
                d: base,
            },
        );
        let (_, edge_faces) = wall_beside(
            &mut topo,
            [-32768.0, 0.0, base],
            280_000.0,
            [base, base + height],
            &[side],
        );
        let moved = (Vec3::new(-tilt, 0.0, 1.0), base - height);
        assert_eq!(
            refuses(&topo, &edge_faces, side, moved),
            Some(RefusalKind::Unproven)
        );
    }

    #[test]
    fn crossing_reads_strict_touching_grazing_and_clear_paths() {
        let margin = 1e-6;
        // A hidden corner leaving, reaching the wall, or staying inside.
        assert_eq!(
            crossing(-1.0, 1.0, -1.0, margin, 0.0),
            Some(RefusalKind::Limit)
        );
        assert_eq!(
            crossing(-1.0, 1e-7, -1.0, margin, 0.0),
            Some(RefusalKind::Limit)
        );
        assert_eq!(crossing(-1.0, -2.0, -2.0, margin, 0.0), None);
        // An exposed corner entering, passing through, grazing or clear.
        assert_eq!(
            crossing(1.0, -1.0, -1.0, margin, 0.0),
            Some(RefusalKind::Limit)
        );
        assert_eq!(
            crossing(1.0, 1.0, -0.5, margin, 0.0),
            Some(RefusalKind::Limit)
        );
        assert_eq!(
            crossing(1.0, 1.0, 1e-7, margin, 0.0),
            Some(RefusalKind::Unproven)
        );
        assert_eq!(crossing(1.0, 2.0, 0.5, margin, 0.0), None);
        // A corner on the wall in the source: out of it is a change, into
        // it is how the source already reads it.
        assert_eq!(
            crossing(0.0, 1.0, 0.0, margin, 0.0),
            Some(RefusalKind::Limit)
        );
        assert_eq!(
            crossing(0.0, 0.0, 0.0, margin, 0.0),
            Some(RefusalKind::Limit)
        );
        assert_eq!(crossing(0.0, -1.0, -1.0, margin, 0.0), None);
    }

    /// A drafted plane's heights each keep their side, or each cross, before
    /// the middle line's reading decides; anything between is unproven.
    #[test]
    fn a_drift_widens_every_reading() {
        let margin = 1e-6;
        let drift = 0.1;
        assert_eq!(crossing(-1.0, -1.0, -1.0, margin, drift), None);
        assert_eq!(crossing(1.0, 1.0, 0.5, margin, drift), None);
        assert_eq!(
            crossing(-1.0, 1.0, -1.0, margin, drift),
            Some(RefusalKind::Limit)
        );
        assert_eq!(
            crossing(1.0, 1.0, -0.5, margin, drift),
            Some(RefusalKind::Limit)
        );
        // Within the drift of the wall at either end, or grazing it.
        assert_eq!(
            crossing(-1.0, -0.05, -1.0, margin, drift),
            Some(RefusalKind::Unproven)
        );
        assert_eq!(
            crossing(0.05, -1.0, -1.0, margin, drift),
            Some(RefusalKind::Unproven)
        );
        assert_eq!(
            crossing(1.0, 1.0, 0.05, margin, drift),
            Some(RefusalKind::Unproven)
        );
        // A tangent source corner moving inside no longer passes unread.
        assert_eq!(
            crossing(0.0, -1.0, -1.0, margin, drift),
            Some(RefusalKind::Unproven)
        );
    }

    #[test]
    fn a_drafted_plane_moves_its_line_with_the_height() {
        let w = Vec3::new(0.0, 0.0, 1.0);
        let frame = Frame {
            origin: remus_math::vec::Point3::new(0.0, 0.0, 0.0),
            u: Vec3::new(1.0, 0.0, 0.0),
            v: w.cross(Vec3::new(1.0, 0.0, 0.0)),
            w,
        };
        let tolerance = Tolerance::new();
        // x − z/10000 = 7: the line x = 7 + z/10000.
        let Section::Side(line) = frame.line(Vec3::new(1.0, 0.0, -1e-4), 7.0, tolerance, 100.0)
        else {
            panic!("a drafted plane is a side")
        };
        for z in [0.0, 9.0, 18.0] {
            assert!(
                (line.at(z).offset - 1e-4f64.mul_add(z, 7.0)).abs() < 1e-12,
                "z {z}"
            );
        }
        // The same tilt over a region a billion wide is no rim.
        assert!(matches!(
            frame.line(Vec3::new(1e-13, 0.0, 1.0), 3.0, tolerance, 1e9),
            Section::Side(_)
        ));
        // A rim plane is no line of the section; a face within 5e-13 of
        // across the axis (`x = 10⁶ · z`) still is one.
        assert!(matches!(frame.line(w, 3.0, tolerance, 100.0), Section::Rim));
        assert!(matches!(
            frame.line(Vec3::new(1e-13, 0.0, 1.0), 3.0, tolerance, 100.0),
            Section::Rim
        ));
        let Section::Side(steep) = frame.line(Vec3::new(1.0, 0.0, -1e6), 0.0, tolerance, 100.0)
        else {
            panic!("a steep plane is a side")
        };
        assert!(
            (steep.at(1e-4).offset - 100.0).abs() < 1e-6,
            "{}",
            steep.at(1e-4).offset
        );
    }

    #[test]
    fn corners_and_reaches_are_exact() {
        let tolerance = Tolerance::new();
        let x = Line {
            normal: [1.0, 0.0],
            offset: 4.25,
            slope: 0.0,
            error: 0.0,
            slope_error: 0.0,
            turn: 0.0,
        };
        let y = Line {
            normal: [0.0, -1.0],
            offset: 3.25,
            slope: 0.0,
            error: 0.0,
            slope_error: 0.0,
            turn: 0.0,
        };
        let (point, sine) = corner(x, y, tolerance).unwrap();
        assert!((sine - 1.0).abs() < 1e-15);
        assert!((point[0] - 4.25).abs() < 1e-15 && (point[1] + 3.25).abs() < 1e-15);
        assert!(corner(x, x, tolerance).is_none());
        assert!((segment_reach([-3.0, 4.0], [3.0, 4.0]) - 4.0).abs() < 1e-15);
        assert!((segment_reach([3.0, 4.0], [6.0, 8.0]) - 5.0).abs() < 1e-15);
    }
}
