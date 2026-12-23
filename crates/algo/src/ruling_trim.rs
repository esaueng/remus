//! Cylinder faces bounded only by rulings and by circles across the axis,
//! read exactly along a ruling.
//!
//! A cylinder face whose every boundary edge is a straight ruling (a line
//! along the axis on the cylinder) or an arc of a circle across the axis on
//! the cylinder has, in its `(u, v)` chart, a boundary of vertical and
//! horizontal segments. Along any ruling `u` clear of the vertical ones, the
//! face is therefore exactly the set of levels `v` with an odd number of arc
//! crossings below them: below the lowest crossing the ruling is off the
//! face, and every crossing of a horizontal boundary segment toggles it. That
//! needs no wire to close in the chart. A boss wall unified across a block's
//! top, a band whose bottom rim steps round the block along two rulings and
//! an arc on the block's top while its top rim is a whole circle, is read as
//! exactly as a rectangle.
//!
//! Each use of an edge in a wire counts once, so a slit (an arc run once in
//! each direction) toggles twice and leaves material on both sides, as it
//! is.
//!
//! Every breakpoint is a vertex's own chart angle, read once per vertex in
//! the cylinder's frame: an arc ends at exactly the angle its neighbouring
//! ruling stands at, never at an angle rebuilt from its parameter sweep, so
//! the breakpoints close on each other wherever the face is placed. The
//! reading carries a margin, a length: the largest tolerance any of the
//! face's vertices or edges states, plus a bound on the rounding of a chart
//! read at the magnitude of the face's coordinates (the read is relative to
//! the cylinder's origin, but every coordinate is rounded at its own
//! magnitude). Points within the caller's band plus that margin of a ruling,
//! an arc end or an arc level are left undecided, and so is every ruling
//! the boundary crosses an odd number of times (an inconsistent reading),
//! so a crossing count the reading cannot certify is never reported. A face
//! whose margin is not small against it (a sixteenth of its radius, its
//! height or its angular span) is not read at all: its undecided band would
//! cover much of it.

use std::f64::consts::TAU;

use remus_math::compact_sort::CompactSort;
use remus_math::surfaces::CylindricalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::{Face, FaceSurface};

/// Rounding bound, in units of `f64::EPSILON` times the magnitude of the
/// face's coordinates, on a chart angle times the radius or a chart level
/// read from a point: the point's own rounding, the subtraction of the
/// cylinder's origin, three dot products against unit axes and `atan2`.
/// Generous by design; it only widens the undecided band.
const CHART_ROUNDING: f64 = 64.0;

/// One arc of a circle across the axis on the cylinder, in the cylinder's
/// chart: it covers `u` from `start` turning with `u` through `start +
/// sweep` (`end`, an angle read from a vertex, not rebuilt from `sweep`) at
/// level `v`. A whole circle has `sweep == 2π`.
#[derive(Debug, Clone, Copy)]
struct Arc {
    start: f64,
    end: f64,
    sweep: f64,
    v: f64,
}

/// A cylinder face's boundary read as rulings and arcs. See the module docs.
#[derive(Debug, Clone)]
pub struct RulingTrim {
    radius: f64,
    arcs: Vec<Arc>,
    /// The chart `u` of every ruling edge, in `[0, 2π)`.
    rulings: Vec<f64>,
    /// A length added to every caller's band: the largest stated tolerance
    /// of the face's vertices and edges, plus the chart rounding bound at
    /// the face's coordinate magnitude.
    margin: f64,
}

/// The angle `u` brought into `[0, 2π)`.
fn wrap(u: f64) -> f64 {
    let wrapped = u.rem_euclid(TAU);
    if wrapped >= TAU { 0.0 } else { wrapped }
}

/// The angular distance between two chart angles, at most `π`.
fn angular_gap(a: f64, b: f64) -> f64 {
    let d = wrap(a - b);
    d.min(TAU - d)
}

/// The largest magnitude of a point's coordinates.
fn magnitude(point: Point3) -> f64 {
    point.x().abs().max(point.y().abs()).max(point.z().abs())
}

impl RulingTrim {
    /// Read `face` on `surface`, when every edge of every wire is a ruling or
    /// an arc of a circle across the axis on the cylinder (each within ten
    /// linear tolerances plus the margin), and the vertices' chart readings
    /// agree with the edges they bound within the margin. `None` otherwise,
    /// when the face has no arc, or when the margin is not small against the
    /// face: over a sixteenth of the radius or of the arcs' height range, or
    /// spanning a chord whose angle is over a sixteenth of the widest arc's.
    #[must_use]
    pub fn read(topo: &Topology, face: &Face, tol: Tolerance) -> Option<Self> {
        let FaceSurface::Cylinder(surface) = face.surface() else {
            return None;
        };
        let radius = surface.radius();
        let axis = surface.axis();
        let wires: Vec<_> = std::iter::once(face.outer_wire())
            .chain(face.inner_wires().iter().copied())
            .collect();
        // The face's coordinate magnitude and its loosest stated tolerance.
        let mut scale = magnitude(surface.origin()).max(radius);
        let mut stated = 0.0f64;
        for &wire in &wires {
            for oriented in topo.wire(wire).ok()?.edges() {
                let edge = topo.edge(oriented.edge()).ok()?;
                stated = stated.max(edge.tolerance().unwrap_or(0.0));
                for vid in [edge.start(), edge.end()] {
                    let vertex = topo.vertex(vid).ok()?;
                    scale = scale.max(magnitude(vertex.point()));
                    stated = stated.max(vertex.tolerance());
                }
            }
        }
        let margin = stated + CHART_ROUNDING * f64::EPSILON * scale;
        if !(margin.is_finite() && radius.is_finite() && radius > margin) {
            return None;
        }
        let near = 10.0 * tol.linear + margin;
        let slack = near / radius;
        let turns_with_u = surface.x_axis().cross(surface.y_axis()).dot(axis) > 0.0;
        let on_cylinder = |point: Point3| {
            let offset = point - surface.origin();
            let radial = offset - axis * offset.dot(axis);
            (radial.length() - radius).abs() <= near
        };
        let mut arcs = Vec::new();
        let mut rulings = Vec::new();
        for &wire in &wires {
            for oriented in topo.wire(wire).ok()?.edges() {
                let edge = topo.edge(oriented.edge()).ok()?;
                let start = topo.vertex(edge.start()).ok()?.point();
                let end = topo.vertex(edge.end()).ok()?.point();
                if !(on_cylinder(start) && on_cylinder(end)) {
                    return None;
                }
                // Each vertex's chart reading; the same vertex always reads
                // the same, so arcs and rulings meeting at it share it.
                let (u_start, v_start) = surface.project_point(start);
                let (u_end, v_end) = surface.project_point(end);
                match edge.curve() {
                    EdgeCurve::Line => {
                        let run = end - start;
                        let along = run.dot(axis);
                        if (run - axis * along).length() > near
                            || angular_gap(u_start, u_end) > slack
                        {
                            return None;
                        }
                        rulings.push(wrap(u_start));
                    }
                    EdgeCurve::Circle(circle) => {
                        let offset = circle.center() - surface.origin();
                        let off_axis = (offset - axis * offset.dot(axis)).length();
                        let normal = circle.normal();
                        let level = offset.dot(axis);
                        // A rim tilted off the axis's normal plane rises and
                        // falls by `R sin θ` round the turn; it is read as one
                        // level only when that, with the cross product's
                        // rounding, fits inside the margin every reading
                        // leaves undecided about the level.
                        let rise = circle.radius()
                            * 4.0f64.mul_add(f64::EPSILON, normal.cross(axis).length());
                        if off_axis > near
                            || (circle.radius() - radius).abs() > near
                            || !rise.is_finite()
                            || rise > margin
                            || (v_start - level).abs() > near
                            || (v_end - level).abs() > near
                        {
                            return None;
                        }
                        let (t0, t1) = edge.strict_domain().ok()?;
                        let domain_sweep = t1 - t0;
                        if !(domain_sweep > 0.0 && domain_sweep <= TAU + 1e-12) {
                            return None;
                        }
                        // The arc runs from its start vertex with the circle's
                        // parameter; the chart's `u` turns the same way when
                        // the two normals agree.
                        let with_u = (normal.dot(axis) > 0.0) == turns_with_u;
                        let (low, high) = if with_u {
                            (wrap(u_start), wrap(u_end))
                        } else {
                            (wrap(u_end), wrap(u_start))
                        };
                        if edge.start() == edge.end() {
                            // A whole circle: its parameter must make the
                            // whole turn.
                            if TAU - domain_sweep > slack {
                                return None;
                            }
                            arcs.push(Arc {
                                start: low,
                                end: low,
                                sweep: TAU,
                                v: level,
                            });
                            continue;
                        }
                        // Two distinct ends: the chart sweep between them must
                        // agree with the parameter's, and neither be within
                        // the margin of nothing or of a whole turn.
                        let sweep = wrap(high - low);
                        if sweep <= slack
                            || TAU - sweep <= slack
                            || (sweep - domain_sweep).abs() > 2.0 * slack
                        {
                            return None;
                        }
                        arcs.push(Arc {
                            start: low,
                            end: high,
                            sweep,
                            v: level,
                        });
                    }
                    EdgeCurve::NurbsCurve(_)
                    | EdgeCurve::Ellipse(_)
                    | EdgeCurve::Hyperbola(_)
                    | EdgeCurve::Parabola(_) => return None,
                }
            }
        }
        // A face whose margin is not small against it is not read: a point
        // within the margin of a boundary entity is no more on the face than
        // off it, and when that band covers much of the face a ray's hits
        // through it all go undecided and drop out of the vote. Read as the
        // sample fallback does: the margin within a sixteenth of the radius
        // and of the arcs' height range, and the angle of the chord it spans
        // within a sixteenth of the widest arc. A face with no arc has no
        // height range and is not read either.
        let span = arcs.iter().map(|arc| arc.sweep).fold(0.0f64, f64::max);
        let (lowest, highest) = arcs
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), arc| {
                (lo.min(arc.v), hi.max(arc.v))
            });
        let chord_angle = 2.0 * (margin / (2.0 * radius)).min(1.0).asin();
        let small = |extent: f64| 16.0 * margin <= extent;
        if !(small(radius) && small(highest - lowest) && 16.0 * chord_angle <= span) {
            return None;
        }
        Some(Self {
            radius,
            arcs,
            rulings,
            margin,
        })
    }

    /// Whether the arc covers chart angle `u` strictly inside, clear of its
    /// ends by `slack` radians.
    fn covers(arc: &Arc, u: f64, slack: f64) -> Option<bool> {
        if arc.sweep >= TAU {
            return Some(true);
        }
        if angular_gap(u, arc.start) <= slack || angular_gap(u, arc.end) <= slack {
            return None;
        }
        Some(wrap(u - arc.start) < arc.sweep)
    }

    /// The levels where the ruling at chart angle `u` crosses the boundary,
    /// in order, or `None` when `u` is within `band` plus the margin (a
    /// length on the cylinder) of a ruling edge or an arc end, or the
    /// ruling crosses the boundary an odd number of times.
    ///
    /// The length becomes an angle as the chord it spans: a point `d` from a
    /// ruling in the model is up to `2 asin(d / 2R)` round from it, more
    /// than `d / R`.
    fn crossings(&self, u: f64, band: f64) -> Option<Vec<f64>> {
        let slack = 2.0 * ((band + self.margin) / (2.0 * self.radius)).min(1.0).asin();
        if slack.is_nan() {
            return None;
        }
        let u = wrap(u);
        if self
            .rulings
            .iter()
            .any(|&ruling| angular_gap(u, ruling) <= slack)
        {
            return None;
        }
        let mut levels = Vec::new();
        for arc in &self.arcs {
            if Self::covers(arc, u, slack)? {
                levels.push(arc.v);
            }
        }
        if levels.len() % 2 != 0 {
            return None;
        }
        levels.compact_sort_unstable_by(f64::total_cmp);
        Some(levels)
    }

    /// Whether the chart point `(u, v)` lies on the face: `None` within
    /// `band` plus the margin of the boundary, or on a ruling the reading
    /// cannot certify.
    #[must_use]
    pub fn contains(&self, (u, v): (f64, f64), band: f64) -> Option<bool> {
        let levels = self.crossings(u, band)?;
        if levels
            .iter()
            .any(|&level| (level - v).abs() <= band + self.margin)
        {
            return None;
        }
        Some(levels.iter().filter(|&&level| level < v).count() % 2 == 1)
    }

    /// Whether the chart point `(u, v)` lies on one of the face's boundary
    /// arcs: an arc at a level within `band` plus the margin of `v` covers
    /// `u`. `None` within `band` plus the margin of a ruling edge or an arc
    /// end, or where the ruling at `u` crosses the boundary an odd number of
    /// times.
    #[must_use]
    pub fn on_arc(&self, (u, v): (f64, f64), band: f64) -> Option<bool> {
        let levels = self.crossings(u, band)?;
        Some(
            levels
                .iter()
                .any(|&level| (level - v).abs() <= band + self.margin),
        )
    }

    /// Whether the stretch of level `v` running from chart angle `from` with
    /// `u` through `sweep`, from one boundary of the face to another, lies
    /// off the face.
    ///
    /// Along a level the reading only changes at a ruling edge or an arc
    /// end (the stops), so it is constant across each gap between them. The
    /// stretch is off when each of its ends lies on a stop past which the
    /// face resumes at this level (the gap beyond decided on) and the middle
    /// of every gap along it is decided off by [`Self::contains`]. Only stops within the
    /// margin (the face's stated tolerances and the reading's rounding, as
    /// an angle, the chord it spans) of each other, or of the stretch's
    /// ends, are one point, and only while their whole chain lies within the
    /// margin: a wider gap is read whatever its width, so a sliver of the
    /// face narrower than `band` beside an end or between two stops, which
    /// [`Self::contains`] cannot decide, makes the stretch undecided rather
    /// than off. A stop between two gaps off the face carries no material at
    /// this level either: a ruling used once has the face on one side, one
    /// used once each way on both, and an arc's end lies off the level.
    /// A stretch ending off the face but not where the face resumes (on no
    /// stop, or on one at another level) ends on some other curve there
    /// (another section crossing the level), which this reading says
    /// nothing of; it is left undecided, so a caller dropping the stretch
    /// never leaves that curve hanging.
    /// `false` when the stretch is no wider than twice `band` plus the margin
    /// (as an angle) or makes a whole turn, the face is not decided to
    /// resume past either end, or a gap is not decided off.
    #[must_use]
    pub fn level_stretch_off(&self, from: f64, sweep: f64, v: f64, band: f64) -> bool {
        let chord_angle = |length: f64| 2.0 * (length / (2.0 * self.radius)).min(1.0).asin();
        let slack = chord_angle(band + self.margin);
        let merge = chord_angle(self.margin);
        if !(slack.is_finite() && merge.is_finite() && sweep > 2.0 * slack && sweep < TAU) {
            return false;
        }
        let arc_ends = self
            .arcs
            .iter()
            .filter(|arc| arc.sweep < TAU)
            .flat_map(|arc| [arc.start, arc.end]);
        // Each stop's angle along the stretch.
        let along: Vec<f64> = self
            .rulings
            .iter()
            .copied()
            .chain(arc_ends)
            .map(|stop| wrap(stop - from))
            .collect();
        // Both ends on the face's boundary at this level: on a stop, with
        // the face resuming past it (a stop at another level, such as an
        // arc end below the stretch, has no face beside it here).
        if !(self.face_resumes_past(&along, sweep, 1.0, from, v, band, merge)
            && self.face_resumes_past(&along, 0.0, -1.0, from, v, band, merge))
        {
            return false;
        }
        // Those past its end (before its start) are left out.
        let mut stops: Vec<f64> = along
            .into_iter()
            .filter(|&a| a <= sweep)
            .chain([0.0, sweep])
            .collect();
        stops.compact_sort_unstable_by(f64::total_cmp);
        // Stops chained within `merge` of each other are one point only
        // while the whole chain is: a longer chain (stops staggered across
        // the stretch, from boundaries at other levels) hides what lies
        // between them, so it leaves the stretch undecided.
        let mut chain_start = 0.0;
        let mut read = 0usize;
        for pair in stops.windows(2) {
            if pair[1] - pair[0] <= merge {
                if pair[1] - chain_start > merge {
                    return false;
                }
                continue;
            }
            if self.contains((wrap(from + 0.5 * (pair[0] + pair[1])), v), band) != Some(false) {
                return false;
            }
            read += 1;
            chain_start = pair[1];
        }
        read > 0
    }

    /// Whether the end of a stretch at `at` along it (stops `along`, angles
    /// from `from`) lies on a stop whose gap on the far side, read away from
    /// the stretch (`outward` `+1` past its end, `-1` before its start), is
    /// decided on the face at level `v`. Stops chained within `merge` of
    /// each other through the end, on both its sides, are one point while
    /// the whole chain is; a longer chain, or an end on no stop, is not
    /// read.
    #[allow(clippy::too_many_arguments)]
    fn face_resumes_past(
        &self,
        along: &[f64],
        at: f64,
        outward: f64,
        from: f64,
        v: f64,
        band: f64,
        merge: f64,
    ) -> bool {
        // Each stop's distance past the end, away from the stretch, and
        // behind it, into the stretch.
        let mut past: Vec<f64> = along.iter().map(|&a| wrap(outward * (a - at))).collect();
        past.compact_sort_unstable_by(f64::total_cmp);
        let mut behind: Vec<f64> = past.iter().map(|&d| TAU - d).collect();
        behind.compact_sort_unstable_by(f64::total_cmp);
        // The chain of stops through the end, both ways: it is one point
        // only while its whole width is within `merge`, inside the stretch
        // as well as past it.
        let mut inner = None;
        for &w in behind.iter().take_while(|&&w| w <= merge) {
            if w - inner.unwrap_or(0.0) > merge {
                break;
            }
            inner = Some(w);
        }
        let mut edge = None;
        for &d in &past {
            if d - edge.unwrap_or(0.0) <= merge {
                edge = Some(d);
                continue;
            }
            // No stop at the end, or a chain wider than `merge`.
            if inner.is_none() && edge.is_none() {
                return false;
            }
            let outer = edge.unwrap_or(0.0);
            if inner.unwrap_or(0.0) + outer > merge {
                return false;
            }
            let probe = at + outward * 0.5 * (outer + d);
            return self.contains((wrap(from + probe), v), band) == Some(true);
        }
        false
    }

    /// A point on the face, decided by [`Self::contains`] at `band`: on the
    /// ruling midway across a gap between ruling edges and arc ends, at the
    /// middle of the longest stretch of the face along it. The gaps are
    /// tried widest first, and a gap whose ruling crosses no material (the
    /// part of the cylinder the face leaves out) is passed over. `None` when
    /// no gap gives a point the containment test accepts.
    #[must_use]
    pub fn interior(&self, surface: &CylindricalSurface, band: f64) -> Option<Point3> {
        let mut stops: Vec<f64> = self.rulings.clone();
        for arc in self.arcs.iter().filter(|arc| arc.sweep < TAU) {
            stops.push(arc.start);
            stops.push(arc.end);
        }
        // Midpoints of the gaps between consecutive stops, widest first.
        let mut candidates: Vec<(f64, f64)> = if stops.is_empty() {
            vec![(TAU, 0.0)]
        } else {
            stops.compact_sort_unstable_by(f64::total_cmp);
            let last = stops[stops.len() - 1];
            std::iter::once((stops[0] + TAU - last, last))
                .chain(stops.windows(2).map(|pair| (pair[1] - pair[0], pair[0])))
                .map(|(gap, from)| (gap, wrap(0.5f64.mul_add(gap, from))))
                .collect()
        };
        candidates.compact_sort_by(|a, b| b.0.total_cmp(&a.0));
        let reach = band + self.margin;
        for (gap, u) in candidates {
            if gap * self.radius <= 2.0 * reach {
                break;
            }
            let Some(levels) = self.crossings(u, band) else {
                continue;
            };
            let (length, low) = levels
                .chunks_exact(2)
                .map(|pair| (pair[1] - pair[0], pair[0]))
                .fold((0.0, 0.0), |best, candidate| {
                    if candidate.0 > best.0 {
                        candidate
                    } else {
                        best
                    }
                });
            if length <= 2.0 * reach {
                continue;
            }
            let point = surface.evaluate(u, 0.5f64.mul_add(length, low));
            if self.contains(surface.project_point(point), band) == Some(true) {
                return Some(point);
            }
        }
        None
    }
}

#[cfg(test)]
pub mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]
    use super::*;
    use remus_math::curves::Circle3D;
    use remus_math::vec::Vec3;
    use remus_topology::edge::Edge;
    use remus_topology::face::FaceId;
    use remus_topology::vertex::{Vertex, VertexId};
    use remus_topology::wire::{OrientedEdge, Wire};

    /// One boundary edge in the chart: from `(u, v)` to `(u, v)`, an arc
    /// turning with `u` when `arc`, a ruling otherwise.
    pub type ChartEdge = ((f64, f64), (f64, f64), bool);

    /// A face on `surface` bounded by `loops` (the first outer), each a
    /// chain of chart edges whose ends are shared vertices; the wire runs
    /// each edge forward or reversed as the chain needs.
    pub fn chart_face(
        topo: &mut Topology,
        surface: &CylindricalSurface,
        loops: &[&[ChartEdge]],
    ) -> FaceId {
        let mut vertices: Vec<((f64, f64), VertexId)> = Vec::new();
        let mut vertex = |topo: &mut Topology, at: (f64, f64)| {
            if let Some(&(_, id)) = vertices.iter().find(|(key, _)| *key == at) {
                return id;
            }
            let id = topo.add_vertex(Vertex::new(surface.evaluate(at.0, at.1), 1e-7));
            vertices.push((at, id));
            id
        };
        let mut wires = Vec::new();
        for chain in loops {
            let mut oriented = Vec::new();
            let mut at = chain[0].0;
            for &(from, to, arc) in *chain {
                let (a, b) = (vertex(topo, from), vertex(topo, to));
                let curve = if arc {
                    EdgeCurve::Circle(
                        Circle3D::new_with_ref(
                            surface.origin() + surface.axis() * from.1,
                            surface.axis(),
                            surface.radius(),
                            surface.x_axis(),
                        )
                        .unwrap(),
                    )
                } else {
                    EdgeCurve::Line
                };
                let mut edge = Edge::new(a, b, curve);
                if arc {
                    let sweep = if a == b { TAU } else { wrap(to.0 - from.0) };
                    edge.set_trim(Some((from.0, from.0 + sweep)));
                }
                let forward = at == from;
                at = if forward { to } else { from };
                oriented.push(OrientedEdge::new(topo.add_edge(edge), forward));
            }
            wires.push(topo.add_wire(Wire::new(oriented, true).unwrap()));
        }
        topo.add_face(Face::new(
            wires[0],
            wires[1..].to_vec(),
            FaceSurface::Cylinder(surface.clone()),
        ))
    }

    /// An R2 wall about `z` through `(x, y, 0)`: its top rim a whole circle at
    /// `z = 10`, its bottom rim at `z = 0` stepping up to `z = 5` over
    /// `u` in `[0.2, 1.8]` (a boss wall unified across a block's top).
    fn stepped_wall(topo: &mut Topology, (x, y): (f64, f64)) -> (FaceId, CylindricalSurface) {
        let surface =
            CylindricalSurface::new(Point3::new(x, y, 0.0), Vec3::new(0.0, 0.0, 1.0), 2.0).unwrap();
        let bottom: &[ChartEdge] = &[
            ((1.8, 0.0), (0.2, 0.0), true),
            ((0.2, 0.0), (0.2, 5.0), false),
            ((0.2, 5.0), (1.8, 5.0), true),
            ((1.8, 5.0), (1.8, 0.0), false),
        ];
        let top: &[ChartEdge] = &[((0.0, 10.0), (0.0, 10.0), true)];
        (chart_face(topo, &surface, &[bottom, top]), surface)
    }

    /// The stepped wall classifies exactly or abstains at every placement,
    /// never wrongly: points just either side of the step's rulings (the
    /// review's ray at `u = 0.199972`, `2.8e-5` short of the ruling, among
    /// them) at levels below the wall, beside the step, on the wall and above
    /// it, with the wall at the origin and moved to `1e6`, `1e9` and `1e12`.
    /// Once the margin is clear of the ruling, the origin decides.
    #[test]
    fn a_translated_stepped_wall_never_misreads_a_crossing() {
        let mut probes = vec![0.199_972, 1.0, 3.0];
        for d in [1e-12, 1e-9, 1e-7, 1e-6, 2.8e-5, 1e-4, 1e-3, 1e-2] {
            probes.extend([0.2 - d, 0.2 + d, 1.8 - d, 1.8 + d]);
        }
        for placement in [(0.0, 0.0), (1e6, 1e6), (1e9, -1e9), (1e12, 1e12)] {
            let mut topo = Topology::new();
            let (face, surface) = stepped_wall(&mut topo, placement);
            let trim = RulingTrim::read(&topo, topo.face(face).unwrap(), Tolerance::new())
                .expect("the stepped wall reads");
            for &u in &probes {
                let bottom = if u > 0.2 && u < 1.8 { 5.0 } else { 0.0 };
                for z in [-1.0, 2.5, 7.0, 11.0] {
                    let truth = z > bottom && z < 10.0;
                    let point = surface.evaluate(u, z);
                    let verdict = trim.contains(surface.project_point(point), 1e-6);
                    assert!(
                        verdict.is_none() || verdict == Some(truth),
                        "{placement:?}, u {u}, z {z}: read {verdict:?}, is {truth}"
                    );
                    let clear = (u - 0.2).abs().min((u - 1.8).abs()) >= 1e-4;
                    if placement == (0.0, 0.0) && clear {
                        assert_eq!(verdict, Some(truth), "u {u}, z {z} at the origin");
                    }
                }
            }
        }
    }

    /// A ruling whose stated tolerance is `0.06` on an R1 wall over `u` in
    /// `[1, 6]`, `3` tall: a point `0.060005` round from it is
    /// `2 sin(0.0300025) = 0.05999` from it in the model, inside the
    /// tolerance, so it is not decided (an angle of `0.06 / R` would have
    /// cleared it). A point `0.2` round is decided.
    #[test]
    fn a_stated_tolerance_is_read_as_the_chord_it_spans() {
        let mut topo = Topology::new();
        let surface =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0)
                .unwrap();
        let face = loose_ruling_wall(&mut topo, &surface, (1.0, 6.0), 0.06);
        let trim = RulingTrim::read(&topo, topo.face(face).unwrap(), Tolerance::new()).unwrap();
        let near = surface.evaluate(1.060_005, 1.5);
        assert!((near - surface.evaluate(1.0, 1.5)).length() < 0.06);
        assert_eq!(trim.contains(surface.project_point(near), 1e-6), None);
        assert_eq!(trim.contains((1.2, 1.5), 1e-6), Some(true));
    }

    /// An R1 wall over `u` in `[low, high]`, `3` tall, whose ruling at `low`
    /// states `tolerance`.
    fn loose_ruling_wall(
        topo: &mut Topology,
        surface: &CylindricalSurface,
        (low, high): (f64, f64),
        tolerance: f64,
    ) -> FaceId {
        let face = chart_face(
            topo,
            surface,
            &[&[
                ((low, 0.0), (high, 0.0), true),
                ((high, 0.0), (high, 3.0), false),
                ((low, 3.0), (high, 3.0), true),
                ((low, 3.0), (low, 0.0), false),
            ]],
        );
        let ruling = topo
            .wire(topo.face(face).unwrap().outer_wire())
            .unwrap()
            .edges()
            .iter()
            .map(remus_topology::wire::OrientedEdge::edge)
            .find(|&edge| {
                let edge = topo.edge(edge).unwrap();
                let start = topo.vertex(edge.start()).unwrap().point();
                matches!(edge.curve(), EdgeCurve::Line)
                    && angular_gap(surface.project_point(start).0, low) < 1e-9
            })
            .unwrap();
        topo.edge_mut(ruling)
            .unwrap()
            .set_tolerance(Some(tolerance))
            .unwrap();
        face
    }

    /// A face whose margin is not small against it is not read (the fifth
    /// re-check's reproducer: a ruling stating `0.5` on an R1 wall over
    /// `[π/4 − 0.503, π/4 + 1]`, where every ray from a point near `π/4`
    /// leaves inside the ruling's band). Neither is a wall over `u` in
    /// `[1, 6]` whose ruling states `0.07`, over a sixteenth of the radius,
    /// nor a wall over `[1, 1.5]` whose ruling states `0.04`, whose chord
    /// angle is over a sixteenth of the wall's span. With `0.06` and `0.03`
    /// they read.
    #[test]
    fn a_margin_not_small_against_the_face_is_not_read() {
        use std::f64::consts::FRAC_PI_4;
        let surface =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0)
                .unwrap();
        for (range, tolerance, reads) in [
            ((FRAC_PI_4 - 0.503, FRAC_PI_4 + 1.0), 0.5, false),
            ((FRAC_PI_4 - 0.503, FRAC_PI_4 + 1.0), 1e-7, true),
            ((1.0, 6.0), 0.07, false),
            ((1.0, 6.0), 0.06, true),
            ((1.0, 1.5), 0.04, false),
            ((1.0, 1.5), 0.03, true),
        ] {
            let mut topo = Topology::new();
            let face = loose_ruling_wall(&mut topo, &surface, range, tolerance);
            let trim = RulingTrim::read(&topo, topo.face(face).unwrap(), Tolerance::new());
            assert_eq!(trim.is_some(), reads, "{range:?}, tolerance {tolerance}");
        }
    }

    /// A wall `1e-5` wide (an R1 face over `u` in `[0, 1e-5]`, `v` in
    /// `[0, 1]`) whose boundary-centroid sample lands at `u = 6.2830953`, on
    /// the part of the cylinder the face leaves out: the trim rejects the
    /// sample and finds the midpoint of the face's own angular range.
    #[test]
    fn a_narrow_wall_gets_a_sample_inside_its_own_range() {
        let mut topo = Topology::new();
        let surface =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0)
                .unwrap();
        let face = chart_face(
            &mut topo,
            &surface,
            &[&[
                ((0.0, 0.0), (1e-5, 0.0), true),
                ((1e-5, 0.0), (1e-5, 1.0), false),
                ((0.0, 1.0), (1e-5, 1.0), true),
                ((0.0, 1.0), (0.0, 0.0), false),
            ]],
        );
        let trim = RulingTrim::read(&topo, topo.face(face).unwrap(), Tolerance::new()).unwrap();
        let band = 1e-6;
        let rejected = surface.evaluate(6.283_095_3, 0.5);
        assert_ne!(
            trim.contains(surface.project_point(rejected), band),
            Some(true)
        );
        let inside = trim.interior(&surface, band).expect("a sample on the face");
        let (u, v) = surface.project_point(inside);
        assert!(u > 0.0 && u < 1e-5 && (u - 5e-6).abs() < 1e-9, "{u}");
        assert!((v - 0.5).abs() < 1e-9, "{v}");
        assert_eq!(trim.contains((u, v), band), Some(true));
    }

    /// A band `1e-9` tall leaves no point the trim can decide: the face is
    /// not read at all (its margin is over a sixteenth of its height), and
    /// read with that gate lifted, `interior` gives no point it could not
    /// place.
    #[test]
    fn a_band_thinner_than_the_margin_has_no_interior() {
        let mut topo = Topology::new();
        let surface =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0)
                .unwrap();
        let face = chart_face(
            &mut topo,
            &surface,
            &[&[
                ((0.0, 0.0), (1.0, 0.0), true),
                ((1.0, 0.0), (1.0, 1e-9), false),
                ((0.0, 1e-9), (1.0, 1e-9), true),
                ((0.0, 1e-9), (0.0, 0.0), false),
            ]],
        );
        assert!(RulingTrim::read(&topo, topo.face(face).unwrap(), Tolerance::new()).is_none());
        let mut trim = trim(&[(0.0, 1.0, 0.0), (0.0, 1.0, 1e-9)], &[0.0, 1.0]);
        trim.radius = 1.0;
        trim.margin = 1e-7;
        assert_eq!(trim.interior(&surface, 1e-6), None);
        assert_eq!(trim.contains((0.5, 5e-10), 1e-6), None);
    }

    /// An R `1e8` stepped wall whose top rim tilts `5e-13` off the axis's
    /// normal plane rises to `10.00005` at `u = π/2` (the review's
    /// reproducer). A wall point there at `10.00002` is on the face, below
    /// the rim; the trim must not read it off the face as a level of `10`
    /// would. The rim's rise does not fit the margin, so the face is not
    /// read; the same rim square to the axis, or tilted `1e-17` (under the
    /// cross product's own rounding), still reads, and puts the point off
    /// the face, above the rim.
    #[test]
    fn a_tilted_rim_is_read_only_within_the_margin() {
        let radius = 1e8;
        let surface =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), radius)
                .unwrap();
        let bottom: &[ChartEdge] = &[
            ((1.8, 0.0), (0.2, 0.0), true),
            ((0.2, 0.0), (0.2, 5.0), false),
            ((0.2, 5.0), (1.8, 5.0), true),
            ((1.8, 5.0), (1.8, 0.0), false),
        ];
        let top: &[ChartEdge] = &[((0.0, 10.0), (0.0, 10.0), true)];
        for (tilt, reads) in [(0.0, true), (5e-13, false), (1e-17, true)] {
            let mut topo = Topology::new();
            let face = chart_face(&mut topo, &surface, &[bottom, top]);
            let rim = topo
                .wire(topo.face(face).unwrap().inner_wires()[0])
                .unwrap()
                .edges()[0]
                .edge();
            let normal = (surface.axis() - surface.y_axis() * tilt)
                .normalize()
                .unwrap();
            let tilted = Circle3D::new_with_ref(
                surface.origin() + surface.axis() * 10.0,
                normal,
                radius,
                surface.x_axis(),
            )
            .unwrap();
            let edge = topo.edge_mut(rim).unwrap();
            edge.set_curve(EdgeCurve::Circle(tilted));
            edge.set_trim(Some((0.0, TAU)));
            let trim = RulingTrim::read(&topo, topo.face(face).unwrap(), Tolerance::new());
            assert_eq!(trim.is_some(), reads, "tilt {tilt}");
            let hit = surface.origin() + surface.y_axis() * radius + surface.axis() * 10.000_02;
            if let Some(trim) = trim {
                let below_rim = 10.000_02 < tilt.mul_add(radius, 10.0);
                let verdict = trim.contains(surface.project_point(hit), 1e-6);
                assert!(
                    verdict.is_none() || verdict == Some(below_rim),
                    "tilt {tilt}: read {verdict:?}, is {below_rim}"
                );
            }
        }
    }

    fn trim(arcs: &[(f64, f64, f64)], rulings: &[f64]) -> RulingTrim {
        RulingTrim {
            radius: 2.0,
            arcs: arcs
                .iter()
                .map(|&(start, sweep, v)| Arc {
                    start,
                    end: if sweep >= TAU {
                        start
                    } else {
                        wrap(start + sweep)
                    },
                    sweep,
                    v,
                })
                .collect(),
            rulings: rulings.to_vec(),
            margin: 0.0,
        }
    }

    /// A band whose bottom rim steps up between `1` and `2` radians (a boss
    /// wall unified over a block's top) and whose top rim is a whole circle.
    #[test]
    fn a_stepped_band_reads_by_parity() {
        let band = trim(
            &[(2.0, TAU - 1.0, 0.0), (1.0, 1.0, 5.0), (0.0, TAU, 10.0)],
            &[1.0, 2.0],
        );
        assert_eq!(band.contains((0.0, 3.0), 1e-9), Some(true));
        assert_eq!(band.contains((1.5, 3.0), 1e-9), Some(false));
        assert_eq!(band.contains((1.5, 7.0), 1e-9), Some(true));
        assert_eq!(band.contains((0.0, 11.0), 1e-9), Some(false));
        assert_eq!(band.contains((0.0, -1.0), 1e-9), Some(false));
        assert_eq!(band.contains((1.0, 3.0), 1e-9), None);
        assert_eq!(band.contains((0.0, 5.0 + 1e-12), 1e-9), Some(true));
        assert_eq!(band.contains((1.5, 5.0 + 1e-12), 1e-9), None);
        let surface =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 2.0)
                .unwrap();
        let inside = band.interior(&surface, 1e-9).unwrap();
        let (u, v) = surface.project_point(inside);
        assert_eq!(band.contains((u, v), 1e-6), Some(true));
        // Midway across the widest gap between the step's rulings, where the
        // band runs from 0 to 10.
        assert!((wrap(u) - (2.0 + 0.5 * (TAU - 1.0))).abs() < 1e-9, "{u}");
        assert!((v - 5.0).abs() < 1e-9, "{v}");
    }

    /// An arc run once each way (a slit) leaves material on both sides.
    #[test]
    fn a_slit_keeps_material_on_both_sides() {
        let slit = trim(
            &[
                (0.0, TAU, 0.0),
                (0.5, 1.0, 4.0),
                (0.5, 1.0, 4.0),
                (0.0, TAU, 10.0),
            ],
            &[],
        );
        assert_eq!(slit.contains((1.0, 3.0), 1e-9), Some(true));
        assert_eq!(slit.contains((1.0, 6.0), 1e-9), Some(true));
        assert_eq!(slit.contains((1.0, 4.0), 1e-9), None);
        assert_eq!(slit.contains((0.5, 6.0), 1e-9), None);
    }

    /// Stops staggered across a stretch, each within the margin of the next
    /// (slits at another level, every end a stop) but the chain far wider
    /// than it: no gap is wide enough to read, and the wall the stretch runs
    /// along is not read as off it (#2533 re-check).
    #[test]
    fn stops_staggered_across_a_stretch_leave_it_undecided() {
        let step = 2.5e-7;
        let mut arcs = vec![(0.0, TAU, 0.0), (0.0, TAU, 10.0)];
        for k in 0..8 {
            let start = 2.0 + 2.0 * step * f64::from(k);
            arcs.push((start, step, 2.0));
            arcs.push((start, step, 2.0));
        }
        let mut wall = trim(&arcs, &[]);
        wall.margin = 1e-6;
        let merge = 2.0 * (wall.margin / (2.0 * wall.radius)).asin();
        assert!(step < merge);
        // The level the stretch runs along is the wall's (read clear of the
        // stops, which it cannot be within their band).
        assert_eq!(wall.contains((3.0, 8.0), 1e-9), Some(true));
        assert_eq!(wall.contains((2.0 + 8.0 * step, 8.0), 1e-9), None);
        assert!(!wall.level_stretch_off(2.0, 16.0 * step, 8.0, 1e-9));
        assert!(!wall.level_stretch_off(2.0 - 4.0 * step, 24.0 * step, 8.0, 1e-9));
    }

    /// A stretch ending a hair past the notch's side, with arc ends at
    /// another level just inside and just past its end: each stop within
    /// the margin of the next, but the chain through the end wider than it,
    /// so the sliver of wall between the side and the end is not hidden
    /// (#2533 re-check). Read from side to side before those arc ends are
    /// added, the stretch is off.
    #[test]
    fn a_chain_through_a_stretch_end_counts_its_inner_stops() {
        let mut wall = trim(
            &[
                (0.5, 5.5, 0.0),
                (0.5, 1.5, 10.0),
                (3.0, 3.0, 10.0),
                (2.0, 1.0, 6.0),
            ],
            &[0.5, 6.0, 2.0, 3.0],
        );
        wall.margin = 1e-6;
        let merge = 2.0 * (wall.margin / (2.0 * wall.radius)).asin();
        assert!(wall.level_stretch_off(2.0, 1.0, 8.0, 1e-9));
        wall.arcs.push(Arc {
            start: 3.0 + 0.5 * merge,
            end: 3.0 + 1.5 * merge,
            sweep: merge,
            v: 2.0,
        });
        assert!(!wall.level_stretch_off(2.0, 1.0 + 0.75 * merge, 8.0, 1e-9));
    }
}
