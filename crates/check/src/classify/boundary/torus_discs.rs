//! Contractible fitted boundaries on ring tori. A sampled polygon loses
//! crossings between the chord and the trim, even well away from the edge.
//! Instead, count signed crossings of the projected spline itself.
use super::bezier_trim::{Chart, Control, MAX_BISECTIONS, bisect_controls, extract, join, wrap};
use super::{CheckError, EdgeCurve, FaceId, Point3, Topology, Vec3, paired_seams};
use remus_math::nurbs::NurbsCurve;
use remus_math::surfaces::ToroidalSurface;
use remus_topology::edge::EdgeId;
use std::f64::consts::PI;
use std::ops::Range;

#[derive(Debug, Clone)]
pub(super) struct Trim {
    full: bool,
    discs: Vec<Disc>,
}

#[derive(Debug, Clone)]
struct Disc {
    edge: EdgeId,
    error: f64,
    knots: Vec<usize>,
    spans: Vec<Span>,
}

#[derive(Debug, Clone)]
struct Span {
    chart: Chart,
    piece: Piece,
    depth: u32,
    turn: i32,
}

#[derive(Debug, Clone)]
enum Piece {
    Run {
        indices: Range<usize>,
        start: Vec3,
        end: Vec3,
    },
    Bezier(Vec<Control>),
}

fn unresolved() -> CheckError {
    CheckError::ClassificationFailed("unresolved ring torus spline trim".into())
}

fn seam(from: f64, to: f64) -> i32 {
    i32::from(from - to > PI) - i32::from(to - from > PI)
}

// A depth bound alone permits an exponential tree. Limit the sum over
// the face too, independently for preparation and for each contact.
const MAX_SPANS: usize = 65_536;
const MAX_SPLITS: usize = 4096;

struct Section<'a> {
    t: &'a ToroidalSurface,
    curve: &'a NurbsCurve,
    knots: &'a [usize],
    error: f64,
}

impl Section<'_> {
    fn controls(&self, i: usize) -> Option<Vec<Control>> {
        let k = self.knots[i];
        let knots = self.curve.knots();
        extract(self.curve, self.t.center(), k, knots[k], knots[k + 1]).ok()
    }

    // Adjacent runs share the identical midpoint, so their half-open
    // signs cancel even for a crossing exactly on a knot.
    fn split(&self, piece: &Piece) -> Option<(Piece, Piece)> {
        match piece {
            Piece::Run {
                indices,
                start,
                end,
            } => {
                if indices.len() <= 1 {
                    return None;
                }
                let mid = indices.start + indices.len() / 2;
                let k = self.knots[mid];
                let a = self.curve.knots()[k];
                let joint = extract(self.curve, self.t.center(), k, a, a)
                    .ok()?
                    .first()?
                    .point;
                Some((
                    Piece::Run {
                        indices: indices.start..mid,
                        start: *start,
                        end: joint,
                    },
                    Piece::Run {
                        indices: mid..indices.end,
                        start: joint,
                        end: *end,
                    },
                ))
            }
            Piece::Bezier(c) => {
                let (a, mut b) = bisect_controls(c)?;
                b.reverse();
                Some((Piece::Bezier(a), Piece::Bezier(b)))
            }
        }
    }

    // Group knot intervals while their joint control hull fits in a
    // single angular chart. Extract individual Béziers only where needed.
    fn chart(&self, piece: &mut Piece, preparing: bool) -> Option<Chart> {
        if let Piece::Run {
            indices,
            start,
            end,
        } = piece
        {
            if indices.len() > 1 {
                let first = self.knots[indices.start] - self.curve.degree();
                let last = self.knots[indices.end - 1];
                let mut radius = (*end - *start).length_squared();
                for &p in &self.curve.control_points()[first..=last] {
                    radius = radius.max((p - self.t.center() - *start).length_squared());
                    // Leave room to recenter either child at its
                    // own start during a query. This is only a grouping
                    // limit. Every span still needs its chart enclosure.
                    if preparing && radius >= self.t.minor_radius().powi(2) / 256. {
                        return None;
                    }
                }
                return Chart::enclose(self.t, *start, radius.sqrt(), self.error);
            }
            let mut control = self.controls(indices.start)?;
            join(&mut control, self.t.center(), *start, *end, self.error).ok()?;
            *piece = Piece::Bezier(control);
        }
        let Piece::Bezier(c) = piece else { return None };
        Chart::hull(self.t, c, self.error)
    }
}

impl Span {
    fn append(
        section: &Section<'_>,
        mut piece: Piece,
        depth: u32,
        spans: &mut Vec<Self>,
        left: &mut usize,
    ) -> Option<()> {
        if let Some(chart) = section.chart(&mut piece, true) {
            *left = left.checked_sub(1)?;
            let turn = spans
                .last()
                .map_or(0, |s| s.turn + seam(s.chart.u, chart.u));
            spans.push(Self {
                chart,
                piece,
                depth,
                turn,
            });
            return Some(());
        }
        if depth >= MAX_BISECTIONS {
            return None;
        }
        let (a, b) = section.split(&piece)?;
        Self::append(section, a, depth + 1, spans, left)?;
        Self::append(section, b, depth + 1, spans, left)
    }

    // In the continuous lift, cast a +u ray from *every* period image
    // of the hit. For one crossing the number of images to its left is
    // its u turn plus the side of the hit in the principal chart, up to
    // a common additive constant. That constant cancels on a closed lift.
    // Thus neither seam needs a preferred cut, even for a wide disc.
    fn crossings(&self, section: &Section<'_>, hit: &Chart, left: &mut usize) -> Option<i64> {
        let c = &self.chart;
        if wrap(c.v - hit.v).abs() > c.dv + hit.dv {
            return Some(0);
        }
        if wrap(c.u - hit.u).abs() > c.du + hit.du {
            let end = match &self.piece {
                Piece::Run { end, .. } => *end,
                Piece::Bezier(control) => control.last()?.point,
            };
            let copies = self.turn + i32::from(c.u > hit.u);
            return Some(i64::from(copies) * i64::from(c.step_to(section.t, end, hit.v)));
        }
        if self.depth >= MAX_BISECTIONS {
            return None;
        }
        *left = left.checked_sub(1)?;
        let (a, b) = section.split(&self.piece)?;
        let mut count = |mut piece: Piece| {
            let chart = section.chart(&mut piece, false)?;
            let turn = self.turn + seam(c.u, chart.u);
            Self {
                chart,
                piece,
                turn,
                depth: self.depth + 1,
            }
            .crossings(section, hit, left)
        };
        Some(count(a)? + count(b)?)
    }
}

// The basis recurrence divides by knot differences. A positive
// interval and its reciprocal must both be representable normally.
// Repeated knots do not contribute an interval.
fn check_intervals(curve: &NurbsCurve) -> Result<(), CheckError> {
    for pair in curve.knots().windows(2) {
        let width = pair[1] - pair[0];
        if width != 0. && (!width.is_normal() || !width.recip().is_normal()) {
            return Err(unresolved());
        }
    }
    Ok(())
}

// Polygon and graze samples can land exactly on the start of a tiny
// interval before a query reaches the disc winding test.
pub fn check_sampling(topo: &Topology, id: FaceId) -> Result<(), CheckError> {
    let face = topo.face(id)?;
    if matches!(face.surface(), super::FaceSurface::Torus(t) if t.major_radius() > t.minor_radius())
    {
        for &wid in std::iter::once(&face.outer_wire()).chain(face.inner_wires()) {
            if let [oe] = topo.wire(wid)?.edges()
                && let EdgeCurve::NurbsCurve(curve) = topo.edge(oe.edge())?.curve()
            {
                check_intervals(curve)?;
            }
        }
    }
    Ok(())
}

impl Trim {
    fn read(topo: &Topology, id: FaceId, t: &ToroidalSurface) -> Result<Option<Self>, CheckError> {
        let face = topo.face(id)?;
        let full = !face.inner_wires().is_empty();
        // A pair of winding rims bounds a band, not two discs. Only take
        // holes when the outer wire is a pair of doubled chart seams.
        if full && !paired_seams(topo, t, topo.wire(face.outer_wire())?.edges())? {
            return Ok(None);
        }
        let mut discs = Vec::new();
        let mut left = MAX_SPANS;
        let mut work = 1_usize << 24;
        let mut poles_left = MAX_SPANS;
        let outer = [face.outer_wire()];
        let wires = if full { face.inner_wires() } else { &outer };
        for &wid in wires {
            let wire = topo.wire(wid)?;
            let [oe] = wire.edges() else { return Ok(None) };
            let edge = topo.edge(oe.edge())?;
            let EdgeCurve::NurbsCurve(curve) = edge.curve() else {
                return Ok(None);
            };
            let vertex = topo.vertex(edge.start())?;
            let tol = edge.effective_tolerance(vertex.tolerance());
            let (a, b) = edge
                .strict_domain()
                .map_err(crate::error::edge_domain_validation)?;
            let p = curve.degree();
            let n = curve.control_points().len();
            if !wire.is_closed()
                || !edge.is_closed()
                || !(1..=32).contains(&p)
                || !tol.is_finite()
                || tol < 0.
                || n > MAX_SPANS
            {
                return Err(unresolved());
            }
            // Blossom extraction takes O(p³) work per span. Refuse before
            // allocating the control nets or processing a high-degree input.
            poles_left = poles_left.checked_sub(n).ok_or_else(unresolved)?;
            work = work.checked_sub(n * p.pow(3)).ok_or_else(unresolved)?;
            curve.validate()?;
            check_intervals(curve)?;
            let knots = curve.knots();
            // Continuous on the full domain. The active windows used by
            // blossom extraction also cover unclamped periodic splines.
            let (lo, hi) = curve.domain();
            #[expect(
                clippy::float_cmp,
                reason = "Knot multiplicities and full domains are exact"
            )]
            if (a.min(b), a.max(b)) != (lo, hi)
                || !(hi - lo).is_finite()
                || knots.windows(2).any(|w| w[0] > w[1])
                || !(knots[n + p] - knots[0]).is_finite()
                || knots.windows(p + 2).any(|w| w[0] == w[p + 1])
                || knots[p + 1..n].windows(p + 1).any(|w| w[0] == w[p])
            {
                return Err(unresolved());
            }
            // Keep rational blending clear of underflow even after
            // scaling by the largest weight in each active window.
            let largest = curve.weights().iter().copied().fold(0., f64::max);
            if curve.weights().iter().any(|w| w / largest < f64::EPSILON) {
                return Err(unresolved());
            }
            let poles = curve.control_points();
            let anchor = vertex.point() - t.center();
            // End poles need not lie on an unclamped spline. Read the
            // one-sided values with the same blossom as the first and
            // last spans, before joining either to the stored vertex.
            let indices: Vec<_> = (p..n).filter(|&k| knots[k] < knots[k + 1]).collect();
            let first = *indices.first().ok_or_else(unresolved)?;
            let last = *indices.last().ok_or_else(unresolved)?;
            let start = extract(curve, t.center(), first, lo, lo)?[0].point;
            let end = extract(curve, t.center(), last, hi, hi)?[0].point;
            let gap = (start - anchor).length().max((end - anchor).length());
            let scale = t
                .center()
                .0
                .into_iter()
                .map(f64::abs)
                .fold(t.major_radius(), f64::max);
            let levels = (MAX_BISECTIONS + 1) * u32::try_from(p).map_err(|_| unresolved())?;
            // Cover the blossom and every subsequent de Casteljau level.
            let mut radius = scale;
            for &pole in poles {
                let r = (pole - t.center()).length();
                if !r.is_finite() {
                    return Err(unresolved());
                }
                radius = radius.max(r);
            }
            let rounding = (128. + 8. * f64::from(levels)) * f64::EPSILON * radius;
            if !gap.is_finite() || gap > tol.max(vertex.tolerance()) + rounding {
                return Err(unresolved());
            }
            let error = rounding + gap + tol;
            let section = Section {
                t,
                curve,
                knots: &indices,
                error,
            };
            let mut spans = Vec::new();
            let run = Piece::Run {
                indices: 0..indices.len(),
                start: anchor,
                end: anchor,
            };
            Span::append(&section, run, 0, &mut spans, &mut left).ok_or_else(unresolved)?;
            let first = spans.first().ok_or_else(unresolved)?;
            let last = spans.last().ok_or_else(unresolved)?;
            let v_turn = spans
                .windows(2)
                .map(|w| seam(w[0].chart.v, w[1].chart.v))
                .sum::<i32>();
            if last.turn + seam(last.chart.u, first.chart.u) != 0
                || v_turn + seam(last.chart.v, first.chart.v) != 0
            {
                return Err(unresolved());
            }
            discs.push(Disc {
                edge: oe.edge(),
                knots: indices,
                spans,
                error,
            });
        }
        Ok(Some(Self { full, discs }))
    }

    fn contains(&self, topo: &Topology, t: &ToroidalSurface, point: Point3) -> Option<bool> {
        let p = point - t.center();
        let error = 128.
            * f64::EPSILON
            * (t.major_radius() + t.center().0.into_iter().map(f64::abs).fold(0., f64::max));
        let hit = Chart::enclose(t, p, 0., error)?;
        let mut left = MAX_SPLITS;
        for disc in &self.discs {
            let mut winding = 0;
            let EdgeCurve::NurbsCurve(curve) = topo.edge(disc.edge).ok()?.curve() else {
                return None;
            };
            let section = Section {
                t,
                curve,
                knots: &disc.knots,
                error: disc.error,
            };
            for span in &disc.spans {
                winding += span.crossings(&section, &hit, &mut left)?;
            }
            match winding.abs() {
                0 => {}
                1 => return Some(!self.full),
                _ => return None,
            }
        }
        Some(self.full)
    }
}

pub(super) fn count(
    topo: &Topology,
    id: FaceId,
    t: &ToroidalSurface,
    cache: Option<&super::FaceCache>,
    hits: &[Point3],
) -> Result<Option<u32>, CheckError> {
    let owned;
    let trim = if let Some(cache) = cache {
        if let Some(trim) = cache.torus_discs.get() {
            trim.as_deref()
        } else {
            let built = Trim::read(topo, id, t)?.map(Box::new);
            cache.torus_discs.get_or_init(|| built).as_deref()
        }
    } else {
        owned = Trim::read(topo, id, t)?;
        owned.as_ref()
    };
    let Some(trim) = trim else { return Ok(None) };
    let mut count = 0;
    for &point in hits {
        count += u32::from(trim.contains(topo, t, point).ok_or_else(|| {
            CheckError::ClassificationFailed(crate::classify::TORUS_TRIM_GRAZE.into())
        })?);
    }
    Ok(Some(count))
}

// Only a point on the original edge (or its vertex) is a witness. The
// chart's uncertainty includes sewing and projection errors and can be
// much wider than the caller's distance tolerance. A miss or an exhausted
// search therefore leaves the graze unresolved.
fn nearby_point(
    curve: &NurbsCurve,
    point: Point3,
    tolerance: f64,
    left: &mut usize,
) -> Option<Point3> {
    let p = curve.degree();
    let knots = curve.knots();
    let poles = curve.control_points();
    for k in p..poles.len() {
        let (a, b) = (knots[k], knots[k + 1]);
        if a >= b {
            continue;
        }
        // Positive weights keep each span inside its active pole box.
        let window = &poles[k - p..=k];
        if (0..3).any(|i| {
            window.iter().all(|q| q.0[i] - point.0[i] > tolerance)
                || window.iter().all(|q| point.0[i] - q.0[i] > tolerance)
        }) {
            continue;
        }
        // Evaluate the original span relative to the query. In world
        // coordinates blending two different poles can round exactly
        // onto the query. Charge the same convex-blend roundoff as in
        // preparation, now at the scale of the query-relative poles.
        let scale = window
            .iter()
            .map(|q| (*q - point).length())
            .fold(0., f64::max);
        let levels = (MAX_BISECTIONS + 1) * u32::try_from(p).ok()?;
        let rounding = (128. + 8. * f64::from(levels)) * f64::EPSILON * scale;
        let controls = extract(curve, point, k, a, b).ok()?;
        let mut stack = vec![(controls, 0)];
        while let Some((net, depth)) = stack.pop() {
            let start = net[0].point;
            let radius = net
                .iter()
                .map(|c| (c.point - start).length())
                .fold(0., f64::max);
            if start.length() > radius + tolerance {
                continue;
            }
            if depth >= MAX_BISECTIONS {
                continue;
            }
            *left = left.checked_sub(1)?;
            let (first, mut second) = bisect_controls(&net)?;
            let offset = first.last()?.point;
            if offset.length() + rounding < tolerance {
                return Some(point + offset);
            }
            second.reverse();
            stack.push((second, depth + 1));
            stack.push((first, depth + 1));
        }
    }
    None
}

/// Recover a qualified trim graze for a boundary or distance query. Ray
/// parity and direct trim membership still abstain on the same contact.
pub fn contact(
    topo: &Topology,
    id: FaceId,
    point: Point3,
    query: Point3,
    tolerance: f64,
    error: CheckError,
) -> Result<Point3, CheckError> {
    if !matches!(&error, CheckError::ClassificationFailed(s) if s == crate::classify::TORUS_TRIM_GRAZE)
    {
        return Err(error);
    }
    // Returning a world point costs up to half a spacing per axis.
    // Two epsilons at its coordinate scale cover that reconstruction
    // and the carrier foot's storage. Charge subtraction and the norm
    // at the displacement scale, including an off-surface distance.
    let magnitude = point.0.into_iter().map(f64::abs).fold(0., f64::max);
    let rounding = 2. * f64::EPSILON * magnitude
        + 16. * f64::EPSILON * ((query - point).length() + tolerance)
        + f64::MIN_POSITIVE.sqrt();
    if !rounding.is_finite() || rounding >= tolerance {
        return Err(error);
    }
    let tolerance = tolerance - rounding;
    // Trim::read has already checked the full domains, positive weights,
    // total pole count and extraction cost for these discs.
    let face = topo.face(id)?;
    let outer = [face.outer_wire()];
    let wires = if face.inner_wires().is_empty() {
        &outer[..]
    } else {
        face.inner_wires()
    };
    let mut left = MAX_SPLITS;
    for &wire in wires {
        let [oe] = topo.wire(wire)?.edges() else {
            return Err(error);
        };
        let edge = topo.edge(oe.edge())?;
        let vertex = topo.vertex(edge.start())?.point();
        if (point - vertex).length() < tolerance {
            return Ok(vertex);
        }
        if let EdgeCurve::NurbsCurve(curve) = edge.curve()
            && let Some(q) = nearby_point(curve, point, tolerance, &mut left)
        {
            return Ok(q);
        }
    }
    Err(error)
}
