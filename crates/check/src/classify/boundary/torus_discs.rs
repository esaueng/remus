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
            let knots = curve.knots();
            // A continuous spline over its full clamped domain. Its end
            // poles are its endpoint values, including for rational curves.
            let (lo, hi) = curve.domain();
            #[expect(
                clippy::float_cmp,
                reason = "Knot multiplicities and full domains are exact"
            )]
            if (a.min(b), a.max(b)) != (lo, hi)
                || !(hi - lo).is_finite()
                || knots.windows(2).any(|w| w[0] > w[1])
                || knots[0] != lo
                || knots[n + p] != hi
                || knots[p + 1] == lo
                || knots[n - 1] == hi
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
            let gap = (poles[0] - vertex.point())
                .length()
                .max((poles[n - 1] - vertex.point()).length());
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
            let indices: Vec<_> = (p..n).filter(|&k| knots[k] < knots[k + 1]).collect();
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
