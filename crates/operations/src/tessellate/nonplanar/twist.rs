//! Samples for the twist of a NURBS face.
//!
//! The interior grid counts the segments each parameter direction needs from
//! how its own lines bend. A line that does not bend can still carry a surface
//! that turns: along a ruling of a bilinear wall, or of a screw flank, the
//! normal turns about the ruling. No line of the grid shows it, so a wall
//! straight both ways took the least grid there is, one interior point and
//! four triangles, at any tolerance.
//!
//! Twist is read here from the two things it does to a cell of the grid:
//!
//! * the normal turns about a side by more than the side itself bends
//!   ([`turn_about`]), which `angular_tol` caps as it caps the turn of a chord;
//! * the corners leave their common plane. The surface over a cell with
//!   straight sides stands `|w · n| / 4` off either flat triangle across it,
//!   `w = P00 - P10 - P01 + P11`, which `deflection` caps.
//!
//! [`grid_lines`] halves the intervals of a grid that pass either limit, and
//! [`refine_twisted_edges`] the chords of the shared edges, which are part of
//! the same cells: one straight side of a wall is one chord, and a triangle on
//! it has one normal for all of the turn along it. Both halve, so the lines of
//! a grid and the samples of its sides fall on the same places. A twist is
//! seldom even (between rulings a little short of opposite nearly all of the
//! turn is in the middle), so intervals are halved where the turn is, rather
//! than counted for the worst place.
//!
//! What is left between that grid and sides out of step with it is closed by
//! [`missing_points`], read off the triangulation itself.
//!
//! A face within both limits keeps the grid and the edges it had.

use remus_math::compact_sort::CompactSort;
use remus_math::det_hash::DetHashSet;
use remus_math::nurbs::surface::{DerivativeScratch, NurbsSurface};
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::face::{FaceId, FaceSurface};

use super::super::boundary_plan::{SampleChains, SampleParams};
use super::super::planar_crossings::bisect_chords;
use super::sheared_chart::ShearedChart;
use super::{
    MAX_INTERIOR_GRID_POINTS, NurbsFrame, interior_grid_resolution, pcurve_uv, self_relative,
};

/// Rounds of halving, and so the most parts of one interval or chord: 2^12.
const MAX_ROUNDS: i32 = 12;
/// No interval or chord this short is halved: a hundred cells of the grid that
/// merges mesh vertices.
const MIN_LENGTH: f64 = 100.0 * super::MERGE_GRID;
/// Nor a chord this small a part of its edge. Two edges that run together into
/// a tip would else be sampled where they no longer stand apart.
const MIN_PART: f64 = 1.0 / 1024.0;

/// The share of the deflection from which a cell's warp counts as [`Twist::Close`].
const CLOSE: f64 = 0.1;
/// A parameter line this much shorter than the cell or chord beside it, at the
/// speed it has there, has collapsed onto a point.
const COLLAPSED: f64 = 1e-3;
/// How far off the surface a boundary sample's place may stand before it is
/// looked for on all of the surface.
const PLACE_TOLERANCE: f64 = 10.0 * super::MERGE_GRID;

/// The lines of an interior grid, ends included, in increasing order.
pub(super) struct GridLines {
    pub(super) us: Vec<f64>,
    pub(super) vs: Vec<f64>,
}

/// The two limits a cell is held to. An `angular` of zero or less is no limit.
#[derive(Clone, Copy)]
struct Limits {
    deflection: f64,
    angular: f64,
}

impl Limits {
    /// Whether a turn about a line that itself bends by `bend` asks for more
    /// lines. One that bends half as much or more is already cut for that: what
    /// the surface turns about it there stays within twice the limit.
    fn turns(self, (turn, bend): (f64, f64)) -> bool {
        self.angular > 0.0 && turn > self.angular * (1.0 + 1e-9) && turn > 2.0 * bend
    }
}

/// A place on the surface: its point and first derivatives.
#[derive(Clone, Copy)]
struct Place {
    point: Point3,
    du: Vec3,
    dv: Vec3,
}

impl Place {
    fn normal(&self) -> Option<Vec3> {
        self.du.cross(self.dv).normalize().ok()
    }
}

/// Reads places of one surface, wrapping parameters past a closed direction.
struct Reader<'a> {
    surface: &'a NurbsSurface,
    scratch: DerivativeScratch,
}

impl<'a> Reader<'a> {
    fn new(surface: &'a NurbsSurface) -> Self {
        Self {
            surface,
            scratch: DerivativeScratch::new(),
        }
    }

    fn at(&mut self, u: f64, v: f64) -> Place {
        let wrap = |t: f64, (t0, t1): (f64, f64), closed: bool| {
            if closed && t1 > t0 && !(t0..=t1).contains(&t) {
                t0 + (t - t0).rem_euclid(t1 - t0)
            } else {
                t
            }
        };
        let surface = self.surface;
        let u = wrap(u, surface.domain_u(), surface.is_periodic_u());
        let v = wrap(v, surface.domain_v(), surface.is_periodic_v());
        let (point, du, dv) = self.scratch.evaluate_and_partials_from(surface, u, v);
        Place { point, du, dv }
    }
}

/// How far the normal turns about a line from one place of it to another,
/// beyond the turn the line's own bending gives it: the angle left between the
/// normals once the first is carried along by the least rotation that takes
/// the line's one direction onto the other. The whole angle between the
/// normals where the line is straight, and none along a line of curvature. With
/// it, how far the line itself bends.
fn turn_about((from, along0): (&Place, Vec3), (to, along1): (&Place, Vec3)) -> (f64, f64) {
    let (Some(n0), Some(n1), Ok(t0), Ok(t1)) = (
        from.normal(),
        to.normal(),
        along0.normalize(),
        along1.normalize(),
    ) else {
        return (0.0, 0.0);
    };
    let facing = 1.0 + t0.dot(t1);
    // A line that turns back on itself says nothing about a twist.
    if facing <= 1e-6 {
        return (0.0, 0.0);
    }
    let carried = n0 - (t0 + t1) * (n0.dot(t1) / facing);
    let angle = |a: Vec3, b: Vec3| a.cross(b).length().atan2(a.dot(b));
    (angle(carried, n1), angle(t0, t1))
}

/// How far the surface over a cell with these corners stands off the flat
/// triangles across it for its twist: `|w · n| / 4`.
fn warp([p00, p10, p01, p11]: [Point3; 4], normal: Option<Vec3>) -> f64 {
    normal.map_or(0.0, |n| ((p00 - p10) - (p01 - p11)).dot(n).abs() / 4.0)
}

/// Whether a cell of `n_u` by `n_v` even ones over the parameter box
/// `(u0, u1, v0, v1)` may pass a limit, from a few places: the most the twist
/// does between two of them, taken to be up to four times as sharp somewhere
/// between. Spares every other face the reading of its grid.
#[allow(clippy::cast_precision_loss)]
fn may_twist(
    reader: &mut Reader<'_>,
    bounds: (f64, f64, f64, f64),
    (n_u, n_v): (usize, usize),
    limits: Limits,
) -> bool {
    let count = |knots: &[f64]| {
        let spans = knots.windows(2).filter(|k| k[1] > k[0]).count();
        spans.clamp(4, 16)
    };
    let (across_u, across_v) = (
        count(reader.surface.knots_u()),
        count(reader.surface.knots_v()),
    );
    let us = evenly((bounds.0, bounds.1), across_u, 1.0 / 64.0);
    let vs = evenly((bounds.2, bounds.3), across_v, 1.0 / 64.0);
    let places: Vec<Vec<Place>> = us
        .iter()
        .map(|&u| vs.iter().map(|&v| reader.at(u, v)).collect())
        .collect();
    // Intervals between the places to one of the grid.
    let share_u = across_u as f64 / n_u as f64;
    let share_v = across_v as f64 / n_v as f64;
    // The places stand a little inside the box, for the turn along all of it.
    let turns = |turns: &mut dyn Iterator<Item = (f64, f64)>, share: f64| {
        let (all, most) = turns
            .filter(|&(turn, bend)| turn > bend)
            .fold((0.0, 0.0_f64), |(all, most), (turn, _)| {
                (all + turn, most.max(turn))
            });
        limits.turns((1.1 * all, 0.0)) && limits.turns((4.0 * share * most, 0.0))
    };
    let along_u = |j: usize| {
        places.windows(2).map(move |rows| {
            let (a, b) = (&rows[0][j], &rows[1][j]);
            turn_about((a, a.du), (b, b.du))
        })
    };
    let along_v = |row: &[Place]| -> Vec<(f64, f64)> {
        row.windows(2)
            .map(|ends| turn_about((&ends[0], ends[0].dv), (&ends[1], ends[1].dv)))
            .collect()
    };
    (0..vs.len()).any(|j| turns(&mut along_u(j), share_u))
        || places
            .iter()
            .any(|row| turns(&mut along_v(row).into_iter(), share_v))
        || places.windows(2).any(|rows| {
            (1..vs.len()).any(|j| {
                let cell = [rows[0][j - 1], rows[1][j - 1], rows[0][j], rows[1][j]];
                let off = warp(cell.map(|place| place.point), cell[3].normal());
                4.0 * share_u * share_v * off > limits.deflection
            })
        })
}

/// `n + 1` even places of a range, its ends drawn in by the share `inset`
/// (a side that collapses onto a point has no normal there).
#[allow(clippy::cast_precision_loss)]
fn evenly((lo, hi): (f64, f64), n: usize, inset: f64) -> Vec<f64> {
    let (lo, span) = (
        (hi - lo).mul_add(inset, lo),
        (hi - lo) * 2.0f64.mul_add(-inset, 1.0),
    );
    (0..=n)
        .map(|i| span.mul_add(i as f64 / n as f64, lo))
        .collect()
}

/// The last place of an interval that ends on a crease, on its own side of it.
fn before(from: f64, crease: f64) -> f64 {
    (crease - from).mul_add(-1e-6, crease)
}

/// The knots inside `(lo, hi)` across which the surface may fold. A repeated
/// knot is stored with the same bits each time.
#[allow(clippy::float_cmp)]
fn creases(knots: &[f64], degree: usize, (lo, hi): (f64, f64)) -> Vec<f64> {
    knots
        .chunk_by(|a, b| a == b)
        .filter(|run| run.len() >= degree)
        .map(|run| run[0])
        .filter(|&k| k > lo && k < hi)
        .collect()
}

/// `n` even intervals of a range with a line on every crease: the nearest
/// inner line moved onto it where it is close, else one more.
fn lines((lo, hi): (f64, f64), n: usize, creases: &[f64]) -> Vec<f64> {
    let mut lines = evenly((lo, hi), n, 0.0);
    let close = 0.25 * (hi - lo) / (lines.len() - 1) as f64;
    for &crease in creases {
        let inner = 1..lines.len() - 1;
        match lines[inner]
            .iter_mut()
            .find(|line| (**line - crease).abs() < close)
        {
            Some(line) => *line = crease,
            None => lines.push(crease),
        }
    }
    lines.compact_sort_by(f64::total_cmp);
    lines.dedup();
    lines
}

/// Halve the marked intervals.
fn halve(lines: &mut Vec<f64>, marked: &[bool]) {
    let mut halved = Vec::with_capacity(lines.len() * 2);
    for (i, &line) in lines.iter().enumerate() {
        halved.push(line);
        if marked.get(i).copied().unwrap_or(false) {
            halved.push(f64::midpoint(line, lines[i + 1]));
        }
    }
    *lines = halved;
}

/// What the twist of a face asks of its grid.
pub(super) enum Twist {
    /// Nothing.
    Slight,
    /// The grid as it is, but its cells stand off by a tenth of the deflection
    /// or more, on top of what they do for their bending: see
    /// [`missing_points`].
    Close,
    /// More lines, and [`missing_points`] between them and the boundary.
    Lines(GridLines),
}

/// Reads the grid of `n_u` by `n_v` even intervals over the parameter box
/// `(u0, u1, v0, v1)`, and halves its intervals until no cell passes a limit.
///
/// Halving stops past [`MAX_INTERIOR_GRID_POINTS`], which the caller refuses as it refuses any
/// other grid of that size.
pub(super) fn grid_lines(
    surface: &NurbsSurface,
    (u0, u1, v0, v1): (f64, f64, f64, f64),
    (n_u, n_v): (usize, usize),
    deflection: f64,
    angular: f64,
) -> Twist {
    let limits = Limits {
        deflection,
        angular,
    };
    let (mut reader, mut tips) = (Reader::new(surface), Reader::new(surface));
    let close_to = Limits {
        deflection: CLOSE * deflection,
        angular,
    };
    if !may_twist(&mut reader, (u0, u1, v0, v1), (n_u, n_v), close_to) {
        return Twist::Slight;
    }
    let folds_u = creases(surface.knots_u(), surface.degree_u(), (u0, u1));
    let folds_v = creases(surface.knots_v(), surface.degree_v(), (v0, v1));
    let mut us = lines((u0, u1), n_u, &folds_u);
    let mut vs = lines((v0, v1), n_v, &folds_v);
    let (mut changed, mut close) = (false, false);
    let least = 0.5_f64.powi(MAX_ROUNDS);
    for _ in 0..MAX_ROUNDS {
        if us.len().saturating_mul(vs.len()) > MAX_INTERIOR_GRID_POINTS {
            break;
        }
        let mut split = (vec![false; us.len() - 1], vec![false; vs.len() - 1]);
        let mut row = |u: f64| -> Vec<(Place, Place)> {
            let mut from = reader.at(u, vs[0]);
            vs.windows(2)
                .map(|v| {
                    let next = reader.at(u, v[1]);
                    let to = if folds_v.contains(&v[1]) {
                        reader.at(u, before(v[0], v[1]))
                    } else {
                        next
                    };
                    (std::mem::replace(&mut from, next), to)
                })
                .collect()
        };
        let mut from = row(us[0]);
        for (i, u) in us.windows(2).enumerate() {
            let next = row(u[1]);
            let folded = folds_u.contains(&u[1]).then(|| row(before(u[0], u[1])));
            let to = folded.as_ref().unwrap_or(&next);
            let wide = u[1] - u[0] > least * (u1 - u0);
            for (j, ((p00, p01), (p10, p11))) in from.iter().zip(to).enumerate() {
                let high = vs[j + 1] - vs[j] > least * (v1 - v0);
                let long = |p: &Place, q: &Place| (q.point - p.point).length();
                let len_u = long(p00, p10).max(long(p01, p11));
                let len_v = long(p00, p01).max(long(p10, p11));
                let (may_u, may_v) = (wide && len_u > MIN_LENGTH, high && len_v > MIN_LENGTH);
                // Where a side of the box collapses onto a point the normal says
                // nothing: it is read a little before that end.
                let (step_u, step_v) = (u[1] - u[0], vs[j + 1] - vs[j]);
                let lost = |p: &Place| {
                    (p.du * step_u).length() < COLLAPSED * len_u
                        || (p.dv * step_v).length() < COLLAPSED * len_v
                };
                let mut turns = |(p, at): (&Place, (f64, f64)), (q, to): (&Place, (f64, f64))| {
                    if long(p, q) <= MIN_LENGTH {
                        return false;
                    }
                    let (du, dv) = (to.0 - at.0, to.1 - at.1);
                    let mut read = |place: &Place, part: f64| {
                        if lost(place) {
                            tips.at(du.mul_add(part, at.0), dv.mul_add(part, at.1))
                        } else {
                            *place
                        }
                    };
                    let (p, q) = (read(p, 1.0 / 64.0), read(q, 63.0 / 64.0));
                    let along = |p: &Place| p.du * du + p.dv * dv;
                    limits.turns(turn_about((&p, along(&p)), (&q, along(&q))))
                };
                let (a, b) = ((p00, (u[0], vs[j])), (p10, (u[1], vs[j])));
                let (c, d) = ((p01, (u[0], vs[j + 1])), (p11, (u[1], vs[j + 1])));
                if may_u && !split.0[i] && (turns(a, b) || turns(c, d)) {
                    split.0[i] = true;
                }
                if may_v && !split.1[j] && (turns(a, c) || turns(b, d)) {
                    split.1[j] = true;
                }
                let sound = [p00, p10, p01, p11].into_iter().find(|p| !lost(p));
                let normal = sound.and_then(Place::normal);
                let off = warp([p00.point, p10.point, p01.point, p11.point], normal);
                close |= off > close_to.deflection;
                if off > limits.deflection {
                    if len_u >= len_v && may_u {
                        split.0[i] = true;
                    } else if may_v {
                        split.1[j] = true;
                    }
                }
            }
            from = next;
        }
        if !split.0.iter().chain(&split.1).any(|&marked| marked) {
            break;
        }
        changed = true;
        halve(&mut us, &split.0);
        halve(&mut vs, &split.1);
    }
    if changed {
        Twist::Lines(GridLines { us, vs })
    } else if close {
        Twist::Close
    } else {
        Twist::Slight
    }
}

/// Halve the chords of the shared edges of twisted NURBS faces until none
/// passes a limit on them, in place: neither the turn of the face about the
/// chord nor the warp of the cell between it and the first line of the face's
/// grid. How far the chord strays for its own bending is not read here: that is
/// the count of the edge itself, on this face as on any other. Returns the
/// number of samples inserted.
///
/// A face on the other side of such an edge takes the same samples, as it
/// does those of any other.
///
/// # Errors
///
/// Returns an error if a topology lookup fails.
pub(in crate::tessellate) fn refine_twisted_edges(
    topo: &Topology,
    faces: &[FaceId],
    edge_points: &mut SampleChains,
    edge_params: &mut SampleParams,
    deflection: f64,
    angular: f64,
) -> Result<usize, crate::OperationsError> {
    let limits = Limits {
        deflection,
        angular,
    };
    let mut inserted = 0;
    for &face_id in faces {
        let face = topo.face(face_id)?;
        let FaceSurface::Nurbs(surface) = face.surface() else {
            continue;
        };
        let domain = |s: &NurbsSurface| {
            let ((u0, u1), (v0, v1)) = (s.domain_u(), s.domain_v());
            (u0, u1, v0, v1)
        };
        if !may_twist(&mut Reader::new(surface), domain(surface), (1, 1), limits) {
            continue;
        }
        let Some(frame) = NurbsFrame::new(surface) else {
            continue;
        };
        let FaceSurface::Nurbs(relative) = frame.surface() else {
            continue;
        };
        // Every edge once, with the chart place of each of its samples.
        let mut seen: DetHashSet<usize> = DetHashSet::default();
        let mut sides: Vec<(EdgeId, Vec<(f64, f64)>)> = Vec::new();
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for oriented in topo.wire(wire)?.edges() {
                let edge = oriented.edge();
                if !seen.insert(edge.index()) {
                    continue;
                }
                let Some(points) = edge_points.get(&edge.index()) else {
                    continue;
                };
                let pcurve = topo.pcurve_oriented(edge, face_id, oriented.is_forward());
                let places: Option<Vec<(f64, f64)>> = points
                    .iter()
                    .map(|&point| {
                        let near =
                            pcurve.and_then(|p| pcurve_uv(p, point, face.surface(), Some(&frame)));
                        place_on(&frame, relative, point, near)
                    })
                    .collect();
                if let Some(places) = places {
                    sides.push((edge, places));
                }
            }
        }
        let closed = (relative.is_periodic_u(), relative.is_periodic_v());
        let mut bounds = domain(relative);
        let trimmed = sides.iter().flat_map(|(_, places)| places).fold(
            (
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::INFINITY,
                f64::NEG_INFINITY,
            ),
            |b, &(u, v)| (b.0.min(u), b.1.max(u), b.2.min(v), b.3.max(v)),
        );
        if !closed.0 {
            (bounds.0, bounds.1) = (trimmed.0, trimmed.1);
        }
        if !closed.1 {
            (bounds.2, bounds.3) = (trimmed.2, trimmed.3);
        }
        if !(bounds.1 > bounds.0 && bounds.3 > bounds.2) {
            continue;
        }
        let cells = Cells::of(frame.surface(), relative, bounds, limits);
        let mut reader = Reader::new(relative);
        for (edge, mut places) in sides {
            let whole: f64 = edge_points.get(&edge.index()).map_or(0.0, |points| {
                points.windows(2).map(|c| (c[1] - c[0]).length()).sum()
            });
            let least = MIN_LENGTH.max(MIN_PART * whole);
            for _ in 0..MAX_ROUNDS {
                let Some(points) = edge_points.get(&edge.index()) else {
                    break;
                };
                let long: Vec<usize> = places
                    .windows(2)
                    .zip(points.windows(2))
                    .enumerate()
                    .filter(|(_, (ends, chord))| {
                        let length = (chord[1] - chord[0]).length();
                        length > least
                            && chord_twists(
                                &mut reader,
                                &cells,
                                (ends[0], ends[1], length),
                                bounds,
                                limits,
                            )
                    })
                    .map(|(at, _)| at)
                    .collect();
                let old = points.clone();
                let count = bisect_chords(topo, edge.index(), &long, edge_points, edge_params)?;
                if count == 0 {
                    break;
                }
                inserted += count;
                let Some(points) = edge_points.get(&edge.index()) else {
                    break;
                };
                let Some(next) = places_after(&frame, &old, &places, points) else {
                    break;
                };
                places = next;
            }
        }
    }
    Ok(inserted)
}

/// The place of a boundary sample, from the one its pcurve gives. That is
/// found by a short search along the curve, too coarse on a long one for the
/// chords here and on the wrong turn of a coil, so it only seeds the
/// projection, and says which side of a seam the sample is on.
fn place_on(
    frame: &NurbsFrame,
    surface: &NurbsSurface,
    point: Point3,
    near: Option<(f64, f64)>,
) -> Option<(f64, f64)> {
    let seeded = near.and_then(|near| frame.project_seeded(point, near));
    let (u, v) = match seeded {
        Some((place, off)) if off <= PLACE_TOLERANCE => place,
        _ => {
            let spans = frame.project_spans(point);
            let found = seeded.into_iter().chain(spans);
            found.min_by(|a, b| a.1.total_cmp(&b.1))?.0
        }
    };
    let Some(near) = near else {
        return Some((u, v));
    };
    let side = |at: f64, near: f64, (lo, hi): (f64, f64), closed: bool| {
        if closed && (at - near).abs() > 0.5 * (hi - lo) {
            near
        } else {
            at
        }
    };
    Some((
        side(u, near.0, surface.domain_u(), surface.is_periodic_u()),
        side(v, near.1, surface.domain_v(), surface.is_periodic_v()),
    ))
}

/// The chart places of a chain once some of its chords are halved.
fn places_after(
    frame: &NurbsFrame,
    old: &[Point3],
    places: &[(f64, f64)],
    points: &[Point3],
) -> Option<Vec<(f64, f64)>> {
    let mut next = Vec::with_capacity(points.len());
    let mut kept = 0;
    for &point in points {
        if old.get(kept) == Some(&point) {
            next.push(places[kept]);
            kept += 1;
            continue;
        }
        let (a, b) = (places.get(kept.checked_sub(1)?)?, places.get(kept)?);
        let middle = (f64::midpoint(a.0, b.0), f64::midpoint(a.1, b.1));
        next.push(
            frame
                .project_seeded(point, middle)
                .map(|(place, _)| place)
                .or_else(|| frame.project(point).ok())?,
        );
    }
    Some(next)
}

/// The size of a grid's cell at any place of its box.
enum Cells {
    Even(f64, f64),
    /// Of a sheared chart: the width, the height, and how far a step up by that
    /// height leads along `u`.
    Sheared(f64, f64, f64),
    Lines(GridLines),
}

impl Cells {
    /// The cells of the grid the face's interior will take.
    #[allow(clippy::cast_precision_loss)]
    fn of(
        surface: &FaceSurface,
        nurbs: &NurbsSurface,
        bounds: (f64, f64, f64, f64),
        limits: Limits,
    ) -> Self {
        let (u0, u1, v0, v1) = bounds;
        let (deflection, angular) = (limits.deflection, limits.angular);
        if let Some(chart) = ShearedChart::detect(nurbs, bounds) {
            let corners = [(u0, v0), (u1, v0), (u0, v1), (u1, v1)];
            let grid = chart.grid(nurbs, &corners, bounds, deflection, angular);
            let column = grid.s_span / grid.n_s as f64;
            let row = (v1 - v0) / grid.n_v as f64;
            let origin = chart.u_at(0.0, 0.0);
            return Self::Sheared(
                chart.u_at(column, 0.0) - origin,
                row,
                chart.u_at(0.0, row) - origin,
            );
        }
        let (n_u, n_v) = interior_grid_resolution(surface, u1 - u0, v1 - v0, deflection, angular);
        match grid_lines(nurbs, bounds, (n_u, n_v), deflection, angular) {
            Twist::Lines(lines) => Self::Lines(lines),
            Twist::Close | Twist::Slight => {
                Self::Even((u1 - u0) / n_u as f64, (v1 - v0) / n_v as f64)
            }
        }
    }

    /// The sides of the cell at a place, as steps in the parameters.
    fn at(&self, (u, v): (f64, f64)) -> [(f64, f64); 2] {
        let width = |lines: &[f64], t: f64| {
            let next = lines.partition_point(|&line| line <= t);
            let next = next.clamp(1, lines.len() - 1);
            lines[next] - lines[next - 1]
        };
        match self {
            Self::Even(du, dv) => [(*du, 0.0), (0.0, *dv)],
            Self::Sheared(du, dv, lean) => [(*du, 0.0), (*lean, *dv)],
            Self::Lines(grid) => [(width(&grid.us, u), 0.0), (0.0, width(&grid.vs, v))],
        }
    }
}

/// Whether the face passes a limit on the boundary chord between two places,
/// `length` long.
fn chord_twists(
    reader: &mut Reader<'_>,
    cells: &Cells,
    (from, to, length): ((f64, f64), (f64, f64), f64),
    (u0, u1, v0, v1): (f64, f64, f64, f64),
    limits: Limits,
) -> bool {
    // Where a parameter line has collapsed onto the chord's end (a pole, the tip
    // of a blend), its parameter there says nothing: the other end's is taken.
    let still = |side: Vec3, step: f64| (side * step).length() < COLLAPSED * length;
    let (start, end) = (reader.at(from.0, from.1), reader.at(to.0, to.1));
    let (du, dv) = (to.0 - from.0, to.1 - from.1);
    let (from, to) = (
        (
            if still(start.du, du) { to.0 } else { from.0 },
            if still(start.dv, dv) { to.1 } else { from.1 },
        ),
        (
            if still(end.du, du) { from.0 } else { to.0 },
            if still(end.dv, dv) { from.1 } else { to.1 },
        ),
    );
    let (du, dv) = (to.0 - from.0, to.1 - from.1);
    let across =
        |step: f64, (lo, hi): (f64, f64), closed: bool| closed && step.abs() > 0.5 * (hi - lo);
    // A chord across the seam has no straight image to read.
    if across(du, (u0, u1), reader.surface.is_periodic_u())
        || across(dv, (v0, v1), reader.surface.is_periodic_v())
    {
        return false;
    }
    let (a, b) = (reader.at(from.0, from.1), reader.at(to.0, to.1));
    // Nor has one with an end that was placed elsewhere on the face.
    if (b.point - a.point).length() > 2.0 * length {
        return false;
    }
    let along = |place: &Place| place.du * du + place.dv * dv;
    // Read a little inside the chord: the normal is lost on a collapsed end.
    let mut inside = |part: f64| reader.at(du.mul_add(part, from.0), dv.mul_add(part, from.1));
    let (first, last) = (inside(1.0 / 64.0), inside(63.0 / 64.0));
    let (turn, bend) = turn_about((&first, along(&first)), (&last, along(&last)));
    if limits.turns((turn * 64.0 / 62.0, bend)) {
        return true;
    }
    let middle = (f64::midpoint(from.0, to.0), f64::midpoint(from.1, to.1));
    let under = reader.at(middle.0, middle.1);
    // The cell on the chord, as deep as the grid's: along whichever of its sides
    // leads more squarely away from it, as far as the box goes the longer way.
    let [wide, high] = cells.at(middle);
    let square = |side: (f64, f64)| {
        (a.du * side.0 + a.dv * side.1)
            .normalize()
            .map_or(0.0, |side| side.cross(along(&a)).length())
    };
    let side = if square(wide) >= square(high) {
        wide
    } else {
        high
    };
    let room = |sign: f64| {
        let part = |step: f64, at: f64, (lo, hi): (f64, f64)| {
            if step > 0.0 {
                (hi - at) / step
            } else if step < 0.0 {
                (lo - at) / step
            } else {
                1.0
            }
        };
        [from, to].iter().fold(1.0_f64, |room, at| {
            room.min(part(sign * side.0, at.0, (u0, u1)))
                .min(part(sign * side.1, at.1, (v0, v1)))
        })
    };
    let (ahead, behind) = (room(1.0), room(-1.0));
    let part = if ahead >= behind { ahead } else { -behind };
    let step = (part * side.0, part * side.1);
    let (c, d) = (
        reader.at(from.0 + step.0, from.1 + step.1),
        reader.at(to.0 + step.0, to.1 + step.1),
    );
    warp([a.point, b.point, c.point, d.point], under.normal()) > limits.deflection
}

/// Most rounds of [`missing_points`] a face takes.
pub(super) const MAX_FILLS: usize = 8;

/// A corner of a chart triangle: its id, its place, and its own point where
/// that is a sample of the boundary.
pub(super) type Corner = (usize, (f64, f64), Option<Point3>);

/// A side of a chart triangle: its two ids, the lower first, and its middle.
type Side = ((usize, usize), (f64, f64));

/// Where a triangulation of a twisted face still stands off the surface by
/// more than `deflection`: places for more points.
///
/// The grid holds its own cells to the limit. Triangles between it and a side
/// sampled out of step with it (a hole, a trim, a side the neighbour asked
/// more of) span parts of several, and where a face bends as well both errors
/// add up. Each triangle is read at the quarters of its sides and inside; a
/// side of two triangles is asked its middle, and else the worst place inside.
pub(super) fn missing_points(
    frame: &NurbsFrame,
    triangles: impl Iterator<Item = [Corner; 3]>,
    deflection: f64,
) -> Vec<(f64, f64)> {
    let FaceSurface::Nurbs(surface) = frame.surface() else {
        return Vec::new();
    };
    let origin = Point3::new(0.0, 0.0, 0.0);
    let mut reader = Reader::new(surface);
    let mut sides: Vec<Side> = Vec::new();
    let mut inside = Vec::new();
    for corners in triangles {
        let points = corners.map(|(_, (u, v), sample)| {
            sample.map_or_else(
                || surface.evaluate(u, v),
                |point| self_relative(point, frame.anchor),
            )
        });
        // The worst of some places of the triangle, where it is past the limit.
        let mut worst = |places: &[[f64; 3]]| {
            let mut found = (deflection, None);
            for parts in places {
                let mut uv = (0.0, 0.0);
                let mut flat = Vec3::new(0.0, 0.0, 0.0);
                for ((&part, (_, place, _)), point) in parts.iter().zip(corners).zip(points) {
                    uv = (part.mul_add(place.0, uv.0), part.mul_add(place.1, uv.1));
                    flat += (point - origin) * part;
                }
                let place = reader.at(uv.0, uv.1);
                let off = place
                    .normal()
                    .map_or(0.0, |n| ((place.point - origin) - flat).dot(n).abs());
                if off > found.0 {
                    found = (off, Some(uv));
                }
            }
            found.1
        };
        let mut side = |i: usize, j: usize| {
            let places = [0.5, 0.25, 0.75].map(|part| {
                let mut parts = [0.0; 3];
                (parts[i], parts[j]) = (part, 1.0 - part);
                parts
            });
            worst(&places).map(|_| {
                let ((a, from, _), (b, to, _)) = (corners[i], corners[j]);
                let middle = (f64::midpoint(from.0, to.0), f64::midpoint(from.1, to.1));
                ((a.min(b), a.max(b)), middle)
            })
        };
        let loose = [side(0, 1), side(1, 2), side(2, 0)];
        sides.extend(loose.into_iter().flatten());
        let third = 1.0 / 3.0;
        if let Some(uv) = worst(&[
            [third; 3],
            [0.5, 0.25, 0.25],
            [0.25, 0.5, 0.25],
            [0.25, 0.25, 0.5],
        ]) {
            inside.push((loose, uv));
        }
    }
    // A side of one triangle is a chord of the boundary, and stays.
    sides.compact_sort_by_key(|side| side.0);
    let shared: Vec<_> = sides
        .windows(2)
        .filter(|pair| pair[0].0 == pair[1].0)
        .map(|pair| pair[0])
        .collect();
    let split = |side: &Option<Side>| {
        side.is_some_and(|(ends, _)| shared.binary_search_by_key(&ends, |s| s.0).is_ok())
    };
    let inside = inside
        .iter()
        .filter(|(loose, _)| !loose.iter().any(split))
        .map(|&(_, uv)| uv);
    inside.chain(shared.iter().map(|side| side.1)).collect()
}

#[cfg(test)]
mod tests;
