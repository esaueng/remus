//! A ruled NURBS band narrower than the chart meshers can resolve, meshed as
//! one ladder of triangles between its two rims' shared samples.
//!
//! A sweep keeps a run between two round corners however short it is, and
//! along a profile edge that is not a line or a circle the run's band is a
//! NURBS face ruled straight across the run, its rims the edge's two
//! translates a run apart (#2423 recheck: an ellipse along a 2e-7 run). The
//! chart's CDT and the snap fallback both join boundary samples within 1e-6,
//! so across a band that narrow they stitched each rim to the other's
//! samples: the mesh was open (48 edges at deflection 0.05) and, far from the
//! origin, non-manifold. On a thin trim of a wider narrow carrier they lose
//! boundary segments or cover the trim many times over.
//!
//! The ladder is read on the trim itself (#2423 sixth recheck: a ladder
//! oriented at the carrier's middle, held to translates of the carrier's
//! pole offset, faced an off-centre trim backwards, refused thin partial
//! trims and rims sampled unequally, and left the rims' chord error out of
//! its deviation budget):
//!
//! - the carrier is ruled with equal weights across each ruling, every pole
//!   within [`NARROW_BAND`] of its partner;
//! - each rim sample is given its parameters on the carrier, the along
//!   parameter by a Gauss–Newton foot walked sample to sample from the closest
//!   refined span for the middle pair of rim samples, and both rims must run
//!   along the band one way, strictly;
//! - the rims are zipped in the order of that parameter, so rims holding
//!   different numbers of samples and trims anywhere on the carrier are
//!   meshed with every boundary sample;
//! - every triangle must face within 60° of the carrier's normal at its own
//!   centroid, all of them the same way, which is the carrier's native
//!   orientation or its reverse (the caller applies the face's reversal);
//! - the mesh's distance from the carrier, rim chords and interior together,
//!   is measured at every sample's foot and at each triangle's four-division
//!   barycentric grid (each the distance to the carrier's nearest point found
//!   from the grid point's interpolated parameters) and must be within the
//!   deflection. This is a measurement at those points, as the chart meshers
//!   measure their interiors, not a bound between them.
//!
//! Any other face keeps its chart mesh.

use std::cell::RefCell;
use std::cmp::Ordering;

use remus_math::aabb::Aabb3;
use remus_math::det_hash::{DetHashMap, DetHashSet};
use remus_math::nurbs::{DerivativeScratch, NurbsSurface};
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::face::{Face, FaceSurface};

use super::{TriangleMesh, self_relative};

/// A pole and its weight.
type Pole = (Point3, f64);

#[cfg(test)]
thread_local! {
    /// Spans that passed the control hull check and needed projection.
    pub static REFINED_SPANS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    /// Intervening knot evaluations during rim projection.
    pub static BENDS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    /// Faces meshed as ladders on this thread.
    pub static LADDERS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// Widest band meshed as a ladder: ten times the 1e-6 reach at which the
/// chart meshers join boundary samples. Wider bands keep their chart mesh.
const NARROW_BAND: f64 = 1e-5;

/// Barycentric divisions of each triangle at whose points its distance from
/// the carrier is measured.
const GRID: usize = 4;

/// Gauss–Newton steps a foot takes at most.
const FOOT_STEPS: usize = 24;

/// Coarse seeds per knot span of the along parameter.
const SEEDS_PER_SPAN: usize = 8;

/// Mesh `face_data` as a ladder when it is a trim of a NURBS carrier ruled
/// in one parameter direction (degree one, two rows of poles with equal
/// positive weights across each ruling, every pole within [`NARROW_BAND`] of
/// its partner), bounded by one outer wire of four uses: two rims and two
/// sides, each side shared by the pool as one segment shorter than
/// [`NARROW_BAND`] between the rims' ends; and when the zipped rims run one
/// way along the carrier, face one way against its normal at every
/// triangle, and lie within the deflection of it where measured (see the
/// module documentation). Triangles are emitted in the carrier's native
/// orientation (the caller applies the face's reversal).
///
/// Returns `Ok(false)`, with the mesh untouched, for any other face.
pub(in crate::tessellate) fn tessellate_narrow_ruled_band_shared(
    topo: &Topology,
    face_data: &Face,
    deflection: f64,
    edge_global_indices: &DetHashMap<usize, Vec<u32>>,
    merged: &mut TriangleMesh,
) -> Result<bool, crate::OperationsError> {
    let FaceSurface::Nurbs(surface) = face_data.surface() else {
        return Ok(false);
    };
    if !(face_data.inner_wires().is_empty() && deflection.is_finite() && deflection > 0.0) {
        return Ok(false);
    }
    let Some(band) = Band::new(surface) else {
        return Ok(false);
    };
    let wire = topo.wire(face_data.outer_wire())?;
    let uses = wire.edges();
    if uses.len() != 4 {
        return Ok(false);
    }
    let traversal = |k: usize| -> Option<Vec<u32>> {
        let edge = &uses[k % 4];
        let ids = edge_global_indices.get(&edge.edge().index())?;
        Some(if edge.is_forward() {
            ids.clone()
        } else {
            ids.iter().rev().copied().collect()
        })
    };
    for first in 0..2 {
        let (Some(left), Some(ahead), Some(right), Some(back)) = (
            traversal(first),
            traversal(first + 1),
            traversal(first + 2),
            traversal(first + 3),
        ) else {
            continue;
        };
        // The wire runs `left` a → b, a side b → c, the other rim c → d and
        // a side d → a: each side one pool segment joining the rims' ends.
        if ahead.len() != 2
            || back.len() != 2
            || left.len() < 2
            || right.len() < 2
            || left.first() != back.last()
            || left.last() != ahead.first()
            || right.first() != ahead.last()
            || right.last() != back.first()
        {
            continue;
        }
        let positions = &merged.positions;
        let across = |side: &[u32]| {
            (positions[side[0] as usize] - positions[side[1] as usize]).length() < NARROW_BAND
        };
        if !across(&ahead) || !across(&back) {
            continue;
        }
        let right: Vec<u32> = right.into_iter().rev().collect();
        let Some(triangles) = band.ladder(&left, &right, positions, deflection) else {
            continue;
        };
        for triangle in triangles {
            merged.indices.extend_from_slice(&triangle);
        }
        #[cfg(test)]
        LADDERS.with(|count| count.set(count.get() + 1));
        return Ok(true);
    }
    Ok(false)
}

/// A rim sample's place on the carrier: its along and across parameters and
/// its distance from the carrier point there.
#[derive(Clone, Copy, Default)]
struct Foot {
    along: f64,
    across: f64,
    distance: f64,
}

/// A narrow ruled NURBS carrier, re-expressed relative to its first pole so
/// that a band far from the origin is read at its own scale.
struct Band {
    anchor: Point3,
    surface: NurbsSurface,
    /// Whether the rulings run in `u` (the carrier's degree-one direction).
    across_u: bool,
    along_domain: (f64, f64),
    across_domain: (f64, f64),
    scratch: RefCell<(DerivativeScratch, [Vec<Vec3>; 2])>,
}

impl Band {
    /// The carrier when it is ruled in one direction (degree one, two rows
    /// of poles, the weights of each pair equal, normal and positive) with
    /// every pole within [`NARROW_BAND`] of its partner.
    fn new(surface: &NurbsSurface) -> Option<Self> {
        let poles = surface.control_points();
        let weights = surface.weights();
        let across_u = || -> Option<Vec<(Pole, Pole)>> {
            if surface.degree_u() != 1 || poles.len() != 2 || weights.len() != 2 {
                return None;
            }
            Some(
                poles[0]
                    .iter()
                    .zip(&weights[0])
                    .map(|(&p, &w)| (p, w))
                    .zip(poles[1].iter().zip(&weights[1]).map(|(&p, &w)| (p, w)))
                    .collect(),
            )
        };
        let across_v = || -> Option<Vec<(Pole, Pole)>> {
            if surface.degree_v() != 1 || poles.iter().any(|row| row.len() != 2) {
                return None;
            }
            poles
                .iter()
                .zip(weights)
                .map(|(row, w)| Some(((row[0], *w.first()?), (row[1], *w.get(1)?))))
                .collect()
        };
        let narrow = |pairs: &[(Pole, Pole)]| {
            !pairs.is_empty()
                && pairs.iter().all(|((a, wa), (b, wb))| {
                    wa.to_bits() == wb.to_bits()
                        && wa.is_normal()
                        && *wa > 0.0
                        && (*b - *a).length() < NARROW_BAND
                })
        };
        let in_u = across_u().is_some_and(|pairs| narrow(&pairs));
        if !in_u && !across_v().is_some_and(|pairs| narrow(&pairs)) {
            return None;
        }
        let anchor = *poles.first()?.first()?;
        let net = poles
            .iter()
            .map(|row| row.iter().map(|&p| self_relative(p, anchor)).collect())
            .collect();
        let surface = surface.with_control_points(net).ok()?;
        let (u_domain, v_domain) = (surface.domain_u(), surface.domain_v());
        let (along_domain, across_domain) = if in_u {
            (v_domain, u_domain)
        } else {
            (u_domain, v_domain)
        };
        let zero = Vec3::new(0.0, 0.0, 0.0);
        Some(Self {
            anchor,
            surface,
            across_u: in_u,
            along_domain,
            across_domain,
            scratch: RefCell::new((DerivativeScratch::new(), [vec![zero; 2], vec![zero; 2]])),
        })
    }

    /// The carrier's `(u, v)` at an along and an across parameter.
    const fn uv(&self, along: f64, across: f64) -> (f64, f64) {
        if self.across_u {
            (across, along)
        } else {
            (along, across)
        }
    }

    /// The carrier point (relative to the anchor) at `(along, across)`, with
    /// its partials along and across.
    fn partials(&self, along: f64, across: f64) -> (Point3, Vec3, Vec3) {
        let (u, v) = self.uv(along, across);
        let mut scratch = self.scratch.borrow_mut();
        let (scratch, out) = &mut *scratch;
        self.surface.derivatives_into(u, v, 1, scratch, out);
        let point = Point3::new(out[0][0].x(), out[0][0].y(), out[0][0].z());
        let (du, dv) = (out[1][0], out[0][1]);
        if self.across_u {
            (point, dv, du)
        } else {
            (point, du, dv)
        }
    }

    /// The nearest carrier point to `x` (relative to the anchor) found by
    /// Gauss–Newton from `seed`, both parameters clamped to the carrier's
    /// domain; the closest of its steps.
    fn foot(&self, x: Point3, seed: (f64, f64)) -> Option<Foot> {
        let (mut along, mut across) = seed;
        let mut best: Option<Foot> = None;
        for _ in 0..FOOT_STEPS {
            let (point, d_along, d_across) = self.partials(along, across);
            let offset = x - point;
            let distance = offset.length();
            if best.is_none_or(|b| distance < b.distance) {
                best = Some(Foot {
                    along,
                    across,
                    distance,
                });
            }
            // Least squares for `d_along · a + d_across · s ≈ offset`, the
            // narrow across partial taken first (modified Gram–Schmidt).
            let across_sq = d_across.length_squared();
            let rest = d_along - d_across * (d_along.dot(d_across) / across_sq);
            let rest_sq = rest.length_squared();
            if !(across_sq.is_normal() && rest_sq.is_normal()) {
                break;
            }
            let step_along = offset.dot(rest) / rest_sq;
            let step_across = (offset - d_along * step_along).dot(d_across) / across_sq;
            let next = (
                (along + step_along).clamp(self.along_domain.0, self.along_domain.1),
                (across + step_across).clamp(self.across_domain.0, self.across_domain.1),
            );
            if !(next.0.is_finite() && next.1.is_finite()) || next == (along, across) {
                break;
            }
            (along, across) = next;
        }
        best.filter(|foot| foot.distance.is_finite())
    }

    /// A return span may carry one end of a segment exactly, with the
    /// opposite normal. Compare how well each projection follows the rim
    /// to the next sample before deciding which span to walk from.
    fn initial_pair(&self, x: Point3, y: Point3, deflection: f64) -> Option<(Foot, Foot)> {
        let (knots, degree) = if self.across_u {
            (self.surface.knots_v(), self.surface.degree_v())
        } else {
            (self.surface.knots_u(), self.surface.degree_u())
        };
        let net = self.surface.control_points();
        let across = 0.5 * (self.across_domain.0 + self.across_domain.1);
        let mut best = None;
        let mut error = f64::INFINITY;
        let mut previous = None;
        let mut scanned = DetHashSet::default();
        for (k, span) in knots.windows(2).enumerate().skip(degree) {
            let (k0, k1) = (span[0], span[1]);
            if !(k0 < k1 && k0 >= self.along_domain.0 && k1 <= self.along_domain.1) {
                continue;
            }
            // The positive-weight span lies in its active poles' convex
            // hull. Skip distant spans before evaluating any basis functions.
            let poles = (k - degree..=k).flat_map(|i| {
                if self.across_u {
                    [net[0][i], net[1][i]]
                } else {
                    [net[i][0], net[i][1]]
                }
            });
            // This span cannot improve the current pair if even its box
            // misses the first point by more than the pair's worst error.
            if !Aabb3::from_points(poles)
                .expanded(deflection.min(error))
                .contains_point(x)
            {
                continue;
            }
            #[cfg(test)]
            REFINED_SPANS.with(|count| count.set(count.get() + 1));
            let mut seed: Option<(f64, f64)> = None;
            for i in 0..SEEDS_PER_SPAN {
                #[allow(clippy::cast_precision_loss)]
                let along = (k1 - k0).mul_add((i as f64 + 0.5) / SEEDS_PER_SPAN as f64, k0);
                let (u, v) = self.uv(along, across);
                let distance = (self.surface.evaluate(u, v) - x).length();
                if seed.is_none_or(|b| distance < b.1) {
                    seed = Some((along, distance));
                }
            }
            let Some(a) = self.foot(x, (seed?.0, across)) else {
                continue;
            };
            // Adjacent spans may walk to exactly the same first foot.
            // That seed determines the second foot and all bend samples.
            // A repeated candidate cannot improve on its previous score.
            let key = (a.along.to_bits(), a.across.to_bits());
            if previous.replace(key) == Some(key) {
                continue;
            }
            if a.distance < error
                && let Some(b) = self.foot(y, (a.along, a.across))
                && b.distance < error
            {
                let mut miss = a.distance.max(b.distance);
                // Either foot can leave the seed span. Compare the rim
                // chord with bends between the actual feet, so a touching
                // return cannot win just by fitting the two ends exactly.
                if degree == 1 {
                    let lo = a.along.min(b.along);
                    let hi = a.along.max(b.along);
                    let first = knots.partition_point(|&knot| knot <= lo);
                    // Separate spans can walk to the same first foot in
                    // any order. Its bits determine the second foot and
                    // bend samples. Even a scan cut short by the current
                    // best cannot win later, as the bound only decreases.
                    if knots.get(first).is_some_and(|&knot| knot < hi) && !scanned.insert(key) {
                        continue;
                    }
                    let chord = y - x;
                    for &knot in &knots[first..] {
                        if knot >= hi || miss >= error {
                            break;
                        }
                        let t = (knot - a.along) / (b.along - a.along);
                        let (u, v) = self.uv(knot, (b.across - a.across).mul_add(t, a.across));
                        #[cfg(test)]
                        BENDS.with(|c| c.set(c.get() + 1));
                        let bend = self.surface.evaluate(u, v) - x;
                        let fraction = (bend.dot(chord) / chord.length_squared()).clamp(0.0, 1.0);
                        miss = miss.max((bend - chord * fraction).length());
                    }
                }
                if miss >= error {
                    continue;
                }
                best = Some((a, b));
                error = miss;
                if error == 0.0 {
                    break;
                }
            }
        }
        best
    }

    /// Walk both ways from the middle pair so that a rim closing on the
    /// carrier's seam reads each end on its own side.
    fn chain(&self, points: &[Point3], deflection: f64) -> Option<Vec<Foot>> {
        let mid = points.len() / 2;
        let mut feet = vec![Foot::default(); points.len()];
        (feet[mid], feet[mid - 1]) = self.initial_pair(points[mid], points[mid - 1], deflection)?;
        for k in mid + 1..points.len() {
            feet[k] = self.foot(points[k], (feet[k - 1].along, feet[k - 1].across))?;
        }
        for k in (0..mid - 1).rev() {
            feet[k] = self.foot(points[k], (feet[k + 1].along, feet[k + 1].across))?;
        }
        Some(feet)
    }

    /// The ladder between `left` and `right` (both running from the `back`
    /// side to the `ahead` side), in the carrier's native orientation, or
    /// `None` when it is not proven to mesh the trim (module documentation).
    fn ladder(
        &self,
        left: &[u32],
        right: &[u32],
        positions: &[Point3],
        deflection: f64,
    ) -> Option<Vec<[u32; 3]>> {
        let at = |gid: u32| self_relative(positions[gid as usize], self.anchor);
        let left_points: Vec<Point3> = left.iter().map(|&g| at(g)).collect();
        let right_points: Vec<Point3> = right.iter().map(|&g| at(g)).collect();
        let left_feet = self.chain(&left_points, deflection)?;
        let right_feet = self.chain(&right_points, deflection)?;
        let way = left_feet.last()?.along - left_feet.first()?.along;
        let runs = |feet: &[Foot]| {
            feet.windows(2).all(|w| {
                ((w[1].along - w[0].along) * way)
                    .partial_cmp(&0.0)
                    .is_some_and(Ordering::is_gt)
            })
        };
        if !(way.is_finite() && runs(&left_feet) && runs(&right_feet)) {
            return None;
        }
        let mut worst = left_feet
            .iter()
            .chain(&right_feet)
            .fold(0.0_f64, |m, foot| m.max(foot.distance));
        // Not within the deflection, or not a number.
        if worst.partial_cmp(&deflection).is_none_or(Ordering::is_gt) {
            return None;
        }
        // Zip the rims in along order; a tie advances the left rim first.
        let (n, m) = (left.len(), right.len());
        let (mut i, mut j) = (0, 0);
        let mut corners: Vec<[(u32, Point3, Foot); 3]> = Vec::with_capacity(n + m);
        let l = |k: usize| (left[k], left_points[k], left_feet[k]);
        let r = |k: usize| (right[k], right_points[k], right_feet[k]);
        while i + 1 < n || j + 1 < m {
            let advance_left = j + 1 == m
                || (i + 1 < n && (left_feet[i + 1].along - right_feet[j + 1].along) * way <= 0.0);
            if advance_left {
                corners.push([l(i), l(i + 1), r(j)]);
                i += 1;
            } else {
                corners.push([l(i), r(j + 1), r(j)]);
                j += 1;
            }
        }
        let mut sense = 0_i8;
        let mut triangles = Vec::with_capacity(corners.len());
        for [(g0, p0, f0), (g1, p1, f1), (g2, p2, f2)] in corners {
            if g0 == g1 || g1 == g2 || g2 == g0 {
                continue;
            }
            let (e1, e2) = (p1 - p0, p2 - p0);
            let turn = e1.cross(e2);
            let length = turn.length();
            if !(length.is_normal()) {
                return None;
            }
            let interpolate = |b1: f64, b2: f64| {
                (
                    (f2.along - f0.along).mul_add(b2, (f1.along - f0.along).mul_add(b1, f0.along)),
                    (f2.across - f0.across)
                        .mul_add(b2, (f1.across - f0.across).mul_add(b1, f0.across)),
                )
            };
            let (along, across) = interpolate(1.0 / 3.0, 1.0 / 3.0);
            let (u, v) = self.uv(along, across);
            let normal = self.surface.normal(u, v).ok()?;
            let agreement = turn.dot(normal) / length;
            let way = if agreement >= 0.5 {
                1
            } else if agreement <= -0.5 {
                -1
            } else {
                return None;
            };
            if sense == 0 {
                sense = way;
            } else if sense != way {
                return None;
            }
            for a in 0..=GRID {
                for b in 0..=GRID - a {
                    if (a == 0 && b == 0) || a == GRID || b == GRID {
                        continue;
                    }
                    #[allow(clippy::cast_precision_loss)]
                    let (b1, b2) = (a as f64 / GRID as f64, b as f64 / GRID as f64);
                    let x = p0 + e1 * b1 + e2 * b2;
                    let foot = self.foot(x, interpolate(b1, b2))?;
                    worst = worst.max(foot.distance);
                }
            }
            // Not within the deflection, or not a number.
            if worst.partial_cmp(&deflection).is_none_or(Ordering::is_gt) {
                return None;
            }
            triangles.push([g0, g1, g2]);
        }
        if triangles.is_empty() {
            return None;
        }
        if sense < 0 {
            for triangle in &mut triangles {
                triangle.swap(1, 2);
            }
        }
        Some(triangles)
    }
}
