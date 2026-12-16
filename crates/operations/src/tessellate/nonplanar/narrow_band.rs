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
//! origin, non-manifold.
//!
//! The ladder is taken only where it is proven to mesh the face (#2423 fifth
//! recheck: a concave trim, a reversed face and a twisted band were meshed
//! wrongly by an earlier ladder that read the wire alone):
//!
//! - the carrier is ruled with equal weights across each ruling, so it is
//!   `(1 − s) L(u) + s R(u)` for its two pole rows' curves, and its rulings
//!   `R(u) − L(u)` are convex combinations of the pole pairs' differences;
//! - the two rims hold equally many samples, each sample of one the other's
//!   translate by one offset `d` (the pole pairs' first difference) within a
//!   gap, and the pole pairs' differences depart from `d` by at most a twist,
//!   so every point of a ladder triangle lies within its rim chord's
//!   deviation plus twist plus gap of the carrier; twist plus gap must be
//!   within a quarter of the deflection;
//! - every triangle turns the same way as the one before it (a concave trim
//!   turns one over), and the way they turn is read from the carrier's own
//!   normal, never the wire, so the ladder is emitted in the carrier's native
//!   orientation whatever the face's reversal (the caller applies it).
//!
//! Any other face keeps its chart mesh.

use remus_math::det_hash::DetHashMap;
use remus_math::nurbs::NurbsSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::face::{Face, FaceSurface};

use super::TriangleMesh;

/// A pole and its weight.
type Pole = (Point3, f64);

#[cfg(test)]
thread_local! {
    /// Faces meshed as ladders on this thread (a count for the tests).
    pub static LADDERS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// Widest band meshed as a ladder: ten times the 1e-6 reach at which the
/// chart meshers join boundary samples. Wider bands keep their chart mesh.
const NARROW_BAND: f64 = 1e-5;

/// Mesh `face_data` as a ladder when it is a band of a NURBS carrier ruled
/// in one parameter direction (degree one, two rows of poles with equal
/// positive weights across each ruling, every pole within [`NARROW_BAND`] of
/// its partner), bounded by one outer wire of four uses: two rims holding
/// equally many samples, translates of each other, and two sides, each
/// shared by the pool as one segment between the rims' ends; and when the
/// ladder lies within the deflection of the carrier and turns one way, read
/// from the carrier's normal. Triangles are emitted in the carrier's native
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
    let Some(pairs) = narrow_ruled(surface) else {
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
    let positions = &merged.positions;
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
            || left.len() != right.len()
            || left.first() != back.last()
            || left.last() != ahead.first()
            || right.first() != ahead.last()
            || right.last() != back.first()
        {
            continue;
        }
        let at = |gid: u32| positions[gid as usize];
        let across = |side: &[u32]| (at(side[0]) - at(side[1])).length() < NARROW_BAND;
        if !across(&ahead) || !across(&back) {
            continue;
        }
        let right: Vec<u32> = right.into_iter().rev().collect();
        if !within_deflection(&pairs, &left, &right, &at, deflection) {
            continue;
        }
        let mut triangles: Vec<[u32; 3]> = Vec::with_capacity(2 * left.len());
        for k in 0..left.len() - 1 {
            for triangle in [
                [left[k], left[k + 1], right[k]],
                [left[k + 1], right[k + 1], right[k]],
            ] {
                if triangle[0] != triangle[1]
                    && triangle[1] != triangle[2]
                    && triangle[2] != triangle[0]
                {
                    triangles.push(triangle);
                }
            }
        }
        let Some(native) = native_turn(surface, &triangles, &at) else {
            continue;
        };
        for [a, b, c] in triangles {
            let triangle = if native { [a, b, c] } else { [a, c, b] };
            merged.indices.extend_from_slice(&triangle);
        }
        #[cfg(test)]
        LADDERS.with(|count| count.set(count.get() + 1));
        return Ok(true);
    }
    Ok(false)
}

/// The pole pairs across the rulings when the carrier is ruled in one
/// direction (degree one, two rows of poles, the weights of each pair equal
/// and positive) with every pole within [`NARROW_BAND`] of its partner, so
/// the carrier is `(1 − s) L(u) + s R(u)` for its two rows' curves.
fn narrow_ruled(surface: &NurbsSurface) -> Option<Vec<(Point3, Point3)>> {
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
    [across_u(), across_v()]
        .into_iter()
        .flatten()
        .find(|pairs| narrow(pairs))
        .map(|pairs| pairs.into_iter().map(|((a, _), (b, _))| (a, b)).collect())
}

/// Whether the ladder pairing `left[k]` with `right[k]` lies within a
/// quarter of `deflection` of the carrier, beyond its rims' own chords.
///
/// With `d` the first pole pair's difference (signed to run from `left` to
/// `right`), the carrier's ruling at any `u` departs from `d` by at most the
/// twist `max |(b − a) − d|` over the pole pairs (a convex combination of
/// those differences, the weights being positive), and each `right[k]`
/// departs from `left[k] + d` by at most the gap. A ladder triangle's point
/// is a point of one rim chord `left[k] left[k + 1]` moved by a fraction of
/// `right[j] − left[j]`, `j ∈ {k, k + 1}`, so it lies within that chord's
/// deviation plus twist plus gap of the carrier point on the same ruling.
fn within_deflection(
    pairs: &[(Point3, Point3)],
    left: &[u32],
    right: &[u32],
    at: &impl Fn(u32) -> Point3,
    deflection: f64,
) -> bool {
    let Some(&(a0, b0)) = pairs.first() else {
        return false;
    };
    let along = b0 - a0;
    let sense = (at(right[0]) - at(left[0])).dot(along);
    if !(sense.is_finite() && sense != 0.0) {
        return false;
    }
    let offset = if sense > 0.0 { along } else { -along };
    let twist = pairs
        .iter()
        .map(|&(a, b)| ((b - a) - along).length())
        .fold(0.0_f64, f64::max);
    let gap = left
        .iter()
        .zip(right)
        .map(|(&l, &r)| ((at(r) - at(l)) - offset).length())
        .fold(0.0_f64, f64::max);
    let off = twist + gap;
    off.is_finite() && off <= 0.25 * deflection
}

/// The triangles' normal, unnormalized, read relative to their first vertex.
fn turn(triangle: [u32; 3], at: &impl Fn(u32) -> Point3) -> Vec3 {
    let [a, b, c] = triangle.map(at);
    (b - a).cross(c - a)
}

/// Whether the ladder, as listed, turns with the carrier's native normal
/// (`Some(true)`), against it (`Some(false)`), or neither one way throughout
/// (`None`): a triangle turned over against the one before it (a concave
/// trim), a triangle with no turn, or a reference that does not settle it.
///
/// The reference is the carrier's normal in the middle of its domain, read
/// against the triangle whose centroid lies nearest that point, which must
/// face within 60° of it.
fn native_turn(
    surface: &NurbsSurface,
    triangles: &[[u32; 3]],
    at: &impl Fn(u32) -> Point3,
) -> Option<bool> {
    let turns: Vec<Vec3> = triangles.iter().map(|&t| turn(t, at)).collect();
    if turns.is_empty()
        || turns
            .iter()
            .any(|n| n.length().partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater))
    {
        return None;
    }
    if turns
        .windows(2)
        .any(|w| w[0].dot(w[1]).partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater))
    {
        return None;
    }
    let (u0, u1) = surface.domain_u();
    let (v0, v1) = surface.domain_v();
    let (u, v) = (0.5 * (u0 + u1), 0.5 * (v0 + v1));
    let point = surface.evaluate(u, v);
    let normal = surface.normal(u, v).ok()?;
    let centroid = |t: &[u32; 3]| {
        let [a, b, c] = t.map(at);
        a + ((b - a) + (c - a)) * (1.0 / 3.0)
    };
    let nearest = triangles
        .iter()
        .zip(&turns)
        .map(|(t, n)| ((centroid(t) - point).length(), *n))
        .min_by(|x, y| x.0.total_cmp(&y.0))?
        .1;
    let agreement = nearest.dot(normal) / nearest.length();
    if agreement >= 0.5 {
        Some(true)
    } else if agreement <= -0.5 {
        Some(false)
    } else {
        None
    }
}
