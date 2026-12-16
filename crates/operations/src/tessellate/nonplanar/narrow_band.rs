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
//! origin, non-manifold. The band is ruled, so the straight segment between
//! two rim samples at the same fraction of their rims lies on it to within
//! its width, and a ladder over the rims' own pool samples meets every
//! neighbour along the samples it already shares.

use remus_math::det_hash::DetHashMap;
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::face::{Face, FaceSurface};

use super::TriangleMesh;

/// Widest band meshed as a ladder: ten times the 1e-6 reach at which the
/// chart meshers join boundary samples. Wider bands keep their chart mesh.
const NARROW_BAND: f64 = 1e-5;

/// Mesh `face_data` as a ladder when it is a band of a NURBS carrier ruled
/// in one parameter direction (degree one, two rows of poles with equal
/// weights, every pole within [`NARROW_BAND`] of its partner), bounded by one
/// outer wire of four uses: two rims and two sides, each side shared by the
/// pool as one segment between the rims' ends. Triangles are emitted in the
/// carrier's native orientation (the caller applies the face's reversal).
///
/// Returns `Ok(false)`, with the mesh untouched, for any other face.
pub(in crate::tessellate) fn tessellate_narrow_ruled_band_shared(
    topo: &Topology,
    face_data: &Face,
    edge_global_indices: &DetHashMap<usize, Vec<u32>>,
    merged: &mut TriangleMesh,
) -> Result<bool, crate::OperationsError> {
    let FaceSurface::Nurbs(surface) = face_data.surface() else {
        return Ok(false);
    };
    if !face_data.inner_wires().is_empty() || !narrow_ruled(surface) {
        return Ok(false);
    }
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
            || right.len() < 2
            || left.first() != back.last()
            || left.last() != ahead.first()
            || right.first() != ahead.last()
            || right.last() != back.first()
        {
            continue;
        }
        let across = |side: &[u32]| {
            (positions[side[0] as usize] - positions[side[1] as usize]).length() < NARROW_BAND
        };
        if !across(&ahead) || !across(&back) {
            continue;
        }
        let right: Vec<u32> = right.into_iter().rev().collect();
        let (Some(along_left), Some(along_right)) =
            (fractions(&left, positions), fractions(&right, positions))
        else {
            continue;
        };
        // The wire bounds the face anticlockwise about its oriented normal,
        // which puts `right` on the left of `left`; native orientation is
        // the other way round on a reversed face.
        let reversed = face_data.is_reversed();
        let mut emit = |a: u32, b: u32, c: u32| {
            if a != b && b != c && c != a {
                let triangle = if reversed { [a, c, b] } else { [a, b, c] };
                merged.indices.extend_from_slice(&triangle);
            }
        };
        let (mut i, mut j) = (0, 0);
        while i + 1 < left.len() || j + 1 < right.len() {
            if j + 1 == right.len()
                || (i + 1 < left.len() && along_left[i + 1] <= along_right[j + 1])
            {
                emit(left[i], left[i + 1], right[j]);
                i += 1;
            } else {
                emit(left[i], right[j + 1], right[j]);
                j += 1;
            }
        }
        return Ok(true);
    }
    Ok(false)
}

/// Whether the carrier is ruled in one direction (degree one, two rows of
/// poles, the weights of the two rows equal) with every pole within
/// [`NARROW_BAND`] of its partner, so the whole band lies within that width
/// of either rim's carrier row and its rulings are straight.
fn narrow_ruled(surface: &remus_math::nurbs::NurbsSurface) -> bool {
    let poles = surface.control_points();
    let weights = surface.weights();
    let pairs: Vec<((Point3, f64), (Point3, f64))> =
        if surface.degree_u() == 1 && poles.len() == 2 && weights.len() == 2 {
            poles[0]
                .iter()
                .zip(&weights[0])
                .map(|(&p, &w)| (p, w))
                .zip(poles[1].iter().zip(&weights[1]).map(|(&p, &w)| (p, w)))
                .collect()
        } else if surface.degree_v() == 1 && poles.iter().all(|row| row.len() == 2) {
            poles
                .iter()
                .zip(weights)
                .filter_map(|(row, w)| Some(((row[0], *w.first()?), (row[1], *w.get(1)?))))
                .collect()
        } else {
            return false;
        };
    !pairs.is_empty()
        && pairs.iter().all(|((a, wa), (b, wb))| {
            wa.to_bits() == wb.to_bits() && (*b - *a).length() < NARROW_BAND
        })
}

/// Cumulative chord length along `chain`, as a fraction of its whole.
fn fractions(chain: &[u32], positions: &[Point3]) -> Option<Vec<f64>> {
    let mut along = Vec::with_capacity(chain.len());
    let mut total = 0.0;
    along.push(0.0);
    for pair in chain.windows(2) {
        total += (positions[pair[1] as usize] - positions[pair[0] as usize]).length();
        along.push(total);
    }
    if !(total.is_finite() && total > 0.0) {
        return None;
    }
    for value in &mut along {
        *value /= total;
    }
    Some(along)
}
