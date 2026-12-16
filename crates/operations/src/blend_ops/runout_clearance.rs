//! Clearance of a fillet band that runs out at both ends.
//!
//! A chain whose two faces are tangent at both of its end vertices (each half
//! of an equal-diameter pipe tee's seam) is built as one walked band from end
//! to end, a lune between its contacts. Nothing at its ends can stop it, so a
//! radius too large for the part shows only in where the band runs: through a
//! wall it should stay inside (a bore fillet of 11 on a wall 3 thick), or with
//! a contact past the end of its support (an outer fillet of 40 on a run 50
//! long). Both are read here against the input with the exact classifier and
//! distance, never a mesh:
//!
//! * the band must lie on one side of the input: inside it for a convex
//!   fillet, which removes material, outside it for a concave one, which adds
//!   it. Points on both sides, each farther than the margin from the input's
//!   boundary, mean the band crosses a face it should not meet;
//! * every contact edge must lie on the input's boundary, within its own
//!   tolerance plus the margin: a contact off it has left its support.
//!
//! Both are read by the exact classifier alone, its on-boundary band set to
//! the margin: the point-to-solid distance has no certified minimum for the
//! seam's elliptic edges.
//!
//! The margin is a thousandth of the radius (at least `1e-6`), well above the
//! walk's own error and well below the violations this guards against (the
//! review's cases sit 0.45 and 5 out at radii 11 and 40). A sample within it
//! decides nothing. Both checks only refuse on positive evidence; acceptance
//! still needs every other blend postcondition.

use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use remus_blend::BlendResult;
use remus_math::det_hash::DetHashSet;

use crate::OperationsError;
use crate::classify::PointClassification;

/// Grid rows and columns sampled across each band's parameter rectangle.
const BAND_SAMPLES: usize = 24;
/// Chords each contact edge is sampled into.
const CONTACT_SAMPLES: usize = 32;

/// Refuse a fillet whose bands run out at both ends when a band crosses the
/// input or a contact leaves it. See the module documentation.
///
/// # Errors
///
/// Returns [`OperationsError::InvalidInput`] naming the violation, or the
/// error of a failed topology lookup, classification or distance query.
pub(super) fn refuse_band_off_input(
    topo: &Topology,
    operation: &'static str,
    input: SolidId,
    result: &BlendResult,
    radius: f64,
) -> Result<(), OperationsError> {
    let margin = (1e-3 * radius.abs()).max(1e-6);
    let input_faces: DetHashSet<FaceId> = solid_faces(topo, input)?.into_iter().collect();
    let mut bands: Vec<FaceId> = Vec::new();
    for face in solid_faces(topo, result.solid)? {
        if !input_faces.contains(&face)
            && matches!(topo.face(face)?.surface(), FaceSurface::Nurbs(_))
        {
            bands.push(face);
        }
    }
    let band_set: DetHashSet<FaceId> = bands.iter().copied().collect();

    // Band interiors: on one side of the input only.
    let mut points: Vec<Point3> = Vec::new();
    for &band in &bands {
        let FaceSurface::Nurbs(surface) = topo.face(band)?.surface() else {
            continue;
        };
        let (u0, u1) = surface.domain_u();
        let (v0, v1) = surface.domain_v();
        for i in 1..BAND_SAMPLES {
            for j in 1..BAND_SAMPLES {
                let u = u0 + (u1 - u0) * fraction(i, BAND_SAMPLES);
                let v = v0 + (v1 - v0) * fraction(j, BAND_SAMPLES);
                points.push(surface.evaluate(u, v));
            }
        }
    }
    if !points.is_empty() {
        // Points within the margin of the input's boundary classify on it and
        // decide nothing.
        let sides = crate::classify::classify_points(topo, input, &points, margin, margin)?;
        let inside = sides
            .iter()
            .filter(|c| matches!(c, PointClassification::Inside))
            .count();
        let outside = sides
            .iter()
            .filter(|c| matches!(c, PointClassification::Outside))
            .count();
        if inside > 0 && outside > 0 {
            return Err(OperationsError::InvalidInput {
                reason: format!(
                    "{operation}: the radius {radius} band runs through a face of the part \
                     ({inside} of its points inside the input and {outside} outside, each \
                     more than {margin:.3e} from its boundary)"
                ),
            });
        }
    }

    // Contact edges: on the input's boundary.
    let mut contacts: Vec<EdgeId> = Vec::new();
    for face in solid_faces(topo, result.solid)? {
        if band_set.contains(&face) {
            continue;
        }
        let data = topo.face(face)?;
        for &wire in std::iter::once(&data.outer_wire()).chain(data.inner_wires()) {
            for oriented in topo.wire(wire)?.edges() {
                contacts.push(oriented.edge());
            }
        }
    }
    let mut band_edges: DetHashSet<EdgeId> = DetHashSet::default();
    for &band in &bands {
        let data = topo.face(band)?;
        for &wire in std::iter::once(&data.outer_wire()).chain(data.inner_wires()) {
            for oriented in topo.wire(wire)?.edges() {
                band_edges.insert(oriented.edge());
            }
        }
    }
    contacts.retain(|edge| band_edges.contains(edge));
    let mut seen: DetHashSet<EdgeId> = DetHashSet::default();
    contacts.retain(|&edge| seen.insert(edge));
    for edge in contacts {
        let data = topo.edge(edge)?;
        let start_tol = topo.vertex(data.start())?.tolerance();
        let end_tol = topo.vertex(data.end())?.tolerance();
        let allowance = data.effective_tolerance(start_tol.max(end_tol)) + margin;
        // The ends are the input's own vertices, where the band runs out
        // between tangent faces; a ray there decides nothing.
        let mut samples = super::sample_edge(topo, edge, CONTACT_SAMPLES)?;
        samples.pop();
        if !samples.is_empty() {
            samples.remove(0);
        }
        let sides = crate::classify::classify_points(topo, input, &samples, allowance, allowance)?;
        if let Some((point, side)) = samples
            .iter()
            .zip(&sides)
            .find(|(_, side)| !matches!(side, PointClassification::OnBoundary))
        {
            return Err(OperationsError::InvalidInput {
                reason: format!(
                    "{operation}: the radius {radius} band leaves its support: its contact \
                     passes ({:.4}, {:.4}, {:.4}), {side:?} the part by more than \
                     {allowance:.3e}",
                    point.x(),
                    point.y(),
                    point.z()
                ),
            });
        }
    }
    Ok(())
}

/// `i / n` as a float.
#[allow(clippy::cast_precision_loss)]
fn fraction(i: usize, n: usize) -> f64 {
    i as f64 / n.max(1) as f64
}
