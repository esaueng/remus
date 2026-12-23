// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Intersection curve from face-face intersection.

use remus_math::aabb::Aabb3;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::FaceId;

use super::pave::PaveBlockId;

/// An intersection curve from face-face intersection, with its
/// pave blocks and associated metadata.
///
/// Fields are populated by phase FF and read by future Builder
/// face-splitting passes.
#[derive(Debug, Clone)]
#[allow(dead_code)]
pub struct IntersectionCurveDS {
    /// The 3D curve geometry.
    pub curve: EdgeCurve,
    /// First face of the intersecting pair.
    pub face_a: FaceId,
    /// Second face of the intersecting pair.
    pub face_b: FaceId,
    /// Bounding box of the curve.
    pub bbox: Aabb3,
    /// Pave blocks split from this curve.
    pub pave_blocks: Vec<PaveBlockId>,
    /// Parameter range on the curve.
    pub t_range: (f64, f64),
    /// Set by the section-pave pass when it split this curve's block or
    /// dropped part of it: `pave_blocks` then lists the surviving LEAF
    /// blocks (possibly none), and the builder feeds one section per leaf
    /// instead of the whole curve.
    pub paved: bool,
}
