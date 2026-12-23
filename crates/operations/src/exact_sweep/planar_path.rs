//! Dimensioned, tangent runs and bends for the exact path sweep.

use remus_math::curves::Circle3D;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;

use super::{Loop, Segment, invalid, profile_reach, read_chain, read_profile_loop, sweep_chain};
use crate::OperationsError;

const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

/// One dimensioned segment of a tangent path in the XZ plane.
/// Lengths, radii and angles must be finite and strictly positive.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PlanarPathSegment {
    /// Advance in the current heading.
    Run {
        /// Distance travelled.
        length: f64,
    },
    /// Turn about +Y, carrying the heading and the section together.
    Bend {
        /// Centre-line radius, strictly greater than the section's radial reach.
        radius: f64,
        /// Angle of the turn, in radians.
        angle: f64,
    },
}

/// An owned XY section for repeated sweeps, independent of its source arena.
pub struct PlanarSection {
    loops: Vec<Loop>,
    normal: Vec3,
    reach: f64,
}

impl PlanarSection {
    /// Read the face's outer boundary and holes in their original placement.
    /// The origin is the path point, even for a section offset from it.
    ///
    /// # Errors
    ///
    /// Refuses a section outside the XY plane or unreadable boundary geometry.
    pub fn from_face(topo: &Topology, profile: FaceId) -> Result<Self, OperationsError> {
        let face = topo.face(profile)?;
        let FaceSurface::Plane { normal, d } = *face.surface() else {
            return Err(invalid("a planar path needs a section in the XY plane"));
        };
        let tol = Tolerance::new();
        let normal = normal.normalize()?;
        if !d.is_finite() || d.abs() > tol.linear || normal.cross(Z).length() > tol.angular {
            return Err(invalid("a planar path needs a section in the XY plane"));
        }
        let mut loops = vec![read_profile_loop(
            topo,
            face.outer_wire(),
            true,
            "planar path",
        )?];
        for &hole in face.inner_wires() {
            loops.push(read_profile_loop(topo, hole, false, "planar path")?);
        }
        for piece in loops.iter().flat_map(|lp| &lp.pieces) {
            if piece.nurbs.control_points().iter().any(|p| {
                !p.x().is_finite()
                    || !p.y().is_finite()
                    || !p.z().is_finite()
                    || p.z().abs() > tol.linear
            }) {
                return Err(invalid("section boundary leaves the XY plane"));
            }
        }
        // Closed-form over lines and trimmed circles, conservative over other
        // exact curves. A test only against the bend axis would miss y offsets.
        let reach = profile_reach(&loops, ORIGIN);
        if !reach.is_finite() {
            return Err(invalid("section reach is not finite"));
        }
        Ok(Self {
            loops,
            normal,
            reach,
        })
    }
}

/// Carry a section along a dimensioned path starting at the origin along +Z.
///
/// Bends turn towards the section's current +X, so after a quarter turn a
/// run advances along +X and the next bend turns towards -Z. As with
/// [`super::sweep_exact`], a closed path that returns its section builds a ring.
/// Only the resulting solid and its boundaries are added to `topo`.
///
/// # Errors
///
/// Refuses an empty path, nonpositive or nonfinite dimensions, or a bend whose
/// radius does not strictly clear the section's radial bound. That bound uses
/// the actual trim for lines and circles, with rounding slack, and can be
/// conservative on other curves. The exact sweep's self-clearance and
/// construction errors propagate. Every refusal leaves the live arena unchanged.
pub fn sweep_planar_path(
    topo: &mut Topology,
    section: &PlanarSection,
    path: &[PlanarPathSegment],
) -> Result<SolidId, OperationsError> {
    let (chain, closed) = spine(path, section.reach)?;
    remus_topology::transaction::run_transacted(topo, |t| {
        sweep_chain(t, section.normal, &section.loops, chain, closed)
    })
}

// Use the same carrier and joint checks as a supplied path. Keep temporary
// vertices and edges out of the caller's arena, including on success.
fn spine(path: &[PlanarPathSegment], reach: f64) -> Result<(Vec<Segment>, bool), OperationsError> {
    let mut topo = Topology::new();
    let linear = Tolerance::new().linear;
    let mut point = ORIGIN;
    let mut heading = Z;
    let mut start = topo.add_vertex(Vertex::new(point, linear));
    let mut edges = Vec::with_capacity(path.len());
    let positive = |x: f64| x.is_finite() && x > 0.0;
    for &piece in path {
        let (curve, trim) = match piece {
            PlanarPathSegment::Run { length } => {
                if !positive(length) {
                    return Err(invalid("run length must be finite and positive"));
                }
                point = point + heading * length;
                (EdgeCurve::Line, None)
            }
            PlanarPathSegment::Bend { radius, angle } => {
                if !positive(radius) || !positive(angle) {
                    return Err(invalid("bend radius and angle must be finite and positive"));
                }
                if reach >= radius {
                    return Err(invalid("section must lie strictly inside the bend radius"));
                }
                let x = Y.cross(heading);
                let arc = Circle3D::with_axes(point + x * radius, Y, radius, -x, heading)?;
                point = arc.evaluate(angle);
                heading = arc.tangent(angle);
                (EdgeCurve::Circle(arc), Some((0.0, angle)))
            }
        };
        if !point.x().is_finite() || !point.z().is_finite() {
            return Err(invalid("planar path has a nonfinite endpoint"));
        }
        let end = topo.add_vertex(Vertex::new(point, linear));
        let mut edge = Edge::with_tolerance(start, end, curve, Some(linear));
        edge.set_trim(trim);
        edges.push(topo.add_edge(edge));
        start = end;
    }
    read_chain(&topo, &edges, linear)
}

#[cfg(test)]
mod tests;
