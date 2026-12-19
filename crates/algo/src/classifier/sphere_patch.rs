//! Trim membership of a ray hit on a sphere face bounded by circular arcs on
//! its sphere, for the ray-cast classifier.
//!
//! Without it a sphere face falls to the planar polygon fallback, which
//! replaces the face by its chorded boundary flattened into one plane: a
//! hemisphere bounded by the equator becomes the equatorial disc, and every
//! point inside a trimmed sphere reads as outside (#1816: a sphere already cut
//! above `z = 1` then cut below `z = -1` dropped the closing disc).
//!
//! The face lies on one side of every one of its loops, looking down its
//! stored surface normal (the outward sphere normal) whether or not it is
//! reversed: a reversed face traverses each loop edge the other way and turns
//! its normal over, and the two flips cancel (as the check crate's
//! `sphere_arcs` reads it since remus#2305; reading the side against the
//! effective normal turned a reversed sphere face, a dimple or a cavity,
//! inside out). No single loop says which side, so the side is read off the
//! shell: in a consistently oriented shell every face lies on the same side
//! of its stored loops, and a planar face measures that side exactly (its
//! loop's vector area against its stored plane normal). Each shell is read
//! alone, since a solid's shells need not share a side; one with no planar
//! face is read on the left (see [`ShellWinding::left`]). From the query
//! point, walk a great circle and find the
//! first boundary arc it crosses: the point is inside exactly when the walk
//! leaves the face there. Every crossing is a closed-form circle-circle event
//! on the sphere, so no chord approximates the boundary. A walk that meets a
//! vertex, touches an arc tangentially or starts on the boundary proves
//! nothing and the next direction is tried; when every direction fails the
//! hit is undecided and the ray reports itself suspicious.
//!
//! The geometric walk is shared with the check crate via topology.

use remus_math::det_hash::DetHashMap;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::face::{FaceId, FaceSurface};
pub use remus_topology::sphere_trim::SphereTrim;

use crate::error::AlgoError;

/// Which side of its stored loops a shell's faces lie on, looking down their
/// stored surface normals (see the module documentation).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ShellWinding {
    /// Measured on the shell's planar loops: `true` on the left.
    Measured(bool),
    /// No planar loop of the shell measures it (a ball, a hollow ball's
    /// cavity, a lens of two balls).
    Unmeasured,
    /// Two planar loops of the shell disagree.
    Inconsistent,
}

impl ShellWinding {
    /// The side a sphere face of the shell lies on, for the ray classifier's
    /// trim and phase FF's hemisphere, `None` when it cannot be said. A
    /// measured shell is read its way. An unmeasured one is read on the
    /// left, the side every producer winds a shell on (primitives, boolean
    /// results, which keep the loops of the faces they carry, and the STEP
    /// reader, whose wires stay relative to the carrier): its loops alone
    /// cannot tell one side from the other, and leaving its trim to the
    /// polygon path flattens a lens's caps into their rim's plane. An
    /// inconsistent shell is read on neither side.
    pub const fn left(self) -> Option<bool> {
        match self {
            Self::Measured(left) => Some(left),
            Self::Unmeasured => Some(true),
            Self::Inconsistent => None,
        }
    }
}

/// The winding of every shell of `solid` holding a sphere face, keyed by its
/// sphere faces. Each shell is read alone: a solid's shells need not share a
/// winding, and one shell's planar faces say nothing of another's (a cavity
/// with no planar face inside a box keeps its own reading).
pub fn sphere_face_windings(
    topo: &Topology,
    solid: remus_topology::solid::SolidId,
    windings: &mut DetHashMap<FaceId, ShellWinding>,
) -> Result<(), AlgoError> {
    let solid = topo.solid(solid)?;
    for shell in std::iter::once(solid.outer_shell()).chain(solid.inner_shells().iter().copied()) {
        let faces = topo.shell(shell)?.faces();
        let mut spheres = Vec::new();
        for &face_id in faces {
            if matches!(topo.face(face_id)?.surface(), FaceSurface::Sphere(_)) {
                spheres.push(face_id);
            }
        }
        if spheres.is_empty() {
            continue;
        }
        let winding = shell_winding(topo, faces, |wire| {
            super::ray_cast::wire_polygon(topo, wire)
        })?;
        for &face_id in &spheres {
            windings.insert(face_id, winding);
        }
    }
    Ok(())
}

/// Whether the faces of a shell lie left of their stored loops looking down
/// their stored surface normals, read off its planar faces: a loop's vector
/// area points along the face's stored plane normal exactly when an outer
/// loop winds the face on its left (an inner loop the other way), reversed or
/// not (see the module documentation). Unmeasured when no planar loop
/// measures it.
fn shell_winding(
    topo: &Topology,
    faces: &[FaceId],
    loop_polygon: impl Fn(remus_topology::wire::WireId) -> Result<Vec<Point3>, AlgoError>,
) -> Result<ShellWinding, AlgoError> {
    let mut verdict = None;
    for &face_id in faces {
        let face = topo.face(face_id)?;
        let FaceSurface::Plane { normal, .. } = *face.surface() else {
            continue;
        };
        for (k, wire) in std::iter::once(face.outer_wire())
            .chain(face.inner_wires().iter().copied())
            .enumerate()
        {
            let area = vector_area(&loop_polygon(wire)?);
            let Ok(unit) = area.normalize() else {
                continue;
            };
            let along = unit.dot(normal);
            // A degenerate or folded loop's direction says nothing.
            if along.abs() < 0.5 {
                continue;
            }
            let left = (along > 0.0) == (k == 0);
            match verdict {
                None => verdict = Some(left),
                Some(seen) if seen != left => return Ok(ShellWinding::Inconsistent),
                Some(_) => {}
            }
        }
    }
    Ok(verdict.map_or(ShellWinding::Unmeasured, ShellWinding::Measured))
}

/// Twice the vector area of the closed polygon through `points`, fanned from
/// its first vertex.
fn vector_area(points: &[Point3]) -> Vec3 {
    let mut sum = Vec3::new(0.0, 0.0, 0.0);
    let Some(&origin) = points.first() else {
        return sum;
    };
    for pair in points[1..].windows(2) {
        sum += (pair[0] - origin).cross(pair[1] - origin);
    }
    sum
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use remus_math::vec::Vec3;
    use remus_topology::Topology;
    use remus_topology::face::FaceSurface;
    use remus_topology::test_utils::{
        make_cw_unit_square_face, make_unit_cube_manifold, make_unit_square_face,
    };

    use super::{ShellWinding, shell_winding};

    fn winding(topo: &Topology, faces: &[remus_topology::face::FaceId]) -> ShellWinding {
        shell_winding(topo, faces, |wire| {
            super::super::ray_cast::wire_polygon(topo, wire)
        })
        .unwrap()
    }

    /// Each shell's winding is read from its own planar loops: a shell wound
    /// left, one wound right and one mixing them are told apart, and a shell
    /// with no planar loop is left unmeasured.
    #[test]
    fn shell_winding_reads_each_shell_alone() {
        let mut topo = Topology::new();
        let left = make_unit_square_face(&mut topo);
        // The clockwise square with its plane normal turned to `+z`: the
        // face lies right of its loop looking down its stored normal.
        let right = make_cw_unit_square_face(&mut topo);
        topo.face_mut(right)
            .unwrap()
            .set_surface(FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            });
        let cube = make_unit_cube_manifold(&mut topo);
        let cube_faces = remus_topology::explorer::solid_faces(&topo, cube).unwrap();
        assert_eq!(winding(&topo, &[left]), ShellWinding::Measured(true));
        assert_eq!(winding(&topo, &[right]), ShellWinding::Measured(false));
        assert_eq!(winding(&topo, &cube_faces), ShellWinding::Measured(true));
        assert_eq!(winding(&topo, &[left, right]), ShellWinding::Inconsistent);
        assert_eq!(winding(&topo, &[]), ShellWinding::Unmeasured);
    }

    /// A measured winding is read as measured, an unmeasured one on the
    /// left every producer keeps, an inconsistent one on neither side.
    #[test]
    fn readings_of_each_winding() {
        for (winding, left) in [
            (ShellWinding::Measured(true), Some(true)),
            (ShellWinding::Measured(false), Some(false)),
            (ShellWinding::Unmeasured, Some(true)),
            (ShellWinding::Inconsistent, None),
        ] {
            assert_eq!(winding.left(), left, "{winding:?}");
        }
    }
}
