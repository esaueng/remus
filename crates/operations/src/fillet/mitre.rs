//! Mitre corners on perpendicular planes.
//!
//! At an L-bracket notch vertex whose concave edge stays sharp, the two convex
//! edges on the cap face are rounded at one radius. Their cylinders' axes lie
//! in the plane one radius under the cap and cross, so the two equal
//! cylinders meet in the plane bisecting the edges: each stripe runs past the
//! vertex to that plane and ends on the same ellipse. The cap's contact lines
//! cross there too, and both walls' contacts land one radius down the sharp
//! concave edge, which is all the corner needs: no setback, no patch.
//!
//! On a rectangular pocket floor the stripes are concave and their axes
//! cross above the floor. The same bisector trims them back to the inset
//! floor corner at one end of the ellipse and the sharp wall edge at the other.
//!
//! When a wall leans ([`oblique_mitre`]) the axes still lie in the plane one
//! radius off the cap, so they still cross, at the centre `O` of the ball
//! tangent to all three planes, and the equal cylinders still meet in the
//! plane through `O` bisecting the edges, which now misses the vertex. Each
//! stripe touches its wall along a line whose height over the cap depends on
//! how that wall leans. Rising from the cap, the crease reaches the lower of
//! the two lines first, where its stripe (the lower one) is tangent to its
//! wall and ends. The other stripe runs on above it, cut by the lower
//! stripe's wall instead, up to the sharp edge, which it meets where it
//! touches its own wall: its end is the mitre's ellipse up to a kink, then
//! its section by that wall.

use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};

/// The mitre plane `(unit normal, n·p)` of a qualified corner, or
/// `None`.
///
/// `cap` is the outward normal of the face both stripes border; `wall_a` and
/// `wall_b` those of each stripe's other face, which meet at the sharp third
/// edge. `dir_a` and `dir_b` run from `vertex` along the two stripes'
/// straight edges. Qualified: pairwise perpendicular supports, each edge on
/// its own two supports, and each edge running out of the
/// other stripe's wall (a box corner, whose edges run into it, is convex).
pub(super) fn mitre_plane(
    cap: Vec3,
    wall_a: Vec3,
    wall_b: Vec3,
    vertex: Point3,
    dir_a: Vec3,
    dir_b: Vec3,
    tol: Tolerance,
) -> Option<(Vec3, f64)> {
    let perpendicular = |x: Vec3, y: Vec3| x.dot(y).abs() <= tol.angular;
    let lies_on = |dir: Vec3, normal: Vec3| perpendicular(dir, normal);
    let qualified = perpendicular(cap, wall_a)
        && perpendicular(cap, wall_b)
        && perpendicular(wall_a, wall_b)
        && lies_on(dir_a, cap)
        && lies_on(dir_a, wall_a)
        && lies_on(dir_b, cap)
        && lies_on(dir_b, wall_b)
        && dir_a.dot(wall_b) > tol.angular
        && dir_b.dot(wall_a) > tol.angular;
    if !qualified {
        return None;
    }
    let normal = (dir_a - dir_b).normalize().ok()?;
    Some((
        normal,
        normal.dot(Vec3::new(vertex.x(), vertex.y(), vertex.z())),
    ))
}

/// Where an oblique mitre steps: the stripe whose wall contact is lower
/// ends wholly on the mitre plane, at `kink` on its wall; the other stripe's
/// end runs on from `kink` along its section by that wall to `foot`, on the
/// sharp edge, where its own wall contact ends.
#[derive(Clone, Copy, Debug)]
pub(super) struct MitreStep {
    /// The lower stripe: 0 for the first edge's, 1 for the second's.
    pub(super) lower: usize,
    /// Where the crease ends on the lower stripe's wall.
    pub(super) kink: Point3,
    /// Where the upper stripe's wall contact meets the sharp edge.
    pub(super) foot: Point3,
}

/// The mitre of an inset corner whose walls are square to each other but
/// need not be square to the cap: `(plane, step)`, the plane `(unit normal, n·p)` both
/// stripes run out on and, when their wall contacts end at different
/// heights over the cap, where the upper stripe's end steps onto the lower
/// stripe's wall; or `None` outside the cell.
///
/// `cap`, `wall_a` and `wall_b` are unit normals pointing to the side the
/// ball rolls on (into the air for concave stripes, into the material for
/// convex ones); `center` is the ball of `radius` tangent to all three
/// planes there. `dir_a` and `dir_b` run from `vertex` along the two
/// stripes' straight edges, which turn square in the cap, and `dir_sharp`
/// along the sharp third edge, `sharp_len` long. Qualified: each edge on
/// its own two supports, the walls square to each other (the turns the
/// cascade routes here; a mitre between walls at another angle is not this
/// construction), each edge running out on the ball's side of the
/// other stripe's wall, the sharp edge on both walls and rising from the cap
/// on the ball's side, both wall contacts ending on the sharp edge when they
/// are level and otherwise the kink lying on the lower wall's side of the
/// sharp edge and the foot inside it.
#[allow(clippy::too_many_arguments)]
pub(super) fn oblique_mitre(
    cap: Vec3,
    wall_a: Vec3,
    wall_b: Vec3,
    center: Point3,
    vertex: Point3,
    dirs: [Vec3; 2],
    dir_sharp: Vec3,
    sharp_len: f64,
    radius: f64,
    tol: Tolerance,
) -> Option<((Vec3, f64), Option<MitreStep>)> {
    let [dir_a, dir_b] = dirs;
    let walls = [wall_a, wall_b];
    let on = |dir: Vec3, normal: Vec3| dir.dot(normal).abs() <= tol.angular;
    let qualified = on(dir_a, cap)
        && on(dir_b, cap)
        && on(dir_a, wall_a)
        && on(dir_b, wall_b)
        && on(dir_a, dir_b)
        && on(wall_a, wall_b)
        && on(dir_sharp, wall_a)
        && on(dir_sharp, wall_b)
        && dir_a.dot(wall_b) > tol.angular
        && dir_b.dot(wall_a) > tol.angular
        && dir_sharp.dot(cap) > tol.angular;
    if !qualified {
        return None;
    }
    let normal = (dir_a - dir_b).normalize().ok()?;
    let plane = (
        normal,
        normal.dot(Vec3::new(center.x(), center.y(), center.z())),
    );
    // Each stripe's wall contact runs along its edge, `radius` off the axis
    // through `center`, until it meets the mitre plane.
    let ends = [0, 1].map(|k| {
        let (wall, dir) = (walls[k], dirs[k]);
        center - wall * radius + dir * (radius * wall.dot(normal) / dir.dot(normal))
    });
    let heights = ends.map(|end| (end - vertex).dot(cap));
    let on_sharp = |point: Point3| {
        let offset = point - vertex;
        let along = offset.dot(dir_sharp);
        (offset - dir_sharp * along).length() <= tol.linear
            && along > tol.linear
            && along < sharp_len - tol.linear
    };
    if (heights[0] - heights[1]).abs() <= tol.linear {
        return ((ends[0] - ends[1]).length() <= tol.linear && on_sharp(ends[0]))
            .then_some((plane, None));
    }
    let lower = usize::from(heights[1] < heights[0]);
    let upper = 1 - lower;
    let (low_wall, up_wall, up_dir) = (walls[lower], walls[upper], dirs[upper]);
    // The upper stripe's wall contact meets the lower stripe's wall on the
    // sharp edge, both walls holding it.
    let start = center - up_wall * radius;
    let foot = start - up_dir * ((start - vertex).dot(low_wall) / up_dir.dot(low_wall));
    if !on_sharp(foot) {
        return None;
    }
    // The kink lies on the lower wall beside the sharp edge, on the side its
    // own edge runs to.
    let kink = ends[lower];
    let mut across = low_wall.cross(dir_sharp);
    if across.dot(dirs[lower]) < 0.0 {
        across = -across;
    }
    if (kink - vertex).dot(across) <= tol.linear {
        return None;
    }
    Some((plane, Some(MitreStep { lower, kink, foot })))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
    const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
    const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

    #[test]
    fn notch_vertex_mitres_on_the_bisector() {
        // L-bracket top notch (8, 8, 20): cap +Z, base top +Y carries the +X
        // edge, wall +X carries the +Y edge.
        let vertex = Point3::new(8.0, 8.0, 20.0);
        let (normal, d) = mitre_plane(Z, Y, X, vertex, X, Y, Tolerance::new()).unwrap();
        let expected = (X - Y).normalize().unwrap();
        assert!((normal - expected).length() < 1e-12);
        assert!(d.abs() < 1e-12, "the plane x = y passes through the vertex");
    }

    #[test]
    fn box_corner_is_not_a_mitre() {
        // Box corner (0, 0, h): edges run +X on face -Y and +Y on face -X.
        let vertex = Point3::new(0.0, 0.0, 5.0);
        assert!(mitre_plane(Z, -Y, -X, vertex, X, Y, Tolerance::new()).is_none());
    }

    #[test]
    fn oblique_supports_are_refused() {
        let wall = (X + Y * 0.1).normalize().unwrap();
        let vertex = Point3::new(8.0, 8.0, 20.0);
        assert!(mitre_plane(Z, Y, wall, vertex, X, Y, Tolerance::new()).is_none());
    }
}
