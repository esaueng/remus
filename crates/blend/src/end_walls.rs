//! Which walls at a blend's end a flat end face may stand beside.
//!
//! A band that ends where nothing of the body carries its end arc is closed
//! by a flat face on the band's own square section: a triangle with the end's
//! corner, its two contacts, the arc between them and two legs from the
//! corner to the contacts. That face is right only when each leg lies on the
//! walls beside it, and when no wall across the band stands in the corner the
//! triangle covers: such a wall cuts the band itself, and the flat face would
//! stop it short of that wall or carry it past.
//!
//! Each wall is read where it is, by the sector its boundary leaves at the
//! corner, never by its whole carrier. The drafted side of a plate runs on in
//! its plane above the plate, across the end of a round at the foot of a post
//! flush with it; the side itself ends at the plate's top and only has to
//! hold the leg along its own top edge.

use std::f64::consts::TAU;

use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::vertex::VertexId;

use crate::BlendError;

/// One leg of a flat end face: from the end's corner to a contact.
#[derive(Debug, Clone)]
pub struct EndLeg {
    /// The body's edge at the corner that the leg runs along, or `None` when
    /// it is not known: every wall then has to hold the leg.
    edge: Option<EdgeId>,
    /// The leg's direction at the corner.
    leaves: Vec3,
    /// Points along the leg, the contact last.
    points: Vec<Point3>,
}

impl EndLeg {
    /// The leg that is the body's own `edge`, from `corner` to its far end.
    ///
    /// # Errors
    /// Returns [`BlendError`] when a topology lookup fails.
    pub fn on_edge(topo: &Topology, edge: EdgeId, corner: VertexId) -> Result<Self, BlendError> {
        let e = topo.edge(edge)?;
        let (start, end) = (
            topo.vertex(e.start())?.point(),
            topo.vertex(e.end())?.point(),
        );
        let (t0, t1) = e.strict_domain().map_err(crate::edge_domain_input)?;
        let from_start = e.start() == corner;
        let mut points: Vec<Point3> = [0.25, 0.5, 0.75]
            .map(|f| {
                let f = if from_start { f } else { 1.0 - f };
                e.curve()
                    .evaluate_with_endpoints(t0 + (t1 - t0) * f, start, end)
            })
            .to_vec();
        points.push(if from_start { end } else { start });
        Ok(Self {
            edge: Some(edge),
            leaves: leaving(topo, edge, from_start)?,
            points,
        })
    }

    /// The straight leg from `corner` to `contact`, along `edge` of the body
    /// when one leaves the corner there.
    ///
    /// # Errors
    /// Returns [`BlendError`] when a topology lookup fails.
    pub fn straight(
        topo: &Topology,
        edge: Option<EdgeId>,
        corner: VertexId,
        contact: Point3,
    ) -> Result<Self, BlendError> {
        let from = topo.vertex(corner)?.point();
        let leaves = match edge {
            Some(edge) => leaving(topo, edge, topo.edge(edge)?.start() == corner)?,
            None => contact - from,
        };
        let points = [0.25, 0.5, 0.75, 1.0]
            .map(|f| from + (contact - from) * f)
            .to_vec();
        Ok(Self {
            edge,
            leaves,
            points,
        })
    }
}

/// The direction in which `edge` leaves its start, or its end.
fn leaving(topo: &Topology, edge: EdgeId, from_start: bool) -> Result<Vec3, BlendError> {
    let e = topo.edge(edge)?;
    let (start, end) = (
        topo.vertex(e.start())?.point(),
        topo.vertex(e.end())?.point(),
    );
    let (t0, t1) = e.strict_domain().map_err(crate::edge_domain_input)?;
    let t = if from_start { t0 } else { t1 };
    let tangent = e.curve().tangent_with_endpoints(t, start, end);
    // Down a descending trim the edge runs against its curve.
    Ok(if from_start == (t1 >= t0) {
        tangent
    } else {
        -tangent
    })
}

/// Whether `wall`, a face of the body at `corner`, crosses the direction
/// `along` there and forbids the flat end face with these two legs.
///
/// A wall beside a leg must hold that leg. A wall that reaches into the
/// corner between the legs must hold both. A wall elsewhere at the corner
/// says nothing about the end, wherever its carrier runs on to.
///
/// # Errors
/// Returns [`BlendError`] when a topology lookup fails or `along` vanishes.
pub fn wall_cuts_flat_end(
    topo: &Topology,
    wall: FaceId,
    corner: VertexId,
    along: Vec3,
    legs: &[EndLeg; 2],
) -> Result<bool, BlendError> {
    let along = along.normalize()?;
    let at = topo.vertex(corner)?.point();
    let linear = remus_math::tolerance::Tolerance::new().linear;
    let face = topo.face(wall)?;
    let surface = face.surface();
    let normal = if let FaceSurface::Plane { normal, .. } = surface {
        *normal
    } else {
        let Some((u, v)) = surface.project_point(at) else {
            return Ok(false);
        };
        surface.normal(u, v)
    }
    .normalize()?;
    if normal.dot(along).abs() <= 1e-6 {
        return Ok(false);
    }
    let on_wall = |p: Point3| {
        if surface.is_planar() {
            return normal.dot(p - at).abs() <= linear;
        }
        surface
            .project_point(p)
            .and_then(|(u, v)| surface.evaluate(u, v))
            .is_some_and(|foot| (foot - p).length() <= linear)
    };
    // The end face is flat, so a leg that bows out of the plane through the
    // corner and the contacts leaves it.
    let (Some(&a), Some(&b)) = (legs[0].points.last(), legs[1].points.last()) else {
        return Ok(true);
    };
    let Ok(section) = (a - at).cross(b - at).normalize() else {
        return Ok(true);
    };
    let holds = [&legs[0], &legs[1]].map(|leg| {
        leg.points
            .iter()
            .all(|&p| on_wall(p) && section.dot(p - at).abs() <= linear)
    });
    let mut beside = [legs[0].edge.is_none(), legs[1].edge.is_none()];
    let mut within = false;
    let slack = linear / (a - at).length().max((b - at).length()).max(linear);
    for &wire in std::iter::once(&face.outer_wire()).chain(face.inner_wires()) {
        let uses = topo.wire(wire)?.edges();
        for (i, arriving) in uses.iter().enumerate() {
            for (leg, beside) in legs.iter().zip(&mut beside) {
                *beside |= leg.edge == Some(arriving.edge());
            }
            let departing = uses[(i + 1) % uses.len()];
            if arriving.oriented_end(topo.edge(arriving.edge())?) != corner
                || departing.oriented_start(topo.edge(departing.edge())?) != corner
            {
                continue;
            }
            // A stored boundary runs counter-clockwise about its surface's
            // stored normal, on a reversed face too: the wall lies between
            // the edge that departs and, further round, the one that arrives.
            let out = leaving(topo, departing.edge(), departing.is_forward())?;
            let back = leaving(topo, arriving.edge(), !arriving.is_forward())?;
            let sector = if normal.dot(along) > 0.0 {
                (out, back)
            } else {
                (back, out)
            };
            within |= !apart(sector, (legs[0].leaves, legs[1].leaves), along, slack);
        }
    }
    Ok((0..2).any(|i| (beside[i] || within) && !holds[i]))
}

/// Whether two sectors about one corner, seen along `along`, share no angle
/// wider than `slack`. The first runs counter-clockwise from its first
/// direction to its second; the second is the lesser angle between its two.
/// Directions that vanish in that view leave it undecided: not apart.
fn apart(sector: (Vec3, Vec3), wedge: (Vec3, Vec3), along: Vec3, slack: f64) -> bool {
    let flat = |v: Vec3| (v - along * v.dot(along)).normalize().ok();
    let (Some(s0), Some(s1), Some(w0), Some(w1)) =
        (flat(sector.0), flat(sector.1), flat(wedge.0), flat(wedge.1))
    else {
        return false;
    };
    let turn = |a: Vec3, b: Vec3| along.dot(a.cross(b)).atan2(a.dot(b)).rem_euclid(TAU);
    let (start, width) = if turn(w0, w1) <= TAU / 2.0 {
        (w0, turn(w0, w1))
    } else {
        (w1, turn(w1, w0))
    };
    let round = turn(s0, s1);
    if round <= slack || TAU - round <= slack {
        // A slit or a whole turn: the two look alike.
        return false;
    }
    let from = turn(start, s0);
    let first = (from + round).min(width) - from;
    let wrapped = (from + round - TAU).min(width);
    first.max(0.0) + wrapped.max(0.0) <= slack
}

#[cfg(test)]
mod tests {
    use super::*;

    fn at(degrees: f64) -> Vec3 {
        let (sin, cos) = degrees.to_radians().sin_cos();
        // Out of the section too: a sector is read as it looks along it.
        Vec3::new(cos, sin, 0.3 * cos)
    }

    fn clear(from: f64, to: f64, legs: (f64, f64)) -> bool {
        let along = Vec3::new(0.0, 0.0, 1.0);
        apart((at(from), at(to)), (at(legs.0), at(legs.1)), along, 1e-7)
    }

    #[test]
    fn a_sector_is_apart_from_the_corner_it_only_borders() {
        for turn in [0.0, 77.0, 180.0, 271.0, 359.0] {
            for legs in [(turn, turn + 90.0), (turn + 90.0, turn)] {
                // Beside the first leg, beside the second, and all the rest.
                assert!(clear(turn + 90.0, turn + 180.0, legs), "{turn}");
                assert!(clear(turn - 180.0, turn, legs), "{turn}");
                assert!(clear(turn + 90.0, turn, legs), "{turn}");
                assert!(clear(turn + 120.0, turn + 200.0, legs), "{turn}");
                // The corner itself, a part of it, and a sector across it.
                assert!(!clear(turn, turn + 90.0, legs), "{turn}");
                assert!(!clear(turn + 40.0, turn + 50.0, legs), "{turn}");
                assert!(!clear(turn + 89.0, turn + 200.0, legs), "{turn}");
                assert!(!clear(turn - 100.0, turn + 1.0, legs), "{turn}");
                assert!(!clear(turn + 50.0, turn + 40.0, legs), "{turn}");
                // A slit and a whole turn look alike: undecided.
                assert!(!clear(turn + 120.0, turn + 120.0, legs), "{turn}");
            }
        }
    }
}
