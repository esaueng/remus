//! A certified material distance for bodies no closed form covers.
//!
//! [`pair`] bounds the distance between the two trimmed boundaries from below
//! over all of them ([`search`]) and answers with a proven pair of boundary
//! points once the two meet within a quarter of the linear tolerance, plus
//! what the stored edges stray from their faces ([`model`]). A
//! common boundary point is zero. Boundaries proven apart leave each
//! connected part of one wholly inside or wholly outside the other body, so
//! one point of each part settles containment ([`inside`]). Everything else
//! (an uncertified trim that matters, a carrier with no enclosure, a spent
//! budget) answers `None`, and the caller keeps its own refusal.

mod inside;
mod model;
mod search;
mod shape;
mod trim;

use super::DistanceResult;
use crate::OperationsError;
use model::Model;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::explorer::solid_vertices;
use remus_topology::solid::SolidId;
use search::{Found, Outcome};

/// A stored vertex near which the arithmetic is done.
fn origin(topo: &Topology, solid: SolidId) -> Result<Option<Point3>, OperationsError> {
    Ok(match solid_vertices(topo, solid)?.first() {
        Some(&v) => Some(topo.vertex(v)?.point()),
        None => None,
    })
}

fn place(found: &Found, origin: Point3) -> DistanceResult {
    let (a, b) = (origin + found.a, origin + found.b);
    DistanceResult {
        distance: found.distance,
        point_a: a,
        point_b: if found.distance == 0.0 { a } else { b },
    }
}

fn common(p: Vec3, origin: Point3) -> DistanceResult {
    place(
        &Found {
            distance: 0.0,
            a: p,
            b: p,
        },
        origin,
    )
}

/// The certified distance between two closed bodies, with its witnesses.
///
/// # Errors
/// Only for missing topology. `None` leaves the pair unresolved.
pub(super) fn pair(
    topo: &Topology,
    a: SolidId,
    b: SolidId,
) -> Result<Option<DistanceResult>, OperationsError> {
    let Some(origin) = origin(topo, a)? else {
        return Ok(None);
    };
    let Some(mut left) = Model::read(topo, a, origin)? else {
        return Ok(None);
    };
    let Some(mut right) = Model::read(topo, b, origin)? else {
        return Ok(None);
    };
    let Outcome::Certified(found) = search::nearest(&mut left, &mut right) else {
        return Ok(None);
    };
    if found.distance == 0.0 {
        return Ok(Some(place(&found, origin)));
    }
    let parts = [left.parts.clone(), right.parts.clone()];
    for (body, parts) in [&mut right, &mut left].into_iter().zip(parts) {
        for p in parts {
            match inside::contains(body, p) {
                Some(true) => return Ok(Some(common(p, origin))),
                Some(false) => {}
                None => return Ok(None),
            }
        }
    }
    Ok(Some(place(&found, origin)))
}

/// The certified nearest material point to each query, in order.
///
/// # Errors
/// Only for missing topology. `None` when any point is unresolved.
pub(super) fn points(
    topo: &Topology,
    queries: &[Point3],
    solid: SolidId,
) -> Result<Option<Vec<DistanceResult>>, OperationsError> {
    let Some(origin) = origin(topo, solid)? else {
        return Ok(None);
    };
    let Some(mut body) = Model::read(topo, solid, origin)? else {
        return Ok(None);
    };
    let mut answers = Vec::with_capacity(queries.len());
    for &query in queries {
        let p = query - origin;
        let mut lone = Model::point(p);
        let Outcome::Certified(found) = search::nearest(&mut lone, &mut body) else {
            return Ok(None);
        };
        let inside = found.distance > 0.0 && {
            match inside::contains(&mut body, p) {
                Some(inside) => inside,
                None => return Ok(None),
            }
        };
        answers.push(if found.distance == 0.0 || inside {
            super::common(query)
        } else {
            DistanceResult {
                distance: found.distance,
                point_a: query,
                point_b: origin + found.b,
            }
        });
    }
    Ok(Some(answers))
}
