//! A certified material distance for bodies no closed form covers.
//!
//! [`pair`] bounds the distance between the two trimmed boundaries from below
//! over all of them ([`search`]) and answers with a proven pair of boundary
//! points once the two meet within a quarter of the linear tolerance, plus
//! what the stored edges stray from their faces. Boundaries proven
//! apart leave each connected part of one wholly inside or wholly outside the
//! other body, so one point of each part settles containment ([`inside`]).
//! Zero is a proven common point. Everything else (boundaries that rounding
//! cannot tell apart, with no such proof, an uncertified trim that matters, a
//! carrier with no enclosure, a spent budget) answers `None`, and the caller
//! keeps its own refusal. Only a query point that near a boundary keeps the
//! tiny distance to it.

mod cross;
mod inside;
mod search;

use super::DistanceResult;
use crate::OperationsError;
use remus_check::certified::model::{Id, Model};
use remus_check::certified::shape::{self, NONE, State};
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::explorer::solid_vertices;
use remus_topology::solid::SolidId;
use search::{Found, Outcome};
use std::collections::VecDeque;

/// A stored vertex near which the arithmetic is done.
fn origin(topo: &Topology, solid: SolidId) -> Result<Option<Point3>, OperationsError> {
    Ok(match solid_vertices(topo, solid)?.first() {
        Some(&v) => Some(topo.vertex(v)?.point()),
        None => None,
    })
}

/// How far an edge may be from its faces.
const STRAY: f64 = 1e-7;

fn read(topo: &Topology, solid: SolidId, origin: Point3) -> Result<Option<Model>, OperationsError> {
    Ok(Model::read(topo, solid, origin, STRAY, Vec::new())?)
}

/// What a pair is.
pub(super) struct Hit {
    pub(super) result: DistanceResult,
    /// Whether the bodies are proven apart.
    pub(super) apart: bool,
}

fn place(found: &Found, origin: Point3) -> DistanceResult {
    DistanceResult {
        distance: found.distance,
        point_a: origin + found.a,
        point_b: origin + found.b,
    }
}

/// A query point nearer the boundary than rounding tells apart, with no proof
/// that it is in the material: never a distance of zero.
fn close(mut found: Found, size: f64) -> Found {
    found.distance = found.distance.max(f64::EPSILON * size);
    found
}

/// Cells one test of a likely common point may read.
const GLANCE: usize = 4000;

/// A point of both bodies, proven: a vertex both store, the point found
/// where their boundaries cross, one beside it inside both, or one of a face
/// inside the other body.
fn shared(a: &mut Model, b: &mut Model, found: &Found) -> Option<Vec3> {
    if let Some(&q) = a.stored.iter().find(|q| b.stored.contains(q)) {
        return Some(q);
    }
    let (p, round) = (found.a, search::rounding(a, b));
    let [on, against] = found.on;
    if cross::crosses(a, on, b, against, round) || cross::crosses(b, against, a, on, round) {
        return Some(p);
    }
    let extent = |model: &Model| {
        let mut far = 0.0_f64;
        for q in &model.stored {
            far = far.max((*q - p).length());
        }
        far
    };
    let reach = extent(a).min(extent(b));
    let steps = [-1.0, 0.0, 1.0];
    // Far enough off the boundary for a few cells to decide, near enough to
    // stay in a thin overlap.
    for share in [0.05, 0.2] {
        for k in 0..27 {
            let [x, y, z] = [k / 9, k / 3 % 3, k % 3].map(|i: usize| steps[i]);
            let Some(d) = shape::unit(Vec3::new(x, y, z)) else {
                continue;
            };
            let q = p + d * (share * reach);
            if inside::contains(a, q, GLANCE) == Some(true)
                && inside::contains(b, q, GLANCE) == Some(true)
            {
                return Some(q);
            }
        }
    }
    flush(a, b)
}

/// A point of a face of either body proven to be inside the other.
fn flush(a: &mut Model, b: &mut Model) -> Option<Vec3> {
    on_face(a, b).or_else(|| on_face(b, a))
}

/// Faces of one body tried for a point inside the other.
const FACES: usize = 24;

/// A point of a face of `a` proven to be inside `b`. Overlapping bodies may
/// lie flush where they were found to meet.
fn on_face(a: &mut Model, b: &mut Model) -> Option<Vec3> {
    for face in 0..a.faces.len().min(FACES) {
        let id = Id::Face(face);
        if !a.faces[face].proven || a.drawn(id) {
            continue;
        }
        let mut nodes = VecDeque::from(a.faces[face].roots.clone());
        let mut left = GLANCE / 16;
        let place = loop {
            let Some(node) = nodes.pop_front().filter(|_| left > 0) else {
                break None;
            };
            left -= 1;
            let n = &a.faces[face].nodes[node as usize];
            if n.state == State::Inside {
                break Some([0, 1].map(|k: usize| n.lo[k].midpoint(n.hi[k])));
            }
            nodes.extend(a.split(id, node).into_iter().filter(|&k| k != NONE));
        };
        let Some(q) = place.map(|at| a.faces[face].jet(at).p) else {
            continue;
        };
        if inside::contains(b, q, GLANCE) == Some(true) {
            return Some(q);
        }
    }
    None
}

/// The certified distance between two closed bodies, with its witnesses.
/// Zero only for a proven common point.
///
/// # Errors
/// Only for missing topology. `None` leaves the pair unresolved.
pub(super) fn pair(
    topo: &Topology,
    a: SolidId,
    b: SolidId,
) -> Result<Option<Hit>, OperationsError> {
    let Some(origin) = origin(topo, a)? else {
        return Ok(None);
    };
    let Some(mut left) = read(topo, a, origin)? else {
        return Ok(None);
    };
    let Some(mut right) = read(topo, b, origin)? else {
        return Ok(None);
    };
    let common = |p: Vec3| {
        Ok(Some(Hit {
            result: super::common(origin + p),
            apart: false,
        }))
    };
    let (found, apart) = match search::nearest(&mut left, &mut right) {
        Outcome::Apart(found) => (found, true),
        Outcome::Near(found) => (found, false),
        // They may still overlap, whatever the search could not settle.
        Outcome::Open => return flush(&mut left, &mut right).map_or(Ok(None), common),
    };
    if !apart && let Some(p) = shared(&mut left, &mut right, &found) {
        return common(p);
    }
    let parts = [left.parts.clone(), right.parts.clone()];
    // Nearer than rounding tells apart, with no proof that they meet.
    let mut open = !apart;
    for (body, parts) in [&mut right, &mut left].into_iter().zip(parts) {
        for p in parts {
            let budget = if apart { inside::BUDGET } else { GLANCE };
            match inside::contains(body, p, budget) {
                Some(true) => return common(p),
                Some(false) => {}
                None => open = true,
            }
        }
    }
    if open {
        let met = if apart {
            flush(&mut left, &mut right)
        } else {
            None
        };
        return met.map_or(Ok(None), common);
    }
    Ok(Some(Hit {
        result: place(&found, origin),
        apart,
    }))
}

/// The certified nearest material point to each query, in order. Zero only
/// for a query proven to be in the material.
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
    let Some(mut body) = read(topo, solid, origin)? else {
        return Ok(None);
    };
    let mut answers = Vec::with_capacity(queries.len());
    for &query in queries {
        let p = query - origin;
        let mut lone = Model::point(p);
        let (found, inside) = match search::nearest(&mut lone, &mut body) {
            Outcome::Apart(found) => {
                let Some(inside) = inside::contains(&mut body, p, inside::BUDGET) else {
                    return Ok(None);
                };
                (found, inside)
            }
            Outcome::Near(found) => {
                let inside = body.stored.contains(&p)
                    || inside::contains(&mut body, p, GLANCE) == Some(true);
                (close(found, p.length() + body.size), inside)
            }
            Outcome::Open => return Ok(None),
        };
        answers.push(if inside {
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
