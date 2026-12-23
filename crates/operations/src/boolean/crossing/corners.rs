//! What no result of a boolean can do without.
//!
//! Where a crease of one body runs cleanly through a face of the other, the
//! two faces beside the crease and the face it runs through meet in one
//! point, and the union, the difference either way and the intersection all
//! have a corner there. Where two faces cross inside the boundaries of both,
//! all of them have an edge there. An edge between two faces that run on as
//! one may be gone from the result, but where it is kept and another crosses
//! it, they share a corner. And the faces of a result agree on every edge as
//! the operands' do, with boundaries that do not cross. A result that fails in this has lost a face or taken in
//! too much, however closed it is.

use remus_check::properties::loop_nesting::face_loop_containment_defect;
use remus_math::compact_sort::CompactSort;
use remus_math::context::OperationContext;
use remus_math::tolerance::Tolerance;
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::explorer::{solid_edges, solid_faces, solid_vertices};
use remus_topology::solid::SolidId;

use super::body::{Body, EdgeG};
use super::bounds::Box3;
use super::pierce::Pierced;
use super::{NEAR, Scale, Stop, Work, pierce, stray, tangle, trace};

/// How far from its place a corner or an edge may stand, against the smaller
/// body: far past any fit or weld, as one that is missing has none near it.
const REACH: f64 = 1e-4;

/// What two bodies are proven to make.
struct Proven {
    operands: [SolidId; 2],
    bodies: [Body; 2],
    corners: Vec<Pierced>,
    /// Points on the edges.
    edges: Vec<Point3>,
    /// How far a result's may stand from them.
    reach: f64,
    /// Whether faces' flags are to be applied for their wires to agree: how
    /// both bodies are stored, where they differ in it at all. `None` where a
    /// body has wires stored clockwise: a result takes faces over as they are,
    /// beside others it winds anew.
    flagged: Option<bool>,
}

/// Whether the solids `made` of two bodies have a corner and an edge wherever
/// the bodies are proven to make one, and faces that agree. A pair nothing is
/// proven of passes, as does a result that cannot be read. A boolean joins
/// what comes nearer than its `tolerance`, or than a vertex or an edge states,
/// so no corner is asked for where the bodies cross by less.
pub fn stand(
    topo: &Topology,
    bodies: [SolidId; 2],
    made: &[SolidId],
    tolerance: Tolerance,
) -> bool {
    let Some(proven) = prove(topo, bodies, tolerance.linear) else {
        return true;
    };
    let made: Vec<(SolidId, Option<Body>)> = made
        .iter()
        .map(|&solid| (solid, Body::unpatched(topo, solid).ok()))
        .collect();
    let missing = proven.missing(topo, &made);
    if let Some((what, at)) = missing {
        log::debug!("a boolean result {what}: {at:?}");
    }
    missing.is_none()
}

/// The edges of a result, each with a box round it.
struct Edges<'a>(Vec<(&'a EdgeG, Box3)>);

impl Edges<'_> {
    /// How many run beside a point.
    fn beside(&self, at: Point3, near: f64, counts: impl Fn(&EdgeG) -> bool) -> usize {
        let round = Box3::round(std::iter::once((&[at][..], 0.0)));
        self.0
            .iter()
            .filter(|(edge, b)| !b.apart(&round, near) && counts(edge) && edge.is_beside(at, near))
            .count()
    }
}

impl Proven {
    /// What the solids made lack, and where.
    fn missing(
        &self,
        topo: &Topology,
        made: &[(SolidId, Option<Body>)],
    ) -> Option<(&'static str, Option<Point3>)> {
        let mut corners = Vec::new();
        for &(solid, _) in made {
            for id in solid_vertices(topo, solid).ok()? {
                corners.push(topo.vertex(id).ok()?.point());
            }
        }
        corners.compact_sort_by(|a, b| a.x().total_cmp(&b.x()));
        let is_corner = |at: Point3| {
            let from = corners.partition_point(|c| c.x() < at.x() - self.reach);
            corners[from..]
                .iter()
                .take_while(|c| c.x() <= at.x() + self.reach)
                .any(|&c| (c - at).length() <= self.reach)
        };
        let mut bare = self.corners.iter().filter(|c| !is_corner(c.point));
        if let Some(lost) = bare.clone().find(|c| c.sharp) {
            return Some(("without a corner", Some(lost.point)));
        }
        let read: Vec<&Body> = made
            .iter()
            .map(|(_, b)| b.as_ref())
            .collect::<Option<_>>()?;
        if let Some(flagged) = self.flagged
            && !read.iter().all(|body| body.faces_agree(flagged))
        {
            return Some(("whose faces disagree on an edge", None));
        }
        let edges = Edges(
            read.iter()
                .flat_map(|body| &body.edges)
                .map(|edge| (edge, edge.round()))
                .collect(),
        );
        // A boundary that runs across itself is no better in the operands.
        let tangled = |id| {
            Body::unpatched(topo, id)
                .ok()
                .and_then(|b| tangle::crossed(&b, self.reach))
        };
        if let Some(at) = read
            .iter()
            .find_map(|body| tangle::crossed(body, self.reach))
            && !self.operands.iter().any(|&id| tangled(id).is_some())
        {
            return Some(("whose edges run across each other", Some(at)));
        }
        // Two loops that cross at corners they share have no edges that do.
        let spills = |id| {
            solid_faces(topo, id).is_ok_and(|faces| {
                faces
                    .into_iter()
                    .any(|face| face_loop_containment_defect(topo, face, self.reach).is_some())
            })
        };
        if made.iter().any(|&(id, _)| spills(id)) && !self.operands.iter().any(|&id| spills(id)) {
            return Some(("with a hole that leaves its face", None));
        }
        // A seam may run through the holes of its own face.
        let bounds = |edge: &EdgeG| !edge.is_seam();
        if let Some(lost) = bare.find(|c| edges.beside(c.point, 10.0 * NEAR, bounds) > 1) {
            return Some(("whose edges cross without a corner", Some(lost.point)));
        }
        let without = |at: &&Point3| edges.beside(**at, self.reach, |_| true) == 0;
        if let Some(&lost) = self.edges.iter().find(without) {
            return Some(("without an edge", Some(lost)));
        }
        let [a, b] = &self.bodies;
        let at = stray::found(topo, [a, b], &read, self.reach)?;
        Some(("with an edge off one of the bodies", Some(at)))
    }
}

/// The largest tolerance a vertex or an edge of a solid states.
fn stated(topo: &Topology, solid: SolidId) -> Option<f64> {
    let mut most = 0.0_f64;
    for id in solid_vertices(topo, solid).ok()? {
        most = most.max(topo.vertex(id).ok()?.tolerance());
    }
    for id in solid_edges(topo, solid).ok()? {
        most = most.max(topo.edge(id).ok()?.tolerance().unwrap_or(0.0));
    }
    Some(most)
}

fn prove(topo: &Topology, operands: [SolidId; 2], tolerance: f64) -> Option<Proven> {
    let near = operands
        .iter()
        .try_fold(tolerance.max(NEAR), |near, &solid| {
            Some(near.max(stated(topo, solid)?))
        })?;
    let read = |solid| {
        Body::read(topo, solid)
            .inspect_err(|Stop(reason)| log::debug!("nothing is proven: {reason}"))
            .ok()
    };
    let (a, b) = (read(operands[0])?, read(operands[1])?);
    let bodies = [&a, &b];
    let scale = Scale::of(bodies, near);
    let farthest = bodies.iter().map(|b| b.farthest()).fold(0.0, f64::max);
    if farthest * f64::EPSILON > NEAR / 16.0 {
        return None;
    }
    let context = OperationContext::default();
    let [first, second] = [0, 1].map(|_| Work::limited(&context, u64::MAX));
    let corners = pierce::evident(topo, bodies, scale, &first);
    let edges = trace::evident(topo, bodies, scale, &second);
    log::debug!(
        "{} corners proven in {} steps, {} points of edges in {}",
        corners.len(),
        first.done.get(),
        edges.len(),
        second.done.get()
    );
    Some(Proven {
        operands,
        corners,
        edges,
        reach: (REACH * scale.size).max(10.0 * near),
        flagged: bodies
            .iter()
            .all(|body| !body.turned)
            .then(|| bodies.iter().all(|body| body.flagged)),
        bodies: [a, b],
    })
}
