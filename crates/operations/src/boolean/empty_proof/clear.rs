//! Certified clear boundaries.
//!
//! Two solids whose boundaries lie apart are nested or share nothing: a
//! connected part of one solid's interior that meets no boundary of the
//! other lies wholly in it or wholly out of it. So once the boundaries are
//! proven apart everywhere, one decided point of each connected part of a
//! boundary settles the whole. If every part of each lies outside the other
//! solid, their intersection is empty; if every part of the blank's lies
//! inside the tool and every part of the tool's outside the blank, the cut
//! is empty.
//!
//! Boundaries are proven apart by branch and bound over pairs of pieces (see
//! `pieces`): curved faces' covers (see `cover`) and strips along their
//! edges against each other, and both, and each operand's planar faces'
//! edges, against the other's planar faces, whose material is read by its
//! exact boundary. Two planar faces that meet do so at an edge of one of
//! them, so the edges settle that pair. Every pair must be apart by more
//! than the linear tolerance, the tolerances both operands' entities state,
//! the measured distance of their edges from their carriers and vertices,
//! how much farther out that lets the carriers' own corners lie, and the
//! rounding of the reading. Points are decided by the parity of a
//! segment's crossings with the boundary, itself proven clear of everything
//! it does not cross.
//!
//! A corner is charged the measured distances over the least sine its
//! carriers are certified to cross at, whatever the size of the distances
//! (see `separation::junction`). Only strips, read piece by piece, count a
//! fixed multiple of theirs, and only along edges certified to keep the
//! sine that multiple needs. A solid with a corner not certified, or with a
//! spline face, whose corners nothing certifies, is not read.
//!
//! The proof reads nothing of the boolean's sections, so it holds whatever
//! the section handling left out. Operands that touch, or come within those
//! tolerances, are never read as clear.

mod body;
mod cover;
mod pieces;
#[cfg(test)]
mod tests;

use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::explorer::solid_vertices;
use remus_topology::solid::SolidId;

use crate::distance::exact_trim::{Budget, Frame};

use body::{Body, off_planar_faces};
use pieces::{Work, apart, trim_budget};

/// How two solids with clear boundaries lie.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Relation {
    /// Neither holds any of the other.
    Apart,
    /// The first lies inside the second.
    Inside,
}

/// How `a` lies to `b`, when their boundaries are proven apart by more than
/// `linear` and every tolerance and rounding involved. `None` when that is
/// not proven, within the work allowed or before `stop` asks to end it, or
/// they lie any other way.
pub(super) fn relation(
    topo: &Topology,
    a: SolidId,
    b: SolidId,
    linear: f64,
    stop: &dyn Fn() -> bool,
) -> Option<Relation> {
    let vertices = solid_vertices(topo, a).ok()?;
    let frame = Frame::at(topo.vertex(*vertices.first()?).ok()?.point());
    let mut a = Body::read(topo, a, &frame)?;
    let mut b = Body::read(topo, b, &frame)?;
    let margin = linear + a.slack + b.slack;
    let mut work = Work::new(stop);
    let mut trims = trim_budget();
    // Which way they lie is read first, for it costs little and declines
    // most operands that share material: only boundaries that are apart make
    // it conclusive.
    let inside = a.side_of(&mut b, margin, &mut work, &mut trims)?;
    if b.side_of(&mut a, margin, &mut work, &mut trims)? {
        return None;
    }
    boundaries_apart(&mut a, &mut b, margin, &mut work, &mut trims).then_some(if inside {
        Relation::Inside
    } else {
        Relation::Apart
    })
}

/// Whether `solid` holds the point `p`, which must lie clear of its
/// boundary by more than `linear` and the tolerances and rounding of the
/// boundary; `None` when that, or its side, is not proven.
pub(super) fn holds(
    topo: &Topology,
    solid: SolidId,
    p: Point3,
    linear: f64,
    stop: &dyn Fn() -> bool,
) -> Option<bool> {
    let frame = Frame::at(p);
    let mut body = Body::read(topo, solid, &frame)?;
    let margin = linear + body.slack;
    let mut trims = trim_budget();
    let p = Point3::new(0.0, 0.0, 0.0);
    body.holds(p, &[], margin, &mut Work::new(stop), &mut trims)
}

fn boundaries_apart(
    a: &mut Body<'_>,
    b: &mut Body<'_>,
    margin: f64,
    work: &mut Work<'_>,
    trims: &mut Budget,
) -> bool {
    let (curved_a, curved_b) = (a.curved.clone(), b.curved.clone());
    let (edges_a, edges_b) = (a.edges.clone(), b.edges.clone());
    if !(off_planar_faces(a, &curved_a, b, margin, work, trims)
        && off_planar_faces(a, &edges_a, b, margin, work, trims)
        && off_planar_faces(b, &curved_b, a, margin, work, trims)
        && off_planar_faces(b, &edges_b, a, margin, work, trims))
    {
        return false;
    }
    let carriers = [&a.carriers, &b.carriers];
    curved_a.iter().all(|&i| {
        curved_b.iter().all(|&j| {
            let trees = [&mut a.tree, &mut b.tree];
            apart(trees, [i, j], carriers, margin, work)
        })
    })
}
