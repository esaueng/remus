//! Circular replacement of a convex chain in the section of a right prism.

use std::f64::consts::PI;

use remus_math::curves::Circle3D;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::adjacency::AdjacencyIndex;
use remus_topology::builder::{make_polygon_wire, wire_plane};
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::solid_faces;
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::transaction::run_transacted;

use crate::OperationsError;
use crate::validate::validate_solid;

#[cfg(test)]
mod tests;

const TOL: Tolerance = Tolerance::new();

/// Round two walls of a polygonal right prism, consuming any convex
/// bevels between their contacts. Returns a new solid in the same topology.
///
/// # Errors
///
/// Rejects invalid selections, nonpositive or nonfinite radii, unsupported
/// solids and rounds that do not fit within the trimmed walls. A failure
/// leaves the topology unchanged.
pub fn fillet_faces(
    topo: &mut Topology,
    solid: SolidId,
    face_a: FaceId,
    face_b: FaceId,
    radius: f64,
) -> Result<SolidId, OperationsError> {
    if !radius.is_finite() || radius <= TOL.linear {
        return Err(invalid("radius must be finite and exceed linear tolerance"));
    }
    round(topo, solid, face_a, face_b, Round::Radius(radius))
}

/// Replace the middle wall of a polygonal right prism by a cylindrical
/// round tangent to that wall and both neighboring sides.
///
/// # Errors
///
/// Rejects invalid or nonadjacent picks, unsupported solids and rounds
/// that would consume either side. A failure leaves the topology unchanged.
pub fn full_round(
    topo: &mut Topology,
    solid: SolidId,
    side_a: FaceId,
    middle: FaceId,
    side_b: FaceId,
) -> Result<SolidId, OperationsError> {
    round(topo, solid, side_a, side_b, Round::Full(middle))
}

#[derive(Clone, Copy)]
enum Round {
    Radius(f64),
    Full(FaceId),
}

fn invalid(reason: &str) -> OperationsError {
    OperationsError::InvalidInput {
        reason: format!("face round: {reason}"),
    }
}

fn unsupported() -> OperationsError {
    OperationsError::Unsupported {
        operation: "face round",
        reason: "expected walls of a single polygonal right prism without holes".into(),
    }
}

struct Wall {
    face: FaceId,
    start: Point3,
    end: Point3,
    normal: Vec3,
}

impl Wall {
    fn turn_to(&self, next: &Self, axis: Vec3) -> f64 {
        self.normal
            .cross(next.normal)
            .dot(axis)
            .atan2(self.normal.dot(next.normal))
    }

    fn check_contact(&self, p: Point3, keep_start: bool) -> Result<(), OperationsError> {
        let (from, to) = if keep_start {
            (self.start, self.end)
        } else {
            (self.end, self.start)
        };
        let dir = (to - from).normalize()?;
        let kept = (p - from).dot(dir);
        if !kept.is_finite()
            || kept <= TOL.linear
            || (p - to).dot(dir) > TOL.linear
            || ((p - from).cross(dir)).length() > TOL.linear
        {
            return Err(invalid("tangent point outside side trim or side consumed"));
        }
        Ok(())
    }
}

struct Prism {
    walls: Vec<Wall>,
    axis: Vec3,
    height: f64,
}

fn normal(topo: &Topology, face: FaceId) -> Result<Vec3, OperationsError> {
    Ok(topo
        .face(face)?
        .effective_plane_normal()
        .ok_or_else(unsupported)?
        .normalize()?)
}

fn section(
    topo: &Topology,
    solid: SolidId,
    a: FaceId,
    b: FaceId,
    kind: Round,
) -> Result<Prism, OperationsError> {
    let faces = solid_faces(topo, solid)?;
    if a == b || !faces.contains(&a) || !faces.contains(&b) {
        return Err(invalid("select distinct faces on the solid"));
    }
    let adj = AdjacencyIndex::build_from_faces(topo, &faces)?;
    let other = match kind {
        Round::Radius(_) => b,
        Round::Full(m) => {
            let neighbors = adj.neighbors_of_face(m);
            if m == a || m == b || !neighbors.contains(&a) || !neighbors.contains(&b) {
                return Err(invalid("middle must share an edge with each distinct side"));
            }
            m
        }
    };
    if !topo.solid(solid)?.inner_shells().is_empty() || !adj.is_manifold() {
        return Err(unsupported());
    }
    // Use the middle for the second normal on a rib, as the two side
    // normals alone need not determine a sweep direction.
    let na = normal(topo, a)?;
    let nb = normal(topo, other)?;
    if na.cross(nb).length() <= TOL.angular {
        return Err(invalid("parallel supports do not determine a spine"));
    }
    // Normalizing the cross product magnifies rounding at a shallow
    // corner. Each cap must instead be square to both walls. The
    // translated-edge check below certifies the common prism axis.
    let mut caps = Vec::new();
    for &id in &faces {
        let face = topo.face(id)?;
        let wire = topo.wire(face.outer_wire())?;
        if !face.inner_wires().is_empty() || !wire.is_closed() {
            return Err(unsupported());
        }
        for oe in wire.edges() {
            if !matches!(topo.edge(oe.edge())?.curve(), EdgeCurve::Line) {
                return Err(unsupported());
            }
        }
        let n = normal(topo, id)?;
        // A third wall can appear square to two nearly parallel
        // supports. A cap must share an edge with both picks and
        // contain one edge for every wall in the prism.
        if wire.edges().len() + 2 == faces.len()
            && adj.neighbors_of_face(id).contains(&a)
            && adj.neighbors_of_face(id).contains(&other)
            && n.dot(na).abs() <= TOL.angular
            && n.dot(nb).abs() <= TOL.angular
        {
            caps.push(id);
        } else if wire.edges().len() != 4 {
            return Err(unsupported());
        }
    }
    let &[base, top] = caps.as_slice() else {
        return Err(unsupported());
    };
    let axis = -normal(topo, base)?;
    let wire = topo.face(base)?.outer_wire();
    let ring = topo.wire(wire)?.edges();
    if ring.len() < 3
        || ring.len() + 2 != faces.len()
        || adj.neighbors_of_face(base).len() != ring.len()
        || adj.neighbors_of_face(top).len() != ring.len()
        || adj.neighbors_of_face(base).contains(&top)
        || (normal(topo, top)? - axis).length() > TOL.angular
    {
        return Err(unsupported());
    }
    if !validate_solid(topo, solid)?.is_valid() {
        return Err(invalid("invalid input solid"));
    }
    let reverse = wire_plane(topo, wire)?.0.dot(axis) < 0.;
    let mut walls = Vec::with_capacity(ring.len());
    let mut height = None;
    for oe in ring {
        let edge = topo.edge(oe.edge())?;
        let mut start = topo.vertex(oe.oriented_start(edge))?.point();
        let mut end = topo.vertex(oe.oriented_end(edge))?.point();
        if reverse {
            std::mem::swap(&mut start, &mut end);
        }
        let face = adj
            .faces_for_edge(oe.edge())
            .iter()
            .copied()
            .find(|&f| f != base)
            .ok_or_else(unsupported)?;
        let outward = (end - start).cross(axis).normalize()?;
        if (normal(topo, face)? - outward).length() > TOL.angular {
            return Err(unsupported());
        }
        // Every cap edge must have its translated counterpart on the
        // same wall. Checking the caps' planes alone admits lofts.
        let far = topo
            .wire(topo.face(face)?.outer_wire())?
            .edges()
            .iter()
            .find(|e| adj.faces_for_edge(e.edge()).contains(&top))
            .ok_or_else(unsupported)?;
        let far = topo.edge(far.edge())?;
        let p = topo.vertex(far.start())?.point();
        let q = topo.vertex(far.end())?.point();
        let h = *height.get_or_insert_with(|| (p - start).dot(axis));
        let offset = axis * h;
        let matches = |u: Point3, v: Point3| {
            (u - start - offset).length() <= TOL.linear && (v - end - offset).length() <= TOL.linear
        };
        if !h.is_finite() || h <= TOL.linear || !(matches(p, q) || matches(q, p)) {
            return Err(unsupported());
        }
        walls.push(Wall {
            face,
            start,
            end,
            normal: outward,
        });
    }
    if reverse {
        walls.reverse();
    }
    Ok(Prism {
        walls,
        axis,
        height: height.ok_or_else(unsupported)?,
    })
}

// Extrusion checks transverse crossings. A mere touch at a distant
// vertex or a tangency inside a retained edge would also pinch the shell.
// For disjoint segments and arcs the closest pair includes an endpoint,
// or lies on the perpendicular from the circle center to the line.
fn touches(circle: &Circle3D, sweep: f64, wall: &Wall) -> bool {
    let a = wall.start;
    let b = wall.end;
    let span = b - a;
    let foot = |p: Point3| a + span * ((p - a).dot(span) / span.length_squared()).clamp(0., 1.);
    let on_arc = |p: Point3| {
        let angle = circle.project(p).rem_euclid(std::f64::consts::TAU);
        angle <= sweep && (circle.evaluate(angle) - p).length() <= TOL.linear
    };
    [a, b, foot(circle.center())].into_iter().any(on_arc)
        || [circle.evaluate(0.), circle.evaluate(sweep)]
            .into_iter()
            .any(|p| (foot(p) - p).length() <= TOL.linear)
        || circle
            .intersect_segment(a, b, TOL.linear)
            .iter()
            .any(|&(_, u)| u <= sweep)
}

fn round(
    topo: &mut Topology,
    solid: SolidId,
    a: FaceId,
    b: FaceId,
    kind: Round,
) -> Result<SolidId, OperationsError> {
    let Prism {
        mut walls,
        axis,
        height,
    } = section(topo, solid, a, b, kind)?;
    let index = |face| {
        walls
            .iter()
            .position(|w| w.face == face)
            .ok_or_else(unsupported)
    };
    let ia = index(a)?;
    let ib = index(b)?;
    // Put the replacement chain first, independent of pick order.
    let first = match kind {
        Round::Radius(_) => {
            if walls[ia].turn_to(&walls[ib], axis) > 0. {
                ia
            } else {
                ib
            }
        }
        Round::Full(m) => (index(m)? + walls.len() - 1) % walls.len(),
    };
    walls.rotate_left(first);
    let last = walls
        .iter()
        .skip(1)
        .position(|w| w.face == a || w.face == b)
        .ok_or_else(unsupported)?
        + 1;
    let left = &walls[0];
    let right = &walls[last];
    let mut sweep = 0.;
    for pair in walls[..=last].windows(2) {
        let turn = pair[0].turn_to(&pair[1], axis);
        if turn <= TOL.angular {
            return Err(invalid("expected a convex chain between the supports"));
        }
        sweep += turn;
    }
    let (center, radius) = match kind {
        Round::Radius(r) => {
            if sweep >= PI - TOL.angular {
                return Err(invalid("no unique convex corner between the supports"));
            }
            // Move along the first offset until the signed distance to
            // the second support is -r. Use the near ends as local origins.
            let tangent = axis.cross(left.normal);
            // Express cos(turn) - 1 as -|n1 - n2|² / 2 to preserve
            // the setback at shallow angles.
            let shift = ((right.start - left.end).dot(right.normal)
                - r * (left.normal - right.normal).length_squared() * 0.5)
                / tangent.dot(right.normal);
            (left.end + tangent * shift - left.normal * r, r)
        }
        Round::Full(_) => {
            if last != 2 {
                return Err(invalid("middle must lie between the selected side walls"));
            }
            let mid = &walls[1];
            let ta = (0.5 * left.turn_to(mid, axis)).tan();
            let tb = (0.5 * mid.turn_to(right, axis)).tan();
            let width = (mid.end - mid.start).length();
            let r = width / (ta + tb);
            let along = r * ta;
            if along <= TOL.linear || width - along <= TOL.linear {
                return Err(invalid("middle contact outside trim"));
            }
            (
                mid.start + axis.cross(mid.normal) * along - mid.normal * r,
                r,
            )
        }
    };
    if !radius.is_finite() || radius <= TOL.linear || sweep * radius <= TOL.linear {
        return Err(invalid("unresolved round"));
    }
    // Each bevel normal occurs along the convex arc. Its support value
    // there is the maximum over the entire circle, so testing just the
    // two tangent endpoints would incorrectly admit a deep bevel.
    for wall in &walls[1..last] {
        if (center - wall.start).dot(wall.normal) + radius > TOL.linear {
            return Err(invalid("round would add material beyond a bevel"));
        }
    }
    let circle = Circle3D::new_with_ref(center, axis, radius, left.normal)?;
    let p = circle.evaluate(0.);
    let q = circle.evaluate(sweep);
    left.check_contact(p, true)?;
    right.check_contact(q, false)?;

    let mut points = vec![left.start, p, q];
    points.extend(walls[last + 1..].iter().map(|w| w.start));
    run_transacted(topo, |topo| {
        let wire = make_polygon_wire(topo, &points, TOL.linear)?;
        let arc = topo.wire(wire)?.edges()[1].edge();
        if walls[last + 1..].iter().any(|w| touches(&circle, sweep, w)) {
            return Err(invalid("round touching or crossing a retained wall"));
        }
        let edge = topo.edge_mut(arc)?;
        edge.set_curve(EdgeCurve::Circle(circle));
        edge.set_trim(Some((0., sweep)));
        let plane = FaceSurface::Plane {
            normal: axis,
            d: crate::dot_normal_point(axis, p),
        };
        let profile = topo.add_face(Face::new(wire, vec![], plane));
        let (result, _) = crate::extrude::extrude_impl(topo, profile, axis, height)?;
        if !validate_solid(topo, result)?.is_valid()
            || !AdjacencyIndex::build(topo, result)?.is_manifold()
        {
            return Err(OperationsError::NonManifoldResult);
        }
        Ok(result)
    })
}
