//! Smooth circular sections in a common angular frame, and equal sections of
//! any outline.

use std::f64::consts::TAU;

use remus_geometry::convert::circle_to_nurbs;
use remus_math::curves::Circle3D;
use remus_math::nurbs::curve::NurbsCurve;
use remus_topology::wire::WireId;

use super::{
    Edge, EdgeCurve, EdgeId, Face, FaceId, FaceSurface, NurbsSurface, OrientedEdge, Shell, Solid,
    SolidId, Tolerance, Topology, Vec3, VertexId, Wire, add_certified_full_turn_ring,
    dot_normal_point, full_circle_nurbs_matches, profile_source_domain, validate_loft_result,
};
use crate::OperationsError;

mod equal;

/// Loft parallel circular faces in order of increasing height along the
/// first face's effective normal.
///
/// Sections that all bound one region, moved along that normal, give its
/// extrusion from the first height to the last. The region may have any
/// outline and holes. Where a loop starts, how it is cut, which way it runs
/// and the order of the holes make no difference.
///
/// Of other sections each loop must trace a single full circle.
/// Holes correspond by unique overlap after projection along that normal.
///
/// Transverse centers and radii interpolate with a cubic of zero end slope
/// on each interval. The sides are C¹ in height, including at interior rims.
///
/// # Errors
/// Rejects fewer than two sections, non-rising or nonparallel planes,
/// unsupported boundaries and holes that cannot be paired or kept apart.
/// Construction and solid validation errors preserve live topology.
/// Rolled-back allocations can advance future IDs.
pub fn loft_through(topo: &mut Topology, profiles: &[FaceId]) -> Result<SolidId, OperationsError> {
    if profiles.len() < 2 {
        return Err(invalid("at least two sections are required"));
    }
    let normal = topo
        .face(profiles[0])?
        .effective_plane_normal()
        .ok_or_else(|| invalid("sections must be planar"))?;
    // Keep a supplied unit frame verbatim. A second normalization can
    // round its components in different directions, so an exact section
    // along the original normal would no longer be parallel to the caps.
    // Band projections still require a normalized vector. Multiplying a
    // long axial displacement by a near-unit length twice can exceed the
    // construction budget even for a straight cylinder.
    let axis = normal.normalize()?;
    let cap_normal = if (normal.length() - 1.).abs() <= 2. * f64::EPSILON {
        normal
    } else {
        axis
    };
    // Circular sections come first, and with them every fault they name. Only
    // equal ones, and sections with a loop that is no circle, can be a prism.
    let sections = circular_sections(topo, profiles, axis);
    let alike = match &sections {
        Ok(sections) => sections.iter().all(|s| s.near(&sections[0], axis)),
        Err(_) => !all_circles(topo, profiles, axis)?,
    };
    if alike && let Ok(Some(prism)) = equal::prism(topo, profiles, axis) {
        let built = remus_topology::transaction::run_validated(
            topo,
            |topo| equal::raise(topo, profiles[0], &prism, axis, cap_normal),
            |topo, solid| validate_loft_result(topo, *solid),
        );
        if built.is_ok() || sections.is_err() {
            return built;
        }
    }
    let sections = sections?;
    remus_topology::transaction::run_validated(
        topo,
        |topo| build(topo, &sections, axis, cap_normal),
        |topo, solid| validate_loft_result(topo, *solid),
    )
}

fn invalid(reason: &str) -> OperationsError {
    OperationsError::InvalidInput {
        reason: format!("loft_through: {reason}"),
    }
}

fn unsupported(reason: &str) -> OperationsError {
    OperationsError::Unsupported {
        operation: "loft_through",
        reason: reason.into(),
    }
}

struct Section {
    outer: Circle3D,
    holes: Vec<Circle3D>,
}

impl Section {
    /// Whether the circles, paired in order, could be the same ones, seen
    /// along `axis`: no farther apart than reading them can leave equal ones.
    fn near(&self, other: &Self, axis: Vec3) -> bool {
        let circles = |s: &Self| -> Vec<Circle3D> {
            std::iter::once(&s.outer).chain(&s.holes).cloned().collect()
        };
        circles(self).iter().zip(&circles(other)).all(|(a, b)| {
            let apart = (a.center() - b.center()).cross(axis).length();
            apart + (a.radius() - b.radius()).abs() <= 4.0 * Tolerance::new().linear
        })
    }
}

fn all_circles(topo: &Topology, profiles: &[FaceId], axis: Vec3) -> Result<bool, OperationsError> {
    for &id in profiles {
        let face = topo.face(id)?;
        let mut wires =
            std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied());
        if !wires.all(|wire| read_circle(topo, wire, axis).is_ok()) {
            return Ok(false);
        }
    }
    Ok(true)
}

fn circular_sections(
    topo: &Topology,
    profiles: &[FaceId],
    axis: Vec3,
) -> Result<Vec<Section>, OperationsError> {
    let mut sections = Vec::with_capacity(profiles.len());
    for &id in profiles {
        let mut next = section(topo, id, axis)?;
        if let Some(previous) = sections.last() {
            pair_sections(previous, &mut next, axis)?;
        }
        sections.push(next);
    }
    Ok(sections)
}

fn section(topo: &Topology, id: FaceId, axis: Vec3) -> Result<Section, OperationsError> {
    remus_topology::validation::validate_face_loops(topo, id)?;
    let face = topo.face(id)?;
    let FaceSurface::Plane { normal, d } = face.surface() else {
        return Err(invalid("sections must be planar"));
    };
    let tol = Tolerance::new();
    let tilt = normal.normalize()?.cross(axis).length();
    if !d.is_finite() || tilt > tol.angular {
        return Err(invalid("section planes must be parallel"));
    }
    let read = |wire| {
        let circle = read_circle(topo, wire, axis)?;
        let gap = (dot_normal_point(*normal, circle.center()) - d).abs() / normal.length();
        if !gap.is_finite() || gap + tilt * circle.radius() > tol.linear {
            return Err(invalid("circle leaves the section plane"));
        }
        Ok(circle)
    };
    let outer = read(face.outer_wire())?;
    let mut holes = Vec::with_capacity(face.inner_wires().len());
    for &wire in face.inner_wires() {
        let hole = read(wire)?;
        let offset = hole.center() - outer.center();
        if offset.dot(axis).abs() > tol.linear
            || offset.length() + hole.radius() + tol.linear >= outer.radius()
        {
            return Err(invalid("hole must be strictly inside its section"));
        }
        // Keep every loop at exactly the same station for the common blend.
        holes.push(Circle3D::new(
            hole.center() - axis * offset.dot(axis),
            axis,
            hole.radius(),
        )?);
    }
    Ok(Section { outer, holes })
}

// Check the curve frames as well as the trims. Transformed circles can
// carry explicit basis vectors. Only a round, single, monotone traversal
// can discard its starting angle and all its internal subdivisions.
fn read_circle(topo: &Topology, id: WireId, axis: Vec3) -> Result<Circle3D, OperationsError> {
    let wire = topo.wire(id)?;
    remus_topology::validation::validate_wire_closed(wire, topo)?;
    let tol = Tolerance::new();
    let edges = wire.edges();
    let first = topo.edge(edges.first().ok_or_else(|| invalid("empty loop"))?.edge())?;
    let (center, radius) = match first.curve() {
        EdgeCurve::Circle(c) => (c.center(), c.radius()),
        EdgeCurve::NurbsCurve(curve) if edges.len() == 1 && first.is_closed() => {
            let remus_geometry::convert::RecognizedCurve::Circle { center, radius, .. } =
                remus_geometry::convert::recognize_curve(curve, tol.linear)
            else {
                return Err(OperationsError::ExactOnlyUnattainable { cause: None });
            };
            if !full_circle_nurbs_matches(curve, center, axis, radius, tol.linear) {
                return Err(OperationsError::ExactOnlyUnattainable { cause: None });
            }
            (center, radius)
        }
        EdgeCurve::Line
        | EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Ellipse(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => {
            return Err(OperationsError::ExactOnlyUnattainable { cause: None });
        }
    };
    if !radius.is_finite() || radius <= tol.linear {
        return Err(invalid("circle radius is unresolved"));
    }
    let mut angle = 0.0_f64;
    for oe in edges {
        let edge = topo.edge(oe.edge())?;
        let start_vertex = topo.vertex(edge.start())?;
        let end_vertex = topo.vertex(edge.end())?;
        if [start_vertex.tolerance(), end_vertex.tolerance()]
            .into_iter()
            .chain(edge.tolerance())
            .any(|t| !t.is_finite() || t < 0.0)
        {
            return Err(invalid("invalid edge or vertex tolerance"));
        }
        let start = start_vertex.point();
        let end = end_vertex.point();
        let (a, b) = match edge.curve() {
            // A raw closed circle's vertex can be anywhere on its carrier.
            EdgeCurve::Circle(c) if edge.is_closed() && edge.trim().is_none() => {
                let t = c.project(start);
                (t, t + TAU)
            }
            EdgeCurve::Circle(_)
            | EdgeCurve::Line
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => profile_source_domain(edge, start, end)?,
        };
        for (t, p) in [(a, start), (b, end)] {
            let gap = (edge.curve().evaluate_with_endpoints(t, start, end) - p).length();
            if !gap.is_finite() || gap > tol.linear {
                return Err(invalid("arc trim misses its vertex"));
            }
        }
        let EdgeCurve::Circle(c) = edge.curve() else {
            if let EdgeCurve::NurbsCurve(curve) = edge.curve()
                && edges.len() == 1
                && (a.min(b), a.max(b)) == curve.domain()
            {
                angle = TAU;
                break;
            }
            return Err(OperationsError::ExactOnlyUnattainable { cause: None });
        };
        let normal = c.normal().normalize()?;
        if normal.cross(axis).length() > tol.angular {
            return Err(invalid("circle axis leaves the section normal"));
        }
        let sign = normal.dot(axis).signum();
        let frame = Circle3D::new_with_ref(center, axis * sign, radius, c.u_axis())?;
        let frame_error =
            (c.u_axis() - frame.u_axis()).length() + (c.v_axis() - frame.v_axis()).length();
        let gap =
            (c.center() - center).length() + (c.radius() - radius).abs() + radius * frame_error;
        if !gap.is_finite() || gap > tol.linear || frame_error > tol.angular {
            return Err(invalid("arcs must share one circle"));
        }
        let span = sign * if oe.is_forward() { b - a } else { a - b };
        if angle * span < 0.0 {
            return Err(invalid("circle traversal reverses direction"));
        }
        angle += span;
    }
    let error = (angle.abs() - TAU).abs();
    if !error.is_finite() || error > tol.angular || radius * error > tol.linear {
        return Err(invalid("each loop must trace one complete circle"));
    }
    Ok(Circle3D::new(center, axis, radius)?)
}

fn pair_sections(lower: &Section, upper: &mut Section, axis: Vec3) -> Result<(), OperationsError> {
    let tol = Tolerance::new().linear;
    let height = (upper.outer.center() - lower.outer.center()).dot(axis);
    if !height.is_finite() || height <= tol {
        return Err(invalid("section heights must rise"));
    }
    if lower.holes.len() != upper.holes.len() {
        return Err(invalid("hole counts must agree"));
    }
    // Search the entire next section, including already matched holes,
    // to reject ambiguous overlap regardless of input order.
    for (i, source) in lower.holes.iter().enumerate() {
        let mut found = None;
        for (j, target) in upper.holes.iter().enumerate() {
            let distance = (target.center() - source.center()).cross(axis).length();
            let gap = distance - source.radius() - target.radius();
            if !gap.is_finite() || gap.abs() <= tol {
                return Err(unsupported("uncertain projected hole overlap"));
            }
            if gap < 0.0 && (j < i || found.replace(j).is_some()) {
                return Err(unsupported("ambiguous hole correspondence"));
            }
        }
        upper
            .holes
            .swap(i, found.ok_or_else(|| unsupported("unmatched hole"))?);
        // A common separating direction at both ends certifies separation
        // for every convex blend of the two center differences and radii.
        for j in 0..i {
            let a = source.center() - lower.holes[j].center();
            let b = upper.holes[i].center() - upper.holes[j].center();
            let direction = (a.normalize()? + b.normalize()?).normalize()?;
            if a.dot(direction) <= source.radius() + lower.holes[j].radius() + tol
                || b.dot(direction) <= upper.holes[i].radius() + upper.holes[j].radius() + tol
            {
                return Err(unsupported("cannot certify disjoint hole walls"));
            }
        }
    }
    Ok(())
}

struct Rim {
    vertex: VertexId,
    edge: EdgeId,
    curve: NurbsCurve,
}

fn build(
    topo: &mut Topology,
    sections: &[Section],
    axis: Vec3,
    cap_normal: Vec3,
) -> Result<SolidId, OperationsError> {
    let mut faces = Vec::new();
    let mut previous: Vec<Rim> = Vec::new();
    for (index, section) in sections.iter().enumerate() {
        let mut rims = Vec::new();
        for (i, circle) in std::iter::once(&section.outer)
            .chain(&section.holes)
            .enumerate()
        {
            let curve = circle_to_nurbs(circle, 0.0, TAU)?;
            let (vertex, edge) =
                add_certified_full_turn_ring(topo, circle.clone(), Tolerance::new().linear)?;
            let rim = Rim {
                vertex,
                edge,
                curve,
            };
            if let Some(lower) = previous.get(i) {
                // Rail down × CCW points outward. Run the rail upward
                // on holes so their normals point into the void.
                let (start, end) = if i == 0 { (&rim, lower) } else { (lower, &rim) };
                faces.push(band(topo, start, end, axis)?);
            }
            rims.push(rim);
        }
        if index == 0 || index == sections.len() - 1 {
            let top = index != 0;
            let normal = if top { cap_normal } else { -cap_normal };
            let mut wires = Vec::new();
            for (i, rim) in rims.iter().enumerate() {
                let edge = OrientedEdge::new(rim.edge, top == (i == 0));
                wires.push(topo.add_wire(Wire::new(vec![edge], true)?));
            }
            let surface = FaceSurface::Plane {
                normal,
                d: dot_normal_point(normal, section.outer.center()),
            };
            faces.push(topo.add_face(Face::new(wires.remove(0), wires, surface)));
        }
        previous = rims;
    }
    let shell = topo.add_shell(Shell::new(faces)?);
    Ok(topo.add_solid(Solid::new(shell, vec![])))
}

fn band(
    topo: &mut Topology,
    start: &Rim,
    end: &Rim,
    axis: Vec3,
) -> Result<FaceId, OperationsError> {
    let a = start.curve.control_points();
    let b = end.curve.control_points();
    // The two middle rows carry only axial displacement from their
    // respective ends. Thus height is linear while transverse motion
    // follows the cubic 3t² − 2t³, with no overshoot or crease.
    let step = axis * ((b[0] - a[0]).dot(axis) / 3.0);
    let rows = vec![
        a.to_vec(),
        a.iter().map(|&p| p + step).collect(),
        b.iter().map(|&p| p - step).collect(),
        b.to_vec(),
    ];
    // A far placement can round a third of the rise away. Every control
    // column must still advance and have the intended end derivatives.
    // The endpoint derivative is three times the stored increment.
    // Bound its relative error on each side of a rim, since the absolute
    // position tolerance alone can hide a large change of direction.
    let tol = Tolerance::new();
    let end_budget = (0.25 * tol.angular * step.length()).min(tol.linear);
    for j in 0..a.len() {
        for i in 0..3 {
            let delta = rows[i + 1][j] - rows[i][j];
            let error = if i == 1 {
                (delta - step).dot(axis).abs()
            } else {
                (delta - step).length()
            };
            let budget = if i == 1 { tol.linear } else { end_budget };
            if !error.is_finite() || error > budget || delta.dot(step) <= 0.0 {
                return Err(OperationsError::ExactOnlyUnattainable { cause: None });
            }
        }
    }
    let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let seam = NurbsCurve::new(
        3,
        knots.clone(),
        rows.iter().map(|row| row[0]).collect(),
        vec![1.0; 4],
    )?;
    let surface = NurbsSurface::new(
        3,
        start.curve.degree(),
        knots,
        start.curve.knots().to_vec(),
        rows,
        vec![start.curve.weights().to_vec(); 4],
    )?;
    let mut edge = Edge::new(start.vertex, end.vertex, EdgeCurve::NurbsCurve(seam));
    edge.set_trim(Some((0.0, 1.0)));
    let seam = topo.add_edge(edge);
    let wire = topo.add_wire(Wire::new(
        vec![
            OrientedEdge::new(end.edge, true),
            OrientedEdge::new(seam, false),
            OrientedEdge::new(start.edge, false),
            OrientedEdge::new(seam, true),
        ],
        true,
    )?);
    Ok(topo.add_face(Face::new(wire, vec![], FaceSurface::Nurbs(surface))))
}

#[cfg(test)]
mod tests;
