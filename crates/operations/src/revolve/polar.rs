//! Full turn of a circular segment about its chord. Neither pole sweeps
//! an edge. Each pair of neighbouring meridians bounds one disk.
use super::ANALYTIC_BAND_TOL_MM;
use crate::dot_normal_point;
use remus_math::curves::Circle3D;
use remus_math::nurbs::{NurbsCurve, NurbsSurface};
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3, Vector};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::VertexId;
use remus_topology::wire::{OrientedEdge, Wire};
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, TAU};

// Compute |(p - origin) × direction| / |direction|. Keep the
// subtraction tails: even a resolved off-axis shift can disappear
// entirely from a coordinate difference against a distant origin.
// Use the supplied direction before normalization rounds its ratios.
fn axis_distance(p: Point3, origin: Point3, direction: Vec3) -> f64 {
    let delta = p - origin;
    let tail = Vector(std::array::from_fn(|i| {
        let b = p.0[i] - delta.0[i];
        (p.0[i] - (delta.0[i] + b)) + (b - origin.0[i])
    }));
    let cross = |v: Vec3| -> Vec3 {
        Vector(std::array::from_fn(|i| {
            let (j, k) = ((i + 1) % 3, (i + 2) % 3);
            // Compensated difference of products, including the error
            // in the separately rounded second product.
            let b = v.0[k] * direction.0[j];
            v.0[j].mul_add(direction.0[k], -b) - v.0[k].mul_add(direction.0[j], -b)
        }))
    };
    (cross(delta) + cross(tail)).length() / direction.length()
}

pub(super) struct Segment {
    lo: VertexId,
    hi: VertexId,
    span: (f64, f64),
    circle: Circle3D,
    axis: Vec3,
}

pub(super) fn plan(
    topo: &Topology,
    face: FaceId,
    origin: Point3,
    direction: Vec3,
) -> Result<Option<Segment>, crate::OperationsError> {
    let f = topo.face(face)?;
    let FaceSurface::Plane { normal, d } = f.surface() else {
        return Ok(None);
    };
    let wire = topo.wire(f.outer_wire())?;
    let [a, b] = wire.edges() else {
        return Ok(None);
    };
    if !f.inner_wires().is_empty() || !wire.is_closed() {
        return Ok(None);
    }
    let (ea, eb) = (topo.edge(a.edge())?, topo.edge(b.edge())?);
    if a.oriented_start(ea) != b.oriented_end(eb) || b.oriented_start(eb) != a.oriented_end(ea) {
        return Ok(None);
    }
    let (arc, chord) = if matches!(ea.curve(), EdgeCurve::Line) {
        (eb, ea)
    } else {
        (ea, eb)
    };
    let EdgeCurve::Circle(c) = arc.curve() else {
        return Ok(None);
    };
    if !matches!(chord.curve(), EdgeCurve::Line) {
        return Ok(None);
    }
    let (t0, t1) = crate::authoritative_edge_domain(arc, "polar meridian")?;
    let (p, q) = (
        topo.vertex(arc.start())?.point(),
        topo.vertex(arc.end())?.point(),
    );
    // Two distinct intersections of a circle with the axis leave a
    // single branch on either side. Keep the stored span (including a
    // major arc), allowing only evaluation roundoff at the two poles.
    let r = c.radius();
    let bound = (128. * f64::EPSILON * r).min(ANALYTIC_BAND_TOL_MM);
    let axis = direction.normalize()?;
    let height = (q - p).dot(axis);
    if !(axis_distance(p, origin, direction) <= bound
        && axis_distance(q, origin, direction) <= bound
        && height.abs() > Tolerance::new().linear
        && (c.evaluate(t0) - p).length() <= bound
        && (c.evaluate(t1) - q).length() <= bound
        && (t1 - t0).abs() < TAU
        && normal.cross(c.u_axis().cross(c.v_axis())).length() * r <= bound
        && (dot_normal_point(*normal, c.center()) - *d).abs() <= bound
        && normal.dot(axis).abs() * r <= bound)
    {
        return Ok(None);
    }

    // Increasing sweep crossed with the low-to-high meridian points
    // outward, independently of the input wire and axis senses.
    let (lo, hi, span) = if height > 0. {
        (arc.start(), arc.end(), (t0, t1))
    } else {
        (arc.end(), arc.start(), (t1, t0))
    };
    Ok(Some(Segment {
        lo,
        hi,
        span,
        circle: c.clone(),
        axis,
    }))
}

// A circular arc in at most four quadratic spans. The middle pole is
// the intersection of the end tangents, one R tan(Δ/2) step along
// the first tangent. This also works in a descending parameterization.
fn meridian(circle: &Circle3D, span: (f64, f64)) -> Result<NurbsCurve, crate::OperationsError> {
    let sweep = span.1 - span.0;
    // Match elliptic_arc_to_nurbs at a near-integer quarter turn. An
    // extra knot there changes the parameterization of the entire rail.
    let ratio = sweep.abs() / FRAC_PI_2;
    let count = (1_u32..4)
        .find(|&i| ratio - f64::from(i) <= 1.0e-12)
        .unwrap_or(4);
    let step = sweep / f64::from(count);
    let arm = circle.radius() * (0.5 * step).tan();
    let weight = (0.5 * step).cos();
    // Keep the original increasing parameter interval even when the arc
    // is traversed backwards. The rails and patch share this domain.
    let start = span.0.min(span.1);
    let mut knots = vec![start; 3];
    let mut points = vec![circle.evaluate(span.0)];
    let mut weights = vec![1.];
    for k in 0..count {
        let a = step.mul_add(f64::from(k), span.0);
        if k != 0 {
            knots.extend([step.abs().mul_add(f64::from(k), start); 2]);
        }
        points.push(points[points.len() - 1] + circle.tangent(a) * arm);
        points.push(circle.evaluate(step.mul_add(f64::from(k + 1), span.0)));
        weights.extend([weight, 1.]);
    }
    knots.extend([span.0.max(span.1); 3]);
    Ok(NurbsCurve::new(2, knots, points, weights)?)
}

pub(super) fn try_segment(
    topo: &mut Topology,
    face: FaceId,
    origin: Point3,
    direction: Vec3,
) -> Result<Option<SolidId>, crate::OperationsError> {
    let Some(Segment {
        lo,
        hi,
        span,
        circle,
        axis,
    }) = plan(topo, face, origin, direction)?
    else {
        return Ok(None);
    };
    // Rotate about the qualified chord locally. Subtracting the remote
    // axis origin again would lose low bits of every interior control.
    let low = topo.vertex(lo)?.point();
    let high = topo.vertex(hi)?.point();
    let local = low + (high - low) * 0.5;
    let profile = meridian(&circle, span)?;
    // The four cardinal directions are r, s, -r and -s, with s = axis × r.
    // Each intervening tangent intersection is the sum of its two
    // neighbouring directions. Build just eight rows, wrapping at the seam.
    let mut net: [Vec<Point3>; 8] = std::array::from_fn(|_| vec![low]);
    let poles = profile.control_points();
    for &p in &poles[1..poles.len() - 1] {
        let offset = p - local;
        let along = axis * offset.dot(axis);
        let r = offset - along;
        let s = axis.cross(r);
        for (row, delta) in net
            .iter_mut()
            .zip([r, r + s, s, s - r, -r, -r - s, -s, r - s])
        {
            row.push(local + along + delta);
        }
    }
    for row in &mut net {
        row.push(high);
    }
    let weights = profile.weights();
    let mid_weights: Vec<_> = weights.iter().map(|w| w * FRAC_1_SQRT_2).collect();
    // Each quadratic quarter turn has one intermediate row. Reuse its
    // boundary rows verbatim as the edge curves, including at the seam.
    let mut rails = Vec::with_capacity(4);
    for i in (0..8).step_by(2) {
        let curve = NurbsCurve::new(
            2,
            profile.knots().to_vec(),
            net[i].clone(),
            weights.to_vec(),
        )?;
        let mut edge = Edge::new(lo, hi, EdgeCurve::NurbsCurve(curve));
        edge.set_trim(Some(profile.domain()));
        rails.push(topo.add_edge(edge));
    }
    let mut faces = Vec::with_capacity(4);
    for i in 0..4 {
        let surface = NurbsSurface::new(
            2,
            2,
            vec![0., 0., 0., 1., 1., 1.],
            profile.knots().to_vec(),
            vec![
                net[2 * i].clone(),
                net[2 * i + 1].clone(),
                net[(2 * i + 2) % 8].clone(),
            ],
            vec![weights.to_vec(), mid_weights.clone(), weights.to_vec()],
        )?;
        let wire = topo.add_wire(Wire::new(
            vec![
                OrientedEdge::new(rails[(i + 1) % 4], true),
                OrientedEdge::new(rails[i], false),
            ],
            true,
        )?);
        faces.push(topo.add_face(Face::new(wire, vec![], FaceSurface::Nurbs(surface))));
    }
    let shell = topo.add_shell(Shell::new(faces)?);
    Ok(Some(topo.add_solid(Solid::new(shell, vec![]))))
}
