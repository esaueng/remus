//! Full turn of a circular segment about its chord. Neither pole sweeps
//! an edge. Each pair of neighbouring meridians bounds one disk.
use super::ANALYTIC_BAND_TOL_MM;
use crate::dot_normal_point;
use remus_math::curves::{Circle3D, Line3D};
use remus_math::nurbs::{NurbsCurve, NurbsSurface};
use remus_math::surfaces::{SurfaceOfRevolution, SweptCurve};
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3, Vector};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::VertexId;
use remus_topology::wire::{OrientedEdge, Wire};
use std::f64::consts::TAU;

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
    let carrier = SurfaceOfRevolution::new(SweptCurve::Circle(circle), Line3D::new(local, axis)?)?;
    let full = carrier.to_nurbs((0., TAU), span)?;
    let mut net = full.control_points().to_vec();
    net[8].clone_from(&full.control_points()[0]);
    let last = net[0].len() - 1;
    for row in &mut net {
        row[0] = low;
        row[last] = high;
    }
    // Each quadratic quarter turn has one intermediate row. Reuse its
    // boundary rows verbatim as the edge curves, including at the seam.
    let mut rails = Vec::with_capacity(4);
    for i in (0..8).step_by(2) {
        let curve = NurbsCurve::new(
            2,
            full.knots_v().to_vec(),
            net[i].clone(),
            full.weights()[i].clone(),
        )?;
        let mut edge = Edge::new(lo, hi, EdgeCurve::NurbsCurve(curve));
        edge.set_trim(Some(full.domain_v()));
        rails.push(topo.add_edge(edge));
    }
    let mut faces = Vec::with_capacity(4);
    for i in 0..4 {
        let surface = NurbsSurface::new(
            2,
            2,
            vec![0., 0., 0., 1., 1., 1.],
            full.knots_v().to_vec(),
            net[2 * i..=2 * i + 2].to_vec(),
            full.weights()[2 * i..=2 * i + 2].to_vec(),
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
