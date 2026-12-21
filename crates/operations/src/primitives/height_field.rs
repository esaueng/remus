//! Exact graph solid with a clamped tensor-product B-spline roof.

use remus_algo::PlaneFrame;
use remus_math::curves2d::{Curve2D, Line2D, NurbsCurve2D};
use remus_math::nurbs::{NurbsCurve, NurbsSurface};
use remus_math::vec::{Point2, Vec2};
use remus_topology::face::FaceId;
use remus_topology::pcurve::PCurve;
use remus_topology::transaction::run_transacted;

use super::{
    Edge, EdgeCurve, Face, FaceSurface, OrientedEdge, Point3, Shell, Solid, SolidId, Tolerance,
    Topology, Vec3, Vertex, Wire,
};
use crate::OperationsError;

/// Creates the solid between z = 0 and a positive bicubic B-spline graph.
///
/// In the local frame the top is `(size[0] * u, size[1] * v, h(u,v))` on
/// the unit square. `heights[i][j]` is a control height in u then v order,
/// not an interpolated sample. Both axes need at least four controls.
/// Each knot vector has four more entries than its control count, with
/// exactly four zeros and four ones at the ends. Interior knots must be
/// nondecreasing and have multiplicity at most three.
///
/// # Errors
///
/// Rejects malformed grids or knots, non-finite values, and extents or
/// control heights at or below the linear tolerance. Construction or
/// validation failure leaves the original topology intact.
pub fn make_height_field(
    topo: &mut Topology,
    size: [f64; 2],
    knots_u: &[f64],
    knots_v: &[f64],
    heights: &[Vec<f64>],
) -> Result<SolidId, OperationsError> {
    let nu = heights.len();
    let nv = heights.first().map_or(0, Vec::len);
    if nu < 4 || nv < 4 || heights.iter().any(|row| row.len() != nv) {
        return Err(OperationsError::InvalidInput {
            reason: "height field requires a rectangular grid of at least 4 by 4 controls".into(),
        });
    }
    if size
        .iter()
        .chain(heights.iter().flatten())
        .any(|&x| !x.is_finite() || x <= Tolerance::new().linear)
    {
        return Err(OperationsError::InvalidInput {
            reason: "height field extents and heights must be finite and exceed linear tolerance"
                .into(),
        });
    }
    let xs = coordinates(knots_u, nu, size[0], "u")?;
    let ys = coordinates(knots_v, nv, size[1], "v")?;
    let points = heights
        .iter()
        .zip(xs)
        .map(|(row, x)| {
            row.iter()
                .zip(&ys)
                .map(|(&z, &y)| Point3::new(x, y, z))
                .collect()
        })
        .collect();
    let surface = NurbsSurface::new(
        3,
        3,
        knots_u.to_vec(),
        knots_v.to_vec(),
        points,
        vec![vec![1.0; nv]; nu],
    )?;
    run_transacted(topo, |t| build(t, size, surface))
}

fn coordinates(
    knots: &[f64],
    count: usize,
    extent: f64,
    axis: &str,
) -> Result<Vec<f64>, OperationsError> {
    // Clamping is structural. Even a small end-knot mismatch would change
    // which controls define the boundary. Four equal interior knots split it.
    if knots.len() != count + 4
        || !knots.starts_with(&[0.0; 4])
        || !knots.ends_with(&[1.0; 4])
        || knots[4..count].iter().any(|&k| !(k > 0.0 && k < 1.0))
        || knots.windows(2).any(|w| {
            let span = w[1] - w[0];
            span < 0.0 || (span > 0.0 && !span.recip().is_finite())
        })
        || knots[4..count].windows(4).any(|w| w[0] >= w[3])
    {
        return Err(OperationsError::InvalidInput {
            reason: format!("invalid clamped cubic height field knots on {axis}"),
        });
    }
    // The Greville abscissae reproduce the identity on every knot span.
    let coords: Vec<_> = knots[1..count + 3]
        .windows(3)
        .map(|w| ((w[0] + w[1] + w[2]) / 3.0) * extent)
        .collect();
    if coords.windows(2).any(|w| w[0] >= w[1]) {
        return Err(OperationsError::InvalidInput {
            reason: format!("height field control coordinates collapse on {axis}"),
        });
    }
    Ok(coords)
}

fn build(
    topo: &mut Topology,
    [width, depth]: [f64; 2],
    surface: NurbsSurface,
) -> Result<SolidId, OperationsError> {
    let net = surface.control_points();
    let u = net.len() - 1;
    let v = net[0].len() - 1;
    let corners = [net[0][0], net[u][0], net[u][v], net[0][v]];
    let tol = Tolerance::new().linear;
    let base = corners.map(|p| topo.add_vertex(Vertex::new(Point3::new(p.x(), p.y(), 0.0), tol)));
    let roof = corners.map(|p| topo.add_vertex(Vertex::new(p, tol)));
    let indices = [0, 1, 2, 3];
    let bottom =
        indices.map(|i| topo.add_edge(Edge::new(base[i], base[(i + 1) % 4], EdgeCurve::Line)));
    let vertical = indices.map(|i| topo.add_edge(Edge::new(base[i], roof[i], EdgeCurve::Line)));

    // Walk CCW but keep each spline in increasing parameter order. This
    // avoids reflecting nonuniform knots for the back and left edges.
    let column = |j: usize| net.iter().map(|row| row[j]).collect::<Vec<_>>();
    let rims = [column(0), net[u].clone(), column(v), net[0].clone()];
    let mut top = Vec::with_capacity(4);
    for (i, points) in rims.into_iter().enumerate() {
        let knots = if i % 2 == 0 {
            surface.knots_u()
        } else {
            surface.knots_v()
        };
        let weights = vec![1.0; points.len()];
        let curve = NurbsCurve::new(3, knots.to_vec(), points, weights)?;
        let next = (i + 1) % 4;
        let (a, b) = if i < 2 { (i, next) } else { (next, i) };
        let mut edge = Edge::new(roof[a], roof[b], EdgeCurve::NurbsCurve(curve));
        edge.set_trim(Some((0.0, 1.0)));
        top.push(OrientedEdge::new(topo.add_edge(edge), i < 2));
    }
    let wire = topo.add_wire(Wire::new(top.clone(), true)?);
    let lid = topo.add_face(Face::new(wire, vec![], FaceSurface::Nurbs(surface)));
    for (edge, (x, y, dx, dy)) in top.iter().zip([
        (0., 0., 1., 0.),
        (1., 0., 0., 1.),
        (0., 1., 1., 0.),
        (0., 0., 0., 1.),
    ]) {
        let line = Line2D::new(Point2::new(x, y), Vec2::new(dx, dy))?;
        set_trim(topo, lid, *edge, Curve2D::Line(line), 1.0)?;
    }

    let floor = plane(
        topo,
        indices.map(|i| OrientedEdge::new(bottom[3 - i], false)),
        Vec3::new(0., 0., -1.),
        0.,
    )?;
    let mut faces = vec![floor, lid];
    let walls = [
        (Vec3::new(0., -1., 0.), 0.),
        (Vec3::new(1., 0., 0.), width),
        (Vec3::new(0., 1., 0.), depth),
        (Vec3::new(-1., 0., 0.), 0.),
    ];
    for (i, (normal, d)) in walls.into_iter().enumerate() {
        let edges = [
            OrientedEdge::new(bottom[i], true),
            OrientedEdge::new(vertical[(i + 1) % 4], true),
            OrientedEdge::new(top[i].edge(), !top[i].is_forward()),
            OrientedEdge::new(vertical[i], false),
        ];
        faces.push(plane(topo, edges, normal, d)?);
    }
    let shell = topo.add_shell(Shell::new(faces)?);
    let solid = topo.add_solid(Solid::new(shell, vec![]));
    if !crate::validate::validate_solid(topo, solid)?.is_valid() {
        return Err(OperationsError::ExactOnlyUnattainable { cause: None });
    }
    Ok(solid)
}

fn plane(
    topo: &mut Topology,
    edges: [OrientedEdge; 4],
    normal: Vec3,
    d: f64,
) -> Result<FaceId, OperationsError> {
    let wire = topo.add_wire(Wire::new(edges.to_vec(), true)?);
    let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Plane { normal, d }));
    let frame = PlaneFrame::from_normal_and_point(
        normal,
        Point3::new(normal.x() * d, normal.y() * d, normal.z() * d),
    );
    for usage in edges {
        let edge = topo.edge(usage.edge())?;
        // Projection onto a plane is affine, so projecting the control
        // polygon preserves the entire curve and its parameter.
        let (curve, end) = if let EdgeCurve::NurbsCurve(c) = edge.curve() {
            let poles = c
                .control_points()
                .iter()
                .map(|&p| frame.project(p))
                .collect();
            let uv =
                NurbsCurve2D::new(c.degree(), c.knots().to_vec(), poles, c.weights().to_vec())?;
            (Curve2D::Nurbs(uv), 1.0)
        } else {
            let a = frame.project(topo.vertex(edge.start())?.point());
            let b = frame.project(topo.vertex(edge.end())?.point());
            let length = (b - a).length();
            if !length.is_finite() {
                return Err(OperationsError::ExactOnlyUnattainable { cause: None });
            }
            (Curve2D::Line(Line2D::new(a, b - a)?), length)
        };
        set_trim(topo, face, usage, curve, end)?;
    }
    Ok(face)
}

fn set_trim(
    topo: &mut Topology,
    face: FaceId,
    usage: OrientedEdge,
    curve: Curve2D,
    end: f64,
) -> Result<(), OperationsError> {
    let (a, b) = if usage.is_forward() {
        (0.0, end)
    } else {
        (end, 0.0)
    };
    topo.set_pcurve_oriented(
        usage.edge(),
        face,
        usage.is_forward(),
        PCurve::new(curve, a, b),
    )?;
    Ok(())
}
