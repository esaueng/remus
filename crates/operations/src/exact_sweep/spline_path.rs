//! Adaptive normal-plane transport for smooth polynomial paths.

mod transport;

use super::{
    Loop, OperationsError, Rigid, invalid, profile_reach, read_profile_loop, to_vec,
    translational::winds_counter_clockwise,
};
use crate::validate::{InnerLoopNesting, validate_solid, wire_loop_nesting_report};
use remus_math::frame::Frame3;
use remus_math::nurbs::{NurbsCurve, NurbsSurface};
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire, WireId};
use transport::Transport;

fn unsupported(reason: &str) -> OperationsError {
    OperationsError::Unsupported {
        operation: "sweep_spline_path",
        reason: reason.into(),
    }
}

/// Carry an in-place planar face along an open spline by rotation-minimizing
/// transport, adding a total right-handed `twist` in radians uniformly in
/// arc length.
///
/// The profile must be in the normal plane at the start.
/// Supports lines and circular arcs on valid simple loops, including holes.
///
/// The path is a clamped polynomial cubic with simple internal knots, or a
/// single line or quadratic span. Its tangents must stay in a forward cone
/// about the chord. The section disk must clear every bend.
///
/// `accuracy` is a positive absolute fit target in model units. The sides
/// are approximate NURBS. A polynomial residual controls frame drift for
/// the numerically integrated twist rate. This excludes roundoff, input
/// vertex tolerances and quadrature error. See the spline path design note.
///
/// # Errors
/// Refuses invalid inputs, unqualified geometry, exhausted fit budgets and
/// invalid resulting shells. A refusal leaves the topology unchanged.
pub fn sweep_spline_path(
    topo: &mut Topology,
    profile: FaceId,
    path: &NurbsCurve,
    twist: f64,
    accuracy: f64,
) -> Result<SolidId, OperationsError> {
    if !twist.is_finite() || !accuracy.is_finite() || accuracy <= 0. {
        return Err(invalid(
            "spline sweep needs finite twist and positive finite accuracy",
        ));
    }
    let local = normalized(path)?;
    let initial = Frame3::from_normal(path.control_points()[0], local.tangent(0.)?)?;
    let loops = profile_loops(topo, profile, initial, accuracy)?;
    let radius = profile_reach(&loops, initial.origin);
    let scale = path
        .control_points()
        .iter()
        .map(|&p| to_vec(p).length())
        .fold(radius, f64::max);
    if !scale.is_finite()
        || !radius.is_finite()
        || radius <= Tolerance::new().linear
        || accuracy < scale * 512. * f64::EPSILON
    {
        return Err(unsupported(
            "unresolved profile size or fit accuracy at this placement",
        ));
    }
    let motion = Transport::new(&local, initial, radius, twist, accuracy)?;
    let poles: usize = loops
        .iter()
        .flat_map(|lp| &lp.pieces)
        .map(|p| p.nurbs.control_points().len())
        .sum();
    if motion.rows.len().saturating_mul(poles) > 1_000_000 {
        return Err(unsupported(
            "spline sweep exceeds the surface control point budget",
        ));
    }
    remus_topology::transaction::run_validated(
        topo,
        |topo| build(topo, &loops, &motion),
        |topo, &solid| {
            let report = validate_solid(topo, solid)?;
            if !report.is_valid() {
                return Err(unsupported(&format!(
                    "swept solid failed validation: {:?}",
                    report.issues
                )));
            }
            Ok(())
        },
    )
}

#[allow(clippy::float_cmp)] // Polynomial weights and clamping are structural.
fn normalized(path: &NurbsCurve) -> Result<NurbsCurve, OperationsError> {
    path.validate()?;
    let degree = path.degree();
    let count = path.control_points().len();
    let (a, b) = path.domain();
    let knots = path.knots();
    if !(1..=3).contains(&degree)
        || (degree < 3 && count != degree + 1)
        || count > 256
        || path.weights().iter().any(|&w| w != path.weights()[0])
        || knots[..degree].iter().any(|&k| k != a)
        || knots[count..].iter().any(|&k| k != b)
        || !(b > a && (b - a).is_finite())
    {
        return Err(unsupported(
            "expected a clamped polynomial cubic or single lower-degree span",
        ));
    }
    let unit: Vec<_> = knots.iter().map(|&k| (k - a) / (b - a)).collect();
    if unit[degree..=count].windows(2).any(|k| k[1] - k[0] < 1e-8) {
        return Err(unsupported(
            "path needs well-separated simple interior knots",
        ));
    }
    Ok(NurbsCurve::new(
        degree,
        unit,
        // Form the derivatives near the path instead of differencing
        // weighted world coordinates on a short knot interval.
        path.control_points()
            .iter()
            .map(|&p| super::to_point(p - path.control_points()[0]))
            .collect(),
        vec![1.; count],
    )?)
}

fn profile_loops(
    topo: &Topology,
    id: FaceId,
    start: Frame3,
    accuracy: f64,
) -> Result<Vec<Loop>, OperationsError> {
    let face = topo.face(id)?;
    let FaceSurface::Plane { normal, d } = *face.surface() else {
        return Err(invalid("expected a plane profile"));
    };
    let tol = Tolerance::new();
    // Side poles drop the axial component in the start frame. Bound
    // the separation this can create at either untouched section rim.
    // The transport residual has a separate quarter of the fit budget.
    let plane_budget = tol.linear.min(0.25 * accuracy);
    if !d.is_finite()
        || (normal.length() - 1.).abs() > tol.relative
        || normal.normalize()?.cross(start.z).length() > tol.angular
        || (to_vec(start.origin).dot(normal) - d).abs() > plane_budget
    {
        return Err(invalid("profile must lie in the start normal plane"));
    }
    let wires: Vec<_> = std::iter::once(face.outer_wire())
        .chain(face.inner_wires().iter().copied())
        .collect();
    let mut loops = Vec::new();
    for &wire_id in &wires {
        let wire = topo.wire(wire_id)?;
        let edges = wire.edges();
        if !wire.is_closed() || edges.is_empty() || edges.len() > 256 {
            return Err(invalid(
                "expected a closed profile wire within the edge budget",
            ));
        }
        for (i, oe) in edges.iter().enumerate() {
            let edge = topo.edge(oe.edge())?;
            let next = &edges[(i + 1) % edges.len()];
            if oe.oriented_end(edge) != next.oriented_start(topo.edge(next.edge())?) {
                return Err(invalid("disconnected profile boundary"));
            }
            let p = topo.vertex(edge.start())?.point();
            let q = topo.vertex(edge.end())?.point();
            if [p, q]
                .iter()
                .any(|&v| (v - start.origin).dot(start.z).abs() > plane_budget)
            {
                return Err(invalid("profile vertex leaves the start normal plane"));
            }
            if !edge.is_closed() && (p - q).length() <= tol.linear {
                return Err(invalid("unresolved profile edge"));
            }
            match edge.curve() {
                EdgeCurve::Line if !edge.is_closed() => {}
                EdgeCurve::Circle(circle)
                    if circle.normal().cross(start.z).length() <= tol.angular =>
                {
                    if let Some((lo, hi)) = edge.trim()
                        && (!(hi - lo).is_finite()
                            || (hi - lo).abs() > std::f64::consts::TAU + tol.angular
                            || (circle.evaluate(lo) - p).length() > tol.linear
                            || (circle.evaluate(hi) - q).length() > tol.linear)
                    {
                        return Err(invalid("invalid circular profile span"));
                    }
                }
                EdgeCurve::Line
                | EdgeCurve::Circle(_)
                | EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_) => {
                    return Err(unsupported("expected planar line and circle boundaries"));
                }
            }
        }
        if !remus_check::validate::check_wire_self_intersection(topo, wire_id, tol.linear)?
            .is_empty()
        {
            return Err(invalid("self-intersecting profile"));
        }
        let lp = read_profile_loop(topo, wire_id, loops.is_empty(), "spline sweep")?;
        for piece in &lp.pieces {
            if piece
                .nurbs
                .control_points()
                .iter()
                .any(|&p| (p - start.origin).dot(start.z).abs() > plane_budget)
            {
                return Err(invalid("profile boundary leaves the start normal plane"));
            }
        }
        loops.push(lp);
    }
    if wires.len() > 1 {
        let nesting = wire_loop_nesting_report(topo, &wires, start.z).nesting;
        if !matches!(nesting, InnerLoopNesting::Nested(depths)
            if depths[0] == 0 && depths[1..].iter().all(|&depth| depth == 1))
        {
            return Err(unsupported(
                "cannot establish separated holes within the outer profile",
            ));
        }
    }
    Ok(loops)
}

impl Transport {
    fn placement(&self) -> Rigid {
        let from = self.initial;
        let to = self.last;
        let columns = Rigid::IDENTITY
            .columns
            .map(|e| to.x * e.dot(from.x) + to.y * e.dot(from.y) + to.z * e.dot(from.z));
        let mut map = Rigid {
            columns,
            ..Rigid::IDENTITY
        };
        map.translation = to_vec(to.origin) - map.vec(to_vec(from.origin));
        map
    }

    fn poles(&self, p: Point3) -> Vec<Point3> {
        let r = p - self.initial.origin;
        let (x, y) = (r.dot(self.initial.x), r.dot(self.initial.y));
        self.rows
            .iter()
            .map(|row| row.origin + row.x * x + row.y * y)
            .collect()
    }

    fn surface(&self, curve: &NurbsCurve) -> Result<NurbsSurface, OperationsError> {
        Ok(NurbsSurface::new(
            curve.degree(),
            7,
            curve.knots().to_vec(),
            self.knots.clone(),
            curve
                .control_points()
                .iter()
                .map(|&p| self.poles(p))
                .collect(),
            curve
                .weights()
                .iter()
                .map(|&w| vec![w; self.rows.len()])
                .collect(),
        )?)
    }
}

fn build(
    topo: &mut Topology,
    loops: &[Loop],
    motion: &Transport,
) -> Result<SolidId, OperationsError> {
    let placement = motion.placement();
    let mut faces = Vec::new();
    let mut caps: [Vec<WireId>; 2] = [vec![], vec![]];
    for lp in loops {
        let forward = winds_counter_clockwise(lp, motion.initial.z) == lp.outer;
        let mut rails = Vec::new();
        let mut vertices = Vec::new();
        for &(p, tol) in &lp.points {
            let ids = [p, placement.point(p)].map(|point| topo.add_vertex(Vertex::new(point, tol)));
            let rail = NurbsCurve::new(
                7,
                motion.knots.clone(),
                motion.poles(p),
                vec![1.; motion.rows.len()],
            )?;
            let mut edge = Edge::new(ids[0], ids[1], EdgeCurve::NurbsCurve(rail));
            edge.set_trim(Some((0., 1.)));
            rails.push(topo.add_edge(edge));
            vertices.push(ids);
        }
        let mut rims = [vec![], vec![]];
        for (i, piece) in lp.pieces.iter().enumerate() {
            let (a, b) = lp.natural_ends(i);
            let curves = [piece.cap.clone(), placement.curve(&piece.cap)?];
            let mut side = Vec::new();
            for (k, curve) in curves.into_iter().enumerate() {
                let mut edge = Edge::new(vertices[a][k], vertices[b][k], curve);
                edge.set_trim(piece.trim);
                let id = topo.add_edge(edge);
                let along = (k == 1) == forward;
                rims[k].push(OrientedEdge::new(id, piece.forward == along));
                side.push(OrientedEdge::new(id, k == 0));
                side.push(OrientedEdge::new(rails[if k == 0 { b } else { a }], k == 0));
            }
            let wire = topo.add_wire(Wire::new(side, true)?);
            let mut face = Face::new(
                wire,
                vec![],
                FaceSurface::Nurbs(motion.surface(&piece.nurbs)?),
            );
            face.set_reversed(piece.forward != forward);
            faces.push(topo.add_face(face));
        }
        for (k, mut rim) in rims.into_iter().enumerate() {
            if (k == 1) != forward {
                rim.reverse();
            }
            caps[k].push(topo.add_wire(Wire::new(rim, true)?));
        }
    }
    for (k, frame) in [motion.initial, motion.last].into_iter().enumerate() {
        let normal = if k == 0 { -frame.z } else { frame.z };
        let plane = FaceSurface::Plane {
            normal,
            d: crate::dot_normal_point(normal, frame.origin),
        };
        faces.push(topo.add_face(Face::new(caps[k][0], caps[k][1..].to_vec(), plane)));
    }
    let shell = topo.add_shell(Shell::new(faces)?);
    Ok(topo.add_solid(Solid::new(shell, vec![])))
}

#[cfg(test)]
mod tests;
