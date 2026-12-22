//! Whether a boolean result's exact edges lie on the faces they bound.
//!
//! A face split along a section that was lost can still close up: its shell
//! is closed and manifold, its counts add up, and the strict checks pass,
//! while one of its edges was borrowed from a face that is missing. A drill
//! whose end cap reaches 0.018 into a bar's wall left the bar's wall bounded
//! by the drill's own rim, without the lens of the end cap between them, and
//! the cut came out 0.09 too large.
//!
//! Only lines, circles and ellipses are read: a boolean carries them over
//! exactly, so one that leaves the surface of a face it bounds was never its
//! boundary. A fitted section may stand off its faces by its fit. Bodies read
//! from a file may have such edges themselves, off by more than they state;
//! an edge of the result is held to twice what its operands' own stray by.

use remus_math::tolerance::Tolerance;
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

/// How many points of an edge are read.
const SAMPLES: u32 = 8;

/// Whether every line, circle and ellipse in the boundary of `result` keeps
/// to the surfaces of the faces it bounds, as its operands' edges do to
/// theirs: within ten linear tolerances past what the edge and its vertices
/// state. A result that cannot be read counts as keeping to them.
pub(super) fn edges_keep_to_their_faces(
    topo: &Topology,
    operands: &[SolidId],
    result: SolidId,
    tol: Tolerance,
) -> bool {
    let limit = 10.0 * tol.linear;
    let Ok(Some(off)) = farthest_off(topo, result, limit) else {
        return true;
    };
    let stray = operands
        .iter()
        .filter_map(|&operand| farthest_off(topo, operand, limit).ok().flatten())
        .fold(0.0, f64::max);
    if off <= 2.0 * stray {
        return true;
    }
    log::debug!("a boolean result bounds a face by an edge {off:.3e} off its surface");
    false
}

/// How far the edge farthest off the surface of a face it bounds is, where
/// that is more than `limit` past the tolerances it states.
fn farthest_off(
    topo: &Topology,
    solid: SolidId,
    limit: f64,
) -> Result<Option<f64>, crate::OperationsError> {
    let mut worst: Option<f64> = None;
    for face in solid_faces(topo, solid)? {
        let face = topo.face(face)?;
        if matches!(face.surface(), FaceSurface::Nurbs(_)) {
            continue;
        }
        for &wire in std::iter::once(&face.outer_wire()).chain(face.inner_wires()) {
            for oriented in topo.wire(wire)?.edges() {
                let edge = topo.edge(oriented.edge())?;
                if let Some(off) = distance_off(topo, edge, face.surface(), limit)? {
                    worst = Some(worst.map_or(off, |most| most.max(off)));
                }
            }
        }
    }
    Ok(worst)
}

/// How far `edge` leaves `surface` where that is more than it may.
fn distance_off(
    topo: &Topology,
    edge: &Edge,
    surface: &FaceSurface,
    limit: f64,
) -> Result<Option<f64>, crate::OperationsError> {
    if !matches!(
        edge.curve(),
        EdgeCurve::Line | EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_)
    ) {
        return Ok(None);
    }
    let (Ok((from, to)), start, end) = (
        edge.strict_domain(),
        topo.vertex(edge.start())?,
        topo.vertex(edge.end())?,
    ) else {
        return Ok(None);
    };
    let stated = edge
        .tolerance()
        .unwrap_or(0.0)
        .max(start.tolerance())
        .max(end.tolerance());
    let mut worst: Option<f64> = None;
    for i in 0..=SAMPLES {
        let t = (to - from).mul_add(f64::from(i) / f64::from(SAMPLES), from);
        let point = edge
            .curve()
            .evaluate_with_endpoints(t, start.point(), end.point());
        let Some(off) = distance_to_surface(surface, point) else {
            continue;
        };
        let reach = point.x().abs().max(point.y().abs()).max(point.z().abs());
        if off > 64.0f64.mul_add(f64::EPSILON * reach, limit + stated)
            && worst.is_none_or(|most| off > most)
        {
            worst = Some(off);
        }
    }
    Ok(worst)
}

/// The distance from `point` to the whole surface a face is cut from; `None`
/// for a surface with no closed form, or a point it has none for.
fn distance_to_surface(surface: &FaceSurface, point: Point3) -> Option<f64> {
    let off = match surface {
        FaceSurface::Plane { normal, d } => {
            let from_origin = point - Point3::new(0.0, 0.0, 0.0);
            (normal.dot(from_origin) - d).abs() / normal.length()
        }
        FaceSurface::Cylinder(s) => {
            let axis = s.axis();
            let from = point - s.origin();
            ((from - axis * from.dot(axis)).length() - s.radius()).abs()
        }
        FaceSurface::Cone(s) => {
            let axis = s.axis();
            let from = point - s.apex();
            let along = from.dot(axis);
            let out = (from - axis * along).length();
            // The nearer of the carrier's two nappes.
            let (sine, cosine) = s.half_angle().sin_cos();
            out.mul_add(sine, -(along.abs() * cosine)).abs()
        }
        FaceSurface::Sphere(s) => ((point - s.center()).length() - s.radius()).abs(),
        FaceSurface::Torus(s) => {
            let axis = s.z_axis();
            let from = point - s.center();
            let along = from.dot(axis);
            let out = (from - axis * along).length();
            ((out - s.major_radius()).hypot(along) - s.minor_radius()).abs()
        }
        FaceSurface::Nurbs(_) => return None,
    };
    off.is_finite().then_some(off)
}
