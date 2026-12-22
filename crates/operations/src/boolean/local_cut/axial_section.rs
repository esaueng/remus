//! A full cylinder against a pocket sharing its wall over any angular span.
//!
//! Work in the open cylinder. A wall ruled parallel to the axis cannot
//! enter it unless a boundary edge does: follow the ruling to its end.
//! Once all projected edges miss the open disc, every transverse face
//! covers either the whole disc or none of it. Its winding about the axis
//! distinguishes the two. With just one such section, the face's outward
//! normal determines the material on *both* sides, including when the
//! section is an end cap. No inference from a shared arc alone is safe.

use super::{
    PlaneFrame, axial_plane_position, edge_clearance, encloses_origin, point_segment_distance,
};
use crate::boolean::{
    BooleanOp, qualified_convex_container, validate_boolean_result_with_tolerance,
    xform_from_canonical_z,
};
use remus_algo::classifier::AnalyticClassifier;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

struct Post {
    origin: Point3,
    axis: Vec3,
    radius: f64,
    lo: f64,
    hi: f64,
}

const ANGLE: f64 = 64.0 * f64::EPSILON;
const ZERO: Point3 = Point3::new(0.0, 0.0, 0.0);

impl Post {
    fn radial(&self, point: Point3) -> Vec3 {
        let offset = point - self.origin;
        offset - self.axis * offset.dot(self.axis)
    }

    fn clearance(&self, topo: &Topology, id: EdgeId, tol: Tolerance) -> Option<f64> {
        let edge = topo.edge(id).ok()?;
        let limit = tol.linear / (16.0 * ANGLE);
        if [edge.start(), edge.end()].into_iter().any(|v| {
            !topo
                .vertex(v)
                .is_ok_and(|v| (v.point() - ZERO).length() <= limit)
        }) {
            return None;
        }
        match edge.curve() {
            EdgeCurve::Line => {
                let project = |id| Some(ZERO + self.radial(topo.vertex(id).ok()?.point()));
                Some(point_segment_distance(
                    ZERO,
                    project(edge.start())?,
                    project(edge.end())?,
                ))
            }
            EdgeCurve::Circle(circle) if circle.normal().cross(self.axis).length() <= ANGLE => {
                let center = circle.center();
                if (center - ZERO).length() + circle.radius() > limit {
                    return None;
                }
                let foot = center - self.radial(center);
                let d = circle.normal().dot(center - ZERO);
                edge_clearance(topo, id, foot, circle.normal(), d, tol).ok()?
            }
            EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_)
            | EdgeCurve::NurbsCurve(_) => None,
        }
    }

    /// Axial split and whether the lower interval is inside the stock.
    fn section(&self, topo: &Topology, stock: SolidId, tol: Tolerance) -> Option<(f64, bool)> {
        let solid = topo.solid(stock).ok()?;
        if !solid.inner_shells().is_empty() {
            return None;
        }
        let shell = topo.shell(solid.outer_shell()).ok()?;
        // Admit arithmetic noise only, never a displacement on the scale
        // of the modelling tolerance.
        let round = (ANGLE * self.radius).min(tol.linear * 1e-4);
        let shares_wall = shell.faces().iter().any(|&fid| {
            topo.face(fid).is_ok_and(|f| {
                f.is_reversed()
                    && matches!(f.surface(), FaceSurface::Cylinder(c)
                    if (c.radius() - self.radius).abs() <= round
                        && self.radial(c.origin()).length() <= round)
            })
        });
        if !shares_wall {
            return None;
        }
        // Keep the effect of frame roundoff over the entire geometry
        // well below the modelling tolerance, including remote placements.
        let limit = tol.linear / (16.0 * ANGLE);
        if (self.origin - ZERO).length() + self.lo.abs().max(self.hi.abs()) + self.radius > limit {
            return None;
        }
        remus_topology::validation::validate_shell_closed(shell, topo).ok()?;
        let mut split = None;
        for &fid in shell.faces() {
            let face = topo.face(fid).ok()?;
            let plane = match *face.surface() {
                FaceSurface::Plane { normal, d } if self.axis.cross(normal).length() <= ANGLE => {
                    let s = axial_plane_position(self.origin, self.axis, normal, d)?;
                    Some((s, normal))
                }
                FaceSurface::Plane { normal, .. } if self.axis.dot(normal).abs() <= ANGLE => None,
                FaceSurface::Cylinder(ref c) if self.axis.cross(c.axis()).length() <= ANGLE => None,
                FaceSurface::Plane { .. }
                | FaceSurface::Cylinder(_)
                | FaceSurface::Cone(_)
                | FaceSurface::Torus(_)
                | FaceSurface::Sphere(_)
                | FaceSurface::Nurbs(_) => return None,
            };
            let mut covered = true;
            for (i, wid) in std::iter::once(face.outer_wire())
                .chain(face.inner_wires().iter().copied())
                .enumerate()
            {
                let wire = topo.wire(wid).ok()?;
                for oe in wire.edges() {
                    let distance = self.clearance(topo, oe.edge(), tol)?;
                    if !distance.is_finite() || distance < self.radius - round {
                        return None;
                    }
                }
                if let Some((s, normal)) = plane {
                    let reference = if normal.x().abs() < 0.9 {
                        Vec3::new(1., 0., 0.)
                    } else {
                        Vec3::new(0., 1., 0.)
                    };
                    let frame = PlaneFrame::new(normal, reference, self.origin + self.axis * s);
                    covered &=
                        encloses_origin(topo, wire, &frame, self.radius * 0.5).ok()?? == (i == 0);
                }
            }
            if let Some((s, normal)) = plane
                && covered
                && s >= self.lo - round
                && s <= self.hi + round
            {
                let lower_inside = (normal.dot(self.axis) > 0.) != face.is_reversed();
                if split.replace((s, lower_inside)).is_some() {
                    return None;
                }
            }
        }
        let (s, lower_inside) = split?;
        let at = if (s - self.lo).abs() <= round {
            self.lo
        } else if (s - self.hi).abs() <= round {
            self.hi
        } else if (s - self.lo).min(self.hi - s) > tol.linear {
            s
        } else {
            return None;
        };
        Some((at, lower_inside))
    }
}

pub(in crate::boolean) fn try_section(
    topo: &mut Topology,
    op: BooleanOp,
    [a, b]: [SolidId; 2],
    classifiers: [Option<&AnalyticClassifier>; 2],
    tol: Tolerance,
) -> Result<Option<SolidId>, crate::OperationsError> {
    let (post, stock, c) = match classifiers {
        [Some(c), None] => (a, b, c),
        [None, Some(c)] => (b, a, c),
        _ => return Ok(None),
    };
    let AnalyticClassifier::Cylinder {
        origin,
        axis,
        radius,
        z_min,
        z_max,
    } = *c
    else {
        return Ok(None);
    };
    let p = Post {
        origin,
        axis,
        radius,
        lo: z_min,
        hi: z_max,
    };
    let Some((s, lower_inside)) = p.section(topo, stock, tol) else {
        return Ok(None);
    };
    if !qualified_convex_container(topo, post, c) {
        return Ok(None);
    }
    let (inside, outside) = if lower_inside {
        ((z_min, s), (s, z_max))
    } else {
        ((s, z_max), (z_min, s))
    };
    let (lo, hi) = match op {
        BooleanOp::Intersect => inside,
        BooleanOp::Cut if a == post => outside,
        BooleanOp::Cut if inside.1 <= inside.0 => {
            return Ok(Some(crate::copy::copy_solid(topo, stock)?));
        }
        BooleanOp::Fuse if outside.1 <= outside.0 => {
            return Ok(Some(crate::copy::copy_solid(topo, stock)?));
        }
        BooleanOp::Fuse | BooleanOp::Cut => return Ok(None),
    };
    if hi <= lo {
        // Match the containment path: an empty Cut reports EmptyResult,
        // an empty Intersect returns the explicit empty solid.
        if op == BooleanOp::Cut {
            return Err(crate::OperationsError::EmptyResult {
                reason: "Cut with cylinder fully contained in tool".into(),
            });
        }
        return Ok(Some(topo.add_empty_solid()));
    }
    if lo <= z_min && hi >= z_max {
        return Ok(Some(crate::copy::copy_solid(topo, post)?));
    }
    if (hi - lo).min(radius) <= tol.linear.max(Tolerance::new().linear) {
        return Ok(None);
    }
    let result = crate::primitives::make_cylinder(topo, radius, hi - lo)?;
    crate::transform::transform_solid(
        topo,
        result,
        &xform_from_canonical_z(origin + axis * lo, axis),
    )?;
    validate_boolean_result_with_tolerance(topo, result, tol)?;
    Ok(Some(result))
}
