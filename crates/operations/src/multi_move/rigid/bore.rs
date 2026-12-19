//! A through bore may be split into patches at longitudinal seams.

use std::collections::BTreeSet;

use remus_math::mat::Mat4;
use remus_math::surfaces::CylindricalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::face_edges;
use remus_topology::face::{FaceId, FaceSurface};

use super::{clear_plane_trims, translation, unsupported};
use crate::OperationsError;

#[derive(Default)]
struct Bore {
    walls: Vec<FaceId>,
    edges: BTreeSet<EdgeId>,
    rims: BTreeSet<EdgeId>,
    caps: Vec<(FaceId, Point3, Vec3)>,
    sides: Vec<(Vec3, Point3)>,
}

impl Bore {
    fn read(
        topo: &Topology,
        all: &[FaceId],
        cyl: &CylindricalSurface,
    ) -> Result<Self, OperationsError> {
        let mut bore = Self::default();
        let tol = Tolerance::new();
        for &id in all {
            let face = topo.face(id)?;
            if let FaceSurface::Cylinder(other) = face.surface() {
                if !face.is_reversed()
                    || !face.inner_wires().is_empty()
                    || other.axis().cross(cyl.axis()).length() > tol.angular
                    || (other.origin() - cyl.origin()).cross(cyl.axis()).length() > tol.linear
                    || (other.radius() - cyl.radius()).abs() > tol.linear
                {
                    return Err(unsupported("expected only patches of one cylindrical bore"));
                }
                bore.walls.push(id);
                bore.edges.extend(face_edges(topo, id)?);
                continue;
            }
            let Some(n) = face.effective_plane_normal() else {
                return Err(unsupported("a bore requires planar stock"));
            };
            let outer = topo.wire(face.outer_wire())?.edges();
            for oe in outer {
                if !matches!(topo.edge(oe.edge())?.curve(), EdgeCurve::Line) {
                    return Err(unsupported("expected polygonal stock"));
                }
            }
            match face.inner_wires() {
                [] => {
                    let edge = outer
                        .first()
                        .ok_or_else(|| unsupported("empty stock boundary"))?;
                    bore.sides
                        .push((n, topo.vertex(topo.edge(edge.edge())?.start())?.point()));
                }
                &[rim] if n.cross(cyl.axis()).length() <= tol.angular => {
                    let mut center = None;
                    for oe in topo.wire(rim)?.edges() {
                        let EdgeCurve::Circle(c) = topo.edge(oe.edge())?.curve() else {
                            return Err(unsupported("a bore needs circular rims"));
                        };
                        if (c.radius() - cyl.radius()).abs() > tol.linear
                            || c.normal().cross(cyl.axis()).length() > tol.angular
                            || (c.center() - cyl.origin()).cross(cyl.axis()).length() > tol.linear
                            || !bore.rims.insert(oe.edge())
                        {
                            return Err(unsupported("unmatched bore rim"));
                        }
                        center = Some(c.center());
                    }
                    bore.caps
                        .push((id, center.ok_or_else(|| unsupported("empty rim"))?, n));
                }
                _ => return Err(unsupported("expected one bore normal to both caps")),
            }
        }
        Ok(bore)
    }

    fn check(
        &self,
        topo: &Topology,
        cyl: &CylindricalSurface,
        delta: Vec3,
    ) -> Result<(), OperationsError> {
        let tol = Tolerance::new();
        let &[(_, a, na), (_, b, nb)] = self.caps.as_slice() else {
            return Err(unsupported("a through bore needs two rims"));
        };
        if na.dot(nb) >= 0.0 || (a - b).dot(na) <= tol.linear || !self.rims.is_subset(&self.edges) {
            return Err(unsupported("the bore does not join opposite caps"));
        }
        for &id in self.edges.difference(&self.rims) {
            let edge = topo.edge(id)?;
            let span = topo.vertex(edge.end())?.point() - topo.vertex(edge.start())?.point();
            if !matches!(edge.curve(), EdgeCurve::Line)
                || span.cross(cyl.axis()).length() > tol.linear
            {
                return Err(unsupported("expected only axial seams between bore rims"));
            }
        }
        // The swept cylinder is the convex hull of these four disks.
        // Project a whole disk onto each stock normal, including sloped sides.
        for &(n, anchor) in &self.sides {
            let reach = cyl.radius() * n.cross(cyl.axis()).length();
            for center in [a, b, a + delta, b + delta] {
                let gap = (anchor - center).dot(n) - reach;
                if !gap.is_finite() || gap <= tol.linear {
                    return Err(unsupported("swept bore may reach a stock boundary"));
                }
            }
        }
        Ok(())
    }
}

pub(super) fn relocate(
    topo: &mut Topology,
    all: &[FaceId],
    selected: &[FaceId],
    m: &Mat4,
) -> Result<(), OperationsError> {
    let FaceSurface::Cylinder(cyl) = topo.face(selected[0])?.surface() else {
        return Err(unsupported("expected a cylindrical wall"));
    };
    let delta = translation(m);
    if delta.dot(cyl.axis()).abs() > Tolerance::new().linear {
        return Err(unsupported("expected a lateral translation"));
    }
    let bore = Bore::read(topo, all, cyl)?;
    if !selected.iter().all(|f| bore.walls.contains(f)) {
        return Err(unsupported("select the bore wall alone"));
    }
    bore.check(topo, cyl, delta)?;
    let mut vertices = BTreeSet::new();
    for &id in &bore.edges {
        let edge = topo.edge(id)?;
        vertices.extend([edge.start(), edge.end()]);
    }
    for id in vertices {
        let vertex = topo.vertex_mut(id)?;
        vertex.set_point(vertex.point() + delta);
    }
    crate::transform::transform_edges(topo, &bore.edges.into_iter().collect::<Vec<_>>(), m)?;
    for id in bore.walls {
        // A translation preserves the wall chart, including both seam uses.
        crate::transform::transform_face_surface(topo, id, m, &Mat4::identity())?;
    }
    for (cap, _, _) in bore.caps {
        clear_plane_trims(topo, cap)?;
    }
    Ok(())
}
