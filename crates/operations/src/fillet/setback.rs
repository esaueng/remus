//! Tangent setback fillets on rectangular prisms. See docs/design/fillet-setback.md.

mod g2;
pub use g2::fillet_setback_g2;
mod patch;
#[cfg(test)]
mod tests;

use std::collections::{BTreeMap, BTreeSet};

use remus_check::validate::{ValidateOptions, validate_solid};
use remus_math::compact_sort::CompactSort;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::surfaces::CylindricalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::{face_edges, solid_edges, solid_faces, solid_vertices};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::validation::{validate_shell_closed, validate_shell_manifold};
use remus_topology::{EdgeId, SolidId, Topology};

use crate::OperationsError;
use crate::boolean::{
    BoundaryCurveOverride, FaceSpec, assembly::assemble_solid_mixed_with_shared_vertices,
};

fn unsupported(reason: &str) -> OperationsError {
    OperationsError::Unsupported {
        operation: "fillet_setback",
        reason: reason.into(),
    }
}

/// Round the selected edges, stopping each stripe `setback` from every
/// three-edge junction and joining those sections with a symmetric G1 patch.
///
/// Distances are in model units. With no such junction this is a regular
/// constant-radius fillet.
///
/// # Errors
///
/// Requires finite `setback > radius > 0` and a nonempty selection from
/// the given solid. With junctions, requires a rectangular prism with
/// separated trims. If the stored coordinates cannot resolve the analytic
/// trims at model tolerance, the build refuses and preserves all live topology.
pub fn fillet_setback(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
    setback: f64,
) -> Result<SolidId, OperationsError> {
    let (all, triple) = selection(topo, solid, edges, radius, setback)?;
    crate::blend_ops::preview_checks::transaction(topo, |topo| {
        if !triple {
            return Ok(crate::blend_ops::fillet_v2(topo, solid, edges, radius)?.solid);
        }
        let corners = prism(topo, solid, &all, edges)?;
        clearance(&corners, radius, setback)?;
        let mut model = Model::default();
        for corner in &corners {
            model.corner(corner, radius, setback)?;
        }
        model.assemble(topo, solid)
    })
}

fn selection(
    topo: &Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
    setback: f64,
) -> Result<(Vec<EdgeId>, bool), OperationsError> {
    if !radius.is_finite()
        || !setback.is_finite()
        || radius <= Tolerance::new().linear
        || setback <= radius
        || edges.is_empty()
    {
        return Err(OperationsError::InvalidInput {
            reason: "setback requires edges and finite setback > radius > 0".into(),
        });
    }
    let all = solid_edges(topo, solid)?;
    let mut ends = BTreeMap::<usize, BTreeSet<usize>>::new();
    for &id in edges {
        if !all.contains(&id) {
            return Err(OperationsError::InvalidInput {
                reason: "edge outside setback solid".into(),
            });
        }
        let edge = topo.edge(id)?;
        for v in [edge.start(), edge.end()] {
            ends.entry(v.index()).or_default().insert(id.index());
        }
    }
    Ok((all, ends.values().any(|ids| ids.len() >= 3)))
}

// The selected directions come first. planes[i] is opposite edge i,
// i.e. the support through this corner perpendicular to axes[i].
struct Corner {
    p: Point3,
    axes: [Vec3; 3],
    planes: [FaceId; 3],
    edges: [EdgeId; 3],
    count: usize,
}

fn prism(
    topo: &Topology,
    solid: SolidId,
    all: &[EdgeId],
    selected: &[EdgeId],
) -> Result<Vec<Corner>, OperationsError> {
    let tol = Tolerance::new();
    let vertices = solid_vertices(topo, solid)?;
    let faces = solid_faces(topo, solid)?;
    let refuse = || unsupported("setback junctions require a rectangular prism");
    if vertices.len() != 8
        || all.len() != 12
        || faces.len() != 6
        || !topo.solid(solid)?.inner_shells().is_empty()
    {
        return Err(refuse());
    }
    let mut walls = Vec::new();
    for id in faces {
        let face = topo.face(id)?;
        let normal = face.effective_plane_normal().ok_or_else(refuse)?;
        if !face.inner_wires().is_empty() || topo.wire(face.outer_wire())?.edges().len() != 4 {
            return Err(refuse());
        }
        walls.push((id, normal, face_edges(topo, id)?));
    }
    let mut corners = Vec::new();
    for vertex in vertices {
        let p = topo.vertex(vertex)?.point();
        let mut incident = Vec::new();
        for &id in all {
            let e = topo.edge(id)?;
            if !matches!(e.curve(), EdgeCurve::Line) {
                return Err(refuse());
            }
            let far = if e.start() == vertex {
                e.end()
            } else if e.end() == vertex {
                e.start()
            } else {
                continue;
            };
            incident.push((id, (topo.vertex(far)?.point() - p).normalize()?));
        }
        incident.compact_sort_by_key(|(id, _)| !selected.contains(id));
        let [(e0, x), (e1, y), (e2, z)] = incident[..] else {
            return Err(refuse());
        };
        let edges = [e0, e1, e2];
        let axes = [x, y, z];
        let plane = |i: usize| {
            let j = (i + 1) % 3;
            let k = (i + 2) % 3;
            walls
                .iter()
                .find(|(_, n, ids)| {
                    ids.contains(&edges[j])
                        && ids.contains(&edges[k])
                        && (*n + axes[i]).length() <= tol.angular
                        && axes[j].dot(axes[k]).abs() <= tol.angular
                })
                .map(|(id, _, _)| *id)
                .ok_or_else(refuse)
        };
        corners.push(Corner {
            p,
            axes,
            planes: [plane(0)?, plane(1)?, plane(2)?],
            edges,
            count: edges.iter().filter(|e| selected.contains(e)).count(),
        });
    }
    validate(topo, solid)?;
    Ok(corners)
}

fn clearance(corners: &[Corner], r: f64, s: f64) -> Result<(), OperationsError> {
    let tol = Tolerance::new().linear;
    // Disjoint end boxes, and unbroken positive-length rails. A lone
    // end has no axial trim. A two-edge ball and ledge occupy a radius cube.
    let extent = |c: &Corner, i: usize| match c.count {
        0 => 0.,
        1 if i == 0 => 0.,
        3 => s,
        _ => r,
    };
    for (index, c) in corners.iter().enumerate() {
        for other in &corners[..index] {
            let separated = (0..3).any(|i| {
                let delta = (other.p - c.p).dot(c.axes[i]).abs();
                let j = other
                    .axes
                    .iter()
                    .position(|axis| axis.dot(c.axes[i]).abs() > 0.5);
                j.is_some_and(|j| delta > extent(c, i) + extent(other, j) + tol)
            });
            if !separated {
                return Err(unsupported("overlapping setback trims"));
            }
        }
    }
    Ok(())
}

fn validate(topo: &Topology, solid: SolidId) -> Result<(), OperationsError> {
    let shell = topo.shell(topo.solid(solid)?.outer_shell())?;
    validate_shell_manifold(shell, topo)?;
    validate_shell_closed(shell, topo)?;
    let report = validate_solid(topo, solid, &ValidateOptions::default())?;
    if !report.is_valid() {
        return Err(OperationsError::PostconditionFailed {
            operation: "fillet_setback",
            error_count: report.error_count(),
            summary: report
                .issues
                .iter()
                .take(3)
                .map(|i| i.description.as_str())
                .collect::<Vec<_>>()
                .join("; "),
        });
    }
    Ok(())
}

#[derive(Default)]
struct Model {
    expected_vertices: usize,
    faces: Vec<FaceSpec>,
    curves: Vec<BoundaryCurveOverride>,
    walls: BTreeMap<usize, Vec<Point3>>,
    stripes: BTreeMap<usize, Stripe>,
}

struct Stripe {
    cylinder: CylindricalSurface,
    start: Vec<Point3>,
    end: Vec<Point3>,
}

impl Model {
    fn corner(&mut self, c: &Corner, r: f64, s: f64) -> Result<(), OperationsError> {
        let [x, y, z] = c.axes;
        let p = c.p;
        let mut rails: [Vec<Point3>; 3] = Default::default();
        let mut walls: [Vec<Point3>; 3] = Default::default();
        match c.count {
            0 => walls = [vec![p], vec![p], vec![p]],
            1 => {
                let a = p + y * r;
                let b = p + z * r;
                rails[0] = vec![a, b];
                walls = [vec![a, b], vec![b], vec![a]];
            }
            2 => {
                // Stop both stripes at the ordinary tangent ball. The
                // unselected edge resumes at the tip of its planar ledge.
                let tip = p + z * r;
                let near_x = tip + x * r;
                let near_y = tip + y * r;
                let far = p + (x + y) * r;
                let center = tip + (x + y) * r;
                let corner = super::rolling_ball::build_two_edge_corner_exact(
                    tip,
                    near_x,
                    far,
                    near_y,
                    center,
                    r,
                    false,
                    Tolerance::new(),
                )
                .ok_or_else(|| unsupported("unresolved two-edge corner ball"))?;
                self.faces.extend(corner);
                rails[0] = vec![near_x, far];
                rails[1] = vec![near_y, far];
                walls = [vec![tip, near_y], vec![tip, near_x], vec![far]];
            }
            _ => self.patch(c, r, s, &mut rails, &mut walls)?,
        }
        // Disjoint end boxes contribute a sharp vertex, a pair of
        // contacts, three contacts and a ledge tip, or ten patch vertices.
        self.expected_vertices += [1, 2, 4, 10][c.count];
        for (i, points) in walls.into_iter().enumerate() {
            self.walls
                .entry(c.planes[i].index())
                .or_default()
                .extend(points);
        }
        for (i, points) in rails.into_iter().take(c.count).enumerate() {
            let key = c.edges[i].index();
            if let Some(stripe) = self.stripes.get_mut(&key) {
                stripe.end = points;
            } else {
                let radial = c.axes[(i + 1) % 3] + c.axes[(i + 2) % 3];
                // Put the periodic seam on the opposite side of the axis.
                let cylinder =
                    CylindricalSurface::with_ref_dir(p + radial * r, c.axes[i], r, radial)?;
                self.stripes.insert(
                    key,
                    Stripe {
                        cylinder,
                        start: points,
                        end: vec![],
                    },
                );
            }
        }
        Ok(())
    }

    fn patch(
        &mut self,
        c: &Corner,
        r: f64,
        s: f64,
        rails: &mut [Vec<Point3>; 3],
        walls: &mut [Vec<Point3>; 3],
    ) -> Result<(), OperationsError> {
        let charts = patch::charts().into_iter().map(|chart| {
            let surface = chart.surface(c.p, c.axes, r, s)?;
            Ok((surface, chart.sides))
        });
        // Six flat/round junctions and four intermediate arc vertices.
        self.add_patch(c, charts, 10, rails, walls)
    }

    fn add_patch(
        &mut self,
        c: &Corner,
        charts: impl IntoIterator<Item = Result<(NurbsSurface, [patch::Side; 4]), OperationsError>>,
        expected: usize,
        rails: &mut [Vec<Point3>; 3],
        walls: &mut [Vec<Point3>; 3],
    ) -> Result<(), OperationsError> {
        use patch::Side;
        let tol = Tolerance::new().linear;
        let mut shared = Vec::<Point3>::new();
        for chart in charts {
            let (surface, sides) = chart?;
            let net = surface.control_points();
            let u = surface.degree_u();
            let v = surface.degree_v();
            let vertices = [net[0][0], net[u][0], net[u][v], net[0][v]].map(|p| {
                if let Some(&q) = shared.iter().find(|&&q| (p - q).length() <= tol) {
                    return q;
                }
                shared.push(p);
                p
            });
            for (i, side) in sides.into_iter().enumerate() {
                let (j, k) = [(0, 3), (0, 1), (1, 2), (3, 2)][i];
                let (start, end) = (vertices[j], vertices[k]);
                match side {
                    Side::Round(axis) => {
                        // The stripe publishes the exact section.
                        for p in [start, end] {
                            if !rails[axis].contains(&p) {
                                rails[axis].push(p);
                            }
                        }
                        continue;
                    }
                    Side::Flat(axis) => {
                        for p in [start, end] {
                            if !walls[axis].contains(&p) {
                                walls[axis].push(p);
                            }
                        }
                    }
                    Side::Inside => {
                        if self.curves.iter().any(|e| {
                            (e.start == start && e.end == end) || (e.start == end && e.end == start)
                        }) {
                            continue;
                        }
                    }
                }
                self.curves.push(BoundaryCurveOverride {
                    start,
                    end,
                    curve: EdgeCurve::NurbsCurve(boundary(&surface, i)?),
                    trim: (0., 1.),
                });
            }
            let reversed = surface
                .normal(0.5, 0.5)?
                .dot(c.axes[0] + c.axes[1] + c.axes[2])
                > 0.;
            self.faces.push(FaceSpec::Surface {
                vertices: vertices.to_vec(),
                surface: FaceSurface::Nurbs(surface),
                reversed,
                inner_wires: vec![],
            });
        }
        if shared.len() != expected {
            return Err(unsupported(
                "setback patch vertices unresolved at model tolerance",
            ));
        }
        Ok(())
    }

    fn assemble(mut self, topo: &mut Topology, solid: SolidId) -> Result<SolidId, OperationsError> {
        for id in solid_faces(topo, solid)? {
            let normal = topo
                .face(id)?
                .effective_plane_normal()
                .ok_or_else(|| unsupported("nonplanar wall"))?;
            let mut vertices = self
                .walls
                .remove(&id.index())
                .ok_or_else(|| unsupported("missing setback wall"))?;
            // A convex support's boundary winds about its vertex average.
            let base = vertices[0];
            let sum = vertices
                .iter()
                .fold(Vec3::new(0., 0., 0.), |sum, &p| sum + (p - base));
            let center = base + sum * (vertices.len() as f64).recip();
            let x = (base - center).normalize()?;
            let y = normal.cross(x);
            let angle = |p: Point3| (p - center).dot(y).atan2((p - center).dot(x));
            vertices.compact_sort_by(|&a, &b| angle(a).total_cmp(&angle(b)));
            self.faces.push(FaceSpec::Planar {
                vertices,
                normal,
                d: crate::dot_normal_point(normal, base),
                inner_wires: vec![],
            });
        }
        for Stripe {
            cylinder,
            mut start,
            mut end,
        } in self.stripes.into_values()
        {
            let order = |a: &Point3, b: &Point3| {
                cylinder
                    .project_point(*a)
                    .0
                    .total_cmp(&cylinder.project_point(*b).0)
            };
            start.compact_sort_by(order);
            end.compact_sort_by(order);
            start.extend(end.into_iter().rev());
            self.faces.push(FaceSpec::CylindricalFace {
                vertices: start,
                cylinder,
                reversed: false,
                inner_wires: vec![],
            });
        }
        let result = assemble_solid_mixed_with_shared_vertices(
            topo,
            &self.faces,
            &self.curves,
            Tolerance::new(),
        )?;
        if result.faces_by_spec.iter().any(Option::is_none)
            || solid_vertices(topo, result.solid)?.len() != self.expected_vertices
        {
            return Err(unsupported("incomplete setback assembly"));
        }
        validate(topo, result.solid)?;
        Ok(result.solid)
    }
}

fn boundary(surface: &NurbsSurface, side: usize) -> Result<NurbsCurve, OperationsError> {
    let (degree, knots) = if side.is_multiple_of(2) {
        (surface.degree_v(), surface.knots_v())
    } else {
        (surface.degree_u(), surface.knots_u())
    };
    let (points, weights) = (0..=degree)
        .map(|t| {
            let (i, j) = match side {
                0 => (0, t),
                1 => (t, 0),
                2 => (surface.degree_u(), t),
                _ => (t, surface.degree_v()),
            };
            (surface.control_points()[i][j], surface.weights()[i][j])
        })
        .unzip();
    Ok(NurbsCurve::new(degree, knots.to_vec(), points, weights)?)
}
