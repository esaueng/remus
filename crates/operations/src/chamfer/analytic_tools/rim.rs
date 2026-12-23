//! A straight bevel around a planar opening or foot. Its end walls continue
//! past the old rim. A square-ended prism both splits a flat wall into
//! coplanar pieces (stopping the next blend) and cuts past a rounded one.
//! Instead extend each end wall to its section by the bevel plane.
//! Tier: native. Both ends must be trivalent, with a straight rail on
//! the cap and a perpendicular wall or quarter round at the end.

use super::{BlendEngine, BlendFaceOrigins, BlendResult, OperationsError, edge_material_frames_at};
use crate::chamfer::unsupported;
use remus_math::{
    aabb::Aabb3,
    curves::Ellipse3D,
    tolerance::Tolerance,
    vec::{Point3, Vec3},
};
use remus_topology::{
    Topology,
    adjacency::AdjacencyIndex,
    edge::{Edge, EdgeCurve, EdgeId},
    explorer::{face_edges, face_wires, solid_faces},
    face::{Face, FaceId, FaceSurface},
    shell::Shell,
    solid::SolidId,
    vertex::{Vertex, VertexId},
    wire::{OrientedEdge, Wire},
};

struct Rim {
    edge: EdgeId,
    cap: FaceId,
    wall: FaceId,
    across: Vec3,
    down: Vec3,
    distance: f64,
}

struct End {
    face: FaceId,
    vertex: VertexId,
    rail: EdgeId,
    side: EdgeId,
    contact: Point3,
    section: EdgeCurve,
    angle: Option<f64>,
    side_trim: Option<(f64, f64)>,
}

impl Rim {
    fn end(
        &self,
        t: &Topology,
        adj: &AdjacencyIndex,
        v: VertexId,
        along: Vec3,
    ) -> Result<Option<End>, OperationsError> {
        let tol = Tolerance::new();
        let p = t.vertex(v)?.point();
        let mut rail = None;
        let mut side = None;
        for (id, pair) in adj.edge_faces_iter() {
            if id == self.edge {
                continue;
            }
            let e = t.edge(id)?;
            if e.start() != v && e.end() != v {
                continue;
            }
            let [a, b] = pair else { return Ok(None) };
            let other = if e.start() == v { e.end() } else { e.start() };
            let span = t.vertex(other)?.point() - p;
            if pair.contains(&self.cap)
                && rail.is_none()
                && matches!(e.curve(), EdgeCurve::Line)
                && (span.normalize()? + self.across).length() <= tol.angular
            {
                rail = Some((id, if *a == self.cap { *b } else { *a }));
            } else if pair.contains(&self.wall) && side.is_none() {
                side = Some((id, if *a == self.wall { *b } else { *a }, span));
            } else {
                return Ok(None);
            }
        }
        let (Some((rail, face)), Some((side, other, span))) = (rail, side) else {
            return Ok(None);
        };
        if face != other || face == self.cap || face == self.wall {
            return Ok(None);
        }
        let d = self.distance;
        let edge = t.edge(side)?;
        let mut end = End {
            face,
            vertex: v,
            rail,
            side,
            contact: p + self.down * d,
            section: EdgeCurve::Line,
            angle: None,
            side_trim: None,
        };
        match (t.face(face)?.surface(), edge.curve()) {
            (FaceSurface::Plane { normal, .. }, EdgeCurve::Line)
                if normal.cross(along).length() <= tol.angular
                    && (span.normalize()? - self.down).length() <= tol.angular =>
            {
                if span.length() <= d + tol.linear {
                    return Err(unsupported("chamfer consumes the rim wall"));
                }
            }
            (FaceSurface::Cylinder(cyl), EdgeCurve::Circle(circle)) => {
                let r = cyl.radius();
                let centre = p + self.down * r;
                let (a, b) = crate::authoritative_edge_domain(edge, "chamfer rim")?;
                if cyl.axis().cross(self.across).length() > tol.angular
                    || circle.normal().cross(self.across).length() > tol.angular
                    || (circle.radius() - r).abs() > tol.linear
                    || (circle.center() - centre).length() > tol.linear
                    || (centre - cyl.origin()).cross(cyl.axis()).length() > tol.linear
                    || ((b - a).abs() - std::f64::consts::FRAC_PI_2).abs() > tol.angular
                    || (span - (self.down + along) * r).length() > tol.linear
                {
                    return Ok(None);
                }
                if r <= d + tol.linear {
                    return Err(unsupported("chamfer reaches the end of the adjacent round"));
                }
                // At depth z the cylinder reaches sqrt(z(2r-z)) along the
                // rim. The bevel x+z=d lifts that arc to an ellipse with
                // major radius sqrt(2)r along x-z.
                let reach = (d * (2. * r - d)).sqrt();
                let theta = reach.atan2(r - d);
                let major = self.across - self.down;
                let ellipse = Ellipse3D::new_with_ref(
                    centre + self.across * (d - r),
                    major.cross(along),
                    std::f64::consts::SQRT_2 * r,
                    r,
                    major,
                )?;
                end.contact = end.contact + along * reach;
                let delta = (b - a).signum() * theta;
                let (trim, at) = if edge.start() == v {
                    ((a + delta, b), a + delta)
                } else {
                    ((a, b - delta), b - delta)
                };
                if (circle.evaluate(at) - end.contact).length() > tol.linear
                    || (ellipse.evaluate(theta) - end.contact).length() > tol.linear
                    || (ellipse.evaluate(0.) - (p + self.across * d)).length() > tol.linear
                {
                    return Err(unsupported("unresolved chamfer section on a round"));
                }
                end.side_trim = Some(trim);
                end.angle = Some(theta);
                end.section = EdgeCurve::Ellipse(ellipse);
            }
            (
                FaceSurface::Plane { .. }
                | FaceSurface::Cylinder(_)
                | FaceSurface::Nurbs(_)
                | FaceSurface::Cone(_)
                | FaceSurface::Sphere(_)
                | FaceSurface::Torus(_),
                _,
            ) => return Ok(None),
        }
        Ok(Some(end))
    }

    fn clear(
        &self,
        t: &Topology,
        adj: &AdjacencyIndex,
        faces: &[FaceId],
        start: &End,
        finish: &End,
    ) -> Result<bool, OperationsError> {
        let tol = Tolerance::new();
        let d = self.distance;
        let p = t.vertex(start.vertex)?.point();
        let q = t.vertex(finish.vertex)?.point();
        // The chip fits inside the triangular prism on the two rails.
        // Prove clearance against the other faces (their planes first, so
        // a rigid rotation does not introduce spurious box overlaps).
        let prism = [p, q].map(|v| [v, v + self.across * d, v + self.down * d]);
        let corners = || prism.iter().flatten().copied();
        let bounds = Aabb3::from_points(corners()).expanded(tol.linear);
        let local = [self.cap, self.wall, start.face, finish.face];
        for &face in faces {
            if local.contains(&face) {
                continue;
            }
            if let FaceSurface::Plane { normal, d } = t.face(face)?.surface() {
                let height = |p| crate::dot_normal_point(*normal, p) - d;
                if corners().all(|p| height(p) > tol.linear)
                    || corners().all(|p| height(p) < -tol.linear)
                {
                    continue;
                }
            }
            if crate::measure::conservative_face_set_bounding_box(t, &[face])?.intersects(bounds) {
                // The wall below a round lies in a plane that crosses the
                // prism, but its polygon starts beyond the setback.
                if t.face(face)?.surface().is_planar() && beyond_setback(t, face, p, self.down, d)?
                {
                    continue;
                }
                return Ok(false);
            }
        }
        // Boundaries incident to any face just excluded are clear too.
        for (id, pair) in adj.edge_faces_iter() {
            if [self.edge, start.rail, finish.rail, start.side, finish.side].contains(&id) {
                if !t.pcurves_for_edge(id).is_empty() {
                    return Ok(false);
                }
            } else if pair.iter().all(|f| local.contains(f)) {
                let bound = remus_check::distance::face_bounds::edge_span_bound(t, id)?;
                if !bound.is_prunable() || bound.aabb().intersects(bounds) {
                    return Ok(false);
                }
            }
        }

        Ok(true)
    }
}

fn beyond_setback(
    t: &Topology,
    face: FaceId,
    p: Point3,
    down: Vec3,
    d: f64,
) -> Result<bool, OperationsError> {
    for id in face_edges(t, face)? {
        let edge = t.edge(id)?;
        if !matches!(edge.curve(), EdgeCurve::Line) {
            return Ok(false);
        }
        for v in [edge.start(), edge.end()] {
            if (t.vertex(v)?.point() - p).dot(down) <= d + Tolerance::new().linear {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

pub(super) fn build(
    t: &mut Topology,
    solid: SolidId,
    edge: EdgeId,
    d: f64,
    adj: &AdjacencyIndex,
) -> Result<Option<BlendResult>, OperationsError> {
    let tol = Tolerance::new();
    let e = t.edge(edge)?;
    if !matches!(e.curve(), EdgeCurve::Line) || !t.solid(solid)?.inner_shells().is_empty() {
        return Ok(None);
    }
    let [a, b] = adj.faces_for_edge(edge) else {
        return Ok(None);
    };
    let mut cap = *a;
    let mut wall = *b;
    if !t.face(cap)?.surface().is_planar() || !t.face(wall)?.surface().is_planar() {
        return Ok(None);
    }
    let inner = |f| {
        t.face(f).is_ok_and(|face| {
            face.inner_wires().iter().any(|&w| {
                t.wire(w)
                    .is_ok_and(|w| w.edges().iter().any(|oe| oe.edge() == edge))
            })
        })
    };
    if inner(wall) {
        std::mem::swap(&mut cap, &mut wall);
    }
    if !inner(cap) || inner(wall) {
        return Ok(None);
    }
    let Some(frame) = edge_material_frames_at(t, edge, cap, wall)? else {
        return Ok(None);
    };
    if frame.concave().is_none() || frame.outward1.dot(frame.outward2).abs() > tol.angular {
        return Ok(None);
    }
    let rim = Rim {
        edge,
        cap,
        wall,
        across: frame.into1,
        down: frame.into2,
        distance: d,
    };
    let p = t.vertex(e.start())?.point();
    let q = t.vertex(e.end())?.point();
    let axis = (q - p).normalize()?;
    let Some(start) = rim.end(t, adj, e.start(), axis)? else {
        return Ok(None);
    };
    let Some(finish) = rim.end(t, adj, e.end(), -axis)? else {
        return Ok(None);
    };
    if start.face == finish.face || (finish.contact - start.contact).dot(axis) <= tol.linear {
        return Err(unsupported("chamfer end sections overlap"));
    }
    let faces = solid_faces(t, solid)?;
    if !rim.clear(t, adj, &faces, &start, &finish)? {
        // A square cut cannot substitute for the section on a cylinder.
        if start.angle.is_some() || finish.angle.is_some() {
            return Err(unsupported(
                "cannot certify clearance for a rounded rim end",
            ));
        }
        return Ok(None);
    }
    let normal = (frame.outward1 + frame.outward2).normalize()?;
    let plane = FaceSurface::Plane {
        normal,
        d: crate::dot_normal_point(normal, p + rim.across * d),
    };
    let copy = crate::copy::copy_solid_with_entity_map(t, solid)?;
    let (v0, c0) = start.install(t, &copy, &rim)?;
    let (v1, c1) = finish.install(t, &copy, &rim)?;
    let top = copy.edge_map[&edge.index()];
    let lower = t.add_edge(Edge::new(v0, v1, EdgeCurve::Line));
    let wire = t.face(copy.face_map[&wall.index()])?.outer_wire();
    let mut uses = t.wire(wire)?.edges().to_vec();
    let oe = uses
        .iter_mut()
        .find(|oe| oe.edge() == top)
        .ok_or_else(|| unsupported("missing rim edge"))?;
    *oe = OrientedEdge::new(lower, oe.is_forward());
    t.replace_boundary_wire(wire, Wire::new(uses, true)?)?;
    let mut loop_edges = vec![
        OrientedEdge::new(top, true),
        OrientedEdge::new(c1, true),
        OrientedEdge::new(lower, false),
        OrientedEdge::new(c0, false),
    ];
    if axis.cross(rim.down - rim.across).dot(normal) < 0. {
        loop_edges.reverse();
        for oe in &mut loop_edges {
            *oe = OrientedEdge::new(oe.edge(), !oe.is_forward());
        }
    }
    let w = t.add_wire(Wire::new(loop_edges, true)?);
    let bevel = t.add_face(Face::new(w, vec![], plane));
    let shell = t.solid(copy.solid)?.outer_shell();
    let mut result = t.shell(shell)?.faces().to_vec();
    result.push(bevel);
    *t.shell_mut(shell)? = Shell::new(result)?;
    if !crate::validate::validate_solid(t, copy.solid)?.is_valid() {
        return Err(unsupported("invalid rim bevel"));
    }
    let history = BlendFaceOrigins {
        survived: faces
            .into_iter()
            .map(|f| (f, copy.face_map[&f.index()]))
            .collect(),
        created: vec![(bevel, vec![cap, wall])],
        ..Default::default()
    };
    Ok(Some(BlendResult {
        solid: copy.solid,
        succeeded: vec![edge],
        failed: vec![],
        is_partial: false,
        skipped: vec![],
        face_origins: Some(history),
        engine: BlendEngine::PlanarBevel,
    }))
}

impl End {
    // Move the old endpoint along the cap rail, split off a new vertex
    // on the wall side, and share the section with the bevel. Only the
    // copied shell changes. Every old face has one exact descendant.
    fn install(
        self,
        t: &mut Topology,
        copy: &crate::copy::CopiedSolidEntities,
        rim: &Rim,
    ) -> Result<(VertexId, EdgeId), OperationsError> {
        let top = copy.vertex_map[&self.vertex.index()];
        let v = t.vertex(top)?;
        let p = v.point() + rim.across * rim.distance;
        let lower = t.add_vertex(Vertex::new(self.contact, v.tolerance()));
        t.vertex_mut(top)?.set_point(p);
        let side = copy.edge_map[&self.side.index()];
        let e = t.edge_mut(side)?;
        if e.start() == top {
            e.set_start(lower);
        } else {
            e.set_end(lower);
        }
        e.set_trim(self.side_trim);
        let mut edge = Edge::new(top, lower, self.section);
        edge.set_trim(self.angle.map(|angle| (0., angle)));
        let bridge = t.add_edge(edge);
        for wire in face_wires(t, copy.face_map[&self.face.index()])? {
            let mut uses = t.wire(wire)?.edges().to_vec();
            for (i, oe) in uses.iter().enumerate() {
                let end = oe.oriented_end(t.edge(oe.edge())?);
                if end == top || end == lower {
                    uses.insert(i + 1, OrientedEdge::new(bridge, end == top));
                    t.replace_boundary_wire(wire, Wire::new(uses, true)?)?;
                    return Ok((lower, bridge));
                }
            }
        }
        Err(unsupported("missing rim end"))
    }
}
