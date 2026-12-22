//! Construction history for certified disconnected cap operations.
//! Each retained piece is copied from its source. Nested cuts
//! contribute an annular wall bounded by two original discs.

use super::{
    BooleanOp, EdgeCurve, EdgeEvent, EntityEvolution, FaceId, FaceSurface, SolidId, Topology,
    VertexEvent, assembly, exact_only_refusal,
};
use crate::OperationsError;
use crate::copy::{CopiedSolidEntities, copy_solid_with_entity_map};
use remus_algo::{
    CapRelation,
    error::AlgoError,
    gfa::{BooleanRegion, CheckedSelection},
};
use remus_math::{
    compact_sort::CompactSort,
    tolerance::Tolerance,
    vec::{Point3, Vec3},
};
use remus_topology::{shell::Shell, solid::Solid};

pub(super) fn shell_solid(
    topo: &mut Topology,
    faces: Vec<FaceId>,
) -> Result<SolidId, OperationsError> {
    let shell = topo.add_shell(Shell::new(faces)?);
    Ok(topo.add_solid(Solid::new(shell, vec![])))
}

pub(super) fn copied(copy: CopiedSolidEntities) -> BooleanRegion {
    let mut evolution = EntityEvolution {
        faces: copy
            .face_map
            .into_iter()
            .map(|(from, to)| (to.index(), Some(from)))
            .collect(),
        edges: copy
            .edge_map
            .into_iter()
            .map(|(from, to)| (to.index(), EdgeEvent::Preserved(from)))
            .collect(),
        vertices: copy
            .vertex_map
            .into_iter()
            .map(|(from, to)| (to.index(), VertexEvent::Preserved(from)))
            .collect(),
    };
    evolution.faces.compact_sort_by_key(|e| e.0);
    evolution.edges.compact_sort_by_key(|e| e.0);
    evolution.vertices.compact_sort_by_key(|e| e.0);
    BooleanRegion {
        solid: copy.solid,
        evolution,
    }
}

/// A retained connected component and any tool caps nested in it.
struct Piece {
    source: SolidId,
    holes: Vec<SolidId>,
}

struct Component {
    solid: SolidId,
    inside: bool,
    holes: Vec<SolidId>,
}

pub(super) struct Plan {
    pieces: Vec<Piece>,
    contact: bool,
    uncertain: Vec<[SolidId; 2]>,
    caps: Vec<Cap>,
    operands: [Vec<SolidId>; 2],
    op: BooleanOp,
}

#[derive(Clone, Copy)]
struct Cap {
    center: Point3,
    radius: f64,
    rim: Point3,
    axis: Vec3,
    radial: Vec3,
    width: f64,
}

impl Cap {
    fn read(t: &Topology, s: SolidId, tol: Tolerance) -> Option<Self> {
        let (ball, c, axis) = remus_algo::cap_geometry(t, s, tol)?;
        Some(Self {
            center: ball.center(),
            radius: ball.radius(),
            axis,
            rim: c.center(),
            radial: c.u_axis(),
            width: c.radius(),
        })
    }

    fn volume(self) -> f64 {
        let h = self.radius - (self.rim - self.center).dot(self.axis);
        std::f64::consts::PI * h * h * (3. * self.radius - h) / 3.
    }

    // A linear functional on a bounded plane or cylinder reaches its
    // extremum on the boundary. Read complete circles, never just their
    // seam vertices. A sphere can reach its extremum inside a patch.
    fn clear(self, t: &Topology, s: SolidId, margin: f64) -> Option<bool> {
        if self.beyond(t, s, self.axis, margin).is_some() {
            return Some(true);
        }
        if (self.rim - self.center).dot(self.axis) <= margin {
            return None;
        }
        // A minor cap lies within the cylinder over its disc. A
        // supporting line of the disc can separate an extra even
        // when its nearest face is coplanar with the disc.
        for id in remus_topology::explorer::solid_edges(t, s).ok()? {
            let e = t.edge(id).ok()?;
            let p = match e.curve() {
                EdgeCurve::Circle(c) => c.center(),
                EdgeCurve::Line
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_) => t.vertex(e.start()).ok()?.point(),
            };
            let d = p - self.rim;
            let v = d - self.axis * d.dot(self.axis);
            if v.length() > margin
                && self
                    .beyond(t, s, -v.normalize().ok()?, margin + self.width)
                    .is_some()
            {
                return Some(true);
            }
        }
        None
    }

    fn beyond(self, t: &Topology, s: SolidId, axis: Vec3, margin: f64) -> Option<()> {
        let behind = |p: Point3, r: f64| (self.rim - p).dot(axis) > margin + r;
        for id in remus_topology::explorer::solid_faces(t, s).ok()? {
            match t.face(id).ok()?.surface() {
                FaceSurface::Sphere(ball) if behind(ball.center(), ball.radius()) => continue,
                FaceSurface::Plane { .. } | FaceSurface::Cylinder(_) => {}
                FaceSurface::Sphere(_)
                | FaceSurface::Cone(_)
                | FaceSurface::Torus(_)
                | FaceSurface::Nurbs(_) => return None,
            }
            for eid in remus_topology::explorer::face_edges(t, id).ok()? {
                let e = t.edge(eid).ok()?;
                match e.curve() {
                    EdgeCurve::Line
                        if [e.start(), e.end()]
                            .iter()
                            .all(|&v| t.vertex(v).is_ok_and(|v| behind(v.point(), 0.))) => {}
                    EdgeCurve::Circle(c)
                        if behind(c.center(), c.radius() * axis.cross(c.normal()).length()) => {}
                    EdgeCurve::Line
                    | EdgeCurve::Circle(_)
                    | EdgeCurve::Ellipse(_)
                    | EdgeCurve::NurbsCurve(_)
                    | EdgeCurve::Hyperbola(_)
                    | EdgeCurve::Parabola(_) => return None,
                }
            }
        }
        Some(())
    }
}

fn separated(t: &Topology, a: SolidId, b: SolidId, tol: Tolerance) -> bool {
    let (Ok(x), Ok(y)) = (
        remus_check::properties::bounding_box(t, a),
        remus_check::properties::bounding_box(t, b),
    ) else {
        return false;
    };
    let origin = Point3::new(0., 0., 0.);
    let round = [x.min, x.max, y.min, y.max]
        .into_iter()
        .map(|p| (p - origin).length())
        .fold(0., f64::max)
        * 64.
        * f64::EPSILON;
    let margin = tol.linear + round;
    !x.expanded(margin).intersects(y)
        || [(a, b), (b, a)].iter().any(|&(cap, other)| {
            Cap::read(t, cap, tol).and_then(|c| c.clear(t, other, margin)) == Some(true)
        })
}

/// The unit of containment is a connected component, not an operand.
/// A tool can remove one cap and have other parts anywhere else. Only
/// pairs with a proved relation may bypass the ordinary selector.
pub(super) fn partition(
    t: &mut Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    tol: Tolerance,
) -> Result<Option<Plan>, OperationsError> {
    if a == b || t.is_empty_solid(a) || t.is_empty_solid(b) {
        return Ok(None);
    }
    let pair = remus_algo::cap_relation(t, a, b, tol);
    if pair.is_none() {
        return Ok(None);
    }
    let [left, right] = [a, b].map(|s| assembly::face_components(t, s));
    if left.len() == 1
        && right.len() == 1
        && (pair != Some(CapRelation::Separate) || super::opposing_cap_planes(t, a, b, tol))
    {
        return Ok(None);
    }
    let mut split = |pieces: Vec<Vec<FaceId>>| {
        pieces
            .into_iter()
            .map(|faces| {
                Ok(Component {
                    solid: shell_solid(t, faces)?,
                    inside: false,
                    holes: Vec::new(),
                })
            })
            .collect::<Result<Vec<_>, OperationsError>>()
    };
    let (mut left, mut right) = (split(left)?, split(right)?);
    let mut contact = false;
    let mut uncertain = Vec::new();
    for x in &mut left {
        for y in &mut right {
            // A shared component contributes exactly once to a union
            // or intersection and cancels in a difference. The source
            // faces identify it even when the shell IDs are different.
            let faces = |s| {
                t.solid(s)
                    .and_then(|s| t.shell(s.outer_shell()))
                    .map(Shell::faces)
            };
            if faces(x.solid)? == faces(y.solid)? {
                x.inside = true;
                continue;
            }
            match remus_algo::cap_relation(t, x.solid, y.solid, tol) {
                Some(CapRelation::AInsideB) => {
                    x.inside = true;
                    y.holes.push(x.solid);
                }
                Some(CapRelation::BInsideA) => {
                    y.inside = true;
                    x.holes.push(y.solid);
                }
                Some(CapRelation::Separate) => {}
                None if separated(t, x.solid, y.solid, tol) => {}
                None | Some(CapRelation::UnresolvedContact) => {
                    // Incomplete information does not mean separation.
                    uncertain.push([x.solid, y.solid]);
                }
                Some(CapRelation::ExternalContact) => contact = true,
            }
        }
    }
    let operands = [&left, &right].map(|v| v.iter().map(|x| x.solid).collect::<Vec<_>>());
    let caps = operands
        .iter()
        .flatten()
        .filter_map(|&s| Cap::read(t, s, tol))
        .collect();
    let mut pieces = Vec::new();
    for (side, components) in [left, right].into_iter().enumerate() {
        for c in components {
            let keep = match op {
                BooleanOp::Fuse => !c.inside,
                BooleanOp::Intersect => c.inside,
                BooleanOp::Cut => side == 0 && !c.inside,
            };
            if keep {
                pieces.push(Piece {
                    source: c.solid,
                    holes: if op == BooleanOp::Cut {
                        c.holes
                    } else {
                        Vec::new()
                    },
                });
            }
        }
    }
    Ok(Some(Plan {
        pieces,
        contact,
        uncertain,
        caps,
        operands,
        op,
    }))
}

impl Plan {
    pub(super) fn build(
        &self,
        t: &mut Topology,
        tol: Tolerance,
        joined: Option<&remus_math::context::OperationContext>,
    ) -> Result<Option<Vec<BooleanRegion>>, OperationsError> {
        if !self.uncertain.is_empty() {
            return Ok(None);
        }
        // A point contact pinches a single joined solid. Separate
        // regions retain their own topology and undergo the ordinary
        // per-region validation and inter-region contact checks.
        if self.contact
            && self.op == BooleanOp::Fuse
            && let Some(context) = joined
        {
            if !context.allow_touching_results {
                return Err(super::tangent_contact_error(context));
            }
            remus_algo::gfa::TouchingResults::note_relaxed();
        }
        let mut regions = Vec::with_capacity(self.pieces.len());
        for piece in &self.pieces {
            let region = match piece.holes.as_slice() {
                [] => copied(copy_solid_with_entity_map(t, piece.source)?),
                [inner] => {
                    let Some(region) = collar(t, piece.source, *inner, tol)? else {
                        return Ok(None);
                    };
                    region
                }
                _ => return Ok(None),
            };
            if !crate::validate::validate_solid(t, region.solid)?.is_valid() {
                return Ok(None);
            }
            regions.push(region);
        }
        Ok(Some(regions))
    }

    pub(super) fn selection(
        &self,
        op: remus_algo::bop::BooleanOp,
        a: SolidId,
        b: SolidId,
    ) -> CheckedSelection<impl FnOnce(&Topology, &[SolidId]) -> Result<(), AlgoError> + '_> {
        CheckedSelection {
            op,
            a,
            b,
            check: |t: &Topology, solids: &[SolidId]| {
                self.verify(t, solids, Tolerance::default())
                    .map_err(|e| AlgoError::FaceSplitFailed(e.to_string()))
            },
        }
    }

    fn expected(&self, t: &Topology, tol: Tolerance) -> Option<(f64, f64)> {
        let mut mass = 0.;
        let mut scale = 0.;
        for p in &self.pieces {
            let v = Cap::read(t, p.source, tol).map(Cap::volume).or_else(|| {
                crate::measure::mass_properties(t, p.source)
                    .ok()
                    .map(|m| m.mass)
            })?;
            scale += v.abs();
            mass += v;
            for &s in &p.holes {
                mass -= Cap::read(t, s, tol)?.volume();
            }
        }
        Some((mass, scale))
    }

    // In a general selection every returned solid must validate. A
    // closed shell can still be on the wrong side of a complete circle.
    // Check a material witness on both sides of each rim and between
    // adjoining boundaries, independently of the selection algorithm.
    pub(super) fn verify(
        &self,
        t: &Topology,
        solids: &[SolidId],
        tol: Tolerance,
    ) -> Result<(), OperationsError> {
        let mut volume = Some(0.);
        for &s in solids {
            if t.is_empty_solid(s) {
                continue;
            }
            if !crate::validate::validate_solid(t, s)?.is_valid() {
                return Err(exact_only_refusal("invalid spherical cap assembly"));
            }
            volume = volume
                .zip(crate::measure::mass_properties(t, s).ok())
                .map(|(v, m)| v + m.mass);
        }
        if let (Some(volume), Some((want, scale))) = (volume, self.expected(t, tol)) {
            // Known nested or disjoint components fix the total. For an
            // unclassified pair the overlap is bounded by each component's
            // volume. Never assume an unclassified extra was copied whole.
            let mut overlap = 0.;
            for pair in &self.uncertain {
                let mut bound = f64::INFINITY;
                for &s in pair {
                    let mass = Cap::read(t, s, tol)
                        .map(Cap::volume)
                        .or_else(|| crate::measure::mass_properties(t, s).ok().map(|m| m.mass));
                    if let Some(v) = mass {
                        bound = bound.min(v.abs());
                    }
                    if let Ok(bb) = remus_check::properties::bounding_box(t, s) {
                        self.probe(t, solids, bb.min + (bb.max - bb.min) * 0.5, tol)?;
                    }
                }
                overlap += bound;
            }
            let difference = if self.op == BooleanOp::Intersect {
                volume - want
            } else {
                want - volume
            };
            let epsilon = 1e-7 * scale.max(volume.abs()).max(tol.linear.powi(3));
            if !volume.is_finite() || difference < -epsilon || difference > overlap + epsilon {
                return Err(exact_only_refusal(
                    "spherical cap assembly changed the expected volume",
                ));
            }
        }
        for &c in &self.caps {
            let depth = c.radius - (c.rim - c.center).dot(c.axis);
            let step = (depth.min(c.width) * 0.02).max(16. * tol.linear);
            self.probe(t, solids, c.rim + c.axis * (depth * 0.5), tol)?;
            let mut rays = vec![c.radial, -c.radial];
            for other in &self.caps {
                if (other.center - c.center).length() > tol.linear {
                    continue;
                }
                let tangent = other.axis - c.axis * c.axis.dot(other.axis);
                if tangent.length() > tol.angular {
                    let ray = tangent * (1. / tangent.length());
                    rays.push(ray);
                    let edge = c.rim + ray * c.width;
                    let back = c.axis - other.axis * other.axis.dot(c.axis);
                    if back.length() > tol.angular {
                        let opposite = other.rim + back * (other.width / back.length());
                        self.probe(t, solids, edge + (opposite - edge) * 0.5, tol)?;
                    }
                }
            }
            for ray in rays {
                let foot = c.rim + ray * (c.width * 0.8);
                for sign in [-1., 1.] {
                    self.probe(t, solids, foot + c.axis * (step * sign), tol)?;
                }
            }
        }
        Ok(())
    }

    fn probe(
        &self,
        t: &Topology,
        solids: &[SolidId],
        point: Point3,
        tol: Tolerance,
    ) -> Result<(), OperationsError> {
        use remus_check::classify::{PointClassification, classify_point};
        let contains = |ids: &[SolidId], input: bool| -> Option<bool> {
            for &s in ids {
                if t.is_empty_solid(s) {
                    continue;
                }
                if input && let Some(c) = Cap::read(t, s, tol) {
                    let margin =
                        (c.radius - (point - c.center).length()).min((point - c.rim).dot(c.axis));
                    if margin.abs() <= 4. * tol.linear {
                        return None;
                    }
                    if margin > 0. {
                        return Some(true);
                    }
                    continue;
                }
                match classify_point(
                    t,
                    s,
                    point,
                    &remus_check::classify::ClassifyOptions::default(),
                )
                .ok()?
                {
                    PointClassification::Inside => return Some(true),
                    PointClassification::Outside => {}
                    PointClassification::OnBoundary => return None,
                }
            }
            Some(false)
        };
        if let (Some(x), Some(y), Some(z)) = (
            contains(&self.operands[0], true),
            contains(&self.operands[1], true),
            contains(solids, false),
        ) {
            let expected = match self.op {
                BooleanOp::Cut => x && !y,
                BooleanOp::Fuse => x || y,
                BooleanOp::Intersect => x && y,
            };
            if z != expected {
                return Err(exact_only_refusal(
                    "spherical cap selection contradicts its operands",
                ));
            }
        }
        Ok(())
    }
}

/// Merging disconnected solids preserves every result entity ID.
pub(super) fn join(
    topo: &mut Topology,
    regions: Vec<BooleanRegion>,
) -> Result<(SolidId, EntityEvolution), OperationsError> {
    let mut iter = regions.into_iter();
    let Some(first) = iter.next() else {
        return Err(OperationsError::EmptyResult {
            reason: "no cap regions".into(),
        });
    };
    if iter.len() == 0 {
        return Ok((first.solid, first.evolution));
    }
    let mut solids = vec![first.solid];
    let mut evolution = first.evolution;
    for region in iter {
        solids.push(region.solid);
        evolution.faces.extend(region.evolution.faces);
        evolution.edges.extend(region.evolution.edges);
        evolution.vertices.extend(region.evolution.vertices);
    }
    let result = crate::compound_ops::merge_disjoint_solids(topo, &solids)?;
    if !crate::validate::validate_solid(topo, result)?.is_valid() {
        return Err(exact_only_refusal("invalid joined spherical cap regions"));
    }
    Ok((result, evolution))
}

/// For a certified nested pair, the two complete discs already bound
/// the difference. Use the outer cap axis as the pole of a single
/// spherical annulus. Inside the open hemisphere, the outer rim
/// identifies the patch even if the complete inner disc misses the
/// pole. A rim through the pole still needs the general builder.
pub(super) fn collar(
    topo: &mut Topology,
    outer: SolidId,
    inner: SolidId,
    tol: remus_math::tolerance::Tolerance,
) -> Result<Option<BooleanRegion>, OperationsError> {
    use remus_math::surfaces::SphericalSurface;
    use remus_topology::face::Face;
    use remus_topology::wire::{OrientedEdge, Wire};

    let disc = |s| {
        let mut plane = None;
        let mut ball = None;
        for id in remus_topology::explorer::solid_faces(topo, s).ok()? {
            let face = topo.face(id).ok()?;
            if let FaceSurface::Sphere(surface) = face.surface() {
                ball = Some((surface.center(), surface.radius()));
            } else {
                let edge = topo.wire(face.outer_wire()).ok()?.edges().first()?;
                let EdgeCurve::Circle(c) = topo.edge(edge.edge()).ok()?.curve() else {
                    return None;
                };
                plane = Some((id, -face.effective_plane_normal()?, c.center()));
            }
        }
        Some((plane?, ball?))
    };
    let (Some(((base, axis, p), (center, radius))), Some(((tool, n, q), ball))) =
        (disc(outer), disc(inner))
    else {
        return Ok(None);
    };
    if (center, radius) != ball
        || (p - center).dot(axis) <= tol.linear
        || ((center - q) + axis * radius).dot(n).abs() <= tol.linear
    {
        return Ok(None);
    }

    // Copy both discs with their construction records and oppose each
    // effective traversal on the new wall. The copies keep the original
    // edge and vertex lineage even on rims split by the old sphere seam.
    let discs = shell_solid(topo, vec![base, tool])?;
    let copies = copy_solid_with_entity_map(topo, discs)?;
    let (Some(&base), Some(&cut)) = (
        copies.face_map.get(&base.index()),
        copies.face_map.get(&tool.index()),
    ) else {
        return Ok(None);
    };
    topo.face_mut(cut)?.compose_orientation(true);
    let mut boundary = |id| -> Result<_, crate::OperationsError> {
        let face = topo.face(id)?;
        let edges = topo.wire(face.outer_wire())?.edges();
        let uses = if face.is_reversed() {
            edges.to_vec()
        } else {
            edges
                .iter()
                .rev()
                .map(|e| OrientedEdge::new(e.edge(), !e.is_forward()))
                .collect()
        };
        Ok(topo.add_wire(Wire::new(uses, true)?))
    };
    let surface = SphericalSurface::with_axis(center, radius, axis)?;
    let wall = Face::new(
        boundary(base)?,
        vec![boundary(cut)?],
        FaceSurface::Sphere(surface),
    );
    let wall = topo.add_face(wall);
    let mut region = copied(copies);
    region.solid = shell_solid(topo, vec![base, cut, wall])?;
    // The new annulus may replace several patches. It has no single
    // originating face. Every edge, by contrast, comes from a disc.
    region.evolution.faces.push((wall.index(), None));
    Ok(Some(region))
}
