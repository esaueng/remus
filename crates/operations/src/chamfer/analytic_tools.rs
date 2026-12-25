//! Exact analytic chamfer cutters for ridges the boundary rebuild refuses.
//!
//! Straight plane pairs use prismatic cutters; circular plane/cylinder and
//! plane/cone rims use revolved triangles. GFA retains the existing carriers
//! and exact trim curves. Tier: core (edits B-Rep and construction origins).

use crate::boundary_evolution::CollectEntityMap;
use crate::{
    OperationsError,
    boolean::{BooleanOp, require_exact_boolean_result},
};
use remus_blend::query::edge_material_frames_at;
use remus_blend::{BlendEngine, BlendFaceOrigins, BlendResult};
use remus_math::compact_sort::CollectBTreeSet;
use remus_math::{
    compact_sort::CompactSort,
    mat::Mat4,
    tolerance::Tolerance,
    vec::{Point3, Vec3},
};
use remus_topology::{
    Topology,
    builder::make_polygon_wire,
    edge::{EdgeCurve, EdgeId},
    explorer::{solid_edges, solid_faces},
    face::{Face, FaceId, FaceSurface},
    solid::SolidId,
    vertex::VertexId,
};
use std::collections::{BTreeMap, BTreeSet};

mod joined_sweeps;
#[cfg(not(target_arch = "wasm32"))]
mod rim;

#[derive(Clone)]
enum Origin {
    Input(FaceId),
    Bevel(Vec<FaceId>),
    Unresolved,
}
#[derive(Clone)]
struct Tool {
    solid: SolidId,
    concave: bool,
    supports: Vec<FaceId>,
    radial: bool,
    plane: Option<(Point3, Vec3)>,
    /// For a prism extended past its edge's ends: what it may remove.
    reach: Option<Reach>,
    /// For a chip that is filled in: how it was swept.
    sweep: Option<Sweep>,
}

/// The triangle a cutter is swept from, and its path along the edge.
///
/// The cutter only has to supply the chip between the edge and the bevel. Its
/// third corner lies one setback behind the edge, so that its other two sides
/// meet no face along a shared carrier. Where the chip is filled in, those two
/// sides have to stay inside the body, and behind the floor of a blind hole
/// thinner than the setback they come out below the part. A bore that runs
/// along behind the edge would be filled in between the cutter's ends. Such a
/// cut is kept only when neither side shows in the result and no edge of the
/// body runs behind the chip, and is otherwise tried again with the corner
/// nearer the edge ([`Self::DEPTHS`]).
#[derive(Clone, Copy)]
struct Sweep {
    /// The start of the edge.
    edge: Point3,
    /// The corner behind it.
    behind: Point3,
    /// The bevel's two sides.
    contacts: [Point3; 2],
    path: Path,
}

#[derive(Clone, Copy)]
enum Path {
    /// About an axis through a point, by an angle.
    Turn(Point3, Vec3, f64),
    /// Along a direction, for a length.
    Run(Vec3, f64),
}

impl Sweep {
    /// How far behind the edge the corner is tried, in setbacks. At the last,
    /// the bare chip, the two sides lie along the edge's own faces, which the
    /// boolean joins less readily, and which it cannot where the chip also
    /// lies against the one of the next arc of a split rim.
    const DEPTHS: [f64; 5] = [1.0, 0.25, 0.0625, 0.015_625, 0.0];

    /// The same sweep with its corner at `depth`.
    fn at_depth(mut self, depth: f64) -> Self {
        self.behind = self.edge + (self.behind - self.edge) * depth;
        self
    }

    /// The cutter.
    fn solid(&self, topo: &mut Topology) -> Result<SolidId, OperationsError> {
        let [first, second] = self.contacts;
        let along = match self.path {
            Path::Turn(centre, axis, _) => axis.cross(self.edge - centre),
            Path::Run(direction, _) => direction,
        };
        let profile = triangle_along(topo, self.behind, first, second, along)?;
        match self.path {
            Path::Turn(centre, axis, angle) => {
                crate::revolve::revolve(topo, profile, centre, axis, angle)
            }
            Path::Run(direction, length) => {
                crate::extrude::extrude(topo, profile, direction, length)
            }
        }
    }

    /// Whether an edge of the solid runs through the part of the cutter behind
    /// the chip, or across its ends there. The body has to be whole in that
    /// part, so the edge is of something the cutter fills in, or after the cut
    /// of the ends it was closed with.
    fn runs_through(&self, topo: &Topology, solid: SolidId) -> Result<bool, OperationsError> {
        const SAMPLES: u32 = 8;
        for edge in solid_edges(topo, solid)? {
            let edge = topo.edge(edge)?;
            let (from, to) = crate::authoritative_edge_domain(edge, "chamfer cutter")?;
            let [start, end] = [edge.start(), edge.end()].map(|v| topo.vertex(v));
            let (start, end) = (start?.point(), end?.point());
            for i in 0..=SAMPLES {
                let t = from + (to - from) * f64::from(i) / f64::from(SAMPLES);
                if self.is_behind(edge.curve().evaluate_with_endpoints(t, start, end)) {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// Whether a point is behind the chip, clear of all its faces and of the
    /// sides that meet at [`Self::behind`].
    fn is_behind(&self, point: Point3) -> bool {
        let margin = 10.0 * Tolerance::new().linear;
        let [first, second] = self.contacts;
        // The point moved back along the path to the triangle's plane.
        let point = match self.path {
            Path::Turn(centre, axis, angle) => {
                let v = point - centre;
                let height = axis * axis.dot(v);
                let from = self.edge - centre;
                let from = from - axis * axis.dot(from);
                let radius = (v - height).length();
                if radius <= margin {
                    return false;
                }
                let turned = axis.cross(from).dot(v).atan2(from.dot(v)) * angle.signum();
                let slack = margin / radius;
                if (turned + slack).rem_euclid(std::f64::consts::TAU) > angle.abs() + 2.0 * slack {
                    return false;
                }
                centre + height + from * (radius / from.length())
            }
            Path::Run(direction, length) => {
                let along = direction.dot(point - self.edge);
                if along < -margin || along > length + margin {
                    return false;
                }
                point - direction * along
            }
        };
        // How far inside a side of the triangle, walked the way round the chip
        // that goes from the edge to its first contact, the point lies.
        let turn = (first - self.edge).cross(second - self.edge);
        let inside = |from: Point3, to: Point3| {
            turn.dot((to - from).cross(point - from)) / (turn.length() * (to - from).length())
        };
        let in_chip = inside(self.edge, first).min(inside(second, self.edge));
        inside(self.behind, first).min(inside(second, self.behind)) > margin && in_chip < -margin
    }

    /// Whether two points are the same point of the triangle, each somewhere
    /// along the path.
    fn same_station(&self, a: Point3, b: Point3) -> bool {
        let apart = match self.path {
            Path::Turn(centre, axis, _) => {
                let [a, b] = [a - centre, b - centre];
                let radius = |v: Vec3| v.cross(axis).length();
                (radius(a) - radius(b)).hypot(axis.dot(a) - axis.dot(b))
            }
            Path::Run(direction, _) => (a - b).cross(direction).length(),
        };
        apart <= Tolerance::new().linear
    }

    /// The faces of the cutter that [`Self::behind`] swept: neither the bevel,
    /// which does not touch it, nor an end, which has all three corners.
    fn sides(&self, topo: &Topology, cutter: SolidId) -> Result<Vec<FaceId>, OperationsError> {
        let mut sides = Vec::new();
        for face in solid_faces(topo, cutter)? {
            let mut touches = [false; 3];
            let data = topo.face(face)?;
            for wire in std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied())
            {
                for oe in topo.wire(wire)?.edges() {
                    let edge = topo.edge(oe.edge())?;
                    for vertex in [edge.start(), edge.end()] {
                        let point = topo.vertex(vertex)?.point();
                        for (touches, corner) in touches.iter_mut().zip([
                            self.behind,
                            self.contacts[0],
                            self.contacts[1],
                        ]) {
                            *touches |= self.same_station(point, corner);
                        }
                    }
                }
            }
            if touches[0] && !(touches[1] && touches[2]) {
                sides.push(face);
            }
        }
        Ok(sides)
    }

    /// Whether the result shows either of the two sides behind the edge.
    fn shows_a_side(
        &self,
        topo: &Topology,
        cutter: SolidId,
        cut: &Cut,
    ) -> Result<bool, OperationsError> {
        let sides = self.sides(topo, cutter)?;
        for face in solid_faces(topo, cut.solid)? {
            // A face with its source on record names it; one without can only
            // be told by its carrier.
            let shows = match cut.sources.get(&face.index()) {
                Some(source) => sides.iter().any(|side| side.index() == *source),
                None => sides.iter().any(|&side| same_carrier(topo, face, side)),
            };
            if shows {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// The material an extended prism cutter may take: the chip of its own edge.
///
/// The extension lets the cutter's caps and other sides clear the body, so
/// only its bevel plane meets it. Its certificate (`supporting_pair`) proves
/// the body lies in the quarter space of the two supports, not that the
/// bevel meets nothing past the edge's ends: a boss rim tangent to the
/// edge's line beyond its end is bevelled too (#2444). A cut is kept only
/// when the bevel plane carries one new face and that face stays inside the
/// half-spaces of both ends of the edge; otherwise the unextended cutter is
/// tried.
///
/// Every end is bounded (`end_half_spaces`), however its end faces are
/// split or shaped: an end read as unbounded would let one continuous bevel
/// run on past it into distant material, which the one-face test alone
/// cannot tell from the edge's own chip. An edge running on tangentially
/// into a round may bevel onto the round, no farther than its extent.
#[derive(Clone)]
struct Reach {
    edge: EdgeId,
    /// A point of the bevel plane and its unit normal.
    bevel: (Point3, Vec3),
    /// Per end of the edge, the half-spaces `(point, outward normal)` the
    /// chip stays behind (`end_half_spaces`); never empty.
    ends: [Vec<(Point3, Vec3)>; 2],
    /// The prism over exactly the edge, tried when the extended one reaches
    /// past it.
    local: SolidId,
}

/// Try qualified analytic cutters after the primary chamfer engines refuse.
///
/// # Errors
/// Returns an error when construction, exact Boolean trimming or validation fails.
pub fn try_chamfer(
    topo: &mut Topology,
    solid: SolidId,
    seeds: &[EdgeId],
    d1: f64,
    d2: f64,
) -> Result<Option<BlendResult>, OperationsError> {
    remus_topology::transaction::run_transacted(topo, |t| build(t, solid, seeds, d1, d2))
}

fn build(
    topo: &mut Topology,
    solid: SolidId,
    seeds: &[EdgeId],
    d1: f64,
    d2: f64,
) -> Result<Option<BlendResult>, OperationsError> {
    if let Some(result) = super::orthogonal::build(topo, solid, seeds, d1, d2)? {
        return Ok(Some(result));
    }
    // Independent finite strips do not construct the cap at a complete
    // mixed corner. Structural validity alone cannot certify that shape.
    if super::orthogonal::has_complete_mixed_corner(topo, solid, seeds)? {
        return Ok(None);
    }
    let adjacency = topo.build_adjacency(solid)?;
    let mut work = BTreeMap::new();
    for &seed in seeds {
        let pair = adjacency.faces_for_edge(seed);
        if pair.len() != 2 || pair[0] == pair[1] {
            return Ok(None);
        }
        work.insert(seed, [d1, d2]);
    }
    #[cfg(not(target_arch = "wasm32"))]
    if let [edge] = seeds
        && d1.to_bits() == d2.to_bits()
        && let Some(result) = rim::build(topo, solid, *edge, d1, &adjacency)?
    {
        return Ok(Some(result));
    }
    let mut tools = Vec::new();
    for (edge, distances) in work {
        let pair = adjacency.faces_for_edge(edge);
        let Some(tool) = make_tool(
            topo,
            solid,
            edge,
            [pair[0], pair[1]],
            distances,
            true,
            seeds,
        )?
        else {
            return Ok(None);
        };
        tools.push(tool);
    }
    tools.extend(corner_tools(topo, solid, seeds, d1, d2)?);
    if seeds.len() > 1 && seeds.len() <= 32 {
        match remus_topology::transaction::run_transacted(topo, |t| {
            joined_sweeps::build(t, solid, seeds, d1, d2)
        }) {
            Ok(result) => return Ok(Some(result)),
            Err(error) => log::debug!("joined analytic sweeps refused: {error}"),
        }
    }
    let mut refusal = None;
    for order in 0..4 {
        let mut ordered = tools.clone();
        if order % 2 == 1 {
            ordered.reverse();
        }
        ordered.compact_sort_by_key(|tool| {
            (
                !tool.concave,
                if order < 2 {
                    tool.supports.len() == 3
                } else {
                    tool.supports.len() != 3
                },
                if order < 2 { tool.radial } else { !tool.radial },
            )
        });
        let attempt = remus_topology::transaction::run_transacted(topo, |t| {
            apply_tools(t, solid, seeds, &ordered)
        });
        match attempt {
            Ok(result) => return Ok(Some(result)),
            Err(error) => {
                log::debug!("analytic cutter order {order} refused: {error}");
                refusal = Some(error);
            }
        }
    }
    match refusal {
        Some(error) => Err(error),
        None => Ok(None),
    }
}

fn apply_tools(
    topo: &mut Topology,
    solid: SolidId,
    seeds: &[EdgeId],
    tools: &[Tool],
) -> Result<BlendResult, OperationsError> {
    let input = solid_faces(topo, solid)?;
    let mut origins: BTreeMap<usize, Origin> = input
        .iter()
        .map(|&f| (f.index(), Origin::Input(f)))
        .collect_entity_map();
    let mut current = solid;
    for tool in tools {
        if let Some((point, normal)) = tool.plane {
            let bounds = crate::measure::conservative_solid_bounding_box(topo, current)?;
            let center = bounds.min + (bounds.max - bounds.min) * 0.5;
            let span = (bounds.max - bounds.min).length() * 2.0;
            let (result, sources) =
                super::curved_corner::clip(topo, current, point, normal, center, span)?;
            let mut next = BTreeMap::new();
            for (out, source) in sources {
                let origin = match source {
                    Some(source) => origins
                        .get(&source)
                        .cloned()
                        .ok_or_else(|| super::unsupported("corner cap has an unknown source"))?,
                    None => Origin::Bevel(tool.supports.clone()),
                };
                next.insert(out, origin);
            }
            origins = next;
            current = result;
            continue;
        }
        let cut = match &tool.reach {
            None => swept_cut(topo, current, tool, &origins)?,
            Some(reach) => reached_cut(topo, current, tool, reach, &origins)?,
        };
        origins = cut.origins;
        current = cut.solid;
    }
    let mut history = BlendFaceOrigins::default();
    let mut survived = BTreeSet::new();
    for face in solid_faces(topo, current)? {
        match origins.get(&face.index()).ok_or_else(|| {
            super::unsupported("the analytic chamfer result has incomplete origins")
        })? {
            Origin::Input(source) => {
                history.survived.push((*source, face));
                survived.insert(source.index());
            }
            Origin::Bevel(sources) => history.created.push((face, sources.clone())),
            Origin::Unresolved => history.created_unattributed.push(face),
        }
    }
    history.deleted = input
        .into_iter()
        .filter(|f| !survived.contains(&f.index()))
        .collect();
    let report = crate::validate::validate_solid(topo, current)?;
    if !report.is_valid() {
        return Err(super::unsupported("analytic cutters left an invalid solid"));
    }
    Ok(BlendResult {
        solid: current,
        succeeded: seeds.to_vec(),
        failed: Vec::new(),
        is_partial: false,
        skipped: Vec::new(),
        face_origins: Some(history),
        engine: BlendEngine::AnalyticCut,
    })
}

/// One cutter applied to the body: the result, every result face's origin,
/// and which result faces the cutter's own faces left.
struct Cut {
    solid: SolidId,
    origins: BTreeMap<usize, Origin>,
    /// Result faces with a face of the cutter as their exact source.
    from_tool: BTreeSet<usize>,
    /// The face each result face came from, where one was recorded.
    sources: BTreeMap<usize, usize>,
    /// Result faces no source was recorded for (the plain boolean route).
    unsourced: BTreeSet<usize>,
    /// Whether the exact-provenance route built it.
    faithful: bool,
}

/// Cut (or, for a concave ridge, fuse) `tool_solid` into `current`.
fn cut_with(
    topo: &mut Topology,
    current: SolidId,
    tool: &Tool,
    tool_solid: SolidId,
    origins: &BTreeMap<usize, Origin>,
) -> Result<Cut, OperationsError> {
    let op = if tool.concave {
        BooleanOp::Fuse
    } else {
        BooleanOp::Cut
    };
    let algo_op = if tool.concave {
        remus_algo::bop::BooleanOp::Fuse
    } else {
        remus_algo::bop::BooleanOp::Cut
    };
    let tool_origins: BTreeMap<usize, Origin> = solid_faces(topo, tool_solid)?
        .into_iter()
        .map(|face| {
            if tool.supports.is_empty() {
                return (face.index(), Origin::Unresolved);
            }
            let source = tool
                .supports
                .iter()
                .copied()
                .find(|&s| same_carrier(topo, face, s));
            (
                face.index(),
                source.map_or_else(|| Origin::Bevel(tool.supports.clone()), Origin::Input),
            )
        })
        .collect_entity_map();
    let faithful = remus_topology::transaction::run_transacted(topo, |t| {
        let drops = remus_algo::gfa::SectionDropScope::enter();
        let (result, sources) =
            remus_algo::gfa::boolean_with_face_origins(t, algo_op, current, tool_solid)?;
        crate::heal::remove_degenerate_edges(t, result, Tolerance::new().linear)?;
        crate::heal::remove_wire_spurs(t, result)?;
        normalize_new_planar_wires(t, current, result)?;
        orient_new_faces(t, current, result, &sources)?;
        require_exact_boolean_result(t, op, current, tool_solid, result, &drops)?;
        Ok::<_, OperationsError>((result, sources))
    });
    let (result, sources, faithful) = match faithful {
        Ok((result, sources)) => (result, sources, true),
        Err(error) => {
            log::debug!("analytic cutter provenance route refused: {error}");
            // The regular exact boolean also handles coincident planar
            // caps. If that route rebuilds faces without origins, keep
            // the absence explicit rather than inventing ancestry.
            let result = crate::boolean::boolean(topo, op, current, tool_solid)?;
            let sources = solid_faces(topo, result)?
                .into_iter()
                .map(|face| {
                    let index = face.index();
                    let source = (origins.contains_key(&index)
                        || tool_origins.contains_key(&index))
                    .then_some(index);
                    (index, source)
                })
                .collect();
            (result, sources, false)
        }
    };
    let mut next = BTreeMap::new();
    let mut from_tool = BTreeSet::new();
    let mut unsourced = BTreeSet::new();
    let mut recorded = BTreeMap::new();
    for (out, source) in sources {
        if let Some(source) = source {
            recorded.insert(out, source);
        }
        let origin = match source {
            None => {
                unsourced.insert(out);
                Origin::Unresolved
            }
            Some(source) => {
                if tool_origins.contains_key(&source) {
                    from_tool.insert(out);
                }
                origins
                    .get(&source)
                    .or_else(|| tool_origins.get(&source))
                    .ok_or_else(|| {
                        super::unsupported("the analytic chamfer cut has an unknown face origin")
                    })?
                    .clone()
            }
        };
        next.insert(out, origin);
    }
    Ok(Cut {
        solid: result,
        origins: next,
        from_tool,
        sources: recorded,
        unsourced,
        faithful,
    })
}

/// Apply a cutter, and where it fills an edge in, with its corner behind the
/// edge as deep as it can lie with nothing but whole material around it.
fn swept_cut(
    topo: &mut Topology,
    current: SolidId,
    tool: &Tool,
    origins: &BTreeMap<usize, Origin>,
) -> Result<Cut, OperationsError> {
    let Some(sweep) = tool.sweep else {
        return cut_with(topo, current, tool, tool.solid, origins);
    };
    let mut refusal = None;
    for depth in Sweep::DEPTHS {
        // Only a corner that lies too deep is a reason to move it. A cutter
        // that cannot be joined at all is refused as it stands: something is in
        // the way of the bevel, and trying it four more times only takes
        // longer.
        let mut too_deep = refusal.is_some();
        let attempt = remus_topology::transaction::run_transacted(topo, |t| {
            let sweep = sweep.at_depth(depth);
            if depth > 0.0 && sweep.runs_through(t, current)? {
                too_deep = true;
                return Err(super::unsupported(
                    "the part is hollow behind the chamfered edge",
                ));
            }
            let cutter = if refusal.is_none() {
                tool.solid
            } else {
                sweep.solid(t)?
            };
            let cut = cut_with(t, current, tool, cutter, origins)?;
            if depth > 0.0
                && (sweep.shows_a_side(t, cutter, &cut)? || sweep.runs_through(t, cut.solid)?)
            {
                too_deep = true;
                return Err(super::unsupported(
                    "the part is thinner behind the chamfered edge than the cutter",
                ));
            }
            Ok(cut)
        });
        match attempt {
            Ok(cut) => return Ok(cut),
            Err(error) if too_deep => {
                log::debug!("analytic cutter {depth} setbacks deep refused: {error}");
                refusal = Some(error);
            }
            Err(error) => return Err(error),
        }
    }
    Err(refusal.unwrap_or_else(|| super::unsupported("no analytic cutter was tried")))
}

/// Why a cut was not kept: it reached past its edge, or it failed.
enum Attempt {
    Beyond(String),
    Failed(OperationsError),
}

/// Apply an extended prism cutter, kept only when it takes nothing but its
/// own edge's chip; otherwise the prism over exactly the edge, under the same
/// test. Refuses when neither stays on the edge.
fn reached_cut(
    topo: &mut Topology,
    current: SolidId,
    tool: &Tool,
    reach: &Reach,
    origins: &BTreeMap<usize, Origin>,
) -> Result<Cut, OperationsError> {
    let attempt = |topo: &mut Topology, tool_solid: SolidId, extended: bool| {
        remus_topology::transaction::run_transacted(topo, |t| {
            let cut = cut_with(t, current, tool, tool_solid, origins).map_err(Attempt::Failed)?;
            match stays_on_edge(t, &cut, reach, extended).map_err(Attempt::Failed)? {
                None => Ok(cut),
                Some(why) => Err(Attempt::Beyond(why)),
            }
        })
    };
    let beyond = match attempt(topo, tool.solid, true) {
        Ok(cut) => return Ok(cut),
        Err(Attempt::Failed(error)) => return Err(error),
        Err(Attempt::Beyond(why)) => why,
    };
    log::debug!(
        "extended analytic cutter of edge {} {beyond}; trying the cutter over the edge alone",
        reach.edge.index()
    );
    match attempt(topo, reach.local, false) {
        Ok(cut) => Ok(cut),
        Err(Attempt::Failed(error)) => Err(error),
        Err(Attempt::Beyond(why)) => Err(super::unsupported(format!(
            "the chamfer cutter of edge {} would remove material past the edge's \
             ends: extended, it {beyond}; over the edge alone, it {why}",
            reach.edge.index()
        ))),
    }
}

/// `None` when `cut` removed only its edge's chip, else what it did instead.
///
/// The chip's bevel is one face on the cutter's bevel plane, inside each
/// end's half-spaces. Its boundary is read conservatively: vertices exactly,
/// each curved edge through its certified box (an uncertified box counts as
/// reaching past the end). A prism over exactly the edge must, besides,
/// leave no other face of its own in the result (its cap standing in
/// material past an end face narrower than the setback), which only the
/// exact-provenance route can show.
fn stays_on_edge(
    topo: &Topology,
    cut: &Cut,
    reach: &Reach,
    extended: bool,
) -> Result<Option<String>, OperationsError> {
    use remus_geometry::bounds::curve::{
        circle_arc_bounds, ellipse_arc_bounds, hyperbola_arc_bounds, nurbs_curve_bounds,
        parabola_arc_bounds,
    };
    if !extended && !cut.faithful {
        return Ok(Some(
            "was built without face provenance, so its caps cannot be shown \
             to have left the body"
                .into(),
        ));
    }
    let tol = Tolerance::new();
    let (point, normal) = reach.bevel;
    let scale = [point.x(), point.y(), point.z()]
        .into_iter()
        .fold(0.0f64, |m, c| m.max(c.abs()));
    let eps = tol.linear.max(scale * tol.relative);
    let mut pieces = Vec::new();
    for face in solid_faces(topo, cut.solid)? {
        let index = face.index();
        if !cut.from_tool.contains(&index) && !cut.unsourced.contains(&index) {
            continue;
        }
        let data = topo.face(face)?;
        let on_bevel = match data.surface() {
            FaceSurface::Plane { normal: n, d } => {
                let along = n.dot(normal);
                along.abs() > 1.0 - tol.angular
                    && (n.dot(point - Point3::new(0.0, 0.0, 0.0)) - d).abs() <= eps
            }
            FaceSurface::Nurbs(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => false,
        };
        if on_bevel {
            pieces.push(face);
        } else if !extended
            && cut.from_tool.contains(&index)
            && !matches!(cut.origins.get(&index), Some(Origin::Input(_)))
        {
            return Ok(Some(format!(
                "leaves face {index} of the cutter standing in the body"
            )));
        }
    }
    let [piece] = pieces.as_slice() else {
        return Ok(Some(format!(
            "bevels {} separate faces, not one",
            pieces.len()
        )));
    };
    let data = topo.face(*piece)?;
    for wire in std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied()) {
        for oriented in topo.wire(wire)?.edges() {
            let edge = topo.edge(oriented.edge())?;
            let mut boxes = Vec::new();
            for vertex in [edge.start(), edge.end()] {
                let p = topo.vertex(vertex)?.point();
                boxes.push((p, p));
            }
            let (t0, t1) = crate::authoritative_edge_domain(edge, "analytic chamfer reach")?;
            let bound = match edge.curve() {
                EdgeCurve::Line => None,
                EdgeCurve::Circle(c) => Some(circle_arc_bounds(c, t0, t1)),
                EdgeCurve::Ellipse(e) => Some(ellipse_arc_bounds(e, t0, t1)),
                EdgeCurve::Parabola(p) => Some(parabola_arc_bounds(p, t0, t1)),
                EdgeCurve::Hyperbola(h) => Some(hyperbola_arc_bounds(h, t0, t1)),
                EdgeCurve::NurbsCurve(n) => Some(nurbs_curve_bounds(n, t0, t1)),
            };
            if let Some(bound) = bound {
                if !bound.is_prunable() {
                    return Ok(Some(format!(
                        "bevels a face whose edge {} has no certified extent",
                        oriented.edge().index()
                    )));
                }
                let aabb = bound.aabb();
                boxes.push((aabb.min, aabb.max));
            }
            for (end, bounds) in reach.ends.iter().enumerate() {
                for (&(at, outward), &(lo, hi)) in bounds
                    .iter()
                    .flat_map(|bound| boxes.iter().map(move |b| (bound, b)))
                {
                    let reach_past = [
                        (outward.x(), lo.x() - at.x(), hi.x() - at.x()),
                        (outward.y(), lo.y() - at.y(), hi.y() - at.y()),
                        (outward.z(), lo.z() - at.z(), hi.z() - at.z()),
                    ]
                    .into_iter()
                    .map(|(n, lo, hi)| (n * lo).max(n * hi))
                    .sum::<f64>();
                    if reach_past > eps {
                        return Ok(Some(format!(
                            "bevels edge {} {reach_past:.3e} past the edge's {}",
                            oriented.edge().index(),
                            if end == 0 { "start" } else { "end" }
                        )));
                    }
                }
            }
        }
    }
    Ok(None)
}

pub(super) fn normalize_new_planar_wires(
    topo: &mut Topology,
    input: SolidId,
    result: SolidId,
) -> Result<(), OperationsError> {
    let original: BTreeSet<_> = solid_faces(topo, input)?.into_iter().collect_btree_set();
    for face in solid_faces(topo, result)? {
        if original.contains(&face) {
            continue;
        }
        let data = topo.face(face)?;
        let FaceSurface::Plane { normal, .. } = data.surface() else {
            continue;
        };
        let normal = *normal;
        let mut wires: Vec<_> = std::iter::once(data.outer_wire())
            .chain(data.inner_wires().iter().copied())
            .collect();
        let mut changed = false;
        for (index, wire) in wires.iter_mut().enumerate() {
            let edges = topo.wire(*wire)?.edges();
            if edges.iter().any(|edge| {
                topo.edge(edge.edge())
                    .is_ok_and(|e| !matches!(e.curve(), EdgeCurve::Line))
            }) {
                continue;
            }
            let mut area = Vec3::new(0.0, 0.0, 0.0);
            for edge in edges {
                let data = topo.edge(edge.edge())?;
                let a =
                    topo.vertex(edge.oriented_start(data))?.point() - Point3::new(0.0, 0.0, 0.0);
                let b = topo.vertex(edge.oriented_end(data))?.point() - Point3::new(0.0, 0.0, 0.0);
                area += a.cross(b);
            }
            let sign = area.dot(normal);
            if (index == 0 && sign < 0.0) || (index != 0 && sign > 0.0) {
                let reversed = edges
                    .iter()
                    .rev()
                    .map(|edge| {
                        remus_topology::wire::OrientedEdge::new(edge.edge(), !edge.is_forward())
                    })
                    .collect();
                *wire = topo.add_wire(remus_topology::wire::Wire::new(reversed, true)?);
                changed = true;
            }
        }
        if changed {
            topo.set_face_boundary_wires(face, wires[0], wires[1..].to_vec())?;
        }
    }
    Ok(())
}

/// Propagate boundary orientation from retained input faces onto new faces.
/// A retained face is an anchor, never a repair target. Contradictory edge
/// constraints refuse the construction; the ordinary solid/material gates
/// still validate the completed cut.
fn orient_new_faces(
    topo: &mut Topology,
    input: SolidId,
    result: SolidId,
    sources: &[(usize, Option<usize>)],
) -> Result<(), OperationsError> {
    let retained: BTreeSet<_> = solid_faces(topo, input)?.into_iter().collect_btree_set();
    let faces = solid_faces(topo, result)?;
    let mut uses: BTreeMap<usize, Vec<(usize, bool)>> = BTreeMap::new();
    for (i, &id) in faces.iter().enumerate() {
        let face = topo.face(id)?;
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for edge in topo.wire(wire)?.edges() {
                uses.entry(edge.edge().index())
                    .or_default()
                    .push((i, edge.is_forward() != face.is_reversed()));
            }
        }
    }
    let mut neighbors = vec![Vec::new(); faces.len()];
    for incidences in uses.values() {
        let [(a, forward_a), (b, forward_b)] = incidences.as_slice() else {
            return Err(super::unsupported(
                "analytic cutter did not produce a closed manifold",
            ));
        };
        if a != b {
            let different = forward_a == forward_b;
            neighbors[*a].push((*b, different));
            neighbors[*b].push((*a, different));
        }
    }
    let mut flips = vec![None; faces.len()];
    let mut queue = std::collections::VecDeque::new();
    for (i, face) in faces.iter().enumerate() {
        if retained.contains(face) {
            flips[i] = Some(false);
            queue.push_back(i);
        } else if let Some(source) = sources
            .iter()
            .find_map(|&(out, source)| (out == face.index()).then_some(source).flatten())
            .and_then(|source| retained.iter().find(|face| face.index() == source))
        {
            // A split face keeps its certified analytic carrier. Its physical
            // outward side therefore follows that source, independently of
            // the wire direction chosen by the splitter.
            if same_carrier(topo, *face, *source) {
                let output = topo.face(*face)?;
                let original = topo.face(*source)?;
                let opposite = match output.surface() {
                    FaceSurface::Plane { normal: a, .. } => {
                        if let FaceSurface::Plane { normal: b, .. } = original.surface() {
                            a.dot(*b) < 0.0
                        } else {
                            false
                        }
                    }
                    FaceSurface::Nurbs(_)
                    | FaceSurface::Cylinder(_)
                    | FaceSurface::Cone(_)
                    | FaceSurface::Sphere(_)
                    | FaceSurface::Torus(_) => false,
                };
                flips[i] = Some(output.is_reversed() != (original.is_reversed() != opposite));
                queue.push_back(i);
            }
        }
    }
    if queue.is_empty() {
        return Err(super::unsupported(
            "analytic cutter has no retained orientation anchor",
        ));
    }
    while let Some(a) = queue.pop_front() {
        let Some(flip_a) = flips[a] else { continue };
        for &(b, different) in &neighbors[a] {
            let wanted = flip_a != different;
            match flips[b] {
                Some(actual) if actual != wanted => {
                    return Err(super::unsupported(
                        "analytic cutter has contradictory face orientations",
                    ));
                }
                Some(_) => {}
                None => {
                    flips[b] = Some(wanted);
                    queue.push_back(b);
                }
            }
        }
    }
    for (face, flip) in faces.into_iter().zip(flips) {
        match flip {
            Some(true) => {
                let data = topo.face_mut(face)?;
                data.set_reversed(!data.is_reversed());
            }
            Some(false) => {}
            None => {
                return Err(super::unsupported(
                    "analytic cutter left an unanchored component",
                ));
            }
        }
    }
    Ok(())
}

/// Follow the boundary away from a ridge until it reaches the contact.
/// A split of the same straight side is invisible only if the walk keeps
/// moving forward on that side and retains the same neighboring carrier.
fn contact_span(
    topo: &Topology,
    adjacency: &remus_topology::adjacency::AdjacencyIndex,
    face: FaceId,
    index: usize,
    vertex: VertexId,
    offset: Vec3,
) -> Result<Option<Vec3>, OperationsError> {
    let uses = topo.wire(topo.face(face)?.outer_wire())?.edges();
    let origin = topo.vertex(vertex)?.point();
    let first = uses[index];
    let forward = first.oriented_start(topo.edge(first.edge())?) == vertex;
    let mut cursor = vertex;
    let mut initial = None;
    let mut projection = 0.;
    for step in 0..uses.len() {
        let pos = if forward {
            index + step
        } else {
            index + uses.len() - step
        };
        let oe = uses[pos % uses.len()];
        let edge = topo.edge(oe.edge())?;
        if !matches!(edge.curve(), EdgeCurve::Line) {
            return Ok(None);
        }
        let (a, b) = (oe.oriented_start(edge), oe.oriented_end(edge));
        let (from, to) = if forward { (a, b) } else { (b, a) };
        if from != cursor {
            return Ok(None);
        }
        let [a, b] = adjacency.faces_for_edge(oe.edge()) else {
            return Ok(None);
        };
        let other = if *a == face { *b } else { *a };
        let span = topo.vertex(to)?.point() - origin;
        let next = span.dot(offset);
        if !next.is_finite() || next <= projection {
            return Ok(None);
        }
        if let Some((start, neighbor)) = initial {
            if !same_carrier(topo, other, neighbor)
                || span.cross(start).length() > Tolerance::new().linear * start.length()
            {
                return Ok(None);
            }
        } else {
            initial = Some((span, other));
        }
        if next > offset.length_squared() {
            return Ok(Some(span));
        }
        cursor = to;
        projection = next;
    }
    Ok(None)
}

/// A local prism cut off square at the ridge vertices can leave part of
/// its cap on a sloping boss foot, or add material above a pocket mouth.
/// Instead use the triangular chip bounded by the supports, the bevel
/// and the actual end planes. Only for a lone ridge with straight sides.
///
/// A concave ridge's chip is added material: at each end it first tries to
/// run on until it meets the plane of the face its supports' sides lead to
/// (the next wall continued), as [`concave_sections`] reads and proves it,
/// rather than stopping square to the ridge and leaving a wedge proud of or
/// short of that wall when the wall is not square to the ridge. Where that
/// reading does not qualify, the ridge is read below as before, which for
/// most concave ridges keeps the square-ended prism.
fn sloped_chip(
    topo: &mut Topology,
    solid: SolidId,
    edge: EdgeId,
    supports: [FaceId; 2],
    offsets: [Vec3; 2],
    direction: Vec3,
    concave: bool,
) -> Result<Option<SolidId>, OperationsError> {
    let tol = Tolerance::new();
    let adjacency = topo.build_adjacency(solid)?;
    if concave
        && let Some(sections) =
            concave_sections(topo, solid, &adjacency, edge, supports, offsets, direction)?
    {
        return chip_solid(topo, sections, direction).map(Some);
    }
    let data = topo.edge(edge)?;
    let mut sections = [[Point3::new(0., 0., 0.); 3]; 2];
    let mut tilted = false;
    for (section, vertex) in sections.iter_mut().zip([data.start(), data.end()]) {
        let p = topo.vertex(vertex)?.point();
        section[0] = p;
        let mut end = None;
        for (i, face) in supports.into_iter().enumerate() {
            let mut contact = None;
            let uses = topo.wire(topo.face(face)?.outer_wire())?.edges();
            for (index, oe) in uses.iter().enumerate() {
                if oe.edge() == edge {
                    continue;
                }
                let side = topo.edge(oe.edge())?;
                if side.start() != vertex && side.end() != vertex {
                    continue;
                }
                if contact.is_some() {
                    return Ok(None);
                }
                // Intersect the offset rail with this finite side. Its
                // projection perpendicular to the ridge must be the offset.
                let offset = offsets[i];
                let Some(span) = contact_span(topo, &adjacency, face, index, vertex, offset)?
                else {
                    return Ok(None);
                };
                let fraction = offset.length_squared() / span.dot(offset);
                if !(fraction > 0. && fraction < 1.) {
                    return Ok(None);
                }
                let along = span * fraction;
                let shift = along.dot(direction);
                if (along - direction * shift - offset).length() > tol.linear {
                    return Ok(None);
                }
                tilted |= shift.abs() > tol.linear;
                contact = Some(p + along);
                let [a, b] = adjacency.faces_for_edge(oe.edge()) else {
                    return Ok(None);
                };
                let other = if *a == face { *b } else { *a };
                // One side can be a seam on a flush wall. The other
                // must still supply a plane containing the whole section.
                if !same_carrier(topo, face, other) {
                    if end.is_some_and(|f| !same_carrier(topo, f, other)) {
                        return Ok(None);
                    }
                    end = Some(other);
                }
            }
            let Some(q) = contact else { return Ok(None) };
            section[i + 1] = q;
        }
        let Some(end) = end else { return Ok(None) };
        let FaceSurface::Plane { normal, d } = topo.face(end)?.surface() else {
            return Ok(None);
        };
        if normal.dot(direction).abs() <= tol.angular
            || section
                .iter()
                .any(|&q| (crate::dot_normal_point(*normal, q) - d).abs() > tol.linear)
        {
            return Ok(None);
        }
    }
    if !tilted {
        return Ok(None);
    }
    let [[_, b, c], [_, e, f]] = sections;
    if (e - b).dot(direction) <= tol.linear || (f - c).dot(direction) <= tol.linear {
        return Err(super::unsupported("chamfer contacts cross at the ends"));
    }
    chip_solid(topo, sections, direction).map(Some)
}

/// The chip between two end sections `[ridge, rail 1, rail 2]`, whose
/// rails run forward along `direction`.
fn chip_solid(
    topo: &mut Topology,
    sections: [[Point3; 3]; 2],
    direction: Vec3,
) -> Result<SolidId, OperationsError> {
    let [[a, b, c], [d, e, f]] = sections;
    // The two triangles face away from each other. The three side
    // quadrilaterals follow corresponding vertices along the ridge.
    let flip = (b - a).cross(c - a).dot(direction) < 0.;
    let mut specs = Vec::new();
    for mut vertices in [
        vec![a, c, b],
        vec![d, e, f],
        vec![a, b, e, d],
        vec![b, c, f, e],
        vec![c, a, d, f],
    ] {
        if flip {
            vertices.reverse();
        }
        let p = vertices[0];
        let normal = (vertices[1] - p).cross(vertices[2] - p).normalize()?;
        specs.push(crate::boolean::FaceSpec::Planar {
            vertices,
            normal,
            d: crate::dot_normal_point(normal, p),
            inner_wires: vec![],
        });
    }
    crate::boolean::assemble_solid_mixed(topo, &specs, Tolerance::new())
}

/// The end sections of a concave ridge's chip run on to the next walls'
/// planes ([`concave_end_section`]), or `None` where that reading does not
/// qualify and the caller keeps its square-ended reading: an end it cannot
/// read, both ends square to the ridge (the prism is then the same chip),
/// rails that would cross or meet (a ridge shorter than the turn of the
/// walls either side takes up at the setbacks), or a footprint that is
/// not clear.
///
/// The chip is material fused onto its two supports and, at each end, onto
/// the plane of the end face. Only its corners are placed on those faces,
/// so its whole footprint on each carrier (on a support, the quadrilateral
/// between the ridge and the rail; at an end, the triangle of the section)
/// must be clear: no boundary of a face on that carrier may meet it, short
/// of the lines the chip shares with the body (the ridge, and the sides
/// the ends lie along). Otherwise the chip would cover a hole, slot or
/// pocket mouth in that face, or run past its material, and the fuse
/// would seal or fill it.
fn concave_sections(
    topo: &Topology,
    solid: SolidId,
    adjacency: &remus_topology::adjacency::AdjacencyIndex,
    edge: EdgeId,
    supports: [FaceId; 2],
    offsets: [Vec3; 2],
    direction: Vec3,
) -> Result<Option<[[Point3; 3]; 2]>, OperationsError> {
    let tol = Tolerance::new();
    let data = topo.edge(edge)?;
    let mut sections = [[Point3::new(0., 0., 0.); 3]; 2];
    let mut ends = [supports[0]; 2];
    let mut tilted = false;
    for (k, vertex) in [data.start(), data.end()].into_iter().enumerate() {
        let Some((section, shifted, end)) =
            concave_end_section(topo, adjacency, edge, vertex, supports, offsets, direction)?
        else {
            return Ok(None);
        };
        sections[k] = section;
        ends[k] = end;
        tilted |= shifted;
    }
    if !tilted {
        return Ok(None);
    }
    let [start, end] = sections;
    if (0..3).any(|j| (end[j] - start[j]).dot(direction) <= tol.linear) {
        return Ok(None);
    }
    let faces = solid_faces(topo, solid)?;
    for (i, support) in supports.into_iter().enumerate() {
        // Ridge, end, rail, start: the rail is where the bevel meets the
        // support, so a boundary even touching it is in the way.
        let footprint = [start[0], end[0], end[i + 1], start[i + 1]];
        let margins = [tol.linear, tol.linear, -tol.linear, tol.linear];
        if !footprint_clear(topo, &faces, support, &footprint, &margins)? {
            return Ok(None);
        }
    }
    for (section, end) in sections.into_iter().zip(ends) {
        // Along the first support, across the bevel, along the second.
        let margins = [tol.linear, -tol.linear, tol.linear];
        if !footprint_clear(topo, &faces, end, &section, &margins)? {
            return Ok(None);
        }
    }
    Ok(Some(sections))
}

/// Whether no boundary edge of a face of `faces` on the plane of `carrier`
/// meets the convex planar polygon `footprint`, each side moved in by its
/// margin (out, for a negative one). Lines are clipped exactly; a curve is
/// clear only when a bound on it (its circle, its ellipse's major circle or
/// the hull of its positive-weight control points) lies wholly outside one
/// side; any other curve is in the way.
fn footprint_clear(
    topo: &Topology,
    faces: &[FaceId],
    carrier: FaceId,
    footprint: &[Point3],
    margins: &[f64],
) -> Result<bool, OperationsError> {
    let n = footprint.len();
    let (mut sum, mut count) = (Vec3::new(0., 0., 0.), 0.0);
    for &p in footprint {
        sum += p - footprint[0];
        count += 1.0;
    }
    let inside = footprint[0] + sum * (1.0 / count);
    let normal = (footprint[1] - footprint[0]).cross(footprint[2] - footprint[0]);
    let mut sides = Vec::with_capacity(n);
    for (k, &margin) in margins.iter().enumerate() {
        let (a, b) = (footprint[k], footprint[(k + 1) % n]);
        let mut inward = normal.cross(b - a).normalize()?;
        if inward.dot(inside - a) < 0. {
            inward = -inward;
        }
        sides.push((a, inward, margin));
    }
    for &face in faces {
        if !same_carrier(topo, face, carrier) {
            continue;
        }
        let data = topo.face(face)?;
        for wire in std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied()) {
            for oe in topo.wire(wire)?.edges() {
                if !edge_outside(topo, oe.edge(), &sides)? {
                    return Ok(false);
                }
            }
        }
    }
    Ok(true)
}

/// Whether `edge` misses the convex region `sides` bounds: each side a
/// point, its inward unit normal and the least inward distance of the
/// region. See [`footprint_clear`].
fn edge_outside(
    topo: &Topology,
    edge: EdgeId,
    sides: &[(Point3, Vec3, f64)],
) -> Result<bool, OperationsError> {
    let data = topo.edge(edge)?;
    if matches!(data.curve(), EdgeCurve::Line) {
        let a = topo.vertex(data.start())?.point();
        let b = topo.vertex(data.end())?.point();
        let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
        for &(origin, inward, margin) in sides {
            let fa = inward.dot(a - origin) - margin;
            let fb = inward.dot(b - origin) - margin;
            if !(fa.is_finite() && fb.is_finite()) {
                return Ok(false);
            }
            if fa < 0. && fb < 0. {
                return Ok(true);
            }
            if fa < 0. {
                lo = lo.max(fa / (fa - fb));
            } else if fb < 0. {
                hi = hi.min(fa / (fa - fb));
            }
        }
        return Ok(lo > hi);
    }
    for &(origin, inward, margin) in sides {
        let reach = match data.curve() {
            EdgeCurve::Circle(circle) => inward.dot(circle.center() - origin) + circle.radius(),
            EdgeCurve::Ellipse(ellipse) => {
                inward.dot(ellipse.center() - origin)
                    + ellipse.semi_major().max(ellipse.semi_minor())
            }
            EdgeCurve::NurbsCurve(curve) if curve.weights().iter().all(|&w| w > 0.) => curve
                .control_points()
                .iter()
                .map(|&p| inward.dot(p - origin))
                .fold(f64::NEG_INFINITY, f64::max),
            EdgeCurve::Line
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return Ok(false),
        };
        if reach < margin {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The end section of a concave ridge's chip at `vertex`: the vertex and,
/// on each support, the point where the rail `offsets[i]` from the ridge
/// crosses the plane of the end face; whether either point lies off the
/// plane square to the ridge there; and the end face.
///
/// The end face is the face across each support's other side at the
/// vertex, in the wire that carries the ridge (a ridge on a hole's rim
/// included); both supports must lead to the same plane, or one of them
/// to its own carrier (a seam). That side lies on both its support and the
/// end plane, so the crossing is on the side's line: along the side where
/// the side runs toward the rail, on its continuation where it runs away.
/// Either way the point must lie on its support face; [`concave_sections`]
/// proves the rest of the chip's footprint.
fn concave_end_section(
    topo: &Topology,
    adjacency: &remus_topology::adjacency::AdjacencyIndex,
    edge: EdgeId,
    vertex: VertexId,
    supports: [FaceId; 2],
    offsets: [Vec3; 2],
    direction: Vec3,
) -> Result<Option<([Point3; 3], bool, FaceId)>, OperationsError> {
    let tol = Tolerance::new();
    let p = topo.vertex(vertex)?.point();
    let mut end = None;
    for face in supports {
        let data = topo.face(face)?;
        let mut wires =
            std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied());
        let Some(wire) = wires.find(|&w| {
            topo.wire(w)
                .is_ok_and(|w| w.edges().iter().any(|oe| oe.edge() == edge))
        }) else {
            return Ok(None);
        };
        let mut side = None;
        for oe in topo.wire(wire)?.edges() {
            if oe.edge() == edge {
                continue;
            }
            let data = topo.edge(oe.edge())?;
            if data.start() != vertex && data.end() != vertex {
                continue;
            }
            if side.is_some() || !matches!(data.curve(), EdgeCurve::Line) {
                return Ok(None);
            }
            side = Some(oe.edge());
        }
        let Some(side) = side else { return Ok(None) };
        let [a, b] = adjacency.faces_for_edge(side) else {
            return Ok(None);
        };
        let other = if *a == face { *b } else { *a };
        if !same_carrier(topo, face, other) {
            if end.is_some_and(|f| !same_carrier(topo, f, other)) {
                return Ok(None);
            }
            end = Some(other);
        }
    }
    let Some(end) = end else { return Ok(None) };
    let FaceSurface::Plane { normal, d } = topo.face(end)?.surface() else {
        return Ok(None);
    };
    let across = normal.dot(direction);
    if across.abs() <= tol.angular || (crate::dot_normal_point(*normal, p) - d).abs() > tol.linear {
        return Ok(None);
    }
    let mut section = [p; 3];
    let mut shifted = false;
    for (i, (support, offset)) in supports.into_iter().zip(offsets).enumerate() {
        let shift = -normal.dot(offset) / across;
        if !shift.is_finite() {
            return Ok(None);
        }
        let q = p + offset + direction * shift;
        let on = remus_check::distance::point_to_face(topo, q, support)?;
        if !on.is_some_and(|(distance, _)| distance <= tol.linear) {
            return Ok(None);
        }
        shifted |= shift.abs() > tol.linear;
        section[i + 1] = q;
    }
    Ok(Some((section, shifted, end)))
}

fn make_tool(
    topo: &mut Topology,
    solid: SolidId,
    edge: EdgeId,
    supports: [FaceId; 2],
    distances: [f64; 2],
    extend: bool,
    seeds: &[EdgeId],
) -> Result<Option<Tool>, OperationsError> {
    let Some(frames) = edge_material_frames_at(topo, edge, supports[0], supports[1])? else {
        return Ok(None);
    };
    let Some(concave) = frames.concave() else {
        return Ok(None);
    };
    let data = topo.edge(edge)?.clone();
    let a = topo.vertex(data.start())?.point();
    let b = topo.vertex(data.end())?.point();
    let surfaces = [
        topo.face(supports[0])?.surface().clone(),
        topo.face(supports[1])?.surface().clone(),
    ];
    let (lo, hi) = crate::authoritative_edge_domain(&data, "analytic chamfer cutter")?;
    let mid = f64::midpoint(lo, hi);
    let middle = data.curve().evaluate_with_endpoints(mid, a, b);
    let contact = [
        middle + frames.into1 * distances[0],
        middle + frames.into2 * distances[1],
    ];
    // An extended cutter must not turn an oversized setback into a valid
    // half-space cut through an unrelated part of the body. Both requested
    // contacts must still lie on their original trimmed support faces and
    // leave material before a sharp boundary. Consuming the entire support
    // is the excluded fit limit, even when a half-space cut remains valid.
    for (support, point) in supports.into_iter().zip(contact) {
        let Some((distance, _)) = remus_check::distance::point_to_face(topo, point, support)?
        else {
            return Ok(None);
        };
        if distance > Tolerance::new().linear {
            return Ok(None);
        }
        let face = topo.face(support)?;
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for boundary in topo.wire(wire)?.edges() {
                let boundary = boundary.edge();
                let (distance, _) = remus_check::distance::point_to_edge(topo, point, boundary)?;
                if distance > Tolerance::new().linear {
                    continue;
                }
                // A proven smooth join is an internal continuation of the
                // support, not a physical limit of its available material.
                let adjacency = topo.build_adjacency(solid)?;
                let pair = adjacency.faces_for_edge(boundary);
                if pair.len() != 2
                    || (pair[0] != pair[1]
                        && !crate::query::edge_is_g1(topo, boundary, pair[0], pair[1])?)
                {
                    return Ok(None);
                }
            }
        }
    }
    let mut reach = None;
    let mut sweep = None;
    let tool_solid = match data.curve() {
        EdgeCurve::Line if surfaces.iter().all(FaceSurface::is_planar) => {
            let direction = (b - a).normalize()?;
            let global = extend
                && supporting_pair(
                    topo,
                    solid,
                    middle,
                    frames.outward1,
                    frames.outward2,
                    direction,
                )?;
            let shift = a - middle;
            let local = Sweep {
                edge: a,
                behind: a - frames.into1 * distances[0] - frames.into2 * distances[1],
                contacts: [contact[0] + shift, contact[1] + shift],
                path: Path::Run(direction, (b - a).length()),
            };
            if global {
                reach = Some(Reach {
                    edge,
                    bevel: (
                        contact[0],
                        (contact[1] - contact[0]).cross(direction).normalize()?,
                    ),
                    ends: [
                        end_half_spaces(
                            topo,
                            solid,
                            edge,
                            data.start(),
                            supports,
                            -direction,
                            seeds,
                        )?,
                        end_half_spaces(topo, solid, edge, data.end(), supports, direction, seeds)?,
                    ],
                    local: local.solid(topo)?,
                });
            }
            if !global
                && seeds.len() == 1
                && let Some(chip) = sloped_chip(
                    topo,
                    solid,
                    edge,
                    supports,
                    [frames.into1 * distances[0], frames.into2 * distances[1]],
                    direction,
                    concave,
                )?
            {
                chip
            } else if global {
                // The other two profile sides and both prism caps stay
                // strictly outside the complete body bounds. Only the bevel
                // plane can intersect it; its contacts are inside tool edges,
                // avoiding coincident tool vertices at earlier chamfers.
                let bounds = crate::measure::conservative_solid_bounding_box(topo, solid)?;
                let extension = (bounds.max - bounds.min).length();
                let ahead = direction * extension;
                let reach = 2.0 * extension;
                let factor = reach / distances[0].min(distances[1]);
                let [first, second] = local.contacts.map(|contact| contact - ahead);
                let far = Sweep {
                    edge: a - ahead,
                    behind: a - ahead - frames.into1 * reach - frames.into2 * reach,
                    contacts: [
                        first + (first - second) * factor,
                        second + (second - first) * factor,
                    ],
                    path: Path::Run(direction, (b - a).length() + 2.0 * extension),
                };
                far.solid(topo)?
            } else {
                sweep = concave.then_some(local);
                local.solid(topo)?
            }
        }
        EdgeCurve::Circle(circle) if analytic_rim(&surfaces, circle.normal()) => {
            let axis = circle.normal();
            let rotate = |p: Point3| {
                let v = p - circle.center();
                let angle = lo - mid;
                circle.center()
                    + v * angle.cos()
                    + axis.cross(v) * angle.sin()
                    + axis * axis.dot(v) * (1.0 - angle.cos())
            };
            // The third corner lies in the air behind the rim, where any
            // point of its line leaves the rim inside the triangle. One that
            // would reach the axis stops halfway to it, as a profile past its
            // axis sweeps through itself. A whole rim keeps that refusal: its
            // band is rebuilt where it fits, and a setback that did not fit
            // must not be cut instead.
            let behind = frames.into1 * distances[0] + frames.into2 * distances[1];
            let inward = behind.dot(middle - circle.center()) / circle.radius();
            let whole = data.start() == data.end();
            let behind = if whole || inward < circle.radius() - Tolerance::new().linear {
                behind
            } else {
                behind * (circle.radius() / (2.0 * inward))
            };
            let turned = Sweep {
                edge: rotate(middle),
                behind: rotate(middle - behind),
                contacts: contact.map(rotate),
                path: Path::Turn(circle.center(), axis, hi - lo),
            };
            sweep = concave.then_some(turned);
            turned.solid(topo)?
        }
        EdgeCurve::Line
        | EdgeCurve::Circle(_)
        | EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Ellipse(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => return Ok(None),
    };
    Ok(Some(Tool {
        solid: tool_solid,
        concave,
        supports: supports.to_vec(),
        radial: matches!(data.curve(), EdgeCurve::Circle(_)),
        plane: None,
        reach,
        sweep,
    }))
}

/// At a complete convex orthogonal corner the three bevels meet a triangular
/// cap. Its points are the intersections of the two setback lines on each
/// support face, just as in the planar boundary rebuild.
fn corner_tools(
    topo: &Topology,
    solid: SolidId,
    seeds: &[EdgeId],
    d1: f64,
    d2: f64,
) -> Result<Vec<Tool>, OperationsError> {
    let distances = seeds
        .iter()
        .map(|&edge| (edge, [d1, d2]))
        .collect_entity_map();
    corner_tools_with_distances(topo, solid, seeds, &distances)
}

fn corner_tools_with_distances(
    topo: &Topology,
    solid: SolidId,
    seeds: &[EdgeId],
    distances: &BTreeMap<EdgeId, [f64; 2]>,
) -> Result<Vec<Tool>, OperationsError> {
    let adjacency = topo.build_adjacency(solid)?;
    let edges = remus_topology::explorer::solid_edges(topo, solid)?;
    let mut vertices = BTreeMap::new();
    for &edge in &edges {
        let data = topo.edge(edge)?;
        vertices
            .entry(data.start())
            .or_insert_with(Vec::new)
            .push(edge);
        if data.end() != data.start() {
            vertices
                .entry(data.end())
                .or_insert_with(Vec::new)
                .push(edge);
        }
    }
    let mut result = Vec::new();
    for (vertex, incident) in vertices {
        if incident.len() != 3 || incident.iter().any(|edge| !seeds.contains(edge)) {
            continue;
        }
        let mut supports = BTreeMap::new();
        let mut pairs = Vec::new();
        let mut qualified = true;
        for edge in incident {
            if !matches!(topo.edge(edge)?.curve(), EdgeCurve::Line) {
                qualified = false;
                break;
            }
            let pair = adjacency.faces_for_edge(edge);
            if pair.len() != 2 || pair[0] == pair[1] {
                qualified = false;
                break;
            }
            for &face in pair {
                let Some(normal) = topo.face(face)?.effective_plane_normal() else {
                    qualified = false;
                    break;
                };
                supports.insert(face, normal);
            }
            pairs.push(([pair[0], pair[1]], distances[&edge]));
        }
        if !qualified || supports.len() != 3 {
            continue;
        }
        let faces: Vec<_> = supports.keys().copied().collect();
        let normals: Vec<_> = supports.values().copied().collect();
        if (0..3).any(|i| {
            (i + 1..3).any(|j| normals[i].dot(normals[j]).abs() > Tolerance::new().angular)
        }) {
            continue;
        }
        let point = topo.vertex(vertex)?.point();
        if !supporting_pair(
            topo,
            solid,
            point,
            normals[0],
            normals[1],
            normals[0].cross(normals[1]),
        )? || !supporting_pair(
            topo,
            solid,
            point,
            normals[0],
            normals[2],
            normals[0].cross(normals[2]),
        )? {
            continue;
        }
        let mut points = vec![point];
        for &face in &faces {
            let mut offset = Vec3::new(0.0, 0.0, 0.0);
            for (pair, distance) in &pairs {
                if pair[0] == face {
                    offset -= supports[&pair[1]] * distance[0];
                } else if pair[1] == face {
                    offset -= supports[&pair[0]] * distance[1];
                }
            }
            points.push(point + offset);
        }
        let mut normal = (points[2] - points[1])
            .cross(points[3] - points[1])
            .normalize()?;
        let outward = normals
            .iter()
            .copied()
            .fold(Vec3::new(0.0, 0.0, 0.0), |a, b| a + b);
        if normal.dot(outward) < 0.0 {
            normal = -normal;
        }
        result.push(Tool {
            solid,
            concave: false,
            supports: faces,
            radial: false,
            plane: Some((points[1], normal)),
            reach: None,
            sweep: None,
        });
    }
    Ok(result)
}

/// The half-spaces a chamfer's chip stays inside at one end of its edge
/// (`along` points out of the edge there). Never empty: an end the cutter
/// cannot read is bounded at the end vertex itself.
///
/// - Every planar end face that faces away from the edge bounds the chip
///   behind its plane; a face split into coplanar pieces gives one plane
///   however many pieces meet the vertex.
/// - A planar end face that does not face away has material past the end
///   along the edge's line, which no chip of this edge reaches: the chip
///   stays behind the vertex.
/// - Curved end faces (an edge running on tangentially into a round) let the
///   chip run onto them, no farther along the edge than their conservative
///   extent; an unknown extent stays behind the vertex.
/// - A ridge can continue between the supports even where a curved face
///   touches its split vertex. Follow only selected collinear pieces,
///   retaining incident face bounds. Stop at any unselected continuation.
fn end_half_spaces(
    topo: &Topology,
    solid: SolidId,
    edge: EdgeId,
    vertex: VertexId,
    supports: [FaceId; 2],
    along: Vec3,
    seeds: &[EdgeId],
) -> Result<Vec<(Point3, Vec3)>, OperationsError> {
    let tol = Tolerance::new();
    let faces = solid_faces(topo, solid)?;
    let adjacency = topo.build_adjacency(solid)?;
    let mut visited = std::iter::once(edge).collect_btree_set();
    let mut bounds = Vec::new();
    let mut vertex = vertex;
    loop {
        let at = topo.vertex(vertex)?.point();
        let mut ends = Vec::new();
        for &face in &faces {
            if supports.contains(&face) {
                continue;
            }
            let data = topo.face(face)?;
            let mut touches = false;
            for wire in std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied())
            {
                for oriented in topo.wire(wire)?.edges() {
                    let edge = topo.edge(oriented.edge())?;
                    touches |= edge.start() == vertex || edge.end() == vertex;
                }
            }
            if touches {
                ends.push(face);
            }
        }
        let mut curved = Vec::new();
        for &face in &ends {
            let data = topo.face(face)?;
            match data.effective_plane_normal() {
                Some(normal) if normal.dot(along) > tol.angular => bounds.push((at, normal)),
                Some(_) => {
                    bounds.push((at, along));
                    return Ok(bounds);
                }
                None => curved.push(face),
            }
        }
        if !curved.is_empty() {
            let extent = crate::measure::conservative_face_set_bounding_box(topo, &curved)?;
            let reach = [
                (along.x(), extent.min.x() - at.x(), extent.max.x() - at.x()),
                (along.y(), extent.min.y() - at.y(), extent.max.y() - at.y()),
                (along.z(), extent.min.z() - at.z(), extent.max.z() - at.z()),
            ]
            .into_iter()
            .map(|(n, lo, hi)| (n * lo).max(n * hi))
            .sum::<f64>();
            if !reach.is_finite() {
                bounds.push((at, along));
                return Ok(bounds);
            }
            bounds.push((at + along * reach.max(0.0), along));
        }
        // A face touching just the vertex does not give us permission
        // to cut through a different edge on the same two supports.
        let mut next = Vec::new();
        for (candidate, pair) in adjacency.edge_faces_iter() {
            if visited.contains(&candidate)
                || pair.len() != 2
                || !pair.contains(&supports[0])
                || !pair.contains(&supports[1])
            {
                continue;
            }
            let data = topo.edge(candidate)?;
            if data.start() == vertex || data.end() == vertex {
                next.push(candidate);
            }
        }
        if next.is_empty() && !ends.is_empty() {
            return Ok(bounds);
        }
        if let [following] = next.as_slice()
            && seeds.contains(following)
        {
            let data = topo.edge(*following)?;
            if matches!(data.curve(), EdgeCurve::Line) {
                visited.insert(*following);
                vertex = if data.start() == vertex {
                    data.end()
                } else {
                    data.start()
                };
                continue;
            }
        }
        bounds.push((at, along));
        return Ok(bounds);
    }
}

fn triangle(
    topo: &mut Topology,
    a: Point3,
    b: Point3,
    c: Point3,
) -> Result<FaceId, OperationsError> {
    let normal = (b - a).cross(c - a).normalize()?;
    let wire = make_polygon_wire(topo, &[a, b, c], Tolerance::new().linear)?;
    Ok(topo.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane {
            normal,
            d: normal.dot(a - Point3::new(0.0, 0.0, 0.0)),
        },
    )))
}

fn triangle_along(
    topo: &mut Topology,
    a: Point3,
    b: Point3,
    c: Point3,
    direction: Vec3,
) -> Result<FaceId, OperationsError> {
    if (b - a).cross(c - a).dot(direction) < 0.0 {
        triangle(topo, a, c, b)
    } else {
        triangle(topo, a, b, c)
    }
}

fn analytic_rim(surfaces: &[FaceSurface; 2], axis: Vec3) -> bool {
    let (plane, wall) = match &surfaces[0] {
        FaceSurface::Plane { .. } => (&surfaces[0], &surfaces[1]),
        FaceSurface::Nurbs(_)
        | FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => (&surfaces[1], &surfaces[0]),
    };
    let FaceSurface::Plane { normal, .. } = plane else {
        return false;
    };
    let wall_axis = match wall {
        FaceSurface::Cylinder(c) => c.axis(),
        FaceSurface::Cone(c) => c.axis(),
        FaceSurface::Plane { .. }
        | FaceSurface::Nurbs(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => return false,
    };
    normal.dot(axis).abs() > 1.0 - Tolerance::new().angular
        && wall_axis.dot(axis).abs() > 1.0 - Tolerance::new().angular
}

/// Complete curved-boundary bounds certify that extending the cutter cannot
/// enter a remote concave lobe. The temporary frame is rigid and keeps curves.
fn supporting_pair(
    topo: &Topology,
    solid: SolidId,
    point: Point3,
    n1: Vec3,
    n2: Vec3,
    direction: Vec3,
) -> Result<bool, OperationsError> {
    let tol = Tolerance::new();
    if n1.dot(n2).abs() > tol.angular {
        return Ok(false);
    }
    let mut shadow = topo.clone();
    let row = |n: Vec3| {
        [
            n.x(),
            n.y(),
            n.z(),
            -n.dot(point - Point3::new(0.0, 0.0, 0.0)),
        ]
    };
    crate::transform::transform_solid(
        &mut shadow,
        solid,
        &Mat4([row(n1), row(n2), row(direction), [0.0, 0.0, 0.0, 1.0]]),
    )?;
    let bounds = crate::measure::conservative_solid_bounding_box(&shadow, solid)?;
    Ok(bounds.max.x() <= tol.linear && bounds.max.y() <= tol.linear)
}

fn same_carrier(topo: &Topology, first: FaceId, second: FaceId) -> bool {
    let (Ok(a), Ok(b)) = (topo.face(first), topo.face(second)) else {
        return false;
    };
    let tol = Tolerance::new();
    match a.surface() {
        FaceSurface::Plane { normal: a, d: da } => {
            if let FaceSurface::Plane { normal: b, d: db } = b.surface() {
                (a.dot(*b) > 1.0 - tol.angular && (da - db).abs() <= tol.linear)
                    || (a.dot(*b) < -1.0 + tol.angular && (da + db).abs() <= tol.linear)
            } else {
                false
            }
        }
        FaceSurface::Cylinder(a) => {
            if let FaceSurface::Cylinder(b) = b.surface() {
                a.axis().dot(b.axis()).abs() > 1.0 - tol.angular
                    && (a.radius() - b.radius()).abs() <= tol.linear
                    && (b.origin() - a.origin()).cross(a.axis()).length() <= tol.linear
            } else {
                false
            }
        }
        FaceSurface::Cone(a) => {
            if let FaceSurface::Cone(b) = b.surface() {
                a.axis().dot(b.axis()) > 1.0 - tol.angular
                    && (a.apex() - b.apex()).length() <= tol.linear
                    && (a.half_angle() - b.half_angle()).abs() <= tol.angular
            } else {
                false
            }
        }
        FaceSurface::Nurbs(_) | FaceSurface::Sphere(_) | FaceSurface::Torus(_) => false,
    }
}

#[cfg(test)]
mod end_tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use crate::compound_ops::fuse_solids;
    use crate::heal::unify_faces_checked;
    use crate::primitives::{make_box, make_cylinder};
    use crate::transform::transform_solid;

    #[test]
    fn a_tangent_boss_cannot_mask_the_unselected_straight_continuation() {
        let mut topo = Topology::new();
        let block = make_box(&mut topo, 53.0, 69.0, 26.0).unwrap();
        transform_solid(&mut topo, block, &Mat4::translation(-7.0, -3.0, 0.0)).unwrap();
        let boss = make_cylinder(&mut topo, 6.0, 39.0).unwrap();
        transform_solid(&mut topo, boss, &Mat4::translation(22.0, 60.0, 0.0)).unwrap();
        let solid = fuse_solids(&mut topo, &[block, boss]).unwrap();
        unify_faces_checked(&mut topo, solid).unwrap();
        assert!(
            crate::validate::validate_solid(&topo, solid)
                .unwrap()
                .is_valid()
        );

        // The cylinder touches the split at (22, 66, 26). Its extent
        // reaches six units past the split in either direction.
        let split = Point3::new(22.0, 66.0, 26.0);
        let mut pieces = Vec::new();
        for id in remus_topology::explorer::solid_edges(&topo, solid).unwrap() {
            let edge = topo.edge(id).unwrap();
            if !matches!(edge.curve(), EdgeCurve::Line) {
                continue;
            }
            for (v, far) in [(edge.start(), edge.end()), (edge.end(), edge.start())] {
                let at = topo.vertex(v).unwrap().point();
                let dir = (at - topo.vertex(far).unwrap().point())
                    .normalize()
                    .unwrap();
                if (at - split).length() < 1e-8 && dir.x().abs() > 0.999 {
                    pieces.push((id, v, dir));
                }
            }
        }
        assert_eq!(pieces.len(), 2);
        let adjacency = topo.build_adjacency(solid).unwrap();
        let both = [pieces[0].0, pieces[1].0];
        for (id, v, dir) in pieces {
            let supports = adjacency.faces_for_edge(id).try_into().unwrap();
            let allows = |seeds: &[EdgeId]| {
                let bounds = end_half_spaces(&topo, solid, id, v, supports, dir, seeds).unwrap();
                bounds
                    .iter()
                    .all(|(p, n)| (split + dir - *p).dot(*n) <= Tolerance::new().linear)
            };
            // The boss extent alone also admits this point. Require the
            // far block face to bound the selected chain in each direction.
            let terminal_x = if dir.x() > 0.0 { 46.0 } else { -7.0 };
            let bounds = end_half_spaces(&topo, solid, id, v, supports, dir, &both).unwrap();
            assert!(bounds.iter().any(|(p, n)| {
                (p.x() - terminal_x).abs() <= Tolerance::new().linear
                    && n.dot(dir) > 1.0 - Tolerance::new().angular
            }));
            assert!(allows(&both));
            assert!(!allows(&[id]));
        }
    }
}
