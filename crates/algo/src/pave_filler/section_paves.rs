//! Put paves on face–face section curves and drop the pieces that lie off a
//! trimmed curved face (B7).
//!
//! Phase FF gives every section curve ONE pave block from its two ends, and
//! [`super::make_blocks`] splits only operand-edge blocks, so a section never
//! learns where it crosses the boundary of a face it lies on. The plane-face
//! paths make up for that per face (line clips, the split registry), and the
//! analytic extent phase FF restricts curved sections with is a height band
//! plus an angular gap. That extent is the face only while the face is a
//! chart rectangle: it knows nothing of a HOLE in a cylinder wall, nor of a
//! BAY an earlier cut left in the wall's outer wire. A section entering
//! either reached both faces whole, each face decided alone what to keep, and
//! the two disagreed.
//!
//! This pass runs after the operand edges have been split and before
//! `link_existing`/`make_split_edges`:
//!
//! 1. For every section curve with a face that is a TRIMMED analytic curved
//!    face (it has hole wires, or its outer wire is not a chart rectangle),
//!    the pave vertices on that face's trimming edges that lie on the curve
//!    (within the weld band: marched geometry is good to ~1e-6) become extra
//!    paves of the curve's block.
//! 2. The block is split locally, preserving geometrically distinct paves
//!    even when their native parameters differ by less than 1e-10.
//! 3. A leaf is dropped for BOTH faces only with a whole-interval certificate
//!    of exclusion. Outward-rounded Bernstein balls cover every knot span;
//!    each ball is strictly off one of the two faces, the trimmed one or a
//!    planar partner, or has a one-sided endpoint graph certificate. Weld
//!    balls alone never authorize a drop. Strict transverse
//!    flow refuses grazing; contact uncertainty is bounded in arc length at
//!    the linear tolerance. Samples can only retain a leaf.
//!    Unavailable bounds, projection singularities and exhausted work keep it.
//!    Cylinder projection is bounded here; other carriers retain their leaves.
//!
//! A curve the pass changes is marked [`IntersectionCurveDS::paved`]; its
//! `pave_blocks` then lists the surviving leaves, which the builder feeds as
//! one section per leaf, each carrying its pave-block id. Every other curve
//! is left exactly as phase FF made it — in particular every curve between
//! two faces that are chart rectangles or planes, whose calibrated per-face
//! handling this pass does not touch, with one exception: phase FF keeps a
//! ruling of a whole wall in a planar face's plane also where it runs beside
//! that face. The plane's own handling drops it; the wall would keep it as an
//! edge no other face has. It is dropped here for both, whole or not at all.

use std::collections::BTreeMap;
use std::f64::consts::TAU;

use remus_math::compact_sort::CompactSort;
use remus_math::context::OperationContext;
use remus_math::det_hash::DetHashMap;
use remus_math::nurbs::{NurbsCurve, reuse::bound_curve_position};
use remus_math::tolerance::Tolerance;
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::vertex::VertexId;
use remus_topology::wire::WireId;

use crate::chart_trim::{ChartLoop, PlaneRegion, chart_loop, chart_v_periodic, exclusion_loop};
use crate::ds::{GfaArena, IntersectionCurveDS, Pave, PaveBlockId};
use crate::error::AlgoError;

mod endpoint_certificate;

/// Weld-band multiple of the linear tolerance: a pave vertex minted on a
/// marched edge sits up to ~1e-6 off the exact section it lies on.
const WELD_FACTOR: f64 = 100.0;

/// Cheap material probes can only retain a leaf; deletion needs a certificate.
const LEAF_PROBES: [f64; 3] = [0.25, 0.5, 0.75];

/// An analytic curved face whose trimmed region is not a chart rectangle,
/// with the pave vertices on its trimming edges.
struct TrimmedFace {
    surface: FaceSurface,
    v_periodic: bool,
    /// The outer wire, when it closes in the chart and is not a rectangle
    /// there. `None` leaves the outer boundary to phase FF's extent, which is
    /// exact for a rectangle.
    outer: Option<ChartLoop>,
    /// Inner wires that close in the chart: ordinary holes.
    holes: Vec<ChartLoop>,
    /// Refined outlines used only by whole-leaf certificates: `true` for a
    /// hole, `false` for the exterior of the outer outline.
    exclusion: Vec<(ChartLoop, bool)>,
    /// Resolved pave vertices on the trimming edges, ascending by id.
    vertices: Vec<(VertexId, Point3)>,
    /// Native trimming traces and their resolved contacts, for one-sided
    /// endpoint exclusion. The sampled outline cannot decide the contact.
    boundaries: Vec<endpoint_certificate::Boundary>,
    /// Every edge of the outlines in `outer` and `holes` on its exact curve,
    /// for the boundary-riding test.
    traces: Vec<Trace>,
}

/// One trimming edge on its exact curve over its native interval.
struct Trace {
    curve: EdgeCurve,
    domain: (f64, f64),
    /// Native start and end points.
    ends: (Point3, Point3),
    /// A NURBS trace's trimmed span as its own curve: projecting the whole
    /// carrier finds its global foot, which can lie in the excluded part.
    span: Option<NurbsCurve>,
}

impl Trace {
    fn of(topo: &Topology, edge_id: EdgeId) -> Option<Self> {
        let edge = topo.edge(edge_id).ok()?;
        let domain = edge.strict_domain().ok()?;
        Some(Self {
            span: match edge.curve() {
                EdgeCurve::NurbsCurve(n) => crate::chart_trim::nurbs_span(n, domain),
                EdgeCurve::Line
                | EdgeCurve::Circle(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_) => None,
            },
            curve: edge.curve().clone(),
            domain,
            ends: (
                topo.vertex(edge.start()).ok()?.point(),
                topo.vertex(edge.end()).ok()?.point(),
            ),
        })
    }

    fn at(&self, t: f64) -> Point3 {
        let (t0, t1) = self.domain;
        match &self.curve {
            EdgeCurve::Line => self.ends.0 + (self.ends.1 - self.ends.0) * ((t - t0) / (t1 - t0)),
            curve @ (EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_)) => curve.evaluate_with_endpoints(t, self.ends.0, self.ends.1),
        }
    }

    /// Distance from `p` to a point OF the exact trace: the projection's foot
    /// on the trace's span (for a NURBS, a projection onto the span itself),
    /// else the nearer end. It never
    /// understates the distance, so it can witness proximity but not
    /// separation.
    fn witness_distance(&self, p: Point3) -> f64 {
        let (t0, t1) = self.domain;
        let (lo, hi) = (t0.min(t1), t0.max(t1));
        let in_span = |t: f64| (lo..=hi).contains(&t);
        let foot = match &self.curve {
            EdgeCurve::Line => {
                let d = self.ends.1 - self.ends.0;
                let len_sq = d.length_squared();
                (len_sq > 0.0)
                    .then(|| self.ends.0 + d * ((p - self.ends.0).dot(d) / len_sq).clamp(0.0, 1.0))
            }
            EdgeCurve::Circle(c) => Some(lo + (c.project(p) - lo).rem_euclid(TAU))
                .filter(|&t| in_span(t))
                .map(|t| self.at(t)),
            EdgeCurve::Ellipse(e) => Some(lo + (e.project(p) - lo).rem_euclid(TAU))
                .filter(|&t| in_span(t))
                .map(|t| self.at(t)),
            // The span's own nearest point: the whole carrier's can lie in
            // the part the trim excludes.
            EdgeCurve::NurbsCurve(_) => self.span.as_ref().and_then(|span| {
                remus_math::nurbs::projection::project_point_to_curve(span, p, 1e-12)
                    .ok()
                    .filter(|hit| in_span(hit.parameter))
                    .map(|hit| hit.point)
            }),
            EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => None,
        };
        let ends = (p - self.at(t0)).length().min((p - self.at(t1)).length());
        foot.map_or(ends, |q| (p - q).length().min(ends))
    }
}

impl TrimmedFace {
    /// A point can select the off-face component only with positive clearance
    /// from the certified boundary enclosure. It cannot certify a leaf alone.
    fn clearance(&self, p: Point3) -> Option<f64> {
        let uv = self.surface.project_point(p)?;
        let clearance =
            |outline: &ChartLoop| (outline.distance(p) - 2.0 * outline.sagitta).next_down();
        self.exclusion
            .iter()
            .filter(|(outline, inside)| outline.contains(uv, self.v_periodic) == *inside)
            .map(|(outline, _)| clearance(outline))
            .filter(|d| d.is_finite() && *d > 0.0)
            .max_by(f64::total_cmp)
    }

    /// Whether `p` is PROVEN within `band` of the exact boundary: some point
    /// of a trimming edge's own curve lies that close. A whole-outline chord
    /// bound cannot stand in for the distance: the coarsest chord anywhere on
    /// the outline (a rim's, ~0.0086 on a unit wall) would make every point
    /// of a thin wall "near", and a real crossing would lose its pave.
    /// Undecided reads as not near, which keeps the pave.
    fn near_boundary(&self, p: Point3, band: f64) -> bool {
        // The exact boundary lies within each outline's whole-interval chord
        // bound of it, so a point that far from every outline is not near.
        let possible = self
            .outer
            .iter()
            .chain(self.holes.iter())
            .any(|outline| outline.distance(p) - outline.sagitta <= band);
        possible
            && self
                .traces
                .iter()
                .any(|trace| trace.witness_distance(p) <= band)
    }
}

/// Collect the resolved pave vertices on the edges of `wire_id` into `out`,
/// leaving out seam edges (an edge the wire runs both ways is no boundary of
/// the face's region).
fn trimming_vertices(
    topo: &Topology,
    arena: &GfaArena,
    wire_id: WireId,
    out: &mut BTreeMap<VertexId, Point3>,
) {
    let Ok(wire) = topo.wire(wire_id) else {
        return;
    };
    let mut uses: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for oe in wire.edges() {
        *uses.entry(oe.edge()).or_default() += 1;
    }
    for (&edge_id, &count) in &uses {
        if count != 1 {
            continue;
        }
        let mut ends: Vec<VertexId> = Vec::new();
        if let Some(pb_ids) = arena.edge_pave_blocks.get(&edge_id) {
            for leaf in arena.collect_leaf_pave_blocks(pb_ids) {
                if let Some(pb) = arena.pave_blocks.get(leaf) {
                    ends.push(pb.start.vertex);
                    ends.push(pb.end.vertex);
                }
            }
        } else if let Ok(edge) = topo.edge(edge_id) {
            ends.push(edge.start());
            ends.push(edge.end());
        }
        for vid in ends {
            let vid = arena.resolve_vertex(vid);
            if let Ok(v) = topo.vertex(vid) {
                out.insert(vid, v.point());
            }
        }
    }
}

/// `face_id` as a trimmed curved face; `None` for a plane, a NURBS face, and
/// an analytic face that is a chart rectangle without holes (whose extent
/// phase FF already knows exactly).
fn trimmed_face(
    topo: &Topology,
    arena: &GfaArena,
    face_id: FaceId,
    tol: Tolerance,
) -> Option<TrimmedFace> {
    let face = topo.face(face_id).ok()?;
    let surface = face.surface();
    let v_periodic = chart_v_periodic(surface)?;
    let mut vertices: BTreeMap<VertexId, Point3> = BTreeMap::new();
    let mut traces = Vec::new();
    let mut add_traces = |wire_id: WireId| -> Option<()> {
        for oe in topo.wire(wire_id).ok()?.edges() {
            traces.push(Trace::of(topo, oe.edge())?);
        }
        Some(())
    };
    let outer = chart_loop(topo, surface, face.outer_wire(), tol)
        .filter(|outline| !outline.is_chart_rectangle());
    if outer.is_some() {
        trimming_vertices(topo, arena, face.outer_wire(), &mut vertices);
        // An edge without a trace only withholds proximity witnesses.
        let _ = add_traces(face.outer_wire());
    }
    let mut holes = Vec::new();
    for &wire_id in face.inner_wires() {
        if let Some(hole) = chart_loop(topo, surface, wire_id, tol) {
            holes.push(hole);
            trimming_vertices(topo, arena, wire_id, &mut vertices);
            let _ = add_traces(wire_id);
        }
    }
    if outer.is_none() && holes.is_empty() {
        return None;
    }
    let error = tol.linear * WELD_FACTOR / 8.0;
    let mut exclusion = Vec::new();
    let mut boundaries = Vec::new();
    let mut complete_boundary = true;
    for (wire, inside) in outer
        .iter()
        .map(|_| (face.outer_wire(), false))
        .chain(face.inner_wires().iter().map(|&wire| (wire, true)))
    {
        let Some(outline) = chart_loop(topo, surface, wire, tol) else {
            continue;
        };
        let certified = if outline.sagitta <= error {
            Some(outline)
        } else {
            exclusion_loop(topo, surface, wire, error)
        };
        if let Some(outline) = certified {
            exclusion.push((outline, inside));
            if let Some(traces) = endpoint_certificate::boundaries(topo, arena, wire) {
                boundaries.extend(traces);
            } else {
                complete_boundary = false;
            }
        }
    }
    if !complete_boundary {
        boundaries.clear();
    }
    Some(TrimmedFace {
        surface: surface.clone(),
        v_periodic,
        exclusion,
        outer,
        holes,
        vertices: vertices.into_iter().collect(),
        boundaries,
        traces,
    })
}

/// Parameter of the point of `curve` nearest `p` within `(t0, t1)`, and that
/// point. `None` for carriers the pass does not pave.
fn project_on_section(
    curve: &EdgeCurve,
    (t0, t1): (f64, f64),
    (p0, p1): (Point3, Point3),
    p: Point3,
) -> Option<(f64, Point3)> {
    match curve {
        EdgeCurve::Line => {
            let d = p1 - p0;
            let len_sq = d.length_squared();
            if len_sq <= 0.0 {
                return None;
            }
            let s = ((p - p0).dot(d) / len_sq).clamp(0.0, 1.0);
            Some(((t1 - t0).mul_add(s, t0), p0 + d * s))
        }
        EdgeCurve::Circle(c) => {
            let t = t0 + (c.project(p) - t0).rem_euclid(TAU);
            (t <= t1).then(|| (t, curve.evaluate_with_endpoints(t, p0, p1)))
        }
        EdgeCurve::Ellipse(e) => {
            let t = t0 + (e.project(p) - t0).rem_euclid(TAU);
            (t <= t1).then(|| (t, curve.evaluate_with_endpoints(t, p0, p1)))
        }
        EdgeCurve::NurbsCurve(n) => {
            let proj = remus_math::nurbs::projection::project_point_to_curve(n, p, 1e-12).ok()?;
            (proj.parameter >= t0 && proj.parameter <= t1).then_some((proj.parameter, proj.point))
        }
        EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => None,
    }
}

fn is_plane(topo: &Topology, face: FaceId) -> Result<bool, AlgoError> {
    Ok(matches!(
        topo.face(face)?.surface(),
        FaceSurface::Plane { .. }
    ))
}

/// Put trimming-edge paves on the section curves of trimmed curved faces,
/// split the curves' pave blocks there, and drop the leaves that lie off
/// such a face. A straight section of a planar and an untrimmed curved face
/// is dropped where all of it lies off the planar one.
///
/// # Errors
///
/// Returns [`AlgoError`] if a topology lookup fails.
pub fn perform(topo: &Topology, tol: Tolerance, arena: &mut GfaArena) -> Result<(), AlgoError> {
    let weld = tol.linear * WELD_FACTOR;
    let mut faces: DetHashMap<FaceId, Option<TrimmedFace>> = DetHashMap::default();
    let mut regions: DetHashMap<FaceId, Option<PlaneRegion>> = DetHashMap::default();

    for index in 0..arena.curves.len() {
        let (face_a, face_b) = (arena.curves[index].face_a, arena.curves[index].face_b);
        for face_id in [face_a, face_b] {
            faces
                .entry(face_id)
                .or_insert_with(|| trimmed_face(topo, arena, face_id, tol));
        }
        let trimmed: Vec<&TrimmedFace> = [face_a, face_b]
            .iter()
            .filter_map(|face_id| faces.get(face_id).and_then(Option::as_ref))
            .collect();
        if trimmed.is_empty()
            && !(matches!(arena.curves[index].curve, EdgeCurve::Line)
                && is_plane(topo, face_a)? != is_plane(topo, face_b)?)
        {
            continue;
        }
        let Some((root, paves)) = section_paves(topo, arena, &arena.curves[index], &trimmed, weld)?
        else {
            continue;
        };
        for face_id in [face_a, face_b] {
            regions
                .entry(face_id)
                .or_insert_with(|| PlaneRegion::of(topo, face_id));
        }
        let flat: Vec<&PlaneRegion> = [face_a, face_b]
            .iter()
            .filter_map(|face_id| regions.get(face_id).and_then(Option::as_ref))
            .collect();
        let split = !paves.is_empty();
        let leaves = if split {
            if let Some(pb) = arena.pave_blocks.get_mut(root) {
                pb.extra_paves = paves;
            }
            split_section(arena, root)
        } else {
            vec![root]
        };
        let mut kept = Vec::with_capacity(leaves.len());
        for &leaf in &leaves {
            if !leaf_off_face(
                topo,
                arena,
                &arena.curves[index].curve,
                leaf,
                (&trimmed, &flat),
                weld,
            )? {
                kept.push(leaf);
            }
        }
        if !split && kept.len() == leaves.len() {
            continue;
        }
        log::debug!(
            "section_paves: curve#{index} has {} leaf block(s), {} kept",
            leaves.len(),
            kept.len()
        );
        let curve = &mut arena.curves[index];
        curve.pave_blocks = kept;
        curve.paved = true;
    }
    Ok(())
}

/// The root block of `curve_ds` and the trimming-edge pave vertices lying on
/// the curve strictly inside its span, ascending along it. `None` when the
/// curve is not one the pass handles.
fn section_paves(
    topo: &Topology,
    arena: &GfaArena,
    curve_ds: &IntersectionCurveDS,
    trimmed: &[&TrimmedFace],
    weld: f64,
) -> Result<Option<(PaveBlockId, Vec<Pave>)>, AlgoError> {
    // Only a curve still in the state phase FF left it in: one unsplit block.
    let [root] = curve_ds.pave_blocks.as_slice() else {
        return Ok(None);
    };
    let Some(pb) = arena.pave_blocks.get(*root) else {
        return Ok(None);
    };
    if !pb.children.is_empty() || !pb.extra_paves.is_empty() {
        return Ok(None);
    }
    if matches!(
        curve_ds.curve,
        EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_)
    ) {
        return Ok(None);
    }
    let (t0, t1) = pb.parameter_range();
    if !(t0.is_finite() && t1.is_finite() && t1 > t0) {
        return Ok(None);
    }
    let start_v = arena.resolve_vertex(pb.start.vertex);
    let end_v = arena.resolve_vertex(pb.end.vertex);
    let p0 = topo.vertex(start_v)?.point();
    let p1 = topo.vertex(end_v)?.point();

    let bbox = super::helpers::conservative_curve_aabb(&curve_ds.curve, p0, p1)
        .map(|bbox| bbox.expanded(weld + super::helpers::coordinate_slack(bbox)));

    let mut hits: Vec<(f64, VertexId, Point3)> = Vec::new();
    for face in trimmed {
        for &(vid, point) in &face.vertices {
            if vid == start_v || vid == end_v || hits.iter().any(|&(_, seen, _)| seen == vid) {
                continue;
            }
            if bbox.is_some_and(|bbox| !bbox.contains_point(point)) {
                continue;
            }
            if (point - p0).length() <= weld || (point - p1).length() <= weld {
                continue;
            }
            let Some((t, foot)) = project_on_section(&curve_ds.curve, (t0, t1), (p0, p1), point)
            else {
                continue;
            };
            if (foot - point).length() > weld || !pb.contains_parameter_interior(t, 0.0) {
                continue;
            }
            hits.push((t, vid, point));
        }
    }
    // Deterministic order along the curve; ties by vertex id.
    hits.compact_sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.index().cmp(&b.1.index())));
    let mut paves: Vec<Pave> = Vec::new();
    let mut last_point: Option<Point3> = None;
    for (t, vid, point) in hits {
        if last_point.is_some_and(|q| (q - point).length() <= weld) {
            continue;
        }
        paves.push(Pave::new(vid, t));
        last_point = Some(point);
    }
    // Distinct model points at an indistinguishable parameter are unresolved.
    // Keep the original curve rather than invent a zero-width material leaf.
    if paves.windows(2).any(|w| w[0].parameter >= w[1].parameter) {
        return Ok(None);
    }
    // A pave marks where the section CROSSES a trimming edge. A section that
    // rides the boundary through a vertex of it (a cap plane's circle lying
    // along a patch's own rim arcs, two of which meet there) crosses nothing
    // at that vertex, and the builder's re-trace handling is calibrated on
    // the whole section: the midpoints of both pieces beside such a vertex
    // lie on the boundary, and the vertex is not paved.
    let at = |t: f64| match &curve_ds.curve {
        EdgeCurve::Line => p0 + (p1 - p0) * ((t - t0) / (t1 - t0)),
        curve @ (EdgeCurve::Circle(_)
        | EdgeCurve::Ellipse(_)
        | EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_)) => curve.evaluate_with_endpoints(t, p0, p1),
    };
    let rides = |t: f64| {
        let p = at(t);
        trimmed.iter().any(|face| face.near_boundary(p, weld))
    };
    let bounds: Vec<f64> = std::iter::once(t0)
        .chain(paves.iter().map(|pave| pave.parameter))
        .chain(std::iter::once(t1))
        .collect();
    let mut crossing = Vec::with_capacity(paves.len());
    for (k, pave) in paves.into_iter().enumerate() {
        let before = f64::midpoint(bounds[k], bounds[k + 1]);
        let after = f64::midpoint(bounds[k + 1], bounds[k + 2]);
        if !(rides(before) && rides(after)) {
            crossing.push(pave);
        }
    }
    Ok(Some((*root, crossing)))
}

/// Split section blocks without the operand splitter's parameter-space weld.
/// `section_paves` has already welded in MODEL space and sorted strictly.
fn split_section(arena: &mut GfaArena, root: PaveBlockId) -> Vec<PaveBlockId> {
    let Some(pb) = arena.pave_blocks.get(root).cloned() else {
        return vec![root];
    };
    let mut previous = pb.start;
    let mut children = Vec::with_capacity(pb.extra_paves.len() + 1);
    for next in pb
        .extra_paves
        .iter()
        .copied()
        .chain(std::iter::once(pb.end))
    {
        children.push(arena.pave_blocks.alloc(crate::ds::PaveBlock::new(
            pb.original_edge,
            previous,
            next,
        )));
        previous = next;
    }
    if let Some(pb) = arena.pave_blocks.get_mut(root) {
        pb.children.clone_from(&children);
    }
    children
}

/// Enclose the ENTIRE interval in a ball, including every NURBS knot span.
/// Bernstein failure, nonfinite arithmetic and unsupported carriers retain it.
fn section_ball(
    curve: &EdgeCurve,
    range: (f64, f64),
    ends: (Point3, Point3),
) -> Option<(Point3, f64)> {
    let (a, b) = range;
    let m = f64::midpoint(a, b);
    let center = match curve {
        EdgeCurve::Line => ends.0 + (ends.1 - ends.0) * 0.5,
        EdgeCurve::Circle(_)
        | EdgeCurve::Ellipse(_)
        | EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => curve.evaluate_with_endpoints(m, ends.0, ends.1),
    };
    let radius = match curve {
        EdgeCurve::Line => (ends.1 - ends.0).length() * 0.5,
        EdgeCurve::Circle(c) => c.radius() * ((b - a) * 0.5).min(2.0),
        EdgeCurve::Ellipse(e) => e.semi_major().max(e.semi_minor()) * ((b - a) * 0.5).min(2.0),
        EdgeCurve::NurbsCurve(n) => {
            let constant =
                NurbsCurve::new(1, vec![a, a, b, b], vec![center; 2], vec![1.0; 2]).ok()?;
            bound_curve_position(n, &constant, range, 1_000_000, &OperationContext::default())
                .ok()?
        }
        EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => return None,
    };
    let scale = center
        .0
        .iter()
        .chain(ends.0.0.iter())
        .chain(ends.1.0.iter())
        .fold(radius.abs().max(1.0), |s, x| s.max(x.abs()));
    let radius = (radius + 1e-14 * scale).next_up();
    (radius.is_finite() && center.0.iter().all(|x| x.is_finite())).then_some((center, radius))
}

/// Prove exclusion over a cover of the complete leaf, never from probes.
/// Every accepted ball lies off one of the two faces with positive margin, not
/// always the same one: a section on a wall runs on past the end of a flat
/// face where that end lies in a hole of the wall, and off the wall there.
/// A resolved contact needs a one-sided graph certificate, including strict
/// transversality; its weld ball alone says nothing about exclusion.
/// Exhausting either finite budget means KEEP.
fn leaf_off_face(
    topo: &Topology,
    arena: &GfaArena,
    curve: &EdgeCurve,
    leaf: PaveBlockId,
    (trimmed, flat): (&[&TrimmedFace], &[&PlaneRegion]),
    weld: f64,
) -> Result<bool, AlgoError> {
    let Some(pb) = arena.pave_blocks.get(leaf) else {
        return Ok(false);
    };
    let (ta, tb) = pb.parameter_range();
    let start = topo.vertex(arena.resolve_vertex(pb.start.vertex))?.point();
    let end = topo.vertex(arena.resolve_vertex(pb.end.vertex))?.point();
    let at = |t: f64| match curve {
        EdgeCurve::Line => start + (end - start) * ((t - ta) / (tb - ta)),
        EdgeCurve::Circle(_)
        | EdgeCurve::Ellipse(_)
        | EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => curve.evaluate_with_endpoints(t, start, end),
    };
    // Probes may only KEEP. They are a cheap way to avoid certification
    // when the leaf plainly contains material or rides the boundary.
    if LEAF_PROBES.iter().any(|&f| {
        let p = at((tb - ta).mul_add(f, ta));
        trimmed.iter().all(|face| face.clearance(p).is_none())
            && !flat.iter().any(|face| face.excludes(p, 0.0))
    }) {
        return Ok(false);
    }
    let start_id = arena.resolve_vertex(pb.start.vertex);
    let end_id = arena.resolve_vertex(pb.end.vertex);
    let mut pending = vec![(ta, tb, 0)];
    for _ in 0..4096 {
        let Some((a, b, depth)) = pending.pop() else {
            return Ok(true);
        };
        let Some((center, radius)) = section_ball(curve, (a, b), (at(a), at(b))) else {
            return Ok(false);
        };
        if flat
            .iter()
            .any(|face| face.excludes(center, radius + weld / WELD_FACTOR))
            || trimmed.iter().any(|face| {
                [
                    (start_id, start, (ta, b), false),
                    (end_id, end, (a, tb), true),
                ]
                .iter()
                .any(|&(id, point, range, reverse)| {
                    ((center - point).length() + radius).next_up() < weld
                        && endpoint_certificate::excludes(
                            face,
                            curve,
                            range,
                            (at(range.0), at(range.1)),
                            id,
                            reverse,
                            weld / WELD_FACTOR,
                        )
                }) || off_cylinder_face(face, center, radius)
            })
        {
            continue;
        }
        let m = f64::midpoint(a, b);
        if m <= a || m >= b || depth >= 48 {
            return Ok(false);
        }
        pending.extend([(m, b, depth + 1), (a, m, depth + 1)]);
    }
    Ok(pending.is_empty())
}

/// Whether every point of a ball, carried onto a trimmed cylinder face's
/// carrier, is proven off the face. `false` for other carriers.
///
/// Projection onto a cylinder is Lipschitz on a ball clear of its axis: axial
/// factor 1, radial factor R / min(radius). This also covers marched sections
/// slightly off the carrier.
fn off_cylinder_face(face: &TrimmedFace, center: Point3, radius: f64) -> bool {
    let FaceSurface::Cylinder(c) = &face.surface else {
        return false;
    };
    let q = center - c.origin();
    let radial = q - c.axis() * q.dot(c.axis());
    let scale = center
        .0
        .iter()
        .chain(c.origin().0.iter())
        .fold(c.radius().max(1.0), |s, x| s.max(x.abs()));
    let slack = 1e-14 * scale;
    let minimum_radius = (radial.length() - radius - slack).next_down();
    if minimum_radius <= 0.0 {
        return false;
    }
    let (u, v) = c.project_point(center);
    let projected = c.evaluate(u, v);
    let projected_radius = (radius * (c.radius() / minimum_radius).max(1.0) + slack).next_up();
    face.clearance(projected)
        .is_some_and(|d| d > projected_radius)
}

#[cfg(test)]
mod tests {
    //! Closed-form oracles on a unit cylinder wall (axis z). The trimming is
    //! a chart rectangle `u ∈ [u0, u0 + 1]` between two heights — a hole in
    //! the wall, or a bay notched into its top rim — so every crossing of a
    //! section with it is known exactly and each expected pave parameter is
    //! written by hand.
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use remus_math::aabb::Aabb3;
    use remus_math::curves::Circle3D;
    use remus_math::surfaces::CylindricalSurface;
    use remus_math::vec::Vec3;
    use remus_topology::edge::Edge;
    use remus_topology::face::Face;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    use super::*;

    const TOL: f64 = 1e-7;
    const ZERO: Vec3 = Vec3::new(0.0, 0.0, 0.0);

    struct Fixture {
        topo: Topology,
        arena: GfaArena,
        cyl: CylindricalSurface,
        wall: FaceId,
        other: FaceId,
        /// Trimming edges: lower arc, right generator, left generator (and,
        /// for a hole, the upper arc last).
        trim: Vec<EdgeId>,
        /// The wall's seam edge, when its outer wire is cut open.
        seam: Option<EdgeId>,
    }

    fn cylinder() -> CylindricalSurface {
        CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap()
    }

    /// The iso-`v` circle of `cyl` at height `z`, parameterised by the
    /// cylinder's own `u`.
    fn ring(cyl: &CylindricalSurface, z: f64) -> Circle3D {
        let center = Point3::new(0.0, 0.0, z);
        let circle = Circle3D::new_with_ref(
            center,
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            cyl.evaluate(0.0, z) - center,
        )
        .unwrap();
        for u in [0.3, 1.7, 4.0] {
            assert!((circle.evaluate(u) - cyl.evaluate(u, z)).length() < 1e-12);
        }
        circle
    }

    fn arc(
        topo: &mut Topology,
        arena: &mut GfaArena,
        cyl: &CylindricalSurface,
        z: f64,
        (from, a): (VertexId, f64),
        (to, b): (VertexId, f64),
    ) -> EdgeId {
        let mut edge = Edge::new(from, to, EdgeCurve::Circle(ring(cyl, z)));
        edge.set_trim(Some((a, b)));
        let edge = topo.add_edge(edge);
        arena.init_edge_pave_block(edge, from, a, to, b);
        edge
    }

    fn line(topo: &mut Topology, arena: &mut GfaArena, from: VertexId, to: VertexId) -> EdgeId {
        let edge = topo.add_edge(Edge::new(from, to, EdgeCurve::Line));
        arena.init_edge_pave_block(edge, from, 0.0, to, 1.0);
        edge
    }

    fn closed_ring_wire(topo: &mut Topology, cyl: &CylindricalSurface, z: f64) -> WireId {
        let seam = topo.add_vertex(Vertex::new(cyl.evaluate(0.0, z), TOL));
        let mut edge = Edge::new(seam, seam, EdgeCurve::Circle(ring(cyl, z)));
        edge.set_trim(Some((0.0, TAU)));
        let edge = topo.add_edge(edge);
        topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap())
    }

    fn other_face(topo: &mut Topology, cyl: &CylindricalSurface) -> FaceId {
        let outer = closed_ring_wire(topo, cyl, 9.0);
        topo.add_face(Face::new(
            outer,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 9.0,
            },
        ))
    }

    /// A wall with the rectangular hole `u ∈ [u0, u0 + 1] × v ∈ [1, 3]`.
    fn holed(u0: f64) -> Fixture {
        let mut topo = Topology::new();
        let mut arena = GfaArena::new();
        let cyl = cylinder();
        let (u1, v0, v1) = (u0 + 1.0, 1.0, 3.0);
        let a = topo.add_vertex(Vertex::new(cyl.evaluate(u0, v0), TOL));
        let b = topo.add_vertex(Vertex::new(cyl.evaluate(u1, v0), TOL));
        let c = topo.add_vertex(Vertex::new(cyl.evaluate(u1, v1), TOL));
        let d = topo.add_vertex(Vertex::new(cyl.evaluate(u0, v1), TOL));
        let bottom = arc(&mut topo, &mut arena, &cyl, v0, (a, u0), (b, u1));
        let right = line(&mut topo, &mut arena, b, c);
        let top = arc(&mut topo, &mut arena, &cyl, v1, (d, u0), (c, u1));
        let left = line(&mut topo, &mut arena, a, d);
        let hole_wire = topo.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(bottom, true),
                    OrientedEdge::new(right, true),
                    OrientedEdge::new(top, false),
                    OrientedEdge::new(left, false),
                ],
                true,
            )
            .unwrap(),
        );
        let outer = closed_ring_wire(&mut topo, &cyl, 0.0);
        let wall = topo.add_face(Face::new(
            outer,
            vec![hole_wire],
            FaceSurface::Cylinder(cyl.clone()),
        ));
        let other = other_face(&mut topo, &cyl);
        Fixture {
            topo,
            arena,
            cyl,
            wall,
            other,
            trim: vec![bottom, right, left, top],
            seam: None,
        }
    }

    /// A seam-cut wall `v ∈ [0, 4]`, optionally with the bay
    /// `u ∈ [1, 2] × v ∈ [3, 4]` notched into its top rim.
    fn seam_cut(bay: bool) -> Fixture {
        seam_cut_scaled(bay, 4.0, 3.0)
    }

    /// [`seam_cut_scaled`] with the bay.
    fn seam_cut_scaled(bay: bool, height: f64, floor_v: f64) -> Fixture {
        seam_cut_with(bay, height, floor_v, false)
    }

    /// A seam-cut wall `v ∈ [0, height]`, optionally with the bay
    /// `u ∈ [1, 2] × v ∈ [floor, height]` notched into its top rim.
    ///
    /// With `nurbs_left`, the bay's left generator (`u = 1`) is the trimmed
    /// span `[1, 2]` of a degree-1 NURBS whose control heights run
    /// `floor + (height - floor) / 4 -> height -> floor`: the excluded part
    /// of its carrier, `[0, 1]`, retraces the generator's upper part.
    #[allow(clippy::useless_let_if_seq, clippy::too_many_lines)]
    fn seam_cut_with(bay: bool, height: f64, floor_v: f64, nurbs_left: bool) -> Fixture {
        let mut topo = Topology::new();
        let mut arena = GfaArena::new();
        let cyl = cylinder();
        let s0 = topo.add_vertex(Vertex::new(cyl.evaluate(0.0, 0.0), TOL));
        let s1 = topo.add_vertex(Vertex::new(cyl.evaluate(0.0, height), TOL));
        let bottom = arc(&mut topo, &mut arena, &cyl, 0.0, (s0, 0.0), (s0, TAU));
        let seam = line(&mut topo, &mut arena, s0, s1);
        let mut edges = vec![
            OrientedEdge::new(bottom, true),
            OrientedEdge::new(seam, true),
        ];
        let mut trim = Vec::new();
        if bay {
            let a = topo.add_vertex(Vertex::new(cyl.evaluate(1.0, floor_v), TOL));
            let b = topo.add_vertex(Vertex::new(cyl.evaluate(2.0, floor_v), TOL));
            let c = topo.add_vertex(Vertex::new(cyl.evaluate(2.0, height), TOL));
            let d = topo.add_vertex(Vertex::new(cyl.evaluate(1.0, height), TOL));
            // Top rim, traversed from the seam at u = 2π back to u = 0.
            let rim_far = arc(&mut topo, &mut arena, &cyl, height, (c, 2.0), (s1, TAU));
            let right = line(&mut topo, &mut arena, b, c);
            let floor = arc(&mut topo, &mut arena, &cyl, floor_v, (a, 1.0), (b, 2.0));
            let (left, left_forward) = if nurbs_left {
                let rise = height - floor_v;
                let n = NurbsCurve::new(
                    1,
                    vec![0.0, 0.0, 1.0, 2.0, 2.0],
                    vec![
                        cyl.evaluate(1.0, 0.25f64.mul_add(rise, floor_v)),
                        cyl.evaluate(1.0, height),
                        cyl.evaluate(1.0, floor_v),
                    ],
                    vec![1.0; 3],
                )
                .unwrap();
                let mut edge = Edge::new(d, a, EdgeCurve::NurbsCurve(n));
                edge.set_trim(Some((1.0, 2.0)));
                let edge = topo.add_edge(edge);
                arena.init_edge_pave_block(edge, d, 1.0, a, 2.0);
                (edge, false)
            } else {
                (line(&mut topo, &mut arena, a, d), true)
            };
            let rim_near = arc(&mut topo, &mut arena, &cyl, height, (s1, 0.0), (d, 1.0));
            edges.extend([
                OrientedEdge::new(rim_far, false),
                OrientedEdge::new(right, false),
                OrientedEdge::new(floor, false),
                OrientedEdge::new(left, left_forward),
                OrientedEdge::new(rim_near, false),
            ]);
            trim = vec![floor, right, left];
        } else {
            let top = arc(&mut topo, &mut arena, &cyl, height, (s1, 0.0), (s1, TAU));
            edges.push(OrientedEdge::new(top, false));
        }
        edges.push(OrientedEdge::new(seam, false));
        let outer = topo.add_wire(Wire::new(edges, true).unwrap());
        let wall = topo.add_face(Face::new(outer, vec![], FaceSurface::Cylinder(cyl.clone())));
        let other = other_face(&mut topo, &cyl);
        Fixture {
            topo,
            arena,
            cyl,
            wall,
            other,
            trim,
            seam: Some(seam),
        }
    }

    impl Fixture {
        /// Pave `edge` at `parameter`, as an edge-face crossing would, with
        /// the vertex `offset` off the exact point.
        fn cross(&mut self, edge: EdgeId, parameter: f64, point: Point3, offset: Vec3) -> VertexId {
            let vertex = self.topo.add_vertex(Vertex::new(point + offset, TOL));
            let block = self.arena.edge_pave_blocks[&edge][0];
            self.arena
                .pave_blocks
                .get_mut(block)
                .unwrap()
                .add_extra_pave(Pave::new(vertex, parameter));
            vertex
        }

        /// Register a section curve between the wall and the other face.
        fn section(
            &mut self,
            curve: EdgeCurve,
            range: (f64, f64),
            ends: (Point3, Point3),
        ) -> usize {
            let start = self.topo.add_vertex(Vertex::new(ends.0, TOL));
            let end = if (ends.0 - ends.1).length() < TOL {
                start
            } else {
                self.topo.add_vertex(Vertex::new(ends.1, TOL))
            };
            let mut edge = Edge::new(start, end, curve.clone());
            if !matches!(curve, EdgeCurve::Line) {
                edge.set_trim(Some(range));
            }
            let edge = self.topo.add_edge(edge);
            let block = self.arena.pave_blocks.alloc(crate::ds::PaveBlock::new(
                edge,
                Pave::new(start, range.0),
                Pave::new(end, range.1),
            ));
            self.arena.curves.push(IntersectionCurveDS {
                curve,
                face_a: self.wall,
                face_b: self.other,
                bbox: Aabb3::from_points([ends.0, ends.1]),
                pave_blocks: vec![block],
                t_range: range,
                paved: false,
            });
            self.arena.curves.len() - 1
        }

        /// The generator at chart angle `u` from height `z0` to `z1`, with
        /// the `(0, length)` range phase FF gives a line.
        fn generator(&mut self, u: f64, z0: f64, z1: f64) -> usize {
            let ends = (self.cyl.evaluate(u, z0), self.cyl.evaluate(u, z1));
            self.section(EdgeCurve::Line, (0.0, z1 - z0), ends)
        }

        /// The closed iso-`v` ring at height `z`, seamed at `u = 0`.
        fn ring_section(&mut self, z: f64) -> usize {
            let seam = self.cyl.evaluate(0.0, z);
            let circle = EdgeCurve::Circle(ring(&self.cyl, z));
            self.section(circle, (0.0, TAU), (seam, seam))
        }

        fn run(&mut self) {
            crate::pave_filler::make_blocks::perform(&mut self.arena).unwrap();
            perform(&self.topo, Tolerance::new(), &mut self.arena).unwrap();
        }

        fn ranges(&self, curve: usize) -> Vec<(f64, f64)> {
            self.arena.curves[curve]
                .pave_blocks
                .iter()
                .map(|&id| self.arena.pave_blocks.get(id).unwrap().parameter_range())
                .collect()
        }

        fn block(&self, curve: usize, leaf: usize) -> &crate::ds::PaveBlock {
            let id = self.arena.curves[curve].pave_blocks[leaf];
            self.arena.pave_blocks.get(id).unwrap()
        }

        fn untouched(&self, curve: usize) -> bool {
            let ds = &self.arena.curves[curve];
            let [root] = ds.pave_blocks.as_slice() else {
                return false;
            };
            let block = self.arena.pave_blocks.get(*root).unwrap();
            !ds.paved && block.children.is_empty() && block.extra_paves.is_empty()
        }
    }

    fn assert_ranges(actual: &[(f64, f64)], expected: &[(f64, f64)]) {
        assert_eq!(actual.len(), expected.len(), "{actual:?} vs {expected:?}");
        for (a, e) in actual.iter().zip(expected) {
            assert!(
                (a.0 - e.0).abs() < 1e-9 && (a.1 - e.1).abs() < 1e-9,
                "{actual:?} vs {expected:?}"
            );
        }
    }

    #[test]
    fn generator_through_a_hole_keeps_only_its_two_outer_pieces() {
        let mut f = holed(1.0);
        let (lower, upper) = (f.trim[0], f.trim[3]);
        let below = f.cross(lower, 1.5, f.cyl.evaluate(1.5, 1.0), ZERO);
        let above = f.cross(upper, 1.5, f.cyl.evaluate(1.5, 3.0), ZERO);
        let curve = f.generator(1.5, 0.5, 3.5);
        f.run();

        assert!(f.arena.curves[curve].paved);
        // z = 1 and z = 3 on a line parameterised by length from z = 0.5.
        assert_ranges(&f.ranges(curve), &[(0.0, 0.5), (2.5, 3.0)]);
        // The pieces END ON the hole wire's own pave vertices.
        assert_eq!(f.block(curve, 0).end.vertex, below);
        assert_eq!(f.block(curve, 1).start.vertex, above);
    }

    #[test]
    fn a_pave_vertex_inside_the_weld_band_still_splits_and_one_outside_does_not() {
        let radial = Vec3::new(1.5_f64.cos(), 1.5_f64.sin(), 0.0);
        // 5e-6 off the generator: marched-geometry noise, inside 100·tol.
        let mut near = holed(1.0);
        let (lower, upper) = (near.trim[0], near.trim[3]);
        near.cross(lower, 1.5, near.cyl.evaluate(1.5, 1.0), radial * 5e-6);
        near.cross(upper, 1.5, near.cyl.evaluate(1.5, 3.0), radial * 5e-6);
        let curve = near.generator(1.5, 0.5, 3.5);
        near.run();
        assert_ranges(&near.ranges(curve), &[(0.0, 0.5), (2.5, 3.0)]);

        // 5e-5 off: not this curve's crossing. With no pave the piece starts
        // and ends on material, so the hole may not swallow it.
        let mut far = holed(1.0);
        far.cross(lower, 1.5, far.cyl.evaluate(1.5, 1.0), radial * 5e-5);
        far.cross(upper, 1.5, far.cyl.evaluate(1.5, 3.0), radial * 5e-5);
        let curve = far.generator(1.5, 0.5, 3.5);
        far.run();
        assert!(far.untouched(curve));
    }

    #[test]
    fn closed_ring_through_a_hole_loses_the_arc_inside_it() {
        let mut f = holed(1.0);
        let (right, left) = (f.trim[1], f.trim[2]);
        // The ring at z = 2 crosses the hole's two generators at mid-height.
        let at_left = f.cross(left, 0.5, f.cyl.evaluate(1.0, 2.0), ZERO);
        let at_right = f.cross(right, 0.5, f.cyl.evaluate(2.0, 2.0), ZERO);
        let curve = f.ring_section(2.0);
        f.run();

        assert!(f.arena.curves[curve].paved);
        assert_ranges(&f.ranges(curve), &[(0.0, 1.0), (2.0, TAU)]);
        assert_eq!(f.block(curve, 0).end.vertex, at_left);
        assert_eq!(f.block(curve, 1).start.vertex, at_right);
        // Both surviving arcs meet at the ring's own seam vertex.
        assert_eq!(f.block(curve, 0).start.vertex, f.block(curve, 1).end.vertex);
    }

    #[test]
    fn section_wholly_inside_a_hole_is_dropped_for_both_faces() {
        let mut f = holed(1.0);
        let curve = f.generator(1.5, 1.5, 2.5);
        f.run();
        assert!(f.arena.curves[curve].paved);
        assert!(f.arena.curves[curve].pave_blocks.is_empty());
    }

    #[test]
    fn section_clear_of_the_hole_is_left_as_phase_ff_made_it() {
        let mut f = holed(1.0);
        let lower = f.trim[0];
        f.cross(lower, 1.5, f.cyl.evaluate(1.5, 1.0), ZERO);
        // Beside the hole (u = 3) and below it (u = 1.5, z < 1).
        let beside = f.generator(3.0, 0.5, 3.5);
        let below = f.generator(1.5, 0.2, 0.8);
        f.run();
        assert!(f.untouched(beside));
        assert!(f.untouched(below));
    }

    #[test]
    fn hole_straddling_the_chart_seam_is_read_through_the_period() {
        // The hole spans u ∈ [2π − 0.5, 2π + 0.5]; a generator at u = 0.2 and
        // one at u = 2π − 0.2 both run through it.
        for u in [0.2, TAU - 0.2] {
            let mut f = holed(TAU - 0.5);
            let (lower, upper) = (f.trim[0], f.trim[3]);
            let on_arc = if u < 1.0 { u + TAU } else { u };
            f.cross(lower, on_arc, f.cyl.evaluate(u, 1.0), ZERO);
            f.cross(upper, on_arc, f.cyl.evaluate(u, 3.0), ZERO);
            let curve = f.generator(u, 0.5, 3.5);
            f.run();
            assert_ranges(&f.ranges(curve), &[(0.0, 0.5), (2.5, 3.0)]);
        }
    }

    #[test]
    fn an_inner_wire_that_winds_the_period_is_a_band_rim_not_a_hole() {
        let mut topo = Topology::new();
        let arena = GfaArena::new();
        let cyl = cylinder();
        let outer = closed_ring_wire(&mut topo, &cyl, 0.0);
        let rim = closed_ring_wire(&mut topo, &cyl, 2.0);
        let wall = topo.add_face(Face::new(
            outer,
            vec![rim],
            FaceSurface::Cylinder(cyl.clone()),
        ));
        assert!(trimmed_face(&topo, &arena, wall, Tolerance::new()).is_none());
    }

    #[test]
    fn hole_outline_is_sampled_in_wire_order_with_its_chord_error() {
        let f = holed(1.0);
        let face = trimmed_face(&f.topo, &f.arena, f.wall, Tolerance::new()).unwrap();
        // The fixture's outer wire is a lone ring: it winds, so only the
        // hole trims the face.
        assert!(face.outer.is_none());
        assert_eq!(face.holes.len(), 1);
        let hole = &face.holes[0];
        assert_eq!(hole.uv.len(), 4 * crate::chart_trim::SAMPLES_PER_EDGE);
        assert!((hole.lo.x() - 1.0).abs() < 1e-9 && (hole.lo.y() - 1.0).abs() < 1e-9);
        assert!((hole.hi.x() - 2.0).abs() < 1e-9 && (hole.hi.y() - 3.0).abs() < 1e-9);
        // The arcs are chorded: sagitta of a unit-radius arc of 1/24 rad.
        let expected = 1.0 - (0.5_f64 / 24.0).cos();
        assert!((hole.sagitta - expected).abs() < 1e-12, "{}", hole.sagitta);
        // The four corners, no interior pave vertices yet.
        assert_eq!(face.vertices.len(), 4);
        // A hole that is itself a chart rectangle is still a hole.
        assert!(hole.is_chart_rectangle());
    }

    #[test]
    fn a_seam_cut_wall_without_trimming_is_not_this_pass_s_face() {
        let mut f = seam_cut(false);
        let face = trimmed_face(&f.topo, &f.arena, f.wall, Tolerance::new());
        assert!(face.is_none());
        // So a section on it, even one carrying a seam pave, stays whole.
        let seam = f.seam.unwrap();
        f.cross(seam, 0.5, f.cyl.evaluate(0.0, 2.0), ZERO);
        let curve = f.ring_section(2.0);
        f.run();
        assert!(f.untouched(curve));
    }

    #[test]
    fn generator_into_a_bay_of_the_outer_wire_loses_its_piece_in_the_bay() {
        let mut f = seam_cut(true);
        let floor = f.trim[0];
        let at_floor = f.cross(floor, 1.5, f.cyl.evaluate(1.5, 3.0), ZERO);
        // From the wall, across the bay's floor at z = 3, ending in the bay.
        let through = f.generator(1.5, 0.5, 3.8);
        // And one that never leaves the bay.
        let inside = f.generator(1.5, 3.2, 3.8);
        f.run();

        assert!(f.arena.curves[through].paved);
        assert_ranges(&f.ranges(through), &[(0.0, 2.5)]);
        assert_eq!(f.block(through, 0).end.vertex, at_floor);
        assert!(f.arena.curves[inside].paved);
        assert!(f.arena.curves[inside].pave_blocks.is_empty());
    }

    #[test]
    fn closed_ring_across_a_bay_keeps_the_arcs_on_the_wall() {
        let mut f = seam_cut(true);
        let (right, left) = (f.trim[1], f.trim[2]);
        // The ring at z = 3.5 crosses the bay's two generators (z 3 → 4).
        let at_left = f.cross(left, 0.5, f.cyl.evaluate(1.0, 3.5), ZERO);
        let at_right = f.cross(right, 0.5, f.cyl.evaluate(2.0, 3.5), ZERO);
        let curve = f.ring_section(3.5);
        f.run();

        assert_ranges(&f.ranges(curve), &[(0.0, 1.0), (2.0, TAU)]);
        assert_eq!(f.block(curve, 0).end.vertex, at_left);
        assert_eq!(f.block(curve, 1).start.vertex, at_right);
    }

    #[test]
    fn a_section_riding_the_boundary_is_not_paved_at_a_vertex_it_passes() {
        let mut f = seam_cut(true);
        let floor = f.trim[0];
        // An arc lying ALONG the bay's floor (z = 3, u 1.2 → 1.8), and a
        // vertex paved on that floor at u = 1.5: nothing is crossed there.
        f.cross(floor, 1.5, f.cyl.evaluate(1.5, 3.0), ZERO);
        let ends = (f.cyl.evaluate(1.2, 3.0), f.cyl.evaluate(1.8, 3.0));
        let riding = f.section(EdgeCurve::Circle(ring(&f.cyl, 3.0)), (1.2, 1.8), ends);
        // The ruling through the same vertex does cross the floor there.
        let crossing = f.generator(1.5, 2.5, 3.5);
        f.run();
        assert!(f.untouched(riding));
        assert_ranges(&f.ranges(crossing), &[(0.0, 0.5)]);
    }

    /// Wall heights from the 4-unit fixture down to a 0.01 wall on the unit
    /// radius: the rim's chords (24 per edge) bow ~0.0086 off the rim, so on
    /// a thin wall a whole-outline chord bound swallows every probe.
    const WALL_HEIGHTS: [f64; 4] = [4.0, 0.4, 0.04, 0.01];

    /// A ruling crossing a bay's floor half-way up a wall of height `h`
    /// (`0.1 h → 0.9 h`, floor at `0.5 h`) is paved at the floor and loses
    /// its piece in the bay, however thin the wall. Review witness: `h =
    /// 0.01`, where both midpoint probes are 0.002 from the floor and 0.003
    /// from a rim, far outside the weld band, yet within the coarse rim
    /// outline's doubled chord error (0.0171) of it.
    #[test]
    fn a_crossing_on_a_thin_wall_is_paved_at_the_bay_floor() {
        for h in WALL_HEIGHTS {
            let mut f = seam_cut_scaled(true, h, 0.5 * h);
            let floor = f.trim[0];
            let at_floor = f.cross(floor, 1.5, f.cyl.evaluate(1.5, 0.5 * h), ZERO);
            let through = f.generator(1.5, 0.1 * h, 0.9 * h);
            f.run();
            assert!(
                f.arena.curves[through].paved,
                "h = {h}: the crossing was not paved"
            );
            assert_ranges(&f.ranges(through), &[(0.0, 0.4 * h)]);
            assert_eq!(f.block(through, 0).end.vertex, at_floor, "h = {h}");
        }
    }

    /// Review counterexample: the bay's left generator is the trimmed span of
    /// a NURBS whose excluded part retraces it. A ruling riding that
    /// generator, through a vertex paved on it at height 3.5, crosses nothing
    /// there. Its probe at 3.25 lies ON the trimmed span, but the carrier's
    /// global foot of it is the excluded parameter 0, so the riding test must
    /// project onto the span itself.
    #[test]
    fn a_section_riding_a_trimmed_nurbs_generator_is_not_paved() {
        let mut f = seam_cut_with(true, 4.0, 3.0, true);
        let left = f.trim[2];
        // On the trimmed span (4 -> 3 over [1, 2]), height 3.5 is t = 1.5.
        f.cross(left, 1.5, f.cyl.evaluate(1.0, 3.5), ZERO);
        let riding = f.generator(1.0, 3.0, 4.0);
        f.run();
        assert!(f.untouched(riding), "{:?}", f.ranges(riding));
    }

    /// Review counterexample (#1733): the riding witness of a trimming NURBS
    /// must stay inside the trim, however close the trim is to the domain
    /// in parameter. The carrier below climbs to height 1 in its first 1e-13
    /// of parameter; trimmed at 5e-14 it starts at height 0.5, so a point at
    /// height 0.4999 is 1e-4 from it.
    #[test]
    fn a_riding_witness_stays_in_the_trimmed_span() {
        let p = |z: f64| Point3::new(1.0, 0.0, z);
        let n = NurbsCurve::new(
            1,
            vec![0.0, 0.0, 1e-13, 1.0, 1.0],
            vec![p(0.0), p(1.0), p(2.0)],
            vec![1.0; 3],
        )
        .unwrap();
        let trace = Trace {
            curve: EdgeCurve::NurbsCurve(n.clone()),
            domain: (5e-14, 1.0),
            ends: (n.evaluate(5e-14), n.evaluate(1.0)),
            span: crate::chart_trim::nurbs_span(&n, (5e-14, 1.0)),
        };
        let distance = trace.witness_distance(p(0.4999));
        assert!(
            distance >= 0.000_099,
            "witness {distance} understates the true 1e-4"
        );
    }

    /// Review counterexample (#1733), through the production pass: a ruling
    /// crossing from wall material onto the bay's left generator at its
    /// floor corner is paved there, whether that generator is a line or the
    /// trimmed span of the compressed NURBS above (the same geometry).
    #[test]
    fn a_trim_within_parameter_slack_does_not_suppress_a_real_pave() {
        for compressed in [false, true] {
            let mut f = seam_cut_scaled(true, 2.0, 0.5);
            if compressed {
                let n = NurbsCurve::new(
                    1,
                    vec![0.0, 0.0, 1e-13, 1.0, 1.0],
                    vec![
                        f.cyl.evaluate(1.0, 0.0),
                        f.cyl.evaluate(1.0, 1.0),
                        f.cyl.evaluate(1.0, 2.0),
                    ],
                    vec![1.0; 3],
                )
                .unwrap();
                let left = f.trim[2];
                let edge = f.topo.edge_mut(left).unwrap();
                edge.set_curve(EdgeCurve::NurbsCurve(n));
                edge.set_trim(Some((5e-14, 1.0)));
                let block = f.arena.edge_pave_blocks[&left][0];
                f.arena.pave_blocks.get_mut(block).unwrap().start.parameter = 5e-14;
            }
            let through = f.generator(1.0, 0.4998, 0.5002);
            f.run();
            assert!(
                f.arena.curves[through].paved,
                "compressed = {compressed}: the crossing was not paved"
            );
        }
    }

    /// Control at every height: an arc lying along the bay's floor through a
    /// vertex paved on it crosses nothing there and stays whole, while the
    /// ruling through the same vertex is paved.
    #[test]
    fn a_section_riding_a_thin_wall_s_bay_floor_is_not_paved() {
        for h in WALL_HEIGHTS {
            let floor_v = 0.5 * h;
            let mut f = seam_cut_scaled(true, h, floor_v);
            let floor = f.trim[0];
            f.cross(floor, 1.5, f.cyl.evaluate(1.5, floor_v), ZERO);
            let ends = (f.cyl.evaluate(1.2, floor_v), f.cyl.evaluate(1.8, floor_v));
            let riding = f.section(EdgeCurve::Circle(ring(&f.cyl, floor_v)), (1.2, 1.8), ends);
            let crossing = f.generator(1.5, 0.25 * h, 0.75 * h);
            f.run();
            assert!(f.untouched(riding), "h = {h}: {:?}", f.ranges(riding));
            assert_ranges(&f.ranges(crossing), &[(0.0, 0.25 * h)]);
        }
    }

    #[test]
    fn a_bayed_wall_offers_its_trimming_vertices_but_not_its_seam_s() {
        let mut f = seam_cut(true);
        let seam = f.seam.unwrap();
        let on_seam = f.cross(seam, 0.5, f.cyl.evaluate(0.0, 2.0), ZERO);
        crate::pave_filler::make_blocks::perform(&mut f.arena).unwrap();
        let face = trimmed_face(&f.topo, &f.arena, f.wall, Tolerance::new()).unwrap();
        let outer = face.outer.as_ref().unwrap();
        assert!(!outer.is_chart_rectangle());
        assert!((outer.lo.x() - 0.0).abs() < 1e-9 && (outer.hi.x() - TAU).abs() < 1e-9);
        assert!((outer.lo.y() - 0.0).abs() < 1e-9 && (outer.hi.y() - 4.0).abs() < 1e-9);
        // Both seam ends (the rims share them) and the bay's four corners;
        // the vertex paved on the seam is on an edge the wire runs both
        // ways, so it is left out.
        assert_eq!(face.vertices.len(), 6);
        assert!(face.vertices.iter().all(|&(vid, _)| vid != on_seam));
        // A section through that seam vertex therefore stays whole.
        let curve = f.ring_section(2.0);
        perform(&f.topo, Tolerance::new(), &mut f.arena).unwrap();
        assert!(f.untouched(curve));
    }

    #[test]
    fn chart_membership_takes_the_periodic_image_inside_the_outline() {
        let f = seam_cut(true);
        let face = trimmed_face(&f.topo, &f.arena, f.wall, Tolerance::new()).unwrap();
        let outer = face.outer.as_ref().unwrap();
        // On the wall, in the bay, and above the top rim.
        assert!(outer.contains((0.5, 3.5), false));
        assert!(!outer.contains((1.5, 3.5), false));
        assert!(!outer.contains((0.5, 4.5), false));
        // The same wall point named one period away.
        assert!(outer.contains((0.5 - TAU, 3.5), false));
        assert!(outer.contains((0.5 + TAU, 3.5), false));
        // Model distance to the outline from the bay's middle: the bay's
        // generators at u = 1 and u = 2 are a chord of half a radian away,
        // nearer than its floor 0.5 below.
        let in_bay = f.cyl.evaluate(1.5, 3.5);
        let chord = 2.0 * 0.25_f64.sin();
        assert!((outer.distance(in_bay) - chord).abs() < 1e-12);
    }

    // Review oracle: the exact rational quadratic cylinder arc has a height
    // peak z = 2.496243741134287 at u = 1.5. Only its knot spacing changes;
    // the whole generator z = 1.5..2.0 stays below the hole on material.
    #[allow(clippy::too_many_lines)]
    fn material_below_rational_hole_bump(k0: f64, k1: f64, reversed: bool) {
        let mut f = seam_cut(false);
        let mut cps = Vec::new();
        let mut weights = Vec::new();
        for (k, (a, b)) in [(1.0_f64, 1.4_f64), (1.4, 1.6), (1.6, 2.0)]
            .into_iter()
            .enumerate()
        {
            let mid = f64::midpoint(a, b);
            let weight = ((b - a) / 2.0).cos();
            if k == 0 {
                cps.push(f.cyl.evaluate(a, 1.0));
                weights.push(1.0);
            }
            let c = f.cyl.evaluate(mid, 0.0);
            cps.push(Point3::new(
                c.x() / weight,
                c.y() / weight,
                if k == 1 { 4.0 } else { 1.0 },
            ));
            weights.push(weight);
            cps.push(f.cyl.evaluate(b, 1.0));
            weights.push(1.0);
        }
        let curve = remus_math::nurbs::NurbsCurve::new(
            2,
            vec![0., 0., 0., k0, k0, k1, k1, 1., 1., 1.],
            cps,
            weights,
        )
        .unwrap();
        let peak = curve.evaluate(f64::midpoint(k0, k1));
        let (peak_u, peak_v) = f.cyl.project_point(peak);
        assert!((peak - f.cyl.evaluate(peak_u, peak_v)).length() < 1e-12);
        assert!((peak_u - 1.5).abs() < 1e-12 && peak_v > 2.49);
        let a = f.topo.add_vertex(Vertex::new(f.cyl.evaluate(1., 1.), TOL));
        let b = f.topo.add_vertex(Vertex::new(f.cyl.evaluate(2., 1.), TOL));
        let c = f.topo.add_vertex(Vertex::new(f.cyl.evaluate(2., 3.), TOL));
        let d = f.topo.add_vertex(Vertex::new(f.cyl.evaluate(1., 3.), TOL));
        let mut bottom = if reversed {
            Edge::new(b, a, EdgeCurve::NurbsCurve(curve))
        } else {
            Edge::new(a, b, EdgeCurve::NurbsCurve(curve))
        };
        bottom.set_trim(Some(if reversed { (1., 0.) } else { (0., 1.) }));
        let bottom = f.topo.add_edge(bottom);
        if reversed {
            f.arena.init_edge_pave_block(bottom, b, 1., a, 0.);
        } else {
            f.arena.init_edge_pave_block(bottom, a, 0., b, 1.);
        }
        let right = line(&mut f.topo, &mut f.arena, b, c);
        let top = arc(&mut f.topo, &mut f.arena, &f.cyl, 3., (d, 1.), (c, 2.));
        let left = line(&mut f.topo, &mut f.arena, a, d);
        let hole = f.topo.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(left, true),
                    OrientedEdge::new(top, true),
                    OrientedEdge::new(right, false),
                    OrientedEdge::new(bottom, reversed),
                ],
                true,
            )
            .unwrap(),
        );
        let outer = f.topo.face(f.wall).unwrap().outer_wire();
        f.wall = f.topo.add_face(Face::new(
            outer,
            vec![hole],
            FaceSurface::Cylinder(f.cyl.clone()),
        ));
        let trimmed = trimmed_face(&f.topo, &f.arena, f.wall, Tolerance::new()).unwrap();
        let outline = &trimmed.holes[0];
        assert!(
            outline.sagitta.is_finite(),
            "the certificate must be available"
        );
        assert!(outline.distance(peak) <= outline.sagitta);
        // The second face is a radial plane rectangle, so this generator is an
        // actual carrier intersection, bounded at the rectangle's two heights.
        let radial = f.cyl.evaluate(1.5, 0.0) - Point3::new(0., 0., 0.);
        let positions = [
            Point3::new(-2. * radial.x(), -2. * radial.y(), 1.5),
            Point3::new(2. * radial.x(), 2. * radial.y(), 1.5),
            Point3::new(2. * radial.x(), 2. * radial.y(), 2.),
            Point3::new(-2. * radial.x(), -2. * radial.y(), 2.),
        ];
        let vertices = positions.map(|p| f.topo.add_vertex(Vertex::new(p, TOL)));
        let mut edges = Vec::new();
        for k in 0..4 {
            edges.push(OrientedEdge::new(
                line(
                    &mut f.topo,
                    &mut f.arena,
                    vertices[k],
                    vertices[(k + 1) % 4],
                ),
                true,
            ));
        }
        let wire = f.topo.add_wire(Wire::new(edges, true).unwrap());
        f.other = f.topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(-radial.y(), radial.x(), 0.),
                d: 0.,
            },
        ));
        let section = f.generator(1.5, 1.5, 2.0);
        f.run();

        assert_eq!(
            f.ranges(section),
            vec![(0.0, 0.5)],
            "The whole generator is material below the exact hole boundary z>2.49"
        );
    }

    #[test]
    fn narrow_knot_hole_bump_keeps_the_material_generator() {
        for reversed in [false, true] {
            material_below_rational_hole_bump(0.001, 0.002, reversed);
        }
    }

    #[test]
    fn wide_knot_hole_bump_keeps_the_same_material_generator() {
        for reversed in [false, true] {
            material_below_rational_hole_bump(1.0 / 3.0, 2.0 / 3.0, reversed);
        }
    }
    #[test]
    fn review_material_excursion_between_leaf_probes() {
        material_excursion(false, 0.001, 0.002);
    }
    #[test]
    fn review_material_excursion_with_crossing_paves_control() {
        material_excursion(true, 0.001, 0.002);
    }
    #[test]
    fn review_material_excursion_with_tiny_span_crossing_paves() {
        material_excursion(true, 0.001, 0.001_000_000_000_001);
    }
    #[test]
    fn review_material_excursion_with_close_but_resolved_crossing_paves() {
        material_excursion(true, 0.001, 0.001_000_000_01);
    }
    #[test]
    fn review_material_excursion_with_wide_spacing() {
        material_excursion(true, 1.0 / 3.0, 2.0 / 3.0);
    }
    #[allow(clippy::too_many_lines)]
    fn material_excursion(with_paves: bool, k0: f64, k1: f64) {
        let mut f = holed(1.);
        // Give the wall a complete, closed outer boundary at z=0 and z=4.
        let old_hole = f.topo.face(f.wall).unwrap().inner_wires()[0];
        let hole_edges = f
            .topo
            .wire(old_hole)
            .unwrap()
            .edges()
            .iter()
            .rev()
            .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward()))
            .collect();
        let hole = f.topo.add_wire(Wire::new(hole_edges, true).unwrap());
        let s0 = f.topo.add_vertex(Vertex::new(f.cyl.evaluate(0., 0.), TOL));
        let s1 = f.topo.add_vertex(Vertex::new(f.cyl.evaluate(0., 4.), TOL));
        let bottom = arc(&mut f.topo, &mut f.arena, &f.cyl, 0., (s0, 0.), (s0, TAU));
        let top = arc(&mut f.topo, &mut f.arena, &f.cyl, 4., (s1, 0.), (s1, TAU));
        let seam = line(&mut f.topo, &mut f.arena, s0, s1);
        let outer = f.topo.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(bottom, true),
                    OrientedEdge::new(seam, true),
                    OrientedEdge::new(top, false),
                    OrientedEdge::new(seam, false),
                ],
                true,
            )
            .unwrap(),
        );
        f.wall = f.topo.add_face(Face::new(
            outer,
            vec![hole],
            FaceSurface::Cylinder(f.cyl.clone()),
        ));
        // Exact section of this cylinder with an oblique plane. z(u) has a
        // minimum of 0.5 at u=1.5 and is 2.0 at u=1.2 and 1.8.
        let amplitude = 1.5 / (1. - 0.3_f64.cos());
        let height = 0.5 + amplitude;
        let u_center = 1.5;
        let radial = f.cyl.evaluate(u_center, 0.) - Point3::new(0., 0., 0.);
        let z_of = |p: Point3| height - amplitude * (p.x() * radial.x() + p.y() * radial.y());
        let mut cps = Vec::new();
        let mut ws = Vec::new();
        for (k, (a, b)) in [(1.2_f64, 1.3_f64), (1.3, 1.7), (1.7, 1.8)]
            .into_iter()
            .enumerate()
        {
            let w = ((b - a) / 2.).cos();
            if k == 0 {
                let p = f.cyl.evaluate(a, 0.);
                cps.push(Point3::new(p.x(), p.y(), z_of(p)));
                ws.push(1.);
            }
            let p = f.cyl.evaluate(f64::midpoint(a, b), 0.);
            let p = Point3::new(p.x() / w, p.y() / w, 0.);
            cps.push(Point3::new(p.x(), p.y(), z_of(p)));
            ws.push(w);
            let p = f.cyl.evaluate(b, 0.);
            cps.push(Point3::new(p.x(), p.y(), z_of(p)));
            ws.push(1.);
        }
        let n = remus_math::nurbs::NurbsCurve::new(
            2,
            vec![0., 0., 0., k0, k0, k1, k1, 1., 1., 1.],
            cps,
            ws,
        )
        .unwrap();
        for t in [0., 0.25, 0.5, 0.75, 1.] {
            let p = n.evaluate(t);
            let (u, z) = f.cyl.project_point(p);
            if k1 < 0.01 {
                assert!(u > 1. && u < 2. && z > 1. && z < 3.);
            }
            assert!((p - f.cyl.evaluate(u, z)).length() < 1e-12);
            assert!((z - z_of(p)).abs() < 1e-12);
        }
        let material = n.evaluate(f64::midpoint(k0, k1));
        let (u, z) = f.cyl.project_point(material);
        assert!((u - 1.5).abs() < 1e-4 && (z - 0.5).abs() < 1e-4);
        // The other face is the actual section plane. The wall's trimming-edge
        // arena has no interior paves, precisely the uncertain case the end
        // check purports to retain when crossing discovery missed a crossing.
        // This rectangle cuts the actual carrier section at u=1.2 and 1.8:
        // tangent coordinate is +/-sin(.3), radial coordinate 0.9..1.1.
        let tangent =
            f.cyl.evaluate(u_center + std::f64::consts::FRAC_PI_2, 0.) - Point3::new(0., 0., 0.);
        let limit = 0.3_f64.sin();
        let corners = [(0.9, -limit), (1.1, -limit), (1.1, limit), (0.9, limit)].map(|(r, t)| {
            let xy = radial * r + tangent * t;
            let p = Point3::new(xy.x(), xy.y(), z_of(Point3::new(xy.x(), xy.y(), 0.)));
            f.topo.add_vertex(Vertex::new(p, TOL))
        });
        let mut edges = Vec::new();
        for k in 0..4 {
            edges.push(OrientedEdge::new(
                line(&mut f.topo, &mut f.arena, corners[k], corners[(k + 1) % 4]),
                true,
            ));
        }
        let outer = f.topo.add_wire(Wire::new(edges, true).unwrap());
        let normal = Vec3::new(amplitude * radial.x(), amplitude * radial.y(), 1.);
        let norm = normal.length();
        f.other = f.topo.add_face(Face::new(
            outer,
            vec![],
            FaceSurface::Plane {
                normal: normal * norm.recip(),
                d: height / norm,
            },
        ));
        let section = f.section(
            EdgeCurve::NurbsCurve(n.clone()),
            (0., 1.),
            (n.evaluate(0.), n.evaluate(1.)),
        );
        if with_paves {
            let angle = (1. - 0.5 / amplitude).acos();
            let bottom = f.trim[0];
            for u in [1.5 - angle, 1.5 + angle] {
                let p = f.cyl.evaluate(u, 1.);
                let projection =
                    remus_math::nurbs::projection::project_point_to_curve(&n, p, 1e-12).unwrap();
                if k1 - k0 > 1e-12 {
                    assert!(projection.distance < TOL * WELD_FACTOR);
                }
                f.cross(bottom, u, p, ZERO);
            }
        }
        let root = f.arena.curves[section].pave_blocks[0];
        f.run();
        // Closed-form crossings are ~0.344 model units apart. When their
        // projections resolve inside the weld band, BOTH must survive even
        // when their native parameters differ by less than 1e-10.
        if with_paves && k1 - k0 > 1e-12 {
            assert_eq!(f.arena.pave_blocks.get(root).unwrap().children.len(), 3);
            let paves = &f.arena.pave_blocks.get(root).unwrap().extra_paves;
            assert_eq!(paves.len(), 2);
            let points = paves
                .iter()
                .map(|p| f.topo.vertex(p.vertex).unwrap().point())
                .collect::<Vec<_>>();
            assert!((points[0] - points[1]).length() > 0.3);
        }
        assert!(
            f.ranges(section)
                .iter()
                .any(|&(a, b)| a <= f64::midpoint(k0, k1) && f64::midpoint(k0, k1) <= b),
            "Valid cylinder/plane section contains material at {u}, {z}; got {:?}",
            f.ranges(section)
        );
    }
    fn fully_holed() -> Fixture {
        let mut f = holed(1.);
        let old_hole = f.topo.face(f.wall).unwrap().inner_wires()[0];
        let hole_edges = f
            .topo
            .wire(old_hole)
            .unwrap()
            .edges()
            .iter()
            .rev()
            .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward()))
            .collect();
        let hole = f.topo.add_wire(Wire::new(hole_edges, true).unwrap());
        let s0 = f.topo.add_vertex(Vertex::new(f.cyl.evaluate(0., 0.), TOL));
        let s1 = f.topo.add_vertex(Vertex::new(f.cyl.evaluate(0., 4.), TOL));
        let bottom = arc(&mut f.topo, &mut f.arena, &f.cyl, 0., (s0, 0.), (s0, TAU));
        let top = arc(&mut f.topo, &mut f.arena, &f.cyl, 4., (s1, 0.), (s1, TAU));
        let seam = line(&mut f.topo, &mut f.arena, s0, s1);
        let outer = f.topo.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(bottom, true),
                    OrientedEdge::new(seam, true),
                    OrientedEdge::new(top, false),
                    OrientedEdge::new(seam, false),
                ],
                true,
            )
            .unwrap(),
        );
        f.wall = f.topo.add_face(Face::new(
            outer,
            vec![hole],
            FaceSurface::Cylinder(f.cyl.clone()),
        ));
        f
    }

    // A rational quadratic exact section of a unit cylinder and an oblique plane.
    fn conic_section(
        f: &mut Fixture,
        a: f64,
        b: f64,
        center: f64,
        delta: f64,
        amplitude: f64,
        reverse: bool,
    ) -> (usize, NurbsCurve) {
        let radial = f.cyl.evaluate(center, 0.) - Point3::new(0., 0., 0.);
        let height = 1. + amplitude * delta.cos();
        let z =
            |p: Point3| 1. + amplitude * (delta.cos() - (p.x() * radial.x() + p.y() * radial.y()));
        let w = ((b - a) * 0.5).cos();
        let mid = f.cyl.evaluate(f64::midpoint(a, b), 0.);
        let mid = Point3::new(mid.x() / w, mid.y() / w, 0.);
        let points = [f.cyl.evaluate(a, 0.), mid, f.cyl.evaluate(b, 0.)]
            .map(|p| Point3::new(p.x(), p.y(), z(p)));
        let mut n = NurbsCurve::new(
            2,
            vec![0., 0., 0., 1., 1., 1.],
            points.to_vec(),
            vec![1., w, 1.],
        )
        .unwrap();
        if reverse {
            n = n.reversed();
        }
        let normal = Vec3::new(amplitude * radial.x(), amplitude * radial.y(), 1.);
        let tangent =
            f.cyl.evaluate(center + std::f64::consts::FRAC_PI_2, 0.) - Point3::new(0., 0., 0.);
        let inner = (a - center).cos().min((b - center).cos()) - 0.1;
        let corners = [
            (inner, (a - center).sin()),
            (1.1, (a - center).sin()),
            (1.1, (b - center).sin()),
            (inner, (b - center).sin()),
        ]
        .map(|(r, t)| {
            let xy = radial * r + tangent * t;
            f.topo.add_vertex(Vertex::new(
                Point3::new(xy.x(), xy.y(), z(Point3::new(xy.x(), xy.y(), 0.))),
                TOL,
            ))
        });
        let mut edges = Vec::new();
        for k in 0..4 {
            edges.push(OrientedEdge::new(
                line(&mut f.topo, &mut f.arena, corners[k], corners[(k + 1) % 4]),
                true,
            ));
        }
        let outer = f.topo.add_wire(Wire::new(edges, true).unwrap());
        f.other = f.topo.add_face(Face::new(
            outer,
            vec![],
            FaceSurface::Plane {
                normal: normal * normal.length().recip(),
                d: height / normal.length(),
            },
        ));
        for i in 0..=100 {
            let p = n.evaluate(f64::from(i) / 100.);
            let (u, v) = f.cyl.project_point(p);
            assert!((p - f.cyl.evaluate(u, v)).length() < 1e-10);
            assert!((p.z() - z(p)).abs() < 1e-9);
        }
        let section = f.section(
            EdgeCurve::NurbsCurve(n.clone()),
            (0., 1.),
            (n.evaluate(0.), n.evaluate(1.)),
        );
        (section, n)
    }

    #[test]
    fn review_near_end_material_within_weld_but_above_tolerance_is_kept() {
        for reverse in [false, true] {
            let mut f = fully_holed();
            let a = 1.3;
            let delta = 2e-6;
            let (s, n) = conic_section(&mut f, a, a + 0.0004, a + delta, delta, 2e5, reverse);
            let bottom = f.trim[0];
            let p = f.cyl.evaluate(a, 1.);
            let vid = f.cross(bottom, a, p, ZERO);
            let root = f.arena.curves[s].pave_blocks[0];
            let pb = f.arena.pave_blocks.get(root).unwrap();
            let endpoint = if reverse {
                pb.end.vertex
            } else {
                pb.start.vertex
            };
            f.arena.merge_vertices(endpoint, vid);
            let witness = f.cyl.evaluate(a + delta, 1. + 2e5 * (delta.cos() - 1.));
            assert!(witness.z() < 1. - TOL);
            assert!((witness - p).length() > 10. * TOL && (witness - p).length() < TOL * 100.);
            // Independent conic parameter formula for the point at u=a+delta.
            let q = (delta * 0.5_f64).tan();
            let h = 0.0002_f64;
            let t = q / (h.sin() + q * (1. - h.cos()));
            let t = if reverse { 1. - t } else { t };
            let actual = n.evaluate(t);
            assert!((actual - witness).length() < 1e-9);
            assert!(actual.z() < 1. - 3. * TOL);
            f.run();
            assert!(
                f.ranges(s).iter().any(|&(a, b)| a <= t && t <= b),
                "Material deeper than tolerance and over 10 tolerances from the resolved contact was deleted"
            );
        }
    }

    #[test]
    fn review_grazing_exact_plane_cylinder_section_is_kept() {
        for (resolved, reverse) in [(false, false), (true, false), (false, true), (true, true)] {
            let mut f = fully_holed();
            // Closed form: z(u) = 1 + 1e6(1-cos(u-1.5)) has its
            // unique minimum z=1 at u=1.5, with zero first derivative.
            let (s, n) = conic_section(&mut f, 1.4999, 1.5001, 1.5, 0., 1e6, reverse);
            let p = f.cyl.evaluate(1.5, 1.);
            assert!((n.evaluate(0.5) - p).length() < TOL * 0.01);
            if resolved {
                let bottom = f.trim[0];
                f.cross(bottom, 1.5, p, ZERO);
            }
            f.run();
            assert!(
                f.ranges(s).iter().any(|&(a, b)| a <= 0.5 && 0.5 <= b),
                "An exact tangency must be retained or refused"
            );
        }
    }

    #[test]
    fn endpoint_collar_drops_a_transverse_leaf_inside_the_hole() {
        for reverse in [false, true] {
            let mut f = fully_holed();
            let a = 1.3;
            let delta = 2e-6;
            // z(u) = 1 + A(cos(delta) - cos(u-a+delta)) is strictly
            // increasing on this arc: it starts on z=1 and stays in the hole.
            let (s, n) = conic_section(&mut f, a, a + 0.0004, a - delta, delta, 2e5, reverse);
            let bottom = f.trim[0];
            let p = f.cyl.evaluate(a, 1.);
            let vid = f.cross(bottom, a, p, ZERO);
            let root = f.arena.curves[s].pave_blocks[0];
            let pb = f.arena.pave_blocks.get(root).unwrap();
            let endpoint = if reverse {
                pb.end.vertex
            } else {
                pb.start.vertex
            };
            f.arena.merge_vertices(endpoint, vid);
            let h = 0.0002_f64;
            let q = 0.000_001_f64.tan();
            let t = q / (h.sin() + q * (1. - h.cos()));
            let t = if reverse { 1. - t } else { t };
            let actual = n.evaluate(t);
            let expected_z = 1. + 2e5 * (delta.cos() - (2. * delta).cos());
            assert!((actual.z() - expected_z).abs() < 1e-9);
            assert!(actual.z() > 1. + TOL);
            assert!((actual - p).length() < WELD_FACTOR * TOL);
            f.run();
            assert!(
                f.ranges(s).is_empty(),
                "A transverse hole-side leaf must still drop: {:?}",
                f.ranges(s)
            );
        }
    }

    /// A ruling of a whole wall in the plane `y = 0.5`, between `z = 0` and
    /// `z = 4`, against a flat face there over `x` in `across` and `z` in
    /// `along`. Whether any of it is left.
    fn ruling_is_kept(across: [f64; 2], along: [f64; 2]) -> bool {
        let mut f = seam_cut(false);
        let corners = [(0, 0), (1, 0), (1, 1), (0, 1)].map(|(i, k)| {
            f.topo
                .add_vertex(Vertex::new(Point3::new(across[i], 0.5, along[k]), TOL))
        });
        let edges = (0..4)
            .map(|k| {
                let edge = line(&mut f.topo, &mut f.arena, corners[k], corners[(k + 1) % 4]);
                OrientedEdge::new(edge, true)
            })
            .collect();
        let outer = f.topo.add_wire(Wire::new(edges, true).unwrap());
        f.other = f.topo.add_face(Face::new(
            outer,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 1.0, 0.0),
                d: 0.5,
            },
        ));
        let on_wall = Point3::new(0.75_f64.sqrt(), 0.5, 0.0);
        let ruling = f.generator(f.cyl.project_point(on_wall).0, 0.0, 4.0);
        f.run();
        !f.ranges(ruling).is_empty()
    }

    /// A slot's floor cut into a tube before the hole across it: the floor's
    /// plane holds two rulings of the hole's wall, the floor itself neither.
    #[test]
    fn a_ruling_of_a_whole_wall_beside_the_flat_face_is_dropped() {
        let x = 0.75_f64.sqrt();
        for (across, along, kept) in [
            ([0.2, 1.5], [0.0, 4.0], true),
            // Only part of it on the face, and only its end.
            ([0.2, 1.5], [1.0, 2.0], true),
            ([0.2, 1.5], [3.9, 6.0], true),
            // Along the face's side, and as near beside it as makes no odds.
            ([x, 1.5], [0.0, 4.0], true),
            ([x + 5e-8, 1.5], [0.0, 4.0], true),
            // Beside it, on either side, and past its end. One much nearer
            // than this takes more balls to prove than the budget has, and
            // is kept.
            ([x + 0.01, 1.5], [0.0, 4.0], false),
            ([-0.7, x - 0.01], [0.0, 4.0], false),
            ([0.2, 1.5], [4.5, 6.0], false),
        ] {
            assert_eq!(ruling_is_kept(across, along), kept, "{across:?} {along:?}");
        }
    }

    /// The hole's lower edge cut in two at `u = 1.5`: a vertex the trimming
    /// passes straight through.
    fn hole_with_a_parted_edge() -> (Fixture, VertexId) {
        let mut f = fully_holed();
        let face = f.topo.face(f.wall).unwrap();
        let (outer, hole) = (face.outer_wire(), face.inner_wires()[0]);
        let bottom = f.trim[0];
        let edge = f.topo.edge(bottom).unwrap();
        let (a, b) = (edge.start(), edge.end());
        let at = f.cyl.evaluate(1.5, 1.);
        let middle = f.topo.add_vertex(Vertex::new(at, TOL));
        let halves = [((a, 1.), (middle, 1.5)), ((middle, 1.5), (b, 2.))]
            .map(|(p, q)| arc(&mut f.topo, &mut f.arena, &f.cyl, 1., p, q));
        let mut edges = Vec::new();
        for oe in f.topo.wire(hole).unwrap().edges() {
            if oe.edge() != bottom {
                edges.push(*oe);
            } else if oe.is_forward() {
                edges.extend(halves.map(|e| OrientedEdge::new(e, true)));
            } else {
                edges.extend([halves[1], halves[0]].map(|e| OrientedEdge::new(e, false)));
            }
        }
        let hole = f.topo.add_wire(Wire::new(edges, true).unwrap());
        f.wall = f.topo.add_face(Face::new(
            outer,
            vec![hole],
            FaceSurface::Cylinder(f.cyl.clone()),
        ));
        f.trim[0] = halves[0];
        (f, middle)
    }

    /// Whether a plane section that ends on the vertex `id` of the hole's lower
    /// edge, at `u = from`, is dropped. It begins `early` before the vertex,
    /// runs through it with the slope `sin(lead)` and on over `reach`.
    fn dropped_from_vertex(
        (mut f, id): (Fixture, VertexId),
        (from, reach, early): (f64, f64, f64),
        lead: f64,
        reverse: bool,
    ) -> bool {
        // z(u) = 1 + cos(lead) - cos(u - from + lead), so z(from) = 1.
        let near = from - early * reach.signum();
        let (a, b) = (near.min(from + reach), near.max(from + reach));
        let (s, n) = conic_section(&mut f, a, b, from - lead, lead, 1., reverse);
        let at_end = (reach > 0.) == reverse;
        let start = n.evaluate(if at_end { 1. } else { 0. });
        assert!((start - f.cyl.evaluate(from, 1.)).length() < 1.2 * early + 1e-12);
        let root = f.arena.curves[s].pave_blocks[0];
        let pb = f.arena.pave_blocks.get(root).unwrap();
        let end = if at_end { pb.end } else { pb.start };
        f.arena.merge_vertices(end.vertex, id);
        f.run();
        f.ranges(s).is_empty()
    }

    /// Where a section ends on a vertex of the trimming, no single edge tells
    /// its two sides apart. It is dropped when it leaves between the two edges
    /// on the hole's side, and kept on the wall's side and where it leaves
    /// along one of them.
    #[test]
    fn a_section_that_ends_on_a_trimming_vertex_is_dropped_only_into_the_hole() {
        for reverse in [false, true] {
            // The hole's corner: the hole lies beyond it, up and to the right.
            for (reach, lead, into_the_hole) in [
                (0.3, 0.5, true),
                (0.3, 1.2, true),
                (0.3, 0.0, false),
                (0.3, -0.5, false),
                (-0.3, 0.5, false),
                (-0.3, -0.5, false),
            ] {
                let f = fully_holed();
                let corner = f.topo.edge(f.trim[0]).unwrap().start();
                let dropped = dropped_from_vertex((f, corner), (1., reach, 0.), lead, reverse);
                assert_eq!(dropped, into_the_hole, "corner, {reach}, {lead}, {reverse}");
            }
            // A vertex in the middle of the lower edge: the hole lies above.
            for (reach, lead, into_the_hole) in [
                (0.3, 0.5, true),
                (-0.3, -0.5, true),
                (0.3, 0.0, false),
                (-0.3, 0.0, false),
                (0.3, -0.5, false),
                (-0.3, 0.5, false),
            ] {
                let f = hole_with_a_parted_edge();
                let dropped = dropped_from_vertex(f, (1.5, reach, 0.), lead, reverse);
                assert_eq!(dropped, into_the_hole, "middle, {reach}, {lead}, {reverse}");
            }
        }
    }

    /// A section that begins beside the vertex, on the wall, has a stretch of
    /// material before it reaches the hole. Only one within the tolerance is
    /// dropped with the rest.
    #[test]
    fn material_before_a_trimming_vertex_is_kept_beyond_the_tolerance() {
        for reverse in [false, true] {
            for (early, dropped) in [(2e-8, true), (2e-6, false)] {
                let f = hole_with_a_parted_edge();
                let got = dropped_from_vertex(f, (1.5, 0.3, early), 0.5, reverse);
                assert_eq!(got, dropped, "{early}, {reverse}");
            }
        }
    }
}
