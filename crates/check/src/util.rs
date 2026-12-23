// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Shared utility functions for the check crate.

use remus_math::aabb::Aabb3;
use remus_math::vec::{Point2, Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::vertex::VertexId;
use remus_topology::wire::OrientedEdge;

use crate::CheckError;
use remus_math::compact_sort::CompactSort;

/// Compute the normal of a polygon via Newell's method.
///
/// Returns a unit-length normal, or `(0,0,1)` for degenerate polygons.
#[must_use]
pub fn polygon_normal(verts: &[Point3]) -> Vec3 {
    let mut nx = 0.0;
    let mut ny = 0.0;
    let mut nz = 0.0;
    let n = verts.len();
    for i in 0..n {
        let j = (i + 1) % n;
        let vi = verts[i];
        let vj = verts[j];
        nx += (vi.y() - vj.y()) * (vi.z() + vj.z());
        ny += (vi.z() - vj.z()) * (vi.x() + vj.x());
        nz += (vi.x() - vj.x()) * (vi.y() + vj.y());
    }
    let len = (nx.mul_add(nx, ny.mul_add(ny, nz * nz))).sqrt();
    if len < 1e-30 {
        Vec3::new(0.0, 0.0, 1.0)
    } else {
        Vec3::new(nx / len, ny / len, nz / len)
    }
}

/// Number of sample points for closed-curve edges.
pub const CLOSED_CURVE_SAMPLES: usize = 32;

/// Number of samples for an OPEN curved edge (arc or marched conic piece) in
/// wire polygons; sized for sub-degree angular steps on typical arcs.
pub const OPEN_CURVE_SAMPLES: usize = 32;

/// Cap the refinement at eight times the default closed-edge grid.
pub(crate) const CYLINDER_LOOP_LIMIT: usize = 8 * CLOSED_CURVE_SAMPLES;

/// A cylinder section may be one closed spline shared by two walls. Near a
/// tangency the fit needs many spans to turn back on itself. Chording that
/// whole loop just 32 times leaves gaps or overlaps between the two UV
/// outlines, so a ray can lose a crossing or count it twice. Refine in
/// powers of two (keeping the old samples) with the size of the fit, bounded
/// independently of its knot count. Use the same grid for a hole and a rim.
pub(crate) fn cylinder_loop_samples(
    topo: &Topology,
    face: &remus_topology::face::Face,
    wire: remus_topology::wire::WireId,
    base: usize,
) -> Result<usize, CheckError> {
    if !matches!(face.surface(), FaceSurface::Cylinder(_)) {
        return Ok(base);
    }
    fitted_loop_samples(topo, topo.wire(wire)?.edges(), base)
}

fn fitted_loop_samples(
    topo: &Topology,
    edges: &[remus_topology::wire::OrientedEdge],
    base: usize,
) -> Result<usize, CheckError> {
    let [oriented] = edges else {
        return Ok(base);
    };
    let edge = topo.edge(oriented.edge())?;
    if edge.is_closed()
        && let EdgeCurve::NurbsCurve(curve) = edge.curve()
    {
        return Ok(fitted_rim_samples(curve, base));
    }
    Ok(base)
}

fn fitted_rim_samples(curve: &remus_math::nurbs::curve::NurbsCurve, base: usize) -> usize {
    let spans = curve.control_points().len().saturating_sub(curve.degree());
    base.max(spans.next_power_of_two().min(CYLINDER_LOOP_LIMIT))
}

/// Sample a closed-edge curve at `n` evenly spaced parameter values.
///
/// Returns an empty vector for `Line` edges (geometry determined by
/// vertices) and for `Hyperbola` / `Parabola` edges, which are unbounded
/// and can never be closed — there is no periodic domain to sample and
/// this entry point carries no endpoints to trim with. Callers that need
/// the geometry of an open conic edge must go through
/// [`EdgeCurve::domain_with_endpoints`].
#[must_use]
pub fn sample_edge_curve(curve: &EdgeCurve, n: usize) -> Vec<Point3> {
    match curve {
        EdgeCurve::Circle(c) => (0..n)
            .map(|i| {
                let t = std::f64::consts::TAU * (i as f64) / (n as f64);
                c.evaluate(t)
            })
            .collect(),
        EdgeCurve::Ellipse(e) => (0..n)
            .map(|i| {
                let t = std::f64::consts::TAU * (i as f64) / (n as f64);
                e.evaluate(t)
            })
            .collect(),
        EdgeCurve::NurbsCurve(nc) => {
            let (u0, u1) = nc.domain();
            let start_pt = nc.evaluate(u0);
            let end_pt = nc.evaluate(u1);
            let is_closed = (start_pt - end_pt).length() < 1e-6;
            let divisor = if is_closed { n } else { n - 1 };
            (0..n)
                .map(|i| {
                    let t = u0 + (u1 - u0) * (i as f64) / (divisor as f64);
                    nc.evaluate(t)
                })
                .collect()
        }
        // Never closed: an unbounded branch has no periodic domain.
        EdgeCurve::Line | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => vec![],
    }
}

/// Build a polygon from the outer wire of a face by sampling vertex positions
/// and closed-edge curves.
///
/// # Errors
///
/// Returns an error if any topology entity referenced by the face is missing.
pub fn face_polygon(topo: &Topology, face_id: FaceId) -> Result<Vec<Point3>, CheckError> {
    let face = topo.face(face_id)?;
    // A full cylinder wall can carry a fitted rim alongside the opposite
    // rim and two uses of a seam. The spline needs the same resolution
    // as a stand-alone loop: its chords can otherwise overlap the blend
    // or leave a gap, counting a single crossing twice or missing it.
    let sampling = if matches!(face.surface(), FaceSurface::Cylinder(_)) {
        CurveSampling::CylinderRims
    } else {
        CurveSampling::Uniform
    };
    walk_polygon_curve_sampled_except(
        topo,
        topo.wire(face.outer_wire())?.edges(),
        CLOSED_CURVE_SAMPLES,
        OPEN_CURVE_SAMPLES,
        &[],
        sampling,
        None,
    )
}

/// Whether the trim readers ([`face_trim_polygons`]) read `surface`'s face
/// as one boundary walk with its touching cycles spliced in.
///
/// A cylinder wall that face unification merged across its seam can hold
/// its region as several closed wires that meet at the seam's vertices (a
/// lower part, a seam slit and a full upper ring; see
/// [`remus_topology::touching_cycles`]). Read as an outer loop and holes,
/// the ring and the slit are subtracted from a loop they do not lie in, so
/// points of the face read as off it. Joined, the walk crosses the seam
/// once each way and closes in the `(u, v)` chart, as a primitive wall's
/// does. The torus reads winding loops by orientation instead
/// (`AnalyticUvTrim::wraps`) and keeps its stored wires; no other carrier
/// has been seen with touching cycles, so each keeps its stored wires too.
#[must_use]
pub const fn trim_splices_touching_cycles(surface: &FaceSurface) -> bool {
    matches!(surface, FaceSurface::Cylinder(_))
}

/// The outer and hole trim polygons of a face as the classifier, boundary
/// test and distance query read them.
///
/// They are [`face_polygon`] and [`face_hole_polygons`], except that on a
/// carrier where
/// [`trim_splices_touching_cycles`] holds, inner cycles sharing a vertex
/// with the outer walk are spliced into it first. On every other face, and
/// on a cylinder face whose inner wires touch nothing, the polygons
/// are exactly [`face_polygon`] and [`face_hole_polygons`].
///
/// # Errors
///
/// Returns an error if any topology entity referenced by the face is missing.
pub fn face_trim_polygons(
    topo: &Topology,
    face_id: FaceId,
) -> Result<(Vec<Point3>, Vec<Vec<Point3>>), CheckError> {
    let Some(walks) = spliced_walks(topo, face_id)? else {
        return Ok((
            face_polygon(topo, face_id)?,
            face_hole_polygons(topo, face_id)?,
        ));
    };
    let outer = walk_polygon_curve_sampled_except(
        topo,
        &walks.outer,
        CLOSED_CURVE_SAMPLES,
        OPEN_CURVE_SAMPLES,
        &[],
        CurveSampling::KnotSpans,
        None,
    )?;
    Ok((outer, walk_hole_polygons(topo, &walks.holes)?))
}

/// The outer polygon of [`face_trim_polygons`] alone.
///
/// # Errors
///
/// Returns an error if any topology entity referenced by the face is missing.
pub fn face_trim_outer_polygon(
    topo: &Topology,
    face_id: FaceId,
) -> Result<Vec<Point3>, CheckError> {
    match spliced_walks(topo, face_id)? {
        Some(walks) => walk_polygon_curve_sampled_except(
            topo,
            &walks.outer,
            CLOSED_CURVE_SAMPLES,
            OPEN_CURVE_SAMPLES,
            &[],
            CurveSampling::KnotSpans,
            None,
        ),
        None => face_polygon(topo, face_id),
    }
}

/// The hole polygons of [`face_trim_polygons`] alone.
///
/// # Errors
///
/// Returns an error if any topology entity referenced by the face is missing.
pub fn face_trim_hole_polygons(
    topo: &Topology,
    face_id: FaceId,
) -> Result<Vec<Vec<Point3>>, CheckError> {
    match spliced_walks(topo, face_id)? {
        Some(walks) => walk_hole_polygons(topo, &walks.holes),
        None => face_hole_polygons(topo, face_id),
    }
}

/// The face's boundary walks when [`trim_splices_touching_cycles`] holds
/// and some inner cycle was spliced into the outer walk; `None` otherwise,
/// so the stored wires are read exactly as before.
fn spliced_walks(
    topo: &Topology,
    face_id: FaceId,
) -> Result<Option<remus_topology::touching_cycles::ChartWalks>, CheckError> {
    let face = topo.face(face_id)?;
    if face.inner_wires().is_empty() || !trim_splices_touching_cycles(face.surface()) {
        return Ok(None);
    }
    let walks = remus_topology::touching_cycles::chart_walks(topo, face, true)?;
    Ok(walks.spliced.then_some(walks))
}

/// One polygon per hole walk, outlined as [`face_hole_polygons`] outlines
/// the face's inner wires.
fn walk_hole_polygons(
    topo: &Topology,
    holes: &[Vec<remus_topology::wire::OrientedEdge>],
) -> Result<Vec<Vec<Point3>>, CheckError> {
    let mut polygons = Vec::with_capacity(holes.len());
    for hole in holes {
        let poly = walk_polygon_curve_sampled_except(
            topo,
            hole,
            // Splicing a cylinder seam leaves any independent sections
            // on the shared uniform grid, in addition to knot samples.
            fitted_loop_samples(topo, hole, CLOSED_CURVE_SAMPLES)?,
            OPEN_CURVE_SAMPLES,
            &[],
            CurveSampling::KnotSpans,
            None,
        )?;
        if poly.len() >= 3 {
            polygons.push(poly);
        }
    }
    Ok(polygons)
}

/// Build a polygon from a wire by sampling vertex positions plus closed and
/// open curved edges.
///
/// Wires store edges in loop order, but the per-edge orientation flags are
/// not guaranteed to chain head-to-tail; each edge's traversal direction is
/// re-derived from vertex connectivity with the previous edge so the polygon
/// follows the actual loop.
///
/// # Errors
///
/// Returns an error if any topology entity referenced by the wire is missing.
pub fn wire_polygon(
    topo: &Topology,
    wire_id: remus_topology::wire::WireId,
) -> Result<Vec<Point3>, CheckError> {
    wire_polygon_curve_sampled(topo, wire_id, CLOSED_CURVE_SAMPLES, OPEN_CURVE_SAMPLES)
}

/// [`wire_polygon`] with the number of samples a closed curved edge
/// contributes chosen by the caller.
///
/// A loop that is *subtracted* from an otherwise exact measurement is worth
/// outlining more finely than one that merely has to be walked: the chord
/// error falls with the square of the step, so the property integrator asks
/// for several times the default when it removes a hole from a curved face.
///
/// An OPEN curved edge still contributes only its own endpoint here — one
/// chord for the whole arc. [`wire_polygon_curve_sampled`] is the form that
/// outlines those too.
///
/// # Errors
///
/// Returns an error if any topology entity referenced by the wire is missing.
pub fn wire_polygon_sampled(
    topo: &Topology,
    wire_id: remus_topology::wire::WireId,
    closed_samples: usize,
) -> Result<Vec<Point3>, CheckError> {
    wire_polygon_curve_sampled(topo, wire_id, closed_samples, 1)
}

/// [`wire_polygon_sampled`] with the samples an OPEN curved edge contributes
/// chosen as well.
///
/// A closed circle edge is laid down as a polyline, but an open arc used to
/// contribute only its own endpoint — one chord across the whole arc, however
/// far the arc bows away from it. That is invisible on a wire that merely has
/// to be walked, and decisive on one that trims an integration domain: the
/// rolling-ball corner patch of a rounded offset is bounded by three quarter
/// great circles and nothing else, so chording each of them to its endpoints
/// shrinks the region by a quarter and reads the patch's area 25 % low.
///
/// `open_samples` of 1 reproduces the old single-chord behaviour exactly, and
/// is what [`wire_polygon_sampled`] passes.
///
/// # Errors
///
/// Returns an error if any topology entity referenced by the wire is missing.
pub fn wire_polygon_curve_sampled(
    topo: &Topology,
    wire_id: remus_topology::wire::WireId,
    closed_samples: usize,
    open_samples: usize,
) -> Result<Vec<Point3>, CheckError> {
    wire_polygon_curve_sampled_except(topo, wire_id, closed_samples, open_samples, &[])
}

/// [`wire_polygon_curve_sampled`] with the OPEN edges in `chords` laid down
/// as a single chord, the way a `Line` is: the caller knows they map to
/// straight segments in the chart the polygon is projected into (an iso curve
/// of the face's own carrier), so their intermediate samples add vertices
/// and nothing else.
///
/// # Errors
///
/// Returns an error if any topology entity referenced by the wire is missing.
pub(crate) fn wire_polygon_curve_sampled_except(
    topo: &Topology,
    wire_id: remus_topology::wire::WireId,
    closed_samples: usize,
    open_samples: usize,
    chords: &[remus_topology::edge::EdgeId],
) -> Result<Vec<Point3>, CheckError> {
    walk_polygon_curve_sampled_except(
        topo,
        topo.wire(wire_id)?.edges(),
        closed_samples,
        open_samples,
        chords,
        CurveSampling::Uniform,
        None,
    )
}

/// [`wire_polygon_curve_sampled_except`] with the index in the polygon
/// where each edge's samples begin, one per edge of the wire in walk order.
///
/// The face integrator reads those indices as the trim's edge junctions:
/// points the sampler knows are where one boundary edge meets the next,
/// whatever the angle between them (RFC 0011 §3.1).
///
/// # Errors
///
/// Returns an error if any topology entity referenced by the wire is missing.
pub(crate) fn wire_polygon_curve_sampled_with_junctions(
    topo: &Topology,
    wire_id: remus_topology::wire::WireId,
    closed_samples: usize,
    open_samples: usize,
    chords: &[remus_topology::edge::EdgeId],
) -> Result<(Vec<Point3>, Vec<usize>), CheckError> {
    let (points, record) =
        wire_polygon_curve_walked(topo, wire_id, closed_samples, open_samples, chords)?;
    Ok((points, record.junctions))
}

/// [`wire_polygon_curve_sampled_with_junctions`] with where on each edge's
/// curve its samples lie too.
///
/// # Errors
///
/// Returns an error if any topology entity referenced by the wire is missing.
pub(crate) fn wire_polygon_curve_walked(
    topo: &Topology,
    wire_id: remus_topology::wire::WireId,
    closed_samples: usize,
    open_samples: usize,
    chords: &[remus_topology::edge::EdgeId],
) -> Result<(Vec<Point3>, WalkRecord), CheckError> {
    let mut record = WalkRecord::default();
    let points = walk_polygon_curve_sampled_except(
        topo,
        topo.wire(wire_id)?.edges(),
        closed_samples,
        open_samples,
        chords,
        CurveSampling::Uniform,
        Some(&mut record),
    )?;
    Ok((points, record))
}

/// Count used both to budget and to walk the independent cylinder guard.
/// A half-turn or shorter open conic retains at least the angular resolution
/// of a full circle. Splines have no such parameter bound.
pub(crate) fn cylinder_guard_samples(edge: &remus_topology::edge::Edge, samples: usize) -> usize {
    if matches!(edge.curve(), EdgeCurve::Line) {
        1
    } else if matches!(edge.curve(), EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_))
        && edge.start() != edge.end()
        && edge
            .strict_domain()
            .is_ok_and(|(a, b)| (b - a).abs() <= std::f64::consts::PI)
    {
        samples / 2
    } else {
        samples
    }
}

/// The guard uses the usual wire traversal, junctions and seam convention.
pub(crate) fn cylinder_guard_polygon(
    topo: &Topology,
    wire: remus_topology::wire::WireId,
    samples: usize,
) -> Result<JunctionPolygon, CheckError> {
    let mut record = WalkRecord::default();
    let points = walk_polygon_curve_sampled_except(
        topo,
        topo.wire(wire)?.edges(),
        samples,
        samples,
        &[],
        CurveSampling::CylinderGuard,
        Some(&mut record),
    )?;
    Ok((points, record.junctions))
}

/// How the sampler walked one edge of a boundary.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Walked {
    pub(crate) edge: remus_topology::edge::EdgeId,
    /// The parameters on the edge's curve that its even samples run from and
    /// to. Past the domain of a closed curve they count on round it. `None`
    /// where the edge states no domain, or was not sampled evenly.
    pub(crate) along: Option<(f64, f64)>,
}

/// What the sampler records of a boundary beside its points.
#[derive(Debug, Default)]
pub(crate) struct WalkRecord {
    /// The index in the polygon where each edge's samples begin.
    pub(crate) junctions: Vec<usize>,
    pub(crate) edges: Vec<Walked>,
}

#[derive(Clone, Copy)]
enum CurveSampling {
    CylinderGuard,
    Uniform,
    CylinderRims,
    KnotSpans,
}

/// [`wire_polygon_curve_sampled_except`] over a closed walk of oriented
/// edges rather than a stored wire (a face boundary with its touching
/// cycles spliced in, see [`face_trim_polygons`]).
///
/// With `CurveSampling::KnotSpans`, NURBS edges also take [`KNOT_SPAN_SAMPLES`] samples
/// in every knot span they cover, so a span short in parameter but long on
/// the curve (a rational circle whose quarter spans share a sliver of its
/// domain) is never stepped over by one chord. The spliced walks use it;
/// stored wires keep their even samples, refined per closed spline
/// for cylinder rims.
///
/// With `record`, the index in the polygon where each edge's samples begin is
/// appended for every edge of the walk, the sampler's own record of where one
/// edge meets the next, and where on the edge's curve they lie.
fn walk_polygon_curve_sampled_except(
    topo: &Topology,
    walk: &[remus_topology::wire::OrientedEdge],
    closed_samples: usize,
    open_samples: usize,
    chords: &[remus_topology::edge::EdgeId],
    sampling: CurveSampling,
    mut record: Option<&mut WalkRecord>,
) -> Result<Vec<Point3>, CheckError> {
    let mut pts: Vec<Point3> = Vec::new();
    let mut prev_end: Option<remus_topology::vertex::VertexId> = None;

    let knot_spans = matches!(sampling, CurveSampling::KnotSpans);
    for oe in walk {
        if let Some(record) = record.as_deref_mut() {
            record.junctions.push(pts.len());
        }
        // Where the edge's own samples run from and to on its curve.
        let mut along = None;
        let edge = topo.edge(oe.edge())?;
        let curve = edge.curve();
        let start_vid = edge.start();
        let end_vid = edge.end();
        let forward = match prev_end {
            Some(pe) if start_vid == pe && end_vid != pe => true,
            Some(pe) if end_vid == pe && start_vid != pe => false,
            // A closed edge's endpoints coincide, so positional chaining is
            // meaningless — keep the stored traversal flag (the partial-turn
            // torus band's rim phase coherence depends on it).
            _ if start_vid == end_vid => oe.is_forward(),
            // OPEN edges: consecutive wire edges can hold position-equal but
            // DISTINCT vertex ids (assembly refinement mints sub-edge
            // vertices from a different pool than the neighbours). Fall back
            // to positional chaining against the last emitted point; an
            // orientation-flag guess can bow-tie the polygon and flip
            // containment inside the mis-ordered region.
            _ => match prev_end {
                Some(previous_end) => {
                    let last = topo.vertex(previous_end)?.point();
                    let sp = topo.vertex(start_vid)?.point();
                    let ep = topo.vertex(end_vid)?.point();
                    (sp - last).length_squared() <= (ep - last).length_squared()
                }
                None => oe.is_forward(),
            },
        };
        let is_closed_edge = start_vid == end_vid
            && matches!(
                curve,
                EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_) | EdgeCurve::NurbsCurve(_)
            );
        if is_closed_edge {
            // Start sampling at the edge's seam vertex so the polygon chains
            // cleanly with adjacent edges; the curve's own parameter origin
            // is unrelated to the vertex.
            let seam_pt = topo.vertex(start_vid)?.point();
            // Native conics follow their signed stored interval. A negative
            // full turn is distinct from reversing the wire's use; ignoring
            // it sends a periodic wall's two rims in the same direction.
            // NURBS keep the existing domain/seam reconstruction below.
            // The samples go straight into `pts`, without a list of their own.
            #[allow(clippy::cast_precision_loss)]
            let params = |n: usize, period: f64| {
                (0..n).map(move |k| {
                    let i = if forward { k } else { n - k };
                    period * (i as f64) / (n as f64)
                })
            };
            let round = |seam: f64, period: f64| {
                let ends = (seam, seam + period);
                Some(if forward { ends } else { (ends.1, ends.0) })
            };
            match curve {
                EdgeCurve::Circle(c) => {
                    let (t0, t1) = edge
                        .strict_domain()
                        .map_err(crate::error::edge_domain_validation)?;
                    let seam = c.project(seam_pt);
                    along = round(seam, t1 - t0);
                    pts.extend(params(closed_samples, t1 - t0).map(|dt| c.evaluate(seam + dt)));
                }
                EdgeCurve::Ellipse(e) => {
                    let (t0, t1) = edge
                        .strict_domain()
                        .map_err(crate::error::edge_domain_validation)?;
                    let seam = e.project(seam_pt);
                    along = round(seam, t1 - t0);
                    pts.extend(params(closed_samples, t1 - t0).map(|dt| e.evaluate(seam + dt)));
                }
                EdgeCurve::NurbsCurve(nc) => {
                    let closed_samples = match sampling {
                        CurveSampling::CylinderRims => fitted_rim_samples(nc, closed_samples),
                        _ => closed_samples,
                    };
                    let (u0, u1) = nc.domain();
                    let span = u1 - u0;
                    if span.is_finite() && span > 0.0 && knot_spans {
                        let t0 = nurbs_seam_parameter(nc, seam_pt, u0, u1);
                        // Offsets from the seam, round the whole domain.
                        let mut offsets: Vec<f64> =
                            nurbs_span_parameters(nc, u0, u1, closed_samples)
                                .into_iter()
                                .map(|t| (t - t0).rem_euclid(span))
                                .filter(|d| *d < span)
                                .chain([0.0])
                                .collect();
                        // An independent section also needs the mating rim's
                        // seam-relative grid. Knot-span samples are anchored
                        // at the domain start, which need not be the seam.
                        if walk.len() == 1 && t0 > u0 {
                            // The seam is already present at zero. The
                            // reverse traversal starts at the full span.
                            offsets.extend(
                                params(closed_samples, span).filter(|&d| d > 0.0 && d < span),
                            );
                        }
                        offsets.compact_sort_unstable_by(f64::total_cmp);
                        offsets.dedup();
                        // The edge runs against its curve's parameter when
                        // its stored trim descends, as the winding proof in
                        // `remus_topology::touching_cycles` reads it: the
                        // walk goes down the parameter when exactly one of
                        // the coedge and the trim is reversed.
                        let descending = edge.strict_domain().is_ok_and(|(a, b)| b < a);
                        if forward == descending {
                            offsets[1..].reverse();
                        }
                        pts.extend(
                            offsets
                                .into_iter()
                                .map(|d| nc.evaluate(u0 + (t0 - u0 + d).rem_euclid(span))),
                        );
                    } else if span.is_finite() && span > 0.0 {
                        let t0 = nurbs_seam_parameter(nc, seam_pt, u0, u1);
                        along = round(t0, span);
                        pts.extend(
                            params(closed_samples, span)
                                .map(|dt| nc.evaluate(u0 + (t0 - u0 + dt).rem_euclid(span))),
                        );
                    } else {
                        let mut s = sample_edge_curve(curve, closed_samples);
                        if !forward {
                            s.reverse();
                        }
                        pts.extend(s);
                    }
                }
                // Unreachable: `is_closed_edge` above only admits Circle,
                // Ellipse and NurbsCurve. Hyperbola and parabola branches
                // are unbounded and never satisfy start == end.
                EdgeCurve::Line | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => {}
            }
            prev_end = Some(start_vid);
        } else {
            let (from_vid, to_vid) = if forward {
                (start_vid, end_vid)
            } else {
                (end_vid, start_vid)
            };
            let open_samples = match sampling {
                CurveSampling::CylinderGuard => cylinder_guard_samples(edge, open_samples),
                _ => open_samples,
            };
            let is_open_curve = open_samples > 1
                && !matches!(curve, EdgeCurve::Line)
                && !chords.contains(&oe.edge());
            if is_open_curve {
                // Walk the edge's own span, half-open so the next edge
                // supplies the closing point — the same convention the closed
                // branch above uses.
                let start_pt = topo.vertex(start_vid)?.point();
                let end_pt = topo.vertex(end_vid)?.point();
                let (t0, t1) = edge
                    .strict_domain()
                    .map_err(crate::error::edge_domain_validation)?;
                let traversal_start = topo.vertex(from_vid)?.point();
                #[allow(clippy::cast_precision_loss)]
                let mut seq: Vec<Point3> =
                    if let (EdgeCurve::NurbsCurve(nc), true) = (curve, knot_spans && t0 < t1) {
                        nurbs_span_parameters(nc, t0, t1, open_samples)
                            .into_iter()
                            .map(|t| curve.evaluate_with_endpoints(t, start_pt, end_pt))
                            .collect()
                    } else {
                        (0..=open_samples)
                            .map(|i| {
                                let t = (t1 - t0).mul_add(i as f64 / open_samples as f64, t0);
                                curve.evaluate_with_endpoints(t, start_pt, end_pt)
                            })
                            .collect()
                    };
                // A marched conic's stored curve direction can oppose its
                // vertex order. Orient the sampled span positionally to the
                // actual wire traversal, then leave the far endpoint for the
                // next edge so the polygon stays half-open.
                along = Some((t0, t1));
                if (seq[0] - traversal_start).length_squared()
                    > (seq[seq.len() - 1] - traversal_start).length_squared()
                {
                    seq.reverse();
                    along = Some((t1, t0));
                }
                seq.pop();
                pts.extend(seq);
            } else {
                pts.push(topo.vertex(from_vid)?.point());
                along = edge
                    .strict_domain()
                    .ok()
                    .map(|(t0, t1)| if forward { (t0, t1) } else { (t1, t0) });
            }
            prev_end = Some(to_vid);
        }
        if let Some(record) = record.as_deref_mut() {
            record.edges.push(Walked {
                edge: oe.edge(),
                along,
            });
        }
    }

    Ok(pts)
}

/// Build a polygon for each inner wire (hole boundary) of a face.
///
/// A trimmed face is bounded by its outer wire *minus* every inner wire, so
/// containment tests that ignore these polygons treat holes as material.
/// Wires that sample to fewer than 3 points carry no area and are skipped.
///
/// Each hole is outlined exactly as [`face_polygon`] outlines the outer wire,
/// open curved edges included. A hole used to contribute one chord per open
/// arc, so a composite hole of long arcs lost the lens between each arc and
/// its chord: on the torus pierced rim to rim by a frustum (a disc hole of six
/// marched arcs), the arcs bow about 0.06 rad of `u` past their chords, and
/// ray hits in that sliver counted as material.
///
/// # Errors
///
/// Returns an error if any topology entity referenced by the face is missing.
pub fn face_hole_polygons(
    topo: &Topology,
    face_id: FaceId,
) -> Result<Vec<Vec<Point3>>, CheckError> {
    hole_polygons(topo, face_id, None, OPEN_CURVE_SAMPLES)
}

/// [`face_hole_polygons`] with the closed-curve sample count chosen by the
/// caller, as [`wire_polygon_sampled`] takes it.
///
/// # Errors
///
/// Returns an error if any topology entity referenced by the face is missing.
pub fn face_hole_polygons_sampled(
    topo: &Topology,
    face_id: FaceId,
    closed_samples: usize,
) -> Result<Vec<Vec<Point3>>, CheckError> {
    face_hole_polygons_curve_sampled(topo, face_id, closed_samples, 1)
}

/// A sampled wire polygon with the index where each edge's samples begin.
pub(crate) type JunctionPolygon = (Vec<Point3>, Vec<usize>);

/// Sample each hole with its wire ID and the edge junctions reported by
/// [`wire_polygon_curve_sampled_with_junctions`], each closed edge of a hole
/// taking `closed_samples` of its wire.
///
/// # Errors
///
/// Returns an error if any topology entity referenced by the face is missing.
pub(crate) fn face_hole_polygons_curve_sampled_with_junctions(
    topo: &Topology,
    face_id: FaceId,
    closed_samples: &dyn Fn(remus_topology::wire::WireId) -> usize,
    open_samples: usize,
) -> Result<Vec<(remus_topology::wire::WireId, JunctionPolygon)>, CheckError> {
    let face = topo.face(face_id)?;
    let mut holes = Vec::with_capacity(face.inner_wires().len());
    for &wire_id in face.inner_wires() {
        let (poly, junctions) = wire_polygon_curve_sampled_with_junctions(
            topo,
            wire_id,
            closed_samples(wire_id),
            open_samples,
            &[],
        )?;
        if poly.len() >= 3 {
            holes.push((wire_id, (poly, junctions)));
        }
    }
    Ok(holes)
}

/// [`face_hole_polygons_sampled`] with the samples an OPEN curved edge
/// contributes chosen as well, as [`wire_polygon_curve_sampled`] takes it.
///
/// # Errors
///
/// Returns an error if any topology entity referenced by the face is missing.
pub fn face_hole_polygons_curve_sampled(
    topo: &Topology,
    face_id: FaceId,
    closed_samples: usize,
    open_samples: usize,
) -> Result<Vec<Vec<Point3>>, CheckError> {
    hole_polygons(topo, face_id, Some(closed_samples), open_samples)
}

fn hole_polygons(
    topo: &Topology,
    face_id: FaceId,
    closed_samples: Option<usize>,
    open_samples: usize,
) -> Result<Vec<Vec<Point3>>, CheckError> {
    let face = topo.face(face_id)?;
    let mut holes = Vec::with_capacity(face.inner_wires().len());
    for &wire_id in face.inner_wires() {
        let closed_samples = match closed_samples {
            Some(samples) => samples,
            None => cylinder_loop_samples(topo, face, wire_id, CLOSED_CURVE_SAMPLES)?,
        };
        let poly = wire_polygon_curve_sampled(topo, wire_id, closed_samples, open_samples)?;
        if poly.len() >= 3 {
            holes.push(poly);
        }
    }
    Ok(holes)
}

/// Expand an AABB to account for surface curvature that may extend beyond
/// the wire vertices.
///
/// Plane and Cone surfaces are bounded by their vertices, so this is a no-op
/// for those types (a cone cap holding its apex, which no edge reaches, is
/// boxed with its apex by [`face_aabb`]). Sphere, Cylinder, Torus, and NURBS surfaces can bulge
/// beyond the vertex-derived bounding box.
pub fn expand_aabb_for_surface(aabb: &mut Aabb3, surface: &FaceSurface) {
    match surface {
        FaceSurface::Sphere(s) => {
            let c = s.center();
            let r = s.radius();
            aabb_include(aabb, Point3::new(c.x() - r, c.y() - r, c.z() - r));
            aabb_include(aabb, Point3::new(c.x() + r, c.y() + r, c.z() + r));
        }
        FaceSurface::Cylinder(c) => {
            let origin = c.origin();
            let axis = c.axis();
            let r = c.radius();
            let rx = r * (1.0 - axis.x() * axis.x()).max(0.0).sqrt();
            let ry = r * (1.0 - axis.y() * axis.y()).max(0.0).sqrt();
            let rz = r * (1.0 - axis.z() * axis.z()).max(0.0).sqrt();
            for corner in [aabb.min, aabb.max] {
                let rel = Vec3::new(
                    corner.x() - origin.x(),
                    corner.y() - origin.y(),
                    corner.z() - origin.z(),
                );
                let t = axis.dot(rel);
                let coa = Point3::new(
                    origin.x() + axis.x() * t,
                    origin.y() + axis.y() * t,
                    origin.z() + axis.z() * t,
                );
                aabb_include(aabb, Point3::new(coa.x() - rx, coa.y() - ry, coa.z() - rz));
                aabb_include(aabb, Point3::new(coa.x() + rx, coa.y() + ry, coa.z() + rz));
            }
        }
        FaceSurface::Torus(t) => {
            let c = t.center();
            let outer_r = t.major_radius() + t.minor_radius();
            let axis = t.z_axis();
            let axial_offset = Vec3::new(
                axis.x() * t.minor_radius(),
                axis.y() * t.minor_radius(),
                axis.z() * t.minor_radius(),
            );
            aabb_include(
                aabb,
                Point3::new(
                    c.x() - outer_r + axial_offset.x().min(0.0),
                    c.y() - outer_r + axial_offset.y().min(0.0),
                    c.z() - outer_r + axial_offset.z().min(0.0),
                ),
            );
            aabb_include(
                aabb,
                Point3::new(
                    c.x() + outer_r + axial_offset.x().max(0.0),
                    c.y() + outer_r + axial_offset.y().max(0.0),
                    c.z() + outer_r + axial_offset.z().max(0.0),
                ),
            );
        }
        FaceSurface::Nurbs(nurbs) => {
            let (u_min, u_max) = nurbs.domain_u();
            let (v_min, v_max) = nurbs.domain_v();
            let n_samples = 8;
            for iu in 0..=n_samples {
                let u = u_min + (u_max - u_min) * (iu as f64) / (n_samples as f64);
                for iv in 0..=n_samples {
                    let v = v_min + (v_max - v_min) * (iv as f64) / (n_samples as f64);
                    aabb_include(aabb, nurbs.evaluate(u, v));
                }
            }
        }
        FaceSurface::Plane { .. } | FaceSurface::Cone(_) => {}
    }
}

/// Include a single point in an AABB.
fn aabb_include(aabb: &mut Aabb3, p: Point3) {
    *aabb = aabb.union(Aabb3 { min: p, max: p });
}

/// Include a wire vertex with the strict per-coordinate `<` / `>` of
/// [`Aabb3::try_from_points`], not [`aabb_include`]'s union: an equal value
/// (`-0.0` against `0.0`) keeps the coordinate already held, and a NaN on
/// either side never moves it.
#[inline]
fn include_vertex(aabb: &mut Aabb3, p: Point3) {
    if p.x() < aabb.min.x() {
        aabb.min.0[0] = p.x();
    }
    if p.y() < aabb.min.y() {
        aabb.min.0[1] = p.y();
    }
    if p.z() < aabb.min.z() {
        aabb.min.0[2] = p.z();
    }
    if p.x() > aabb.max.x() {
        aabb.max.0[0] = p.x();
    }
    if p.y() > aabb.max.y() {
        aabb.max.0[1] = p.y();
    }
    if p.z() > aabb.max.z() {
        aabb.max.0[2] = p.z();
    }
}

/// Squared distance below which the seam vertex counts as coincident with
/// the curve's domain start (linear tolerance 1e-7, squared).
const SEAM_COINCIDENT_SQ: f64 = 1e-14;

/// Samples per knot span in [`nurbs_span_parameters`].
const KNOT_SPAN_SAMPLES: usize = 8;

/// Parameters of `nc` over `[lo, hi]` (`lo < hi`), increasing, both ends
/// included: `samples` evenly spaced, and [`KNOT_SPAN_SAMPLES`] evenly
/// spaced in every knot span meeting the interval.
pub(crate) fn nurbs_span_parameters(
    nc: &remus_math::nurbs::curve::NurbsCurve,
    lo: f64,
    hi: f64,
    samples: usize,
) -> Vec<f64> {
    let samples = samples.max(1);
    #[allow(clippy::cast_precision_loss)]
    let mut ts: Vec<f64> = (0..=samples)
        .map(|i| (hi - lo).mul_add(i as f64 / samples as f64, lo))
        .collect();
    for knots in nc.knots().windows(2) {
        let (a, b) = (knots[0].max(lo), knots[1].min(hi));
        if b > a {
            #[allow(clippy::cast_precision_loss)]
            ts.extend(
                (1..KNOT_SPAN_SAMPLES)
                    .map(|j| (b - a).mul_add(j as f64 / KNOT_SPAN_SAMPLES as f64, a))
                    .chain([a]),
            );
        }
    }
    // Ties only between equal parameters.
    ts.compact_sort_unstable_by(f64::total_cmp);
    ts.dedup();
    ts
}

/// Parameter of the seam vertex on a closed NURBS rim.
///
/// Closed NURBS edges normally place their seam vertex at the curve's domain
/// start; when they do not, sampling from the domain origin breaks phase
/// coherence with adjacent edges, so the vertex is projected onto the curve.
pub(crate) fn nurbs_seam_parameter(
    nc: &remus_math::nurbs::curve::NurbsCurve,
    seam_pt: Point3,
    u0: f64,
    u1: f64,
) -> f64 {
    if (nc.evaluate(u0) - seam_pt).length_squared() <= SEAM_COINCIDENT_SQ {
        return u0;
    }
    remus_math::nurbs::projection::project_point_to_curve(nc, seam_pt, 1e-9)
        .map_or(u0, |proj| proj.parameter.clamp(u0, u1))
}

/// Expand an AABB to cover the full extent of a curved edge.
///
/// Vertex endpoints alone under-represent curved edges — a closed circle
/// edge has ONE vertex, collapsing the box to a point and starving any
/// AABB prefilter (a plane cap bounded by a single rim circle was never
/// offered to the classifier's BVH, dropping its ray crossings). Circle
/// and ellipse use the exact full-curve extent (a conservative superset
/// for partial arcs); NURBS uses the control-point convex hull.
///
/// Hyperbola and parabola branches are unbounded, so there is no
/// full-curve extent to fall back on: they are bounded by the exact
/// degree-2 Bézier control triangle of the trimmed arc, which requires
/// the edge's `start`/`end` positions.
fn expand_aabb_for_curve(aabb: &mut Aabb3, curve: &EdgeCurve, start: Point3, end: Point3) {
    match curve {
        EdgeCurve::Line => {}
        EdgeCurve::Hyperbola(h) => {
            let (t0, t1) = (h.project(start), h.project(end));
            aabb_include(aabb, h.tangent_intersection(t0, t1));
        }
        EdgeCurve::Parabola(p) => {
            let (t0, t1) = (p.project(start), p.project(end));
            aabb_include(aabb, p.tangent_intersection(t0, t1));
        }
        EdgeCurve::Circle(c) => {
            let cen = c.center();
            let r = c.radius();
            let (u, v) = (c.u_axis(), c.v_axis());
            let ext = [
                r * u.x().hypot(v.x()),
                r * u.y().hypot(v.y()),
                r * u.z().hypot(v.z()),
            ];
            aabb_include(
                aabb,
                Point3::new(cen.x() - ext[0], cen.y() - ext[1], cen.z() - ext[2]),
            );
            aabb_include(
                aabb,
                Point3::new(cen.x() + ext[0], cen.y() + ext[1], cen.z() + ext[2]),
            );
        }
        EdgeCurve::Ellipse(e) => {
            let cen = e.center();
            let (a, b) = (e.semi_major(), e.semi_minor());
            let (u, v) = (e.u_axis(), e.v_axis());
            let ext = [
                (a * u.x()).hypot(b * v.x()),
                (a * u.y()).hypot(b * v.y()),
                (a * u.z()).hypot(b * v.z()),
            ];
            aabb_include(
                aabb,
                Point3::new(cen.x() - ext[0], cen.y() - ext[1], cen.z() - ext[2]),
            );
            aabb_include(
                aabb,
                Point3::new(cen.x() + ext[0], cen.y() + ext[1], cen.z() + ext[2]),
            );
        }
        EdgeCurve::NurbsCurve(nc) => {
            for &p in nc.control_points() {
                aabb_include(aabb, p);
            }
        }
    }
}

/// The points of a circle or ellipse edge that are extreme along each world
/// axis over the edge's own parameter window, with the window's end points.
/// Together with the edge's vertices they bound the arc exactly (to
/// rounding), wherever its seam sits.
///
/// Along axis `k` the conic reads `c_k + a·u_k·cos t + b·v_k·sin t`, extreme
/// at `t* = atan2(b·v_k, a·u_k)` and `t* + π`; each periodic copy inside the
/// window counts. `None` for other carriers, for an edge without a stored
/// trim (no authoritative window), for a non-finite window, and for
/// a window whose ends lie farther than `reach` (plus rounding at the conic's
/// scale) from the edge's vertices, and for a window farther than
/// [`CONIC_EXTREME_PARAMETER_LIMIT`] from zero: the caller then keeps the
/// whole-curve bound rather than trust a window that does not match the edge
/// or extremes it cannot place.
/// Largest parameter magnitude at which [`conic_arc_extremes`] places the
/// conic's extreme angles in a trim window; past it (a spacing of about
/// 1e-10 rad) the caller keeps the whole-conic bound.
const CONIC_EXTREME_PARAMETER_LIMIT: f64 = 1e6;

fn conic_arc_extremes(
    edge: &remus_topology::edge::Edge,
    start: Point3,
    end: Point3,
    reach: f64,
) -> Option<Vec<Point3>> {
    let curve = edge.curve();
    let (center, u_axis, v_axis, a, b) = match curve {
        EdgeCurve::Circle(c) => (c.center(), c.u_axis(), c.v_axis(), c.radius(), c.radius()),
        EdgeCurve::Ellipse(e) => (
            e.center(),
            e.u_axis(),
            e.v_axis(),
            e.semi_major(),
            e.semi_minor(),
        ),
        // B24: exhaustive over `EdgeCurve` — only the trigonometric conics
        // have closed-form axis extrema here.
        EdgeCurve::Line
        | EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => return None,
    };
    let (t0, t1) = edge.strict_domain().ok()?;
    let (lo, hi) = if t0 <= t1 { (t0, t1) } else { (t1, t0) };
    // Far from zero the parameter's own spacing grows (an eighth of a
    // radian at 1e15): the periodic copy of an extreme angle rounds to a
    // neighbouring parameter, and the arc's real extreme escapes the box.
    // There the whole-conic bound stands.
    if !(lo.is_finite() && hi.is_finite()) || lo.abs().max(hi.abs()) > CONIC_EXTREME_PARAMETER_LIMIT
    {
        return None;
    }
    let at = |t: f64| curve.evaluate_with_endpoints(t, start, end);
    let (first, last) = (at(t0), at(t1));
    let scale = a.max(b) + center.x().abs().max(center.y().abs()).max(center.z().abs());
    let slack = reach.max(0.0) + 1e-9 * scale;
    if (first - start).length() > slack || (last - end).length() > slack {
        return None;
    }
    let tau = std::f64::consts::TAU;
    let mut out = vec![first, last];
    for (uk, vk) in [
        (u_axis.x(), v_axis.x()),
        (u_axis.y(), v_axis.y()),
        (u_axis.z(), v_axis.z()),
    ] {
        let t_star = (b * vk).atan2(a * uk);
        for cand in [t_star, t_star + std::f64::consts::PI] {
            // First periodic copy of `cand` at or after `lo`.
            let t = ((lo - cand) / tau).ceil().mul_add(tau, cand);
            if t <= hi {
                out.push(at(t));
            }
        }
    }
    Some(out)
}

/// Compute the axis-aligned bounding box of a face.
///
/// Starts from the outer and inner wires' vertex positions, expands for
/// curved-edge extent,
/// then expands for surface curvature (spheres, cylinders, tori, NURBS).
///
/// # Errors
///
/// Returns an error if any topology entity referenced by the face is missing.
pub fn face_aabb(topo: &Topology, face_id: FaceId) -> Result<Aabb3, CheckError> {
    let face = topo.face(face_id)?;
    let wire = topo.wire(face.outer_wire())?;
    // Every edge's start then end, in wire order, folded into a box seeded
    // from the first start: the point sequence `Aabb3::try_from_points` took
    // when they were collected first. The first missing entity's error wins.
    let mut edges = wire.edges().iter();
    let Some(first) = edges.next() else {
        return Err(CheckError::ClassificationFailed(
            "face has no vertices".into(),
        ));
    };
    let edge = topo.edge(first.edge())?;
    let start = topo.vertex(edge.start())?.point();
    let mut aabb = Aabb3 {
        min: start,
        max: start,
    };
    include_vertex(&mut aabb, topo.vertex(edge.end())?.point());
    for oe in edges {
        let edge = topo.edge(oe.edge())?;
        include_vertex(&mut aabb, topo.vertex(edge.start())?.point());
        include_vertex(&mut aabb, topo.vertex(edge.end())?.point());
    }
    for oe in wire.edges() {
        let edge = topo.edge(oe.edge())?;
        // A line reaches no further than its endpoints, whose lookups the
        // walk above already passed on this same topology.
        if matches!(edge.curve(), EdgeCurve::Line) {
            continue;
        }
        expand_aabb_for_curve(
            &mut aabb,
            edge.curve(),
            topo.vertex(edge.start())?.point(),
            topo.vertex(edge.end())?.point(),
        );
    }
    // Inner wires bound the face too. A hole inside the outer loop adds
    // nothing, so its box is unchanged bit for bit; but a periodic face can
    // hold part of its region in a cycle that only touches the outer wire
    // (a unified cylinder wall's full upper ring, see
    // `remus_topology::touching_cycles`), and a box of the outer wire alone
    // then misses that part: the classifier's ray BVH pruned the face from
    // rays crossing it.
    //
    // An inner wire's circle and ellipse arcs are boxed over their own
    // parameter window, not the whole conic: a plane section nearly along a
    // cylinder's axis (a shallow side pocket) is an ellipse whose major axis
    // dwarfs the face, and its full extent stretched the box far past it.
    for &inner in face.inner_wires() {
        for oe in topo.wire(inner)?.edges() {
            let edge = topo.edge(oe.edge())?;
            let start_vertex = topo.vertex(edge.start())?;
            let end_vertex = topo.vertex(edge.end())?;
            let (start, end) = (start_vertex.point(), end_vertex.point());
            include_vertex(&mut aabb, start);
            include_vertex(&mut aabb, end);
            if matches!(edge.curve(), EdgeCurve::Line) {
                continue;
            }
            let reach = start_vertex.tolerance().max(end_vertex.tolerance());
            if let Some(extremes) = conic_arc_extremes(edge, start, end, reach) {
                for p in extremes {
                    include_vertex(&mut aabb, p);
                }
            } else {
                expand_aabb_for_curve(&mut aabb, edge.curve(), start, end);
            }
        }
    }
    expand_aabb_for_surface(&mut aabb, face.surface());
    if let FaceSurface::Cone(cone) = face.surface()
        && cone_wire_may_hold_apex(topo, face.outer_wire(), cone)?
    {
        include_vertex(&mut aabb, cone.apex());
    }
    Ok(aabb)
}

/// The boundary of a cone face that comes to its carrier's apex once, along
/// one ruling, and leaves it along another: a sector, such as half of a
/// pointed cone. `None` for every other face.
///
/// A whole turn between the two uses of one ruling is a sector too where its
/// rim steps along another ruling, as the wall of a pointed cone with a notch
/// in its base.
///
/// The outer wire's edges in order, from the ruling that leaves the apex round
/// to the one that arrives there. An edge that never leaves the apex (a
/// partial revolve sweeps one from a profile vertex on its axis) is left out.
///
/// The apex has no longitude: [`ConicalSurface::project_point`] answers any
/// angle there. In a sector's chart it is the segment from one ruling to the
/// other, so a reader that takes the projected angle bends the sector towards
/// it. A pointed face closed by one doubled ruling whose rim keeps to arcs
/// (or conics or splines) is a whole turn instead, which its readers know:
/// its seam says where the chart is cut.
///
/// [`ConicalSurface::project_point`]: remus_math::surfaces::ConicalSurface::project_point
///
/// # Errors
///
/// Returns [`CheckError`] if the face or its boundary cannot be read.
pub fn cone_sector_walk(
    topo: &Topology,
    face: &Face,
) -> Result<Option<Vec<OrientedEdge>>, CheckError> {
    let FaceSurface::Cone(cone) = face.surface() else {
        return Ok(None);
    };
    let apex = cone.apex();
    let edges = topo.wire(face.outer_wire())?.edges();
    // A vertex elsewhere may be loose enough to reach the apex. Only the
    // nearest can stand there, and any other that is as near.
    let mut nearest = f64::INFINITY;
    for oriented in edges {
        let start = oriented.oriented_start(topo.edge(oriented.edge())?);
        nearest = nearest.min((topo.vertex(start)?.point() - apex).length());
    }
    let near = nearest + remus_math::tolerance::Tolerance::new().linear;
    let at_apex = |vertex: VertexId| -> Result<bool, CheckError> {
        let vertex = topo.vertex(vertex)?;
        Ok((vertex.point() - apex).length() <= near.min(vertex.tolerance()))
    };
    let mut walk = Vec::new();
    // Where the walk leaves the apex, and where it arrives.
    let (mut leaving, mut arriving) = (None, None);
    for &oriented in edges {
        let edge = topo.edge(oriented.edge())?;
        let ends = (
            at_apex(oriented.oriented_start(edge))?,
            at_apex(oriented.oriented_end(edge))?,
        );
        if ends == (true, true) {
            // A seam cut close to the apex starts with a line that is all
            // there.
            let stays = match edge.curve() {
                EdgeCurve::Line => true,
                EdgeCurve::NurbsCurve(curve) => {
                    let mut poles = curve.control_points().iter();
                    poles.all(|&pole| (pole - apex).length() <= near)
                }
                EdgeCurve::Circle(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_) => false,
            };
            if !stays {
                return Ok(None);
            }
            continue;
        }
        if ends != (false, false) {
            let end = if ends.0 { &mut leaving } else { &mut arriving };
            if end.replace(walk.len()).is_some() || !matches!(edge.curve(), EdgeCurve::Line) {
                return Ok(None);
            }
        }
        walk.push(oriented);
    }
    let (Some(leaving), Some(arriving)) = (leaving, arriving) else {
        return Ok(None);
    };
    if walk.len() < 3 || (arriving + 1) % walk.len() != leaving {
        return Ok(None);
    }
    walk.rotate_left(leaving);
    // Rulings from one vertex of the rim are a seam, whether one edge or two;
    // a rim that steps still needs the chart cut there.
    // From two vertices they bound a sector, whose rim says how far it turns:
    // how near its ends stand says nothing, as the sector or the gap it
    // leaves may be thinner than any tolerance.
    let (first, last) = (walk[0], walk[walk.len() - 1]);
    let out = first.oriented_end(topo.edge(first.edge())?);
    let back = last.oriented_start(topo.edge(last.edge())?);
    if out != back {
        return Ok(Some(walk));
    }
    // What is left once the seam is taken off both ends, in however many
    // pieces, is the rim.
    let mut rim = &walk[1..walk.len() - 1];
    while let [out, inner @ .., back] = rim
        && out.edge() == back.edge()
        && out.is_forward() != back.is_forward()
    {
        rim = inner;
    }
    for oriented in rim {
        if matches!(topo.edge(oriented.edge())?.curve(), EdgeCurve::Line) {
            return Ok(Some(walk));
        }
    }
    Ok(None)
}

/// Whether a cone face may hold its carrier's apex without its boundary
/// reaching it; `false` for every other face.
///
/// Read on its outer wire, which may wind round the cone's axis, as in the
/// box [`face_aabb`] gives it.
/// Consumers that bound or chart a cone face by its boundary alone (its
/// boundary's axial range, its edges' box) do not hold for such a face.
///
/// # Errors
///
/// Returns [`CheckError`] if the face or its boundary cannot be read.
pub fn cone_face_may_hold_apex(topo: &Topology, face_id: FaceId) -> Result<bool, CheckError> {
    let face = topo.face(face_id)?;
    match face.surface() {
        FaceSurface::Cone(cone) => cone_wire_may_hold_apex(topo, face.outer_wire(), cone),
        FaceSurface::Plane { .. }
        | FaceSurface::Nurbs(_)
        | FaceSurface::Cylinder(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => Ok(false),
    }
}

/// Whether a cone face's outer wire may wind round the cone's axis, so that
/// the face holds the apex without its boundary reaching it.
///
/// A cone patch lies in the hull of its boundary when every ruling through
/// it meets the boundary at both ends, which is why [`face_aabb`] bounds a
/// cone face by its edges alone. A cap round the apex (the point of a cone
/// an oblique plane, or a tool's faces, cut off after the seam was cut
/// away) breaks that: its rulings run from the rim to the apex, which no
/// edge reaches, so the face lies in the hull of its rim and its apex, and
/// a box of the rim alone can miss most of it.
///
/// Read from the wire's samples projected along the axis about the apex:
/// `false` when a vertex of the wire lies at the apex (a seam run to it,
/// which puts the apex in the box already); otherwise `true` when their
/// winding round the apex is not zero, when a sample projects onto the
/// apex, when the curve between two samples could pass on the other side of
/// the apex, or when the wire cannot be sampled (a closed circle with no
/// trim). Straight edges are their own chords. A circle, ellipse, hyperbola
/// or parabola is followed between its samples by [`ConicSeenAlongAxis`],
/// which proves where it passes the apex; any other curve between two
/// samples counts as able to pass the apex when their chord passes it closer
/// than the chord's own length.
fn cone_wire_may_hold_apex(
    topo: &Topology,
    outer: remus_topology::wire::WireId,
    cone: &remus_math::surfaces::ConicalSurface,
) -> Result<bool, CheckError> {
    let walk = topo.wire(outer)?.edges();
    let apex = cone.apex();
    let mut straight = Vec::new();
    for oe in walk {
        let edge = topo.edge(oe.edge())?;
        // A boundary that reaches the apex already has it in its box, to
        // the tolerance of the vertex there.
        for vid in [edge.start(), edge.end()] {
            let vertex = topo.vertex(vid)?;
            if (vertex.point() - apex).length() <= vertex.tolerance() {
                return Ok(false);
            }
        }
        if matches!(edge.curve(), EdgeCurve::Line) {
            straight.push(oe.edge());
        }
    }
    // Every edge and vertex resolved above, so a failure here is the
    // samples' own: nothing proves the apex outside the face.
    let Ok((points, junctions)) = wire_polygon_curve_sampled_with_junctions(
        topo,
        outer,
        CLOSED_CURVE_SAMPLES,
        OPEN_CURVE_SAMPLES,
        &straight,
    ) else {
        return Ok(true);
    };
    let n = points.len();
    if n < 2 {
        return Ok(false);
    }
    let (x_axis, y_axis) = (cone.x_axis(), cone.y_axis());
    let flat = |p: Point3| {
        let d = p - apex;
        (d.dot(x_axis), d.dot(y_axis))
    };
    // The edge whose samples segment `i` (from point `i` to the next) runs
    // along: the last edge whose samples begin at or before `i`.
    let mut edge = 0_usize;
    let mut turned = 0.0_f64;
    let mut budget = CONIC_APEX_STEPS;
    for i in 0..n {
        while edge + 1 < junctions.len() && junctions[edge + 1] <= i {
            edge += 1;
        }
        let (ax, ay) = flat(points[i]);
        let (bx, by) = flat(points[(i + 1) % n]);
        if (ax == 0.0 && ay == 0.0) || (bx == 0.0 && by == 0.0) {
            return Ok(true);
        }
        let chord_edge = walk
            .get(edge)
            .filter(|oe| !straight.contains(&oe.edge()))
            .map(|oe| topo.edge(oe.edge()))
            .transpose()?;
        if let Some(conic) =
            chord_edge.and_then(|e| ConicSeenAlongAxis::new(e.curve(), apex, x_axis, y_axis))
        {
            match conic.turn(points[i], points[(i + 1) % n], &mut budget) {
                Some(turn) => turned += turn,
                None => return Ok(true),
            }
            continue;
        }
        if chord_edge.is_some() {
            let (dx, dy) = (bx - ax, by - ay);
            let length = dx.hypot(dy);
            // Distance from the apex to the chord.
            let t = if length > 0.0 {
                (-(ax * dx + ay * dy) / (length * length)).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let gap = t.mul_add(dx, ax).hypot(t.mul_add(dy, ay));
            if gap <= length {
                return Ok(true);
            }
        }
        turned += (ax * by - ay * bx).atan2(ax * bx + ay * by);
    }
    Ok((turned / std::f64::consts::TAU).round() != 0.0)
}

/// Most halvings [`ConicSeenAlongAxis::turn`] makes in one wire before it
/// stops proving and reports that the wire may hold the apex.
const CONIC_APEX_STEPS: usize = 1 << 12;

/// Deepest halving of one chord [`ConicSeenAlongAxis::turn`] makes.
const CONIC_APEX_DEPTH: u32 = 24;

/// A circle, ellipse, hyperbola or parabola edge seen along a cone's axis:
/// its points projected onto the plane square to the axis, about the apex.
///
/// Its parameter `t` is that of the curve's own closed form, and the
/// projection is linear, so the projected curve is `f(t)` with second
/// derivative the projection of the curve's own. On a parameter interval
/// `[a, b]`, `f` stays within `(b − a)² / 8 · max |f''|` of the chord
/// joining `f(a)` to `f(b)` (linear interpolation's error, read through its
/// Green's function, which holds for vectors): when the chord passes the
/// apex farther than that, the arc lies in a convex region round the chord
/// clear of the apex, so it turns round the apex as its chord does.
struct ConicSeenAlongAxis<'a> {
    curve: &'a EdgeCurve,
    apex: Point3,
    x: Vec3,
    y: Vec3,
}

impl<'a> ConicSeenAlongAxis<'a> {
    fn new(curve: &'a EdgeCurve, apex: Point3, x: Vec3, y: Vec3) -> Option<Self> {
        matches!(
            curve,
            EdgeCurve::Circle(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_)
        )
        .then_some(Self { curve, apex, x, y })
    }

    fn flat(&self, p: Point3) -> (f64, f64) {
        let d = p - self.apex;
        (d.dot(self.x), d.dot(self.y))
    }

    /// The length of a vector's projection.
    fn flat_length(&self, v: Vec3) -> f64 {
        v.dot(self.x).hypot(v.dot(self.y))
    }

    fn point(&self, t: f64) -> Option<Point3> {
        match self.curve {
            EdgeCurve::Circle(c) => Some(c.evaluate(t)),
            EdgeCurve::Ellipse(e) => Some(e.evaluate(t)),
            EdgeCurve::Hyperbola(h) => Some(h.evaluate(t)),
            EdgeCurve::Parabola(p) => Some(p.evaluate(t)),
            EdgeCurve::Line | EdgeCurve::NurbsCurve(_) => None,
        }
    }

    /// The parameter of the curve's point nearest `p` in its closed form
    /// (exact for a point on the curve).
    fn parameter(&self, p: Point3) -> Option<f64> {
        match self.curve {
            EdgeCurve::Circle(c) => Some(c.project(p)),
            EdgeCurve::Ellipse(e) => Some(e.project(p)),
            EdgeCurve::Hyperbola(h) => Some(h.project(p)),
            EdgeCurve::Parabola(q) => Some(q.project(p)),
            EdgeCurve::Line | EdgeCurve::NurbsCurve(_) => None,
        }
    }

    /// Whether the parameter is an angle, read modulo a turn.
    const fn periodic(&self) -> bool {
        matches!(self.curve, EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_))
    }

    /// A bound on `|f''|` over `[a, b]`, and a bound on how far the curve
    /// lies from its centre (or vertex) there, for the rounding margin.
    fn bounds(&self, a: f64, b: f64) -> Option<(f64, f64, Point3)> {
        let m = a.abs().max(b.abs());
        match self.curve {
            // f'' = −r (cos t U + sin t V).
            EdgeCurve::Circle(c) => Some((
                c.radius() * (self.flat_length(c.u_axis()) + self.flat_length(c.v_axis())),
                c.radius(),
                c.center(),
            )),
            // f'' = −(a cos t U + b sin t V).
            EdgeCurve::Ellipse(e) => Some((
                e.semi_major().mul_add(
                    self.flat_length(e.u_axis()),
                    e.semi_minor() * self.flat_length(e.v_axis()),
                ),
                e.semi_major() + e.semi_minor(),
                e.center(),
            )),
            // f'' = a cosh t U + b sinh t V, each term largest at the end
            // of the interval farthest from zero.
            EdgeCurve::Hyperbola(h) => {
                let (cosh, sinh) = (m.cosh(), m.sinh());
                Some((
                    (h.semi_major() * cosh).mul_add(
                        self.flat_length(h.u_axis()),
                        h.semi_minor() * sinh * self.flat_length(h.v_axis()),
                    ),
                    h.semi_major().mul_add(cosh, h.semi_minor() * sinh),
                    h.center(),
                ))
            }
            // f'' = A / (2 f), A the axis direction.
            EdgeCurve::Parabola(p) => {
                let f = p.focal_length().abs();
                Some((
                    self.flat_length(p.axis_dir()) / (2.0 * f),
                    m.mul_add(m / (4.0 * f), m),
                    p.vertex(),
                ))
            }
            EdgeCurve::Line | EdgeCurve::NurbsCurve(_) => None,
        }
    }

    /// The angle the curve turns round the apex between its samples `from`
    /// and `to` (a sample of the next edge, for the edge's last chord), or
    /// `None` when that is not proven: the curve may pass the apex, or the
    /// work allowed in `budget` ran out.
    ///
    /// Read as the straight step from `from` onto the curve at its
    /// parameter, the curve to the parameter of `to`, and the straight step
    /// off it to `to`: the steps are within rounding (or, at an edge's end,
    /// its vertex's tolerance) of the samples. Between two samples an
    /// angle's parameter moves the short way, as every sampled turn is cut
    /// into more than two steps.
    fn turn(&self, from: Point3, to: Point3, budget: &mut usize) -> Option<f64> {
        let a = self.parameter(from)?;
        let mut b = self.parameter(to)?;
        if !a.is_finite() || !b.is_finite() {
            return None;
        }
        if self.periodic() {
            let tau = std::f64::consts::TAU;
            b = a + (b - a + std::f64::consts::PI).rem_euclid(tau) - std::f64::consts::PI;
        }
        let (on_a, on_b) = (self.point(a)?, self.point(b)?);
        let (_, reach, centre) = self.bounds(a, b)?;
        let scale = reach
            + (centre - Point3::new(0.0, 0.0, 0.0)).length()
            + (self.apex - Point3::new(0.0, 0.0, 0.0)).length();
        let margin = 64.0 * f64::EPSILON * scale;
        let (fa, fb) = (self.flat(on_a), self.flat(on_b));
        let enter = straight_turn(self.flat(from), fa, margin)?;
        let arc = self.arc_turn((a, fa), (b, fb), margin, 0, budget)?;
        let leave = straight_turn(fb, self.flat(to), margin)?;
        Some(enter + arc + leave)
    }

    fn arc_turn(
        &self,
        (a, fa): (f64, (f64, f64)),
        (b, fb): (f64, (f64, f64)),
        margin: f64,
        depth: u32,
        budget: &mut usize,
    ) -> Option<f64> {
        let (curvature, _, _) = self.bounds(a, b)?;
        let span = b - a;
        let deviation = span * span / 8.0 * curvature;
        if !deviation.is_finite() {
            return None;
        }
        if segment_apex_gap(fa, fb) > deviation.mul_add(1.0 + 1e-12, margin) {
            return straight_turn(fa, fb, margin);
        }
        if depth >= CONIC_APEX_DEPTH || *budget == 0 {
            return None;
        }
        *budget -= 1;
        let mid = 0.5f64.mul_add(span, a);
        let fm = self.flat(self.point(mid)?);
        Some(
            self.arc_turn((a, fa), (mid, fm), margin, depth + 1, budget)?
                + self.arc_turn((mid, fm), (b, fb), margin, depth + 1, budget)?,
        )
    }
}

/// The distance from the origin to the segment from `a` to `b`.
fn segment_apex_gap((ax, ay): (f64, f64), (bx, by): (f64, f64)) -> f64 {
    let (dx, dy) = (bx - ax, by - ay);
    let length2 = dx.mul_add(dx, dy * dy);
    let t = if length2 > 0.0 {
        (-ax.mul_add(dx, ay * dy) / length2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    t.mul_add(dx, ax).hypot(t.mul_add(dy, ay))
}

/// The angle the straight segment from `a` to `b` turns round the origin,
/// or `None` when it passes within `margin` of it.
fn straight_turn(a: (f64, f64), b: (f64, f64), margin: f64) -> Option<f64> {
    if segment_apex_gap(a, b) <= margin {
        return None;
    }
    let ((ax, ay), (bx, by)) = (a, b);
    Some((ax * by - ay * bx).atan2(ax.mul_add(bx, ay * by)))
}

/// [`face_aabb`] widened to a guaranteed bound, for the classifier's ray BVH.
///
/// `face_aabb` bounds a NURBS face by a 9x9 parameter grid, which can miss a
/// bump between grid lines; a BVH box that misses part of a face prunes the
/// face from rays that cross that part. With positive weights (enforced by
/// `NurbsSurface::new`) the convex-hull property puts the surface inside its
/// control net, so the net's points bound it. Measurement keeps the tighter
/// `face_aabb`: on a rational NURBS the net bulges past the surface.
///
/// # Errors
///
/// Returns an error if any topology entity referenced by the face is missing.
pub(crate) fn face_ray_bound(topo: &Topology, face_id: FaceId) -> Result<Aabb3, CheckError> {
    let mut aabb = face_aabb(topo, face_id)?;
    if let FaceSurface::Nurbs(nurbs) = topo.face(face_id)?.surface() {
        for row in nurbs.control_points() {
            for &p in row {
                aabb_include(&mut aabb, p);
            }
        }
    }
    Ok(aabb)
}

/// Test whether a 3D point lies inside a 3D polygon by projecting onto the
/// dominant axis plane (the plane most aligned with the polygon normal).
#[must_use]
pub fn point_in_polygon_3d(point: &Point3, polygon: &[Point3], normal: &Vec3) -> bool {
    use remus_math::predicates::point_in_polygon;

    let ax = normal.x().abs();
    let ay = normal.y().abs();
    let az = normal.z().abs();

    let (proj_pt, proj_poly): (Point2, Vec<Point2>) = if az >= ax && az >= ay {
        (
            Point2::new(point.x(), point.y()),
            polygon.iter().map(|p| Point2::new(p.x(), p.y())).collect(),
        )
    } else if ay >= ax {
        (
            Point2::new(point.x(), point.z()),
            polygon.iter().map(|p| Point2::new(p.x(), p.z())).collect(),
        )
    } else {
        (
            Point2::new(point.y(), point.z()),
            polygon.iter().map(|p| Point2::new(p.y(), p.z())).collect(),
        )
    };

    point_in_polygon(proj_pt, &proj_poly)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use super::*;
    use remus_geometry::convert::curve_to_nurbs::circle_to_nurbs;
    use remus_math::curves::Circle3D;
    use remus_topology::edge::Edge;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    #[test]
    fn wire_polygon_anchors_closed_nurbs_rim_at_seam_vertex() {
        let radius = 2.0;
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), radius).unwrap();
        let nurbs = circle_to_nurbs(&circle, 0.0, std::f64::consts::TAU).unwrap();
        // Seam vertex deliberately away from the curve's domain start.
        let seam_pt = circle.evaluate(1.1);

        let mut topo = Topology::new();
        let v = topo.add_vertex(Vertex::new(seam_pt, 1e-7));
        let e = topo.add_edge(Edge::new(v, v, EdgeCurve::NurbsCurve(nurbs)));
        let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(e, true)], true).unwrap());

        let pts = wire_polygon(&topo, wire).unwrap();
        assert_eq!(pts.len(), CLOSED_CURVE_SAMPLES);
        assert!(
            (pts[0] - seam_pt).length() < 1e-6,
            "first sample {:?} not anchored at seam {:?}",
            pts[0],
            seam_pt
        );
        for p in &pts {
            assert!(
                (p.x().hypot(p.y()) - radius).abs() < 1e-9,
                "sample off the rim circle: {p:?}"
            );
        }
    }

    /// [`wire_polygon_curve_sampled`] as it stood before closed-edge samples
    /// went straight into the polygon, its code kept verbatim (comments
    /// dropped) as the oracle for that change.
    #[allow(clippy::too_many_lines)]
    fn legacy_wire_polygon_curve_sampled(
        topo: &Topology,
        wire_id: remus_topology::wire::WireId,
        closed_samples: usize,
        open_samples: usize,
    ) -> Result<Vec<Point3>, CheckError> {
        let wire = topo.wire(wire_id)?;
        let mut pts: Vec<Point3> = Vec::new();
        let mut prev_end: Option<remus_topology::vertex::VertexId> = None;

        for oe in wire.edges() {
            let edge = topo.edge(oe.edge())?;
            let curve = edge.curve();
            let start_vid = edge.start();
            let end_vid = edge.end();
            let forward = match prev_end {
                Some(pe) if start_vid == pe && end_vid != pe => true,
                Some(pe) if end_vid == pe && start_vid != pe => false,
                _ if start_vid == end_vid => oe.is_forward(),
                _ => match prev_end {
                    Some(previous_end) => {
                        let last = topo.vertex(previous_end)?.point();
                        let sp = topo.vertex(start_vid)?.point();
                        let ep = topo.vertex(end_vid)?.point();
                        (sp - last).length_squared() <= (ep - last).length_squared()
                    }
                    None => oe.is_forward(),
                },
            };
            let is_closed_edge = start_vid == end_vid
                && matches!(
                    curve,
                    EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_) | EdgeCurve::NurbsCurve(_)
                );
            if is_closed_edge {
                let seam_pt = topo.vertex(start_vid)?.point();
                #[allow(clippy::cast_precision_loss)]
                let params = |n: usize, period: f64| -> Vec<f64> {
                    if forward {
                        (0..n).map(|i| period * (i as f64) / (n as f64)).collect()
                    } else {
                        (1..=n)
                            .rev()
                            .map(|i| period * (i as f64) / (n as f64))
                            .collect()
                    }
                };
                let sampled: Vec<Point3> = match curve {
                    EdgeCurve::Circle(c) => {
                        let t0 = c.project(seam_pt);
                        params(closed_samples, std::f64::consts::TAU)
                            .into_iter()
                            .map(|dt| c.evaluate(t0 + dt))
                            .collect()
                    }
                    EdgeCurve::Ellipse(e) => {
                        let t0 = e.project(seam_pt);
                        params(closed_samples, std::f64::consts::TAU)
                            .into_iter()
                            .map(|dt| e.evaluate(t0 + dt))
                            .collect()
                    }
                    EdgeCurve::NurbsCurve(nc) => {
                        let (u0, u1) = nc.domain();
                        let span = u1 - u0;
                        if span.is_finite() && span > 0.0 {
                            let t0 = nurbs_seam_parameter(nc, seam_pt, u0, u1);
                            params(closed_samples, span)
                                .into_iter()
                                .map(|dt| nc.evaluate(u0 + (t0 - u0 + dt).rem_euclid(span)))
                                .collect()
                        } else {
                            let mut s = sample_edge_curve(curve, closed_samples);
                            if !forward {
                                s.reverse();
                            }
                            s
                        }
                    }
                    EdgeCurve::Line | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => vec![],
                };
                pts.extend(sampled);
                prev_end = Some(start_vid);
            } else {
                let (from_vid, to_vid) = if forward {
                    (start_vid, end_vid)
                } else {
                    (end_vid, start_vid)
                };
                let is_open_curve = open_samples > 1 && !matches!(curve, EdgeCurve::Line);
                if is_open_curve {
                    let start_pt = topo.vertex(start_vid)?.point();
                    let end_pt = topo.vertex(end_vid)?.point();
                    let (t0, t1) = edge
                        .strict_domain()
                        .map_err(crate::error::edge_domain_validation)?;
                    let traversal_start = topo.vertex(from_vid)?.point();
                    #[allow(clippy::cast_precision_loss)]
                    let mut seq: Vec<Point3> = (0..=open_samples)
                        .map(|i| {
                            let t = (t1 - t0).mul_add(i as f64 / open_samples as f64, t0);
                            curve.evaluate_with_endpoints(t, start_pt, end_pt)
                        })
                        .collect();
                    if (seq[0] - traversal_start).length_squared()
                        > (seq[open_samples] - traversal_start).length_squared()
                    {
                        seq.reverse();
                    }
                    seq.pop();
                    pts.extend(seq);
                } else {
                    pts.push(topo.vertex(from_vid)?.point());
                }
                prev_end = Some(to_vid);
            }
        }

        Ok(pts)
    }

    fn bits(points: &[Point3]) -> Vec<[u64; 3]> {
        points
            .iter()
            .map(|p| [p.x().to_bits(), p.y().to_bits(), p.z().to_bits()])
            .collect()
    }

    /// A wire of one closed edge on `curve`, seamed at `seam`, walked forward
    /// or backward.
    fn closed_edge_wire(
        topo: &mut Topology,
        curve: EdgeCurve,
        seam: Point3,
        forward: bool,
    ) -> remus_topology::wire::WireId {
        let v = topo.add_vertex(Vertex::new(seam, 1e-7));
        let trim = match &curve {
            EdgeCurve::Circle(circle) => Some(circle.project(seam)),
            EdgeCurve::Ellipse(ellipse) => Some(ellipse.project(seam)),
            EdgeCurve::Line
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => None,
        };
        let mut edge = Edge::new(v, v, curve);
        if let Some(start) = trim {
            edge.set_trim(Some((start, start + std::f64::consts::TAU)));
        }
        let e = topo.add_edge(edge);
        topo.add_wire(Wire::new(vec![OrientedEdge::new(e, forward)], true).unwrap())
    }

    #[test]
    fn closed_conics_follow_the_signed_interval_and_use_direction() {
        use remus_math::curves::Ellipse3D;

        let origin = Point3::new(3.0, -5.0, 7.0);
        let z = Vec3::new(0.0, 0.0, 1.0);
        let x = Vec3::new(1.0, 0.0, 0.0);
        for (curve, a, b) in [
            (
                EdgeCurve::Circle(Circle3D::new_with_ref(origin, z, 2.0, x).unwrap()),
                2.0,
                2.0,
            ),
            (
                EdgeCurve::Ellipse(Ellipse3D::new_with_ref(origin, z, 3.0, 1.25, x).unwrap()),
                3.0,
                1.25,
            ),
        ] {
            for sign in [-1.0, 1.0] {
                for forward in [false, true] {
                    let mut topo = Topology::new();
                    let seam = topo.add_vertex(Vertex::new(origin + Vec3::new(0.0, b, 0.0), 1e-7));
                    let mut edge = Edge::new(seam, seam, curve.clone());
                    let start = std::f64::consts::FRAC_PI_2;
                    edge.set_trim(Some((start, start + sign * std::f64::consts::TAU)));
                    let edge = topo.add_edge(edge);
                    let wire = topo
                        .add_wire(Wire::new(vec![OrientedEdge::new(edge, forward)], true).unwrap());
                    let points = wire_polygon_curve_sampled(&topo, wire, 4, 1).unwrap();
                    let rightward = sign < 0.0 && forward || sign > 0.0 && !forward;
                    let expected = [
                        origin + Vec3::new(0.0, b, 0.0),
                        origin + Vec3::new(if rightward { a } else { -a }, 0.0, 0.0),
                        origin + Vec3::new(0.0, -b, 0.0),
                        origin + Vec3::new(if rightward { -a } else { a }, 0.0, 0.0),
                    ];
                    for (actual, expected) in points.iter().zip(expected) {
                        assert!(
                            (*actual - expected).length() < 1e-12,
                            "sign={sign}, forward={forward}: {actual:?} != {expected:?}"
                        );
                    }
                    topo.edge_mut(edge).unwrap().set_trim(None);
                    assert!(
                        wire_polygon(&topo, wire).is_err(),
                        "missing authority must refuse"
                    );
                    topo.edge_mut(edge)
                        .unwrap()
                        .set_trim(Some((start, f64::NAN)));
                    assert!(
                        wire_polygon(&topo, wire).is_err(),
                        "invalid authority must refuse"
                    );
                }
            }
        }
    }

    /// Closed circle, ellipse and NURBS edges sample to exactly the points
    /// they did when each edge's samples were collected first: forward and
    /// reversed, a rational rim seamed off its domain start, an unevenly
    /// weighted rim, and a closed edge after an open arc has already put
    /// points in the polygon.
    ///
    /// The non-finite-span fallback is not exercised: a validated knot
    /// vector reaches it only by overflowing `u1 - u0`, and
    /// `sample_edge_curve` then evaluates at `0 * inf`, which the curve's
    /// own debug assertion rejects. That branch is the same call either way.
    #[test]
    fn closed_edge_sampling_matches_collected_samples() {
        use remus_math::curves::Ellipse3D;
        use remus_math::nurbs::curve::NurbsCurve;

        let mut topo = Topology::new();
        let mut wires = Vec::new();
        let center = Point3::new(1.5, -2.0, 0.25);
        let normal = Vec3::new(0.3, -0.2, 1.0);
        let circle = Circle3D::new(center, normal, 2.5).unwrap();
        let ellipse = Ellipse3D::new(center, normal, 3.0, 1.25).unwrap();
        let rim = circle_to_nurbs(&circle, 0.0, std::f64::consts::TAU).unwrap();
        // The rim with one interior weight moved: still closed, no longer a
        // circle, and unevenly weighted.
        let mut weights = rim.weights().to_vec();
        weights[2] *= 1.7;
        let lopsided = NurbsCurve::new(
            rim.degree(),
            rim.knots().to_vec(),
            rim.control_points().to_vec(),
            weights,
        )
        .unwrap();
        for forward in [true, false] {
            wires.push(closed_edge_wire(
                &mut topo,
                EdgeCurve::Circle(circle.clone()),
                circle.evaluate(0.7),
                forward,
            ));
            wires.push(closed_edge_wire(
                &mut topo,
                EdgeCurve::Ellipse(ellipse.clone()),
                ellipse.evaluate(2.2),
                forward,
            ));
            wires.push(closed_edge_wire(
                &mut topo,
                EdgeCurve::NurbsCurve(rim.clone()),
                circle.evaluate(1.1),
                forward,
            ));
            wires.push(closed_edge_wire(
                &mut topo,
                EdgeCurve::NurbsCurve(lopsided.clone()),
                lopsided.evaluate(lopsided.knots()[0]),
                forward,
            ));
        }
        // An open quarter arc into a closed rim seamed at its end.
        let a = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
        let b = topo.add_vertex(Vertex::new(circle.evaluate(1.5), 1e-7));
        let mut arc = Edge::new(a, b, EdgeCurve::Circle(circle.clone()));
        arc.set_trim(Some((0.0, 1.5)));
        let arc = topo.add_edge(arc);
        let ref_ring =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0), 0.5).unwrap();
        let ring = Circle3D::new(
            circle.evaluate(1.5) - (ref_ring.evaluate(0.0) - ref_ring.center()),
            Vec3::new(0.0, 1.0, 0.0),
            0.5,
        )
        .unwrap();
        let mut ring = Edge::new(b, b, EdgeCurve::Circle(ring));
        ring.set_trim(Some((0.0, std::f64::consts::TAU)));
        let ring = topo.add_edge(ring);
        for forward in [true, false] {
            wires.push(
                topo.add_wire(
                    Wire::new(
                        vec![
                            OrientedEdge::new(arc, true),
                            OrientedEdge::new(ring, forward),
                        ],
                        true,
                    )
                    .unwrap(),
                ),
            );
        }

        for closed_samples in [0, 1, 2, 7, CLOSED_CURVE_SAMPLES, 128] {
            for open_samples in [1, OPEN_CURVE_SAMPLES] {
                for &wire in &wires {
                    let now = wire_polygon_curve_sampled(&topo, wire, closed_samples, open_samples)
                        .unwrap();
                    let before = legacy_wire_polygon_curve_sampled(
                        &topo,
                        wire,
                        closed_samples,
                        open_samples,
                    )
                    .unwrap();
                    assert_eq!(
                        bits(&now),
                        bits(&before),
                        "wire {wire:?} closed {closed_samples} open {open_samples}"
                    );
                }
            }
        }
    }

    /// [`face_aabb`] as it stood before the vertices were folded into the box
    /// without collecting them first, kept verbatim as the oracle.
    fn legacy_face_aabb(topo: &Topology, face_id: FaceId) -> Result<Aabb3, CheckError> {
        let face = topo.face(face_id)?;
        let wire = topo.wire(face.outer_wire())?;
        let mut points = Vec::new();
        for oe in wire.edges() {
            let edge = topo.edge(oe.edge())?;
            points.push(topo.vertex(edge.start())?.point());
            points.push(topo.vertex(edge.end())?.point());
        }
        let mut aabb = Aabb3::try_from_points(points.iter().copied())
            .ok_or_else(|| CheckError::ClassificationFailed("face has no vertices".into()))?;
        for oe in wire.edges() {
            let edge = topo.edge(oe.edge())?;
            expand_aabb_for_curve(
                &mut aabb,
                edge.curve(),
                topo.vertex(edge.start())?.point(),
                topo.vertex(edge.end())?.point(),
            );
        }
        expand_aabb_for_surface(&mut aabb, face.surface());
        Ok(aabb)
    }

    fn assert_face_aabb_matches_legacy(topo: &Topology, face: FaceId, what: &str) {
        assert_face_aabb_matches_legacy_with(topo, face, what, None);
    }

    /// As [`assert_face_aabb_matches_legacy`], the legacy box widened to
    /// `apex` for a cone face holding its apex, which no edge reaches.
    fn assert_face_aabb_matches_legacy_with(
        topo: &Topology,
        face: FaceId,
        what: &str,
        apex: Option<Point3>,
    ) {
        let legacy = legacy_face_aabb(topo, face).map(|mut aabb| {
            if let Some(apex) = apex {
                include_vertex(&mut aabb, apex);
            }
            aabb
        });
        match (face_aabb(topo, face), legacy) {
            (Ok(now), Ok(before)) => assert_eq!(
                bits(&[now.min, now.max]),
                bits(&[before.min, before.max]),
                "{what}"
            ),
            (now, before) => assert_eq!(format!("{now:?}"), format!("{before:?}"), "{what}"),
        }
    }

    /// A face on `surface` whose outer wire is the closed polygon `points`
    /// (repeats allowed) joined by lines.
    fn polygon_face(topo: &mut Topology, points: &[Point3], surface: FaceSurface) -> FaceId {
        let vertices: Vec<_> = points
            .iter()
            .map(|&p| topo.add_vertex(Vertex::new(p, 1e-7)))
            .collect();
        let edges = (0..vertices.len())
            .map(|i| {
                let e = topo.add_edge(Edge::new(
                    vertices[i],
                    vertices[(i + 1) % vertices.len()],
                    EdgeCurve::Line,
                ));
                OrientedEdge::new(e, true)
            })
            .collect();
        let wire = topo.add_wire(Wire::new(edges, true).unwrap());
        topo.add_face(remus_topology::face::Face::new(wire, vec![], surface))
    }

    /// The box comes out bit for bit as it did when the wire's vertices were
    /// collected first — on every surface kind, with signed zeros, repeated
    /// points and a NaN coordinate — and so does the error for a dangling
    /// edge or vertex, on the first edge or a later one.
    #[test]
    #[allow(clippy::too_many_lines)]
    fn face_aabb_matches_collected_vertices() {
        use remus_math::surfaces::{
            ConicalSurface, CylindricalSurface, SphericalSurface, ToroidalSurface,
        };
        use remus_topology::test_utils::make_unit_cube_manifold;

        let mut topo = Topology::new();
        let cube = make_unit_cube_manifold(&mut topo);
        let mut faces: Vec<(FaceId, String)> = remus_topology::explorer::solid_faces(&topo, cube)
            .unwrap()
            .into_iter()
            .map(|f| (f, "cube face".to_owned()))
            .collect();

        let z = Vec3::new(0.0, 0.0, 1.0);
        let origin = Point3::new(0.0, 0.0, 0.0);
        let cylinder = CylindricalSurface::new(origin, z, 2.0).unwrap();
        let cone = ConicalSurface::new(origin, z, 0.4).unwrap();
        let sphere = SphericalSurface::new(origin, 3.0).unwrap();
        let torus = ToroidalSurface::new(origin, 5.0, 1.5).unwrap();
        let nurbs = remus_geometry::convert::surface_to_nurbs::torus_to_nurbs(&torus).unwrap();

        // Closed circle rims: one vertex, start == end.
        for (surface, rim, what) in [
            (
                FaceSurface::Cylinder(cylinder),
                Circle3D::new(Point3::new(0.0, 0.0, 1.0), z, 2.0).unwrap(),
                "cylinder rim",
            ),
            (
                FaceSurface::Cone(cone),
                Circle3D::new(Point3::new(0.0, 0.0, 2.0), z, 2.0 * 0.4_f64.tan()).unwrap(),
                "cone rim",
            ),
            (
                FaceSurface::Torus(torus),
                Circle3D::new(origin, z, 6.5).unwrap(),
                "torus rim",
            ),
            (
                FaceSurface::Nurbs(nurbs),
                Circle3D::new(origin, z, 3.5).unwrap(),
                "NURBS rim",
            ),
        ] {
            let v = topo.add_vertex(Vertex::new(rim.evaluate(0.3), 1e-7));
            let e = topo.add_edge(Edge::new(v, v, EdgeCurve::Circle(rim)));
            let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(e, true)], true).unwrap());
            let face = topo.add_face(remus_topology::face::Face::new(wire, vec![], surface));
            faces.push((face, what.to_owned()));
        }

        // A 32-gon on the sphere's equator: 64 points through the fold.
        #[allow(clippy::cast_precision_loss)]
        let equator: Vec<Point3> = (0..32)
            .map(|k| {
                let t = std::f64::consts::TAU * k as f64 / 32.0;
                Point3::new(3.0 * t.cos(), 3.0 * t.sin(), 0.0)
            })
            .collect();
        faces.push((
            polygon_face(&mut topo, &equator, FaceSurface::Sphere(sphere)),
            "sphere 32-gon".to_owned(),
        ));

        // Signed zeros, repeated points and a NaN: the strict comparisons
        // keep the first of equal values and never take a NaN.
        let plane = || FaceSurface::Plane { normal: z, d: 0.0 };
        for (points, what) in [
            (
                vec![
                    Point3::new(-0.0, 0.0, -0.0),
                    Point3::new(0.0, -0.0, 0.0),
                    Point3::new(1.0, -0.0, 0.0),
                    Point3::new(1.0, -0.0, 0.0),
                    Point3::new(0.0, 1.0, -0.0),
                ],
                "signed zeros",
            ),
            (
                vec![
                    Point3::new(0.0, 0.0, 0.0),
                    Point3::new(f64::NAN, 2.0, 0.0),
                    Point3::new(-1.0, f64::NAN, 0.0),
                    Point3::new(2.0, 1.0, f64::NAN),
                ],
                "NaN coordinates",
            ),
            (
                vec![
                    Point3::new(f64::NAN, f64::NAN, f64::NAN),
                    Point3::new(1.0, 1.0, 0.0),
                    Point3::new(-1.0, 1.0, 0.0),
                ],
                "NaN first",
            ),
        ] {
            faces.push((polygon_face(&mut topo, &points, plane()), what.to_owned()));
        }

        // Handles this topology does not hold, minted by a larger one.
        let mut other = Topology::new();
        for _ in 0..64 {
            other.add_vertex(Vertex::new(origin, 1e-7));
        }
        let foreign_vertex = other.add_vertex(Vertex::new(origin, 1e-7));
        let mut foreign_edge = None;
        for _ in 0..64 {
            foreign_edge =
                Some(other.add_edge(Edge::new(foreign_vertex, foreign_vertex, EdgeCurve::Line)));
        }
        let foreign_edge = foreign_edge.unwrap();
        let mut p = |x: f64, y: f64| topo.add_vertex(Vertex::new(Point3::new(x, y, 0.0), 1e-7));
        let (a, b, c) = (p(0.0, 0.0), p(1.0, 0.0), p(0.0, 1.0));
        let line = |topo: &mut Topology, s, e| topo.add_edge(Edge::new(s, e, EdgeCurve::Line));
        let (ab, bc, ca) = (
            line(&mut topo, a, b),
            line(&mut topo, b, c),
            line(&mut topo, c, a),
        );
        let dangling_start = line(&mut topo, foreign_vertex, b);
        let dangling_end = line(&mut topo, b, foreign_vertex);
        for (edges, what) in [
            (vec![foreign_edge, bc, ca], "dangling first edge"),
            (vec![ab, bc, foreign_edge], "dangling last edge"),
            (vec![dangling_start, bc, ca], "dangling start vertex"),
            (
                vec![ab, dangling_end, ca],
                "dangling end vertex on a later edge",
            ),
            (
                vec![ab, bc, dangling_start],
                "dangling start vertex on the last edge",
            ),
        ] {
            let wire = topo.add_wire(
                Wire::new(
                    edges
                        .into_iter()
                        .map(|e| OrientedEdge::new(e, true))
                        .collect(),
                    true,
                )
                .unwrap(),
            );
            let face = topo.add_face(remus_topology::face::Face::new(wire, vec![], plane()));
            // The face and its wire resolve: the error is the edge walk's.
            assert!(topo.wire(topo.face(face).unwrap().outer_wire()).is_ok());
            assert!(face_aabb(&topo, face).is_err(), "{what}");
            faces.push((face, what.to_owned()));
        }

        for (face, what) in &faces {
            // The cone face bounded by one closed rim, no seam, holds the
            // apex (at the origin) two units below its rim; every other
            // face keeps its legacy box.
            let apex = (what == "cone rim").then_some(origin);
            assert_eq!(
                cone_face_may_hold_apex(&topo, *face).ok(),
                Some(apex.is_some()),
                "{what}"
            );
            assert_face_aabb_matches_legacy_with(&topo, *face, what, apex);
        }
    }

    /// A cone face whose straight-edged outer wire winds once round the axis
    /// holds the apex, which no edge reaches: its box reaches the apex. The
    /// same wire as one side of the cone does not wind, and a wire with a
    /// vertex on the apex has it in its box already: both keep the box of
    /// their vertices.
    #[test]
    fn cone_face_box_holds_an_unreached_apex() {
        use remus_math::surfaces::ConicalSurface;
        let mut topo = Topology::new();
        let apex = Point3::new(1.0, -2.0, 3.0);
        let z = Vec3::new(0.0, 0.0, 1.0);
        let cone = ConicalSurface::new(apex, z, 0.4).unwrap();
        let rim = |t: f64| {
            let r = 2.0 * 0.4_f64.tan();
            Point3::new(
                apex.x() + r * t.cos(),
                apex.y() + r * t.sin(),
                apex.z() + 2.0,
            )
        };
        #[allow(clippy::cast_precision_loss)]
        let around: Vec<Point3> = (0..12)
            .map(|k| rim(std::f64::consts::TAU * k as f64 / 12.0))
            .collect();
        let side = vec![rim(0.0), rim(0.5), rim(1.0)];
        let pointed = vec![apex, rim(0.0), rim(0.5)];
        for (points, holds) in [(around, true), (side, false), (pointed, false)] {
            let face = polygon_face(&mut topo, &points, FaceSurface::Cone(cone.clone()));
            assert_eq!(cone_face_may_hold_apex(&topo, face).unwrap(), holds);
            let aabb = face_aabb(&topo, face).unwrap();
            let base = legacy_face_aabb(&topo, face).unwrap();
            assert_eq!(
                aabb.min.z().to_bits(),
                if holds { apex.z() } else { base.min.z() }.to_bits()
            );
            assert_eq!(bits(&[aabb.max]), bits(&[base.max]));
            assert!(aabb.contains_point(apex) == (holds || points.contains(&apex)));
        }
    }

    /// A cone face bounded by `curve` (trimmed to `trim`) and straight
    /// edges from the curve's end through `corners` back to its start.
    fn conic_and_lines_face(
        topo: &mut Topology,
        cone: &remus_math::surfaces::ConicalSurface,
        curve: EdgeCurve,
        trim: (f64, f64),
        corners: &[Point3],
    ) -> FaceId {
        let ends = [
            curve.evaluate_with_endpoints(
                trim.0,
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(0.0, 0.0, 0.0),
            ),
            curve.evaluate_with_endpoints(
                trim.1,
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(0.0, 0.0, 0.0),
            ),
        ];
        let mut vertices = vec![
            topo.add_vertex(Vertex::new(ends[0], 1e-7)),
            topo.add_vertex(Vertex::new(ends[1], 1e-7)),
        ];
        vertices.extend(
            corners
                .iter()
                .map(|&p| topo.add_vertex(Vertex::new(p, 1e-7))),
        );
        let mut first = Edge::new(vertices[0], vertices[1], curve);
        first.set_trim(Some(trim));
        let mut edges = vec![OrientedEdge::new(topo.add_edge(first), true)];
        for i in 1..vertices.len() {
            let next = vertices[(i + 1) % vertices.len()];
            let e = topo.add_edge(Edge::new(vertices[i], next, EdgeCurve::Line));
            edges.push(OrientedEdge::new(e, true));
        }
        let wire = topo.add_wire(Wire::new(edges, true).unwrap());
        topo.add_face(remus_topology::face::Face::new(
            wire,
            vec![],
            FaceSurface::Cone(cone.clone()),
        ))
    }

    /// Whether the sampled chords of the face's first (curved) edge pass the
    /// apex closer than their own length: what the conic certificate
    /// replaced, which read such a face as one that may hold the apex.
    fn chord_passes_apex_within_its_length(
        topo: &Topology,
        face: FaceId,
        cone: &remus_math::surfaces::ConicalSurface,
    ) -> bool {
        let wire = topo.face(face).unwrap().outer_wire();
        let (points, junctions) = wire_polygon_curve_sampled_with_junctions(
            topo,
            wire,
            CLOSED_CURVE_SAMPLES,
            OPEN_CURVE_SAMPLES,
            &[],
        )
        .unwrap();
        let flat = |p: Point3| {
            let d = p - cone.apex();
            (d.dot(cone.x_axis()), d.dot(cone.y_axis()))
        };
        (0..junctions[1]).any(|i| {
            let (a, b) = (flat(points[i]), flat(points[i + 1]));
            segment_apex_gap(a, b) <= (b.0 - a.0).hypot(b.1 - a.1)
        })
    }

    /// Conic edges passing close by the apex are followed between their
    /// samples, not read by their chords. A frustum's side cut by a plane
    /// parallel to the axis a small distance `d` from it (a hyperbola seen
    /// along the axis as the line `x = d`) and a cut parallel to a ruling
    /// near the apex (a parabola) hold no apex, though their chords pass it
    /// closer than their lengths; closed on the apex's side they do.
    #[test]
    fn cone_face_conic_passing_the_apex_is_followed_between_samples() {
        use remus_math::curves::{Ellipse3D, Hyperbola3D, Parabola3D};
        use remus_math::surfaces::ConicalSurface;
        let (x, y, z) = (
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        );
        let origin = Point3::new(0.0, 0.0, 0.0);
        let alpha = 0.4_f64;
        let k = alpha.tan();
        let cone = ConicalSurface::new(origin, z, alpha).unwrap();
        let mut topo = Topology::new();
        // The cone's radius at the top of the cut, `R`.
        let top = 5.0;
        let radius = k * top;
        // The middle chords are `d sinh Δt` long, `Δt` the sampling step:
        // they pass the apex within their length once the cut is so close
        // that the step reaches about one.
        for (d, chord_flags) in [(radius / 20.0, false), (radius * 1e-7, true)] {
            // The section of `x = d`: `(d, −d sinh t, (d / k) cosh t)`.
            let hyperbola =
                Hyperbola3D::with_axes(Point3::new(d, 0.0, 0.0), x, z, d / k, d).unwrap();
            let reach = (radius / d).acosh();
            let end = |t: f64| hyperbola.evaluate(t);
            // Closed through the top, on the side away from the apex
            // (`x > d`), and through the bottom, on the apex's side.
            for (corners, holds) in [
                (
                    vec![end(reach) + x * radius, end(-reach) + x * radius],
                    false,
                ),
                (
                    vec![
                        end(reach) - x * (2.0 * radius),
                        end(-reach) - x * (2.0 * radius),
                    ],
                    true,
                ),
            ] {
                let face = conic_and_lines_face(
                    &mut topo,
                    &cone,
                    EdgeCurve::Hyperbola(hyperbola.clone()),
                    (-reach, reach),
                    &corners,
                );
                assert_eq!(
                    chord_passes_apex_within_its_length(&topo, face, &cone),
                    chord_flags,
                    "d {d}"
                );
                assert_eq!(
                    cone_face_may_hold_apex(&topo, face).unwrap(),
                    holds,
                    "hyperbola at d {d}, closed on the {} side",
                    if holds { "apex's" } else { "far" }
                );
                if holds {
                    assert!(face_aabb(&topo, face).unwrap().contains_point(origin));
                }
            }
        }
        // A plane parallel to the ruling `(sin a, 0, cos a)` through the
        // cone's point `vz (−tan a, 0, 1)`: the parabola with vertex there,
        // opening along the ruling, focal length `sin² a · vz / cos a`.
        let (sin_a, cos_a) = alpha.sin_cos();
        for vz in [0.05, 0.01] {
            let vertex = Point3::new(-k * vz, 0.0, vz);
            let focal = sin_a * sin_a * vz / cos_a;
            let parabola =
                Parabola3D::with_axes(vertex, Vec3::new(sin_a, 0.0, cos_a), y, focal).unwrap();
            let reach = 2.0;
            let (lo, hi) = (parabola.evaluate(-reach), parabola.evaluate(reach));
            // Round the vertex's far side: the apex lies inside the
            // parabola's bend, off the face.
            let behind = vertex - x * 1.0;
            let face = conic_and_lines_face(
                &mut topo,
                &cone,
                EdgeCurve::Parabola(parabola.clone()),
                (-reach, reach),
                &[
                    Point3::new(behind.x(), hi.y(), hi.z()),
                    Point3::new(behind.x(), lo.y(), lo.z()),
                ],
            );
            assert!(
                chord_passes_apex_within_its_length(&topo, face, &cone),
                "vz {vz}"
            );
            assert!(!cone_face_may_hold_apex(&topo, face).unwrap(), "vz {vz}");
            // Closed straight across the bend, the face holds it.
            let face = conic_and_lines_face(
                &mut topo,
                &cone,
                EdgeCurve::Parabola(parabola),
                (-reach, reach),
                &[],
            );
            assert!(cone_face_may_hold_apex(&topo, face).unwrap(), "vz {vz}");
        }
        // An oblique section round the apex, one closed ellipse: a cap.
        let ellipse = Ellipse3D::new(
            Point3::new(0.3, 0.0, 2.0),
            Vec3::new(0.2, 0.0, 1.0),
            1.2,
            0.9,
        )
        .unwrap();
        let seam = topo.add_vertex(Vertex::new(ellipse.evaluate(0.0), 1e-7));
        let mut rim = Edge::new(seam, seam, EdgeCurve::Ellipse(ellipse));
        rim.set_trim(Some((0.0, std::f64::consts::TAU)));
        let rim = topo.add_edge(rim);
        let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(rim, true)], true).unwrap());
        let cap = topo.add_face(remus_topology::face::Face::new(
            wire,
            vec![],
            FaceSurface::Cone(cone),
        ));
        assert!(cone_face_may_hold_apex(&topo, cap).unwrap());
        assert!(face_aabb(&topo, cap).unwrap().contains_point(origin));
    }

    /// Lines mixed with every curved kind, at every wire position: the curve
    /// pass skipping the lines leaves the box bit for bit as before, still
    /// widens it for the curves after them, and a dangling entity on a later
    /// line (or on a curved edge after lines) errors exactly as before.
    #[test]
    #[allow(clippy::too_many_lines)]
    fn face_aabb_mixed_line_and_curved_edges_matches_legacy() {
        use remus_math::curves::{Ellipse3D, Hyperbola3D, Parabola3D};
        use remus_math::surfaces::CylindricalSurface;
        use remus_topology::edge::EdgeId;

        let mut topo = Topology::new();
        let z = Vec3::new(0.0, 0.0, 1.0);
        let origin = Point3::new(0.0, 0.0, 0.0);
        let plane = || FaceSurface::Plane { normal: z, d: 0.0 };
        let vertex = |topo: &mut Topology, p: Point3| topo.add_vertex(Vertex::new(p, 1e-7));
        let face_of = |topo: &mut Topology, edges: &[(EdgeId, bool)], surface: FaceSurface| {
            let edges = edges
                .iter()
                .map(|&(e, forward)| OrientedEdge::new(e, forward))
                .collect();
            let wire = topo.add_wire(Wire::new(edges, true).unwrap());
            topo.add_face(remus_topology::face::Face::new(wire, vec![], surface))
        };
        let mut faces: Vec<(FaceId, String)> = Vec::new();

        // Half disc: a diameter and the arc over it, in both orders and
        // orientations. The circle's extent reaches past both vertices in
        // y, so the box spans it only if the arc was expanded.
        let rim = Circle3D::new(origin, z, 2.0).unwrap();
        let a = vertex(&mut topo, rim.evaluate(std::f64::consts::PI));
        let b = vertex(&mut topo, rim.evaluate(0.0));
        let diameter = topo.add_edge(Edge::new(a, b, EdgeCurve::Line));
        let arc = topo.add_edge(Edge::new(b, a, EdgeCurve::Circle(rim.clone())));
        for (edges, what) in [
            ([(diameter, true), (arc, true)], "line then arc"),
            ([(arc, true), (diameter, true)], "arc then line"),
            ([(arc, false), (diameter, false)], "reversed arc then line"),
        ] {
            let face = face_of(&mut topo, &edges, plane());
            let aabb = face_aabb(&topo, face).unwrap();
            assert!(
                aabb.min.y() < -1.9 && aabb.max.y() > 1.9,
                "{what}: {aabb:?}"
            );
            faces.push((face, what.to_owned()));
        }

        // A chain of every curve kind joined by lines. Every rotation puts
        // the lines first, last and between curves; the hyperbola and
        // parabola read their vertices in the curve pass.
        let parabola = Parabola3D::with_axes(
            Point3::new(0.0, -6.0, 0.0),
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            0.5,
        )
        .unwrap();
        let hyperbola = Hyperbola3D::new(Point3::new(8.0, 0.0, 0.0), z, 1.0, 0.75).unwrap();
        let ellipse = Ellipse3D::new(Point3::new(0.0, 7.0, 0.0), z, 3.0, 1.25).unwrap();
        let nurbs_arc = circle_to_nurbs(
            &Circle3D::new(Point3::new(-7.0, 0.0, 0.0), z, 1.5).unwrap(),
            0.3,
            2.5,
        )
        .unwrap();
        let (t0, t1) = nurbs_arc.domain();
        let (n0, n1) = (nurbs_arc.evaluate(t0), nurbs_arc.evaluate(t1));
        let v0 = vertex(&mut topo, Point3::new(-3.0, -3.0, 0.0));
        let p0 = vertex(&mut topo, parabola.evaluate(-1.0));
        let p1 = vertex(&mut topo, parabola.evaluate(1.5));
        let h0 = vertex(&mut topo, hyperbola.evaluate(-0.5));
        let h1 = vertex(&mut topo, hyperbola.evaluate(0.8));
        let e0 = vertex(&mut topo, ellipse.evaluate(0.2));
        let e1 = vertex(&mut topo, ellipse.evaluate(2.0));
        let n0 = vertex(&mut topo, n0);
        let n1 = vertex(&mut topo, n1);
        let mut edge = |s, e, curve| (topo.add_edge(Edge::new(s, e, curve)), true);
        let chain = [
            edge(v0, p0, EdgeCurve::Line),
            edge(p0, p1, EdgeCurve::Parabola(parabola)),
            edge(p1, h0, EdgeCurve::Line),
            edge(h0, h1, EdgeCurve::Hyperbola(hyperbola)),
            edge(h1, e0, EdgeCurve::Line),
            edge(e0, e1, EdgeCurve::Ellipse(ellipse)),
            edge(e1, n0, EdgeCurve::Line),
            edge(n0, n1, EdgeCurve::NurbsCurve(nurbs_arc)),
            edge(n1, v0, EdgeCurve::Line),
        ];
        for k in 0..chain.len() {
            let mut rotated = chain;
            rotated.rotate_left(k);
            let face = face_of(&mut topo, &rotated, plane());
            faces.push((face, format!("conic chain rotated by {k}")));
        }
        let reversed: Vec<_> = chain.iter().rev().map(|&(e, _)| (e, false)).collect();
        faces.push((
            face_of(&mut topo, &reversed, plane()),
            "reversed chain".to_owned(),
        ));
        let curves_only: Vec<_> = chain.iter().copied().skip(1).step_by(2).collect();
        faces.push((
            face_of(&mut topo, &curves_only, plane()),
            "curves without lines".to_owned(),
        ));
        let cylinder = CylindricalSurface::new(origin, z, 9.0).unwrap();
        faces.push((
            face_of(&mut topo, &chain, FaceSurface::Cylinder(cylinder)),
            "conic chain on a cylinder".to_owned(),
        ));
        // Each curved edge closed by one line: its expansion alone carries
        // the box past its two vertices, so skipping that kind would show.
        for &(curved, _) in chain.iter().skip(1).step_by(2) {
            let (s, e) = {
                let edge = topo.edge(curved).unwrap();
                (edge.start(), edge.end())
            };
            let closing = topo.add_edge(Edge::new(e, s, EdgeCurve::Line));
            let face = face_of(&mut topo, &[(closing, true), (curved, true)], plane());
            let ends = [
                topo.vertex(s).unwrap().point(),
                topo.vertex(e).unwrap().point(),
            ];
            let ends = Aabb3::try_from_points(ends).unwrap();
            let aabb = face_aabb(&topo, face).unwrap();
            let what = format!("line closing {curved:?}");
            assert_ne!(
                bits(&[aabb.min, aabb.max]),
                bits(&[ends.min, ends.max]),
                "{what}"
            );
            faces.push((face, what));
        }

        // A zero-length line, a NaN and signed zeros on line endpoints
        // shared with curved edges.
        let pinch = topo.add_edge(Edge::new(a, a, EdgeCurve::Line));
        let nan = vertex(&mut topo, Point3::new(f64::NAN, 1.0, -0.0));
        let to_nan = topo.add_edge(Edge::new(b, nan, EdgeCurve::Line));
        let from_nan = topo.add_edge(Edge::new(nan, a, EdgeCurve::Circle(rim.clone())));
        let neg = vertex(&mut topo, Point3::new(-0.0, 0.0, -0.0));
        let pos = vertex(&mut topo, Point3::new(0.0, -0.0, 0.0));
        let zero_line = topo.add_edge(Edge::new(neg, pos, EdgeCurve::Line));
        let zero_line_back = topo.add_edge(Edge::new(pos, neg, EdgeCurve::Line));
        let zero_arc = topo.add_edge(Edge::new(
            pos,
            neg,
            EdgeCurve::Ellipse(Ellipse3D::new(Point3::new(0.0, 1.25, 0.0), z, 3.0, 1.25).unwrap()),
        ));
        for (edges, what) in [
            (
                vec![(pinch, true), (diameter, true), (arc, true)],
                "zero-length line",
            ),
            (
                vec![(diameter, true), (to_nan, true), (from_nan, true)],
                "NaN between a line and an arc",
            ),
            // Lone lines: no later point restores a zero the box took.
            (vec![(zero_line, true)], "lone line from -0 to +0"),
            (vec![(zero_line_back, true)], "lone line from +0 to -0"),
            (
                vec![(zero_line, true), (zero_arc, true)],
                "signed zeros on a line and an arc",
            ),
            (
                vec![(zero_arc, false), (zero_line, false)],
                "signed zeros on an arc and a line",
            ),
        ] {
            faces.push((face_of(&mut topo, &edges, plane()), what.to_owned()));
        }

        // Handles this topology does not hold, minted by a larger one.
        let mut other = Topology::new();
        for _ in 0..1000 {
            other.add_vertex(Vertex::new(origin, 1e-7));
        }
        let foreign_vertex = other.add_vertex(Vertex::new(origin, 1e-7));
        for _ in 0..1000 {
            other.add_edge(Edge::new(foreign_vertex, foreign_vertex, EdgeCurve::Line));
        }
        let foreign_edge =
            other.add_edge(Edge::new(foreign_vertex, foreign_vertex, EdgeCurve::Line));
        assert!(topo.vertex(foreign_vertex).is_err() && topo.edge(foreign_edge).is_err());
        let dangling_line_end = topo.add_edge(Edge::new(b, foreign_vertex, EdgeCurve::Line));
        let dangling_line_start = topo.add_edge(Edge::new(foreign_vertex, a, EdgeCurve::Line));
        let dangling_arc_end = topo.add_edge(Edge::new(b, foreign_vertex, EdgeCurve::Circle(rim)));
        let dangling_after_parabola = topo.add_edge(Edge::new(p1, foreign_vertex, EdgeCurve::Line));
        let parabola_edge = chain[1].0;
        for (edges, what) in [
            (
                vec![(arc, true), (dangling_line_end, true)],
                "dangling end vertex on a line after an arc",
            ),
            (
                vec![(diameter, true), (arc, true), (dangling_line_start, true)],
                "dangling start vertex on the last line",
            ),
            (
                vec![(arc, true), (foreign_edge, true), (diameter, true)],
                "dangling edge between an arc and a line",
            ),
            (
                vec![(diameter, true), (dangling_arc_end, true)],
                "dangling end vertex on an arc after a line",
            ),
            (
                vec![(parabola_edge, true), (dangling_after_parabola, true)],
                "dangling line after a parabola",
            ),
            (
                vec![(dangling_line_start, true), (arc, true)],
                "dangling start vertex on the first line",
            ),
        ] {
            let face = face_of(&mut topo, &edges, plane());
            assert!(face_aabb(&topo, face).is_err(), "{what}");
            faces.push((face, what.to_owned()));
        }

        for (face, what) in &faces {
            assert_face_aabb_matches_legacy(&topo, *face, what);
        }
    }

    /// A shallow side pocket's rim on a cylinder wall: a plane 1e-3 rad off
    /// the axis cuts the unit cylinder in an ellipse of semi-major 1000
    /// centred 900 up the axis. The hole's arc runs only from z = 1.5 to
    /// 2.5, so the face's box keeps the wall's axial extent [0, 4]; it used
    /// to take the whole ellipse and read [-100.9, 1900.9]. The box still
    /// holds every point of the arc.
    #[test]
    fn face_aabb_bounds_an_inner_ellipse_arc_by_its_window() {
        use remus_math::curves::Ellipse3D;
        use remus_math::surfaces::CylindricalSurface;
        use std::f64::consts::TAU;

        let mut topo = Topology::new();
        let z_axis = Vec3::new(0.0, 0.0, 1.0);
        let height = 4.0;
        let circle_at = |z: f64| {
            Circle3D::new_with_ref(
                Point3::new(0.0, 0.0, z),
                z_axis,
                1.0,
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap()
        };
        let bottom_v = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        let top_v = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, height), 1e-7));
        let mut bottom = Edge::new(bottom_v, bottom_v, EdgeCurve::Circle(circle_at(0.0)));
        bottom.set_trim(Some((0.0, TAU)));
        let mut top = Edge::new(top_v, top_v, EdgeCurve::Circle(circle_at(height)));
        top.set_trim(Some((0.0, TAU)));
        let bottom = topo.add_edge(bottom);
        let top = topo.add_edge(top);
        let seam = topo.add_edge(Edge::new(bottom_v, top_v, EdgeCurve::Line));
        let outer = topo.add_wire(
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

        // The section plane cos(e)·x + sin(e)·z = 0.9 meets the axis at
        // z = 0.9 / sin(e); its ellipse has semi-minor 1 (along y) and
        // semi-major 1 / sin(e) along the axis's projection on the plane.
        let e = 1e-3_f64;
        let normal = Vec3::new(e.cos(), 0.0, e.sin());
        let center = Point3::new(0.0, 0.0, 0.9 / e.sin());
        let major = Vec3::new(-e.sin(), 0.0, e.cos());
        let ellipse = Ellipse3D::new_with_ref(center, normal, 1.0 / e.sin(), 1.0, major).unwrap();
        let (a, u_z) = (ellipse.semi_major(), ellipse.u_axis().z());
        let t_at = |z: f64| ((z - center.z()) / (a * u_z)).acos();
        let (t0, t1) = (t_at(2.5), t_at(1.5));
        assert!(t0 < t1);
        let p0 = ellipse.evaluate(t0);
        let p1 = ellipse.evaluate(t1);
        for p in [p0, p1] {
            assert!((p.x().hypot(p.y()) - 1.0).abs() < 1e-9, "{p:?} on the wall");
        }
        let v0 = topo.add_vertex(Vertex::new(p0, 1e-7));
        let v1 = topo.add_vertex(Vertex::new(p1, 1e-7));
        let mut arc = Edge::new(v0, v1, EdgeCurve::Ellipse(ellipse.clone()));
        arc.set_trim(Some((t0, t1)));
        let arc = topo.add_edge(arc);
        let chord = topo.add_edge(Edge::new(v1, v0, EdgeCurve::Line));
        let hole = topo.add_wire(
            Wire::new(
                vec![OrientedEdge::new(arc, true), OrientedEdge::new(chord, true)],
                true,
            )
            .unwrap(),
        );
        let surface = FaceSurface::Cylinder(
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), z_axis, 1.0).unwrap(),
        );
        let face = topo.add_face(remus_topology::face::Face::new(outer, vec![hole], surface));

        let aabb = face_aabb(&topo, face).unwrap();
        assert!(
            aabb.min.z() >= -1e-9 && aabb.max.z() <= height + 1e-9,
            "axial extent [{}, {}]",
            aabb.min.z(),
            aabb.max.z()
        );
        for i in 0..=10_000 {
            let t = (t1 - t0).mul_add(f64::from(i) / 10_000.0, t0);
            let p = ellipse.evaluate(t);
            assert!(
                aabb.expanded(1e-9).contains_point(p),
                "arc point {p:?} at t = {t} escapes {aabb:?}"
            );
        }
    }

    /// Review of #2114, round 3, finding 5: an inner ellipse arc trimmed to
    /// `[1e15 + 6.625, 1e15 + 10.625]` on `P(t) = (cos t, sin t, 2 + cos t)`.
    /// The parameter's spacing there is an eighth of a radian, so the
    /// periodic copy of the extreme angle rounded to a neighbour and the box
    /// stopped at z = 2.99667 while the arc reaches 2.99906. Far from zero
    /// the whole ellipse bounds the arc instead; every point the edge can
    /// evaluate lies in the box. (The wall stops at z = 2.5, below the arc's
    /// peak, so only the arc's own bound can reach it.)
    #[test]
    fn face_aabb_bounds_an_inner_ellipse_arc_at_a_huge_parameter() {
        use remus_math::curves::Ellipse3D;
        use remus_math::surfaces::CylindricalSurface;
        use std::f64::consts::{SQRT_2, TAU};

        let mut topo = Topology::new();
        let z_axis = Vec3::new(0.0, 0.0, 1.0);
        let height = 2.5;
        let circle_at = |z: f64| {
            Circle3D::new_with_ref(
                Point3::new(0.0, 0.0, z),
                z_axis,
                1.0,
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap()
        };
        let bottom_v = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        let top_v = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, height), 1e-7));
        let mut bottom = Edge::new(bottom_v, bottom_v, EdgeCurve::Circle(circle_at(0.0)));
        bottom.set_trim(Some((0.0, TAU)));
        let mut top = Edge::new(top_v, top_v, EdgeCurve::Circle(circle_at(height)));
        top.set_trim(Some((0.0, TAU)));
        let bottom = topo.add_edge(bottom);
        let top = topo.add_edge(top);
        let seam = topo.add_edge(Edge::new(bottom_v, top_v, EdgeCurve::Line));
        let outer = topo.add_wire(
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

        let major = Vec3::new(1.0, 0.0, 1.0).normalize().unwrap();
        let normal = major.cross(Vec3::new(0.0, 1.0, 0.0));
        let ellipse =
            Ellipse3D::new_with_ref(Point3::new(0.0, 0.0, 2.0), normal, SQRT_2, 1.0, major)
                .unwrap();
        let (t0, t1) = (1e15 + 6.625, 1e15 + 10.625);
        let p0 = ellipse.evaluate(t0);
        let p1 = ellipse.evaluate(t1);
        let v0 = topo.add_vertex(Vertex::new(p0, 1e-7));
        let v1 = topo.add_vertex(Vertex::new(p1, 1e-7));
        let mut arc = Edge::new(v0, v1, EdgeCurve::Ellipse(ellipse.clone()));
        arc.set_trim(Some((t0, t1)));
        let arc = topo.add_edge(arc);
        let chord = topo.add_edge(Edge::new(v1, v0, EdgeCurve::Line));
        let hole = topo.add_wire(
            Wire::new(
                vec![OrientedEdge::new(arc, true), OrientedEdge::new(chord, true)],
                true,
            )
            .unwrap(),
        );
        let surface = FaceSurface::Cylinder(
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), z_axis, 1.0).unwrap(),
        );
        let face = topo.add_face(remus_topology::face::Face::new(outer, vec![hole], surface));

        let aabb = face_aabb(&topo, face).unwrap();
        // Every parameter the edge can evaluate: the window's 33 neighbours.
        let mut t = t0;
        let mut highest = f64::NEG_INFINITY;
        for _ in 0..=32 {
            assert!(t <= t1);
            let p = ellipse.evaluate(t);
            highest = highest.max(p.z());
            assert!(
                aabb.expanded(1e-9).contains_point(p),
                "arc point {p:?} at t = {t} escapes {aabb:?}"
            );
            t = t.next_up();
        }
        assert!(highest > 2.999, "the window reaches its peak: {highest}");
    }
}
