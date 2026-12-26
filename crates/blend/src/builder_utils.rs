// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Shared utilities for fillet and chamfer builders.
//!
//! Functions used by both [`FilletBuilder`](crate::fillet_builder::FilletBuilder)
//! and [`ChamferBuilder`](crate::chamfer_builder::ChamferBuilder) for creating
//! blend faces and sampling contact curves.

use remus_math::compact_sort::CompactSort;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::traits::ParametricSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire, WireId};

use crate::BlendError;
use crate::stripe::Stripe;

/// Add a curved edge only after its stored parameter span has been certified
/// against both topological endpoints.
pub fn add_certified_curve_edge(
    topo: &mut Topology,
    start: VertexId,
    end: VertexId,
    curve: EdgeCurve,
    domain: (f64, f64),
) -> Result<EdgeId, BlendError> {
    let edge = certified_curve_edge(topo, start, end, curve, domain)?;
    Ok(topo.add_edge(edge))
}

/// Give the existing edge `edge` the curve `curve` over `domain`, certified
/// against its endpoints as [`add_certified_curve_edge`] certifies a new
/// one. Every face that uses the edge takes the new curve.
pub fn recurve_certified_edge(
    topo: &mut Topology,
    edge: EdgeId,
    curve: EdgeCurve,
    domain: (f64, f64),
) -> Result<(), BlendError> {
    let (start, end) = {
        let edge = topo.edge(edge)?;
        (edge.start(), edge.end())
    };
    let certified = certified_curve_edge(topo, start, end, curve, domain)?;
    *topo.edge_mut(edge)? = certified;
    Ok(())
}

/// The edge from `start` to `end` along `curve` over `domain`, once that
/// span is certified against both endpoints.
fn certified_curve_edge(
    topo: &Topology,
    start: VertexId,
    end: VertexId,
    curve: EdgeCurve,
    domain: (f64, f64),
) -> Result<Edge, BlendError> {
    if matches!(curve, EdgeCurve::Line) {
        return Err(BlendError::InvalidInput {
            reason: "a generated Line must use its endpoint-local domain".to_string(),
        });
    }
    let start_vertex = topo.vertex(start)?;
    let end_vertex = topo.vertex(end)?;
    let start_point = start_vertex.point();
    let end_point = end_vertex.point();
    let start_tolerance = start_vertex.tolerance();
    let end_tolerance = end_vertex.tolerance();
    for (label, tolerance) in [
        ("start vertex", start_tolerance),
        ("end vertex", end_tolerance),
    ] {
        if !tolerance.is_finite() || tolerance.is_sign_negative() {
            return Err(BlendError::InvalidInput {
                reason: format!("generated curved edge has invalid {label} tolerance {tolerance}"),
            });
        }
    }
    let tolerance = start_tolerance
        .max(end_tolerance)
        .max(remus_math::tolerance::Tolerance::new().linear);
    if !domain.0.is_finite()
        || !domain.1.is_finite()
        || domain.0.partial_cmp(&domain.1) == Some(std::cmp::Ordering::Equal)
    {
        return Err(BlendError::InvalidInput {
            reason: format!(
                "generated {} edge has invalid parameter span [{}, {}]",
                curve.type_tag(),
                domain.0,
                domain.1
            ),
        });
    }
    for (label, parameter, expected) in [
        ("start", domain.0, start_point),
        ("end", domain.1, end_point),
    ] {
        let residual =
            (curve.evaluate_with_endpoints(parameter, start_point, end_point) - expected).length();
        if !residual.is_finite() || residual > tolerance {
            return Err(BlendError::InvalidInput {
                reason: format!(
                    "generated {} edge {label} misses its vertex by {residual} (tolerance {tolerance})",
                    curve.type_tag()
                ),
            });
        }
    }
    let midpoint =
        curve.evaluate_with_endpoints(f64::midpoint(domain.0, domain.1), start_point, end_point);
    if midpoint.0.iter().any(|coordinate| !coordinate.is_finite()) {
        return Err(BlendError::InvalidInput {
            reason: format!(
                "generated {} edge has a non-finite interior point",
                curve.type_tag()
            ),
        });
    }

    let mut edge = Edge::with_tolerance(start, end, curve, Some(tolerance));
    edge.set_trim(Some(domain));
    edge.strict_domain()
        .map_err(|error| BlendError::InvalidInput {
            reason: format!("generated curved edge lacks parameter authority: {error}"),
        })?;
    Ok(edge)
}

fn generated_edge(
    topo: &mut Topology,
    start: VertexId,
    end: VertexId,
    curve: EdgeCurve,
    domain: Option<(f64, f64)>,
) -> Result<EdgeId, BlendError> {
    match (curve, domain) {
        (EdgeCurve::Line, None) => Ok(topo.add_edge(Edge::new(start, end, EdgeCurve::Line))),
        (curve, Some(domain)) => add_certified_curve_edge(topo, start, end, curve, domain),
        (curve, None) => Err(BlendError::InvalidInput {
            reason: format!(
                "generated {} edge is missing parameter authority",
                curve.type_tag()
            ),
        }),
    }
}

fn contact_geometry_matches(
    edge_curve: &EdgeCurve,
    edge_start: Point3,
    edge_end: Point3,
    want_curve: &NurbsCurve,
    tolerance: f64,
) -> bool {
    if matches!(edge_curve, EdgeCurve::Line) {
        let chord = edge_end - edge_start;
        let chord_len_sq = chord.dot(chord);
        if chord_len_sq <= f64::EPSILON {
            return want_curve
                .control_points()
                .iter()
                .all(|point| (*point - edge_start).length() <= tolerance);
        }

        return want_curve.control_points().iter().all(|point| {
            let offset = *point - edge_start;
            let parameter = offset.dot(chord) / chord_len_sq;
            let distance = (offset - chord * parameter).length();
            distance <= tolerance && parameter >= -tolerance && parameter <= 1.0 + tolerance
        });
    }

    let (t0, t1) = want_curve.domain();
    let want_mid = want_curve.evaluate((t0 + t1) * 0.5);
    let edge_mid = edge_curve.evaluate_with_endpoints(0.5, edge_start, edge_end);
    (edge_mid - want_mid).length() <= tolerance
}

/// Create a blend face from a stripe's surface and contact curves.
///
/// Builds a minimal quadrilateral wire from the four contact-curve endpoints
/// and associates the blend surface with it.
///
/// # Errors
///
/// Returns [`BlendError`] if wire or face construction fails.
/// [`create_blend_face`] that REUSES the trimmers' contact edges when they
/// span the same contacts. Minting fresh edges for curves the trimmed
/// neighbours already carry leaves two edge entities per contact — each used
/// by one face — opening the shell along every blend flank. A trimmer edge
/// is adopted (with its vertices) when its endpoints and geometry match the
/// stripe's contact curve within the weld band, in either orientation;
/// otherwise that side falls back to a fresh edge.
pub fn create_blend_face_with_contacts(
    topo: &mut Topology,
    stripe: &Stripe,
    contact1_edge: Option<remus_topology::edge::EdgeId>,
    contact2_edge: Option<remus_topology::edge::EdgeId>,
) -> Result<BlendFaceInfo, BlendError> {
    create_band_face(
        topo,
        stripe,
        contact1_edge,
        contact2_edge,
        CrossEnds::SectionArcs,
    )
}

/// [`create_blend_face_with_contacts`] for a chamfer band, whose two cross
/// edges are straight.
///
/// A chamfer band is ruled between its contact pair, so its end
/// cross-section is the straight ruling from one contact to the other. The
/// analytic chamfers record that section as a [`crate::section::CircSection`]
/// centred on the chord's midpoint, with half the chord as radius: the arc
/// reader would take the normal of a circle through those three collinear
/// points from rounding noise, and wherever the noise is not exactly zero it
/// built a semicircle in a plane of its choosing, off the band's plane, and
/// shared it with the end cap (the `modifier_ops` fuzz finding of Fuzz Smoke
/// run 47648369998: a box edge chamfered with a boss rim, the band's ends
/// half circles bulging 0.035 off a 0.05 chamfer).
///
/// # Errors
///
/// Returns [`BlendError`] if wire or face construction fails.
pub fn create_chamfer_face_with_contacts(
    topo: &mut Topology,
    stripe: &Stripe,
    contact1_edge: Option<remus_topology::edge::EdgeId>,
    contact2_edge: Option<remus_topology::edge::EdgeId>,
) -> Result<BlendFaceInfo, BlendError> {
    create_band_face(
        topo,
        stripe,
        contact1_edge,
        contact2_edge,
        CrossEnds::Rulings,
    )
}

/// The curve a band's two cross edges take.
#[derive(Clone, Copy, PartialEq, Eq)]
enum CrossEnds {
    /// The rolling ball's end section arcs, where the stripe records them.
    SectionArcs,
    /// Straight lines between the contacts (a chamfer's rulings).
    Rulings,
}

fn create_band_face(
    topo: &mut Topology,
    stripe: &Stripe,
    contact1_edge: Option<remus_topology::edge::EdgeId>,
    contact2_edge: Option<remus_topology::edge::EdgeId>,
    ends: CrossEnds,
) -> Result<BlendFaceInfo, BlendError> {
    const WELD: f64 = 1e-5;
    let (t0_1, t1_1) = stripe.contact1.domain();
    let (t0_2, t1_2) = stripe.contact2.domain();

    let p1_start = stripe.contact1.evaluate(t0_1);
    let p1_end = stripe.contact1.evaluate(t1_1);
    let p2_start = stripe.contact2.evaluate(t0_2);
    let p2_end = stripe.contact2.evaluate(t1_2);

    // Adopt a trimmer contact edge when its endpoints match `(want_s, want_e)`
    // in either orientation: returns (edge, forward, start_vid, end_vid) in
    // the WIRE traversal direction.
    let adopt = |topo: &Topology,
                 eid: Option<remus_topology::edge::EdgeId>,
                 want_s: Point3,
                 want_e: Point3,
                 want_curve: &NurbsCurve|
     -> Option<(remus_topology::edge::EdgeId, bool, VertexId, VertexId)> {
        let eid = eid?;
        let e = topo.edge(eid).ok()?;
        let (sv, ev) = (e.start(), e.end());
        let sp = topo.vertex(sv).ok()?.point();
        let ep = topo.vertex(ev).ok()?.point();
        if !contact_geometry_matches(e.curve(), sp, ep, want_curve, WELD) {
            return None;
        }
        if (sp - want_s).length() <= WELD && (ep - want_e).length() <= WELD {
            Some((eid, true, sv, ev))
        } else if (sp - want_e).length() <= WELD && (ep - want_s).length() <= WELD {
            Some((eid, false, ev, sv))
        } else {
            None
        }
    };
    let adopt1 = adopt(topo, contact1_edge, p1_start, p1_end, &stripe.contact1);
    // Contact 2 traverses end -> start in the quad below.
    let adopt2 = adopt(topo, contact2_edge, p2_end, p2_start, &stripe.contact2);

    // Create/reuse vertices (snapshot then allocate).
    let (v1s, v1e) = adopt1.map_or_else(
        || {
            (
                topo.add_vertex(Vertex::new(p1_start, 1e-7)),
                topo.add_vertex(Vertex::new(p1_end, 1e-7)),
            )
        },
        |(_, _, s, e)| (s, e),
    );
    let (v2e, v2s) = adopt2.map_or_else(
        || {
            (
                topo.add_vertex(Vertex::new(p2_end, 1e-7)),
                topo.add_vertex(Vertex::new(p2_start, 1e-7)),
            )
        },
        |(_, _, s, e)| (s, e),
    );

    // Build quad: p1_start -> p1_end -> p2_end -> p2_start -> p1_start.
    // Use actual contact curves for e0 and e2 (the longitudinal edges along
    // the spine direction). Cross edges e1 and e3 are straight lines connecting
    // the two contact curves at the spine endpoints.
    let (e0, e0_fwd) = if let Some((eid, fwd, _, _)) = adopt1 {
        (eid, fwd)
    } else {
        (
            add_certified_curve_edge(
                topo,
                v1s,
                v1e,
                EdgeCurve::NurbsCurve(stripe.contact1.clone()),
                (t0_1, t1_1),
            )?,
            true,
        )
    };
    // Cross edges carry the true end cross-section arcs when the stripe has
    // sections: the fillet's end profile is a circular arc, and a straight
    // chord both misrepresents the surface boundary and can never be shared
    // with a notched end cap. The arc's plane normal comes from the two
    // contact endpoints and the section centre.
    let arc_curve = |sec: &crate::section::CircSection,
                     a: Point3,
                     b: Point3|
     -> Option<(EdgeCurve, (f64, f64))> {
        let u = a - sec.center;
        let v = b - sec.center;
        let n = u.cross(v);
        let n = n.normalize().ok()?;
        let circle = remus_math::curves::Circle3D::new(sec.center, n, sec.radius).ok()?;
        let start = circle.project(a);
        let end = start + (circle.project(b) - start).rem_euclid(std::f64::consts::TAU);
        Some((EdgeCurve::Circle(circle), (start, end)))
    };
    let arcs = ends == CrossEnds::SectionArcs;
    let (end_curve, end_domain) = stripe
        .sections
        .last()
        .filter(|_| arcs)
        .and_then(|sec| arc_curve(sec, p1_end, p2_end))
        .map_or((EdgeCurve::Line, None), |(curve, domain)| {
            (curve, Some(domain))
        });
    let (start_curve, start_domain) = stripe
        .sections
        .first()
        .filter(|_| arcs)
        .and_then(|sec| arc_curve(sec, p2_start, p1_start))
        .map_or((EdgeCurve::Line, None), |(curve, domain)| {
            (curve, Some(domain))
        });
    let e1 = generated_edge(topo, v1e, v2e, end_curve, end_domain)?;
    let (e2, e2_fwd) = if let Some((eid, fwd, _, _)) = adopt2 {
        (eid, fwd)
    } else {
        (
            add_certified_curve_edge(
                topo,
                v2e,
                v2s,
                EdgeCurve::NurbsCurve(stripe.contact2.clone()),
                (t1_2, t0_2),
            )?,
            true,
        )
    };
    let e3 = generated_edge(topo, v2s, v1s, start_curve, start_domain)?;

    let wire = Wire::new(
        vec![
            OrientedEdge::new(e0, e0_fwd),
            OrientedEdge::new(e1, true),
            OrientedEdge::new(e2, e2_fwd),
            OrientedEdge::new(e3, true),
        ],
        true,
    )?;
    let wire_id = topo.add_wire(wire);

    let face = Face::new(wire_id, Vec::new(), stripe.surface.clone());
    let face_id = topo.add_face(face);

    Ok(BlendFaceInfo {
        face: face_id,
        cross_end: (e1, v1e, v2e),
        cross_start: (e3, v2s, v1s),
    })
}

/// A created blend face plus its two cross edges (the end cross-section
/// arcs), each with its (from, to) vertices in the blend wire's traversal
/// direction — the handles the end-cap notch surgery needs to SHARE those
/// arcs instead of leaving both sides use-1.
pub struct BlendFaceInfo {
    /// The blend face.
    pub face: FaceId,
    /// Cross edge at the spine end: `(edge, from, to)`.
    pub cross_end: (remus_topology::edge::EdgeId, VertexId, VertexId),
    /// Cross edge at the spine start: `(edge, from, to)`.
    pub cross_start: (remus_topology::edge::EdgeId, VertexId, VertexId),
}

/// Replace a face's corner path `from -> ... -> to` with the single
/// cross-section arc `edge`, notching the fillet's end profile out of an end
/// cap so the cap and the blend share one edge entity.
///
/// The path may run through one intermediate corner vertex (the box corner
/// sides: two straight edges) or two (a concave notch whose contact splits
/// the corner edge: three straight edges). Every replaced edge must be
/// straight; anything else (an already-notched arc, a curved wall) is left
/// alone, and so is a face whose surface the arc leaves: the band ends on its
/// own square section there, which a wall across it at another angle does not
/// carry. Returns whether a replacement happened.
pub fn notch_face_corner_with_arc(
    topo: &mut Topology,
    face_id: FaceId,
    arc: (remus_topology::edge::EdgeId, VertexId, VertexId),
) -> Result<Option<FaceId>, BlendError> {
    let (arc_eid, va, vb) = arc;
    let wire_id = topo.face(face_id)?.outer_wire();
    let oes = topo.wire(wire_id)?.edges().to_vec();
    let n = oes.len();
    if n < 3 {
        return Ok(None);
    }
    let ends = |oe: &OrientedEdge| -> Result<(VertexId, VertexId), BlendError> {
        let e = topo.edge(oe.edge())?;
        Ok((oe.oriented_start(e), oe.oriented_end(e)))
    };
    let oriented: Vec<(VertexId, VertexId)> =
        oes.iter().map(ends).collect::<Result<Vec<_>, _>>()?;
    for len in [2_usize, 3_usize] {
        if n <= len {
            continue;
        }
        for i in 0..n {
            let mut ok = true;
            for k in 0..len {
                let (_, e_k) = oriented[(i + k) % n];
                let (s_next, _) = oriented[(i + k + 1) % n];
                if e_k != s_next {
                    ok = false;
                    break;
                }
                // Strictly interior corner vertices must be genuine corners,
                // not the arc's own endpoints (which would fold the wire
                // back on itself). The path's end vertex (`k == len - 1`)
                // is `va`/`vb` by construction and is checked below.
                if k + 1 < len && (e_k == va || e_k == vb) {
                    ok = false;
                    break;
                }
            }
            if !ok {
                continue;
            }
            let (s0, _) = oriented[i];
            let (_, e_last) = oriented[(i + len - 1) % n];
            let fwd = s0 == va && e_last == vb;
            let rev = s0 == vb && e_last == va;
            if !(fwd || rev) {
                continue;
            }
            let all_straight = (0..len).all(|k| {
                topo.edge(oes[(i + k) % n].edge())
                    .is_ok_and(|e| matches!(e.curve(), EdgeCurve::Line))
            });
            if !all_straight {
                continue;
            }
            // The replacement must not duplicate a surviving edge: when a
            // wire edge outside the consumed path already spans the arc's
            // endpoints, the result would be a degenerate lens (the arc plus
            // that same direct edge), not a notch.
            let duplicates_survivor = (0..n).any(|k| {
                let rel = (k + n - i) % n;
                if rel < len {
                    return false;
                }
                let edge = topo.edge(oes[k].edge());
                let Ok(edge) = edge else { return false };
                let (a, b) = (edge.start(), edge.end());
                (a == va && b == vb) || (a == vb && b == va)
            });
            if duplicates_survivor || !surface_carries(topo, face_id, arc_eid)? {
                continue;
            }
            let mut new_oes: Vec<OrientedEdge> = Vec::with_capacity(n - len + 1);
            for (k, oe) in oes.iter().enumerate() {
                let rel = (k + n - i) % n;
                if rel == 0 {
                    new_oes.push(OrientedEdge::new(arc_eid, fwd));
                } else if rel >= len {
                    new_oes.push(*oe);
                }
            }
            let new_wire = topo.add_wire(Wire::new(new_oes, true)?);
            let (surface, reversed, inners) = {
                let f = topo.face(face_id)?;
                (
                    f.surface().clone(),
                    f.is_reversed(),
                    f.inner_wires().to_vec(),
                )
            };
            let new_face = if reversed {
                Face::new_reversed(new_wire, inners, surface)
            } else {
                Face::new(new_wire, inners, surface)
            };
            let nf = topo.add_face(new_face);
            return Ok(Some(nf));
        }
    }
    Ok(None)
}

/// Whether every sample of `edge` lies on `face`'s surface, within ten times
/// the linear tolerance: a walked band stops a few tolerances short of the
/// wall that ends it.
fn surface_carries(topo: &Topology, face: FaceId, edge: EdgeId) -> Result<bool, BlendError> {
    const SAMPLES: u32 = 8;
    let band = 10.0 * remus_math::tolerance::Tolerance::new().linear;
    let surface = topo.face(face)?.surface();
    let e = topo.edge(edge)?;
    let (start, end) = (
        topo.vertex(e.start())?.point(),
        topo.vertex(e.end())?.point(),
    );
    let (t0, t1) = e.strict_domain().map_err(crate::edge_domain_input)?;
    Ok((0..=SAMPLES).all(|i| {
        let t = t0 + (t1 - t0) * f64::from(i) / f64::from(SAMPLES);
        let p = e.curve().evaluate_with_endpoints(t, start, end);
        if let FaceSurface::Plane { normal, d } = surface {
            let off = normal.dot(p - Point3::new(0.0, 0.0, 0.0)) - d;
            return off.abs() <= band * normal.length();
        }
        surface
            .project_point(p)
            .and_then(|(u, v)| surface.evaluate(u, v))
            .is_some_and(|foot| (foot - p).length() <= band)
    }))
}

/// Adapter that provides [`ParametricSurface`] for a `FaceSurface::Plane`.
///
/// Planes store only a normal and signed distance `d`, with no parametric
/// frame.  This adapter builds an orthonormal UV frame from the normal so
/// that the walking engine can evaluate, project, and differentiate the
/// plane surface uniformly.
pub struct PlaneAdapter {
    /// Origin point on the plane (the point closest to the world origin).
    pub origin: Point3,
    /// U-direction tangent (unit vector in the plane).
    pub u_dir: Vec3,
    /// V-direction tangent (unit vector in the plane, orthogonal to `u_dir`).
    pub v_dir: Vec3,
    /// Outward-facing unit normal.
    pub norm: Vec3,
}

impl PlaneAdapter {
    /// Build a `PlaneAdapter` from a plane normal and signed distance.
    ///
    /// The UV frame is constructed by choosing a non-parallel reference vector
    /// and computing the cross products.
    #[must_use]
    pub fn from_normal_and_d(normal: Vec3, d: f64) -> Self {
        let origin = Point3::new(normal.x() * d, normal.y() * d, normal.z() * d);

        // Pick a reference vector that is not parallel to the normal.
        let ref_vec = if normal.x().abs() < 0.9 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };

        let u_dir = normal
            .cross(ref_vec)
            .normalize()
            .unwrap_or(Vec3::new(1.0, 0.0, 0.0));
        let v_dir = normal
            .cross(u_dir)
            .normalize()
            .unwrap_or(Vec3::new(0.0, 1.0, 0.0));

        Self {
            origin,
            u_dir,
            v_dir,
            norm: normal,
        }
    }
}

impl ParametricSurface for PlaneAdapter {
    fn evaluate(&self, u: f64, v: f64) -> Point3 {
        self.origin + self.u_dir * u + self.v_dir * v
    }

    fn normal(&self, _u: f64, _v: f64) -> Vec3 {
        self.norm
    }

    fn project_point(&self, point: Point3) -> (f64, f64) {
        let d = point - self.origin;
        (d.dot(self.u_dir), d.dot(self.v_dir))
    }

    fn partial_u(&self, _u: f64, _v: f64) -> Vec3 {
        self.u_dir
    }

    fn partial_v(&self, _u: f64, _v: f64) -> Vec3 {
        self.v_dir
    }
}

/// A [`ParametricSurface`] view that negates the wrapped surface's normal.
///
/// The walking engine's blend constraint places the rolling-ball centre on the
/// `+normal` side of each surface (`centre = p + r·normal`), so the surfaces
/// must present their **inward** (toward-material) normals. `PlaneAdapter`
/// flips a plane via its stored normal, but analytic/NURBS surfaces have an
/// intrinsic outward normal that can't be re-oriented in place — wrapping one
/// here flips it so a fillet against a curved neighbour solves the internal
/// (material-side) branch instead of the external common-tangent one.
pub struct FlippedNormalSurface<'a> {
    inner: &'a dyn ParametricSurface,
}

impl<'a> FlippedNormalSurface<'a> {
    /// Wrap a surface so its normal is negated.
    #[must_use]
    pub const fn new(inner: &'a dyn ParametricSurface) -> Self {
        Self { inner }
    }
}

impl ParametricSurface for FlippedNormalSurface<'_> {
    fn evaluate(&self, u: f64, v: f64) -> Point3 {
        self.inner.evaluate(u, v)
    }

    fn normal(&self, u: f64, v: f64) -> Vec3 {
        -self.inner.normal(u, v)
    }

    fn project_point(&self, point: Point3) -> (f64, f64) {
        self.inner.project_point(point)
    }

    fn partial_u(&self, u: f64, v: f64) -> Vec3 {
        self.inner.partial_u(u, v)
    }

    fn partial_v(&self, u: f64, v: f64) -> Vec3 {
        self.inner.partial_v(u, v)
    }

    fn as_nurbs(&self) -> Option<&remus_math::nurbs::surface::NurbsSurface> {
        self.inner.as_nurbs()
    }
}

/// Extract a `&dyn ParametricSurface` from a `FaceSurface`, or build a
/// `PlaneAdapter` for plane faces.
///
/// Returns `Ok(adapter)` for planes and `Err(face_id)` for unsupported types.
/// For analytic and NURBS surfaces that already implement `ParametricSurface`,
/// the reference is extracted directly and the adapter is unused.
///
/// # Usage pattern
///
/// ```ignore
/// let mut adapter = None;
/// let surf: &dyn ParametricSurface = surface_ref_or_adapter(&face_surface, &mut adapter);
/// ```
#[must_use]
pub fn surface_ref_or_adapter<'a>(
    surface: &'a FaceSurface,
    adapter_slot: &'a mut Option<PlaneAdapter>,
) -> &'a dyn ParametricSurface {
    // For Plane faces, we need to populate the adapter_slot first,
    // then return a reference to it. For all other variants, we can
    // return a reference directly to the surface inside FaceSurface.
    if let FaceSurface::Plane { normal, d } = surface {
        let adapter = adapter_slot.insert(PlaneAdapter::from_normal_and_d(*normal, *d));
        return adapter as &dyn ParametricSurface;
    }
    match surface {
        FaceSurface::Plane { .. } => {
            // Already handled above; this arm is unreachable.
            adapter_slot.insert(PlaneAdapter::from_normal_and_d(
                Vec3::new(0.0, 0.0, 1.0),
                0.0,
            )) as &dyn ParametricSurface
        }
        FaceSurface::Cylinder(c) => c as &dyn ParametricSurface,
        FaceSurface::Cone(c) => c as &dyn ParametricSurface,
        FaceSurface::Sphere(s) => s as &dyn ParametricSurface,
        FaceSurface::Torus(t) => t as &dyn ParametricSurface,
        FaceSurface::Nurbs(n) => n as &dyn ParametricSurface,
    }
}

/// Project a point onto the infinite axis line through `origin` with unit
/// direction `axis`, returning the foot of the perpendicular.
#[must_use]
pub fn project_onto_axis(p: Point3, origin: Point3, axis: Vec3) -> Point3 {
    let d = p - origin;
    origin + axis * axis.dot(d)
}

/// Radial distance from a point to the axis line.
#[must_use]
pub fn radial_distance(p: Point3, origin: Point3, axis: Vec3) -> f64 {
    let d = p - origin;
    (d - axis * axis.dot(d)).length()
}

/// Refuse a closed-rim wall rebuild whose wire carries a curved edge touching
/// the rim vertex.
///
/// Moving one endpoint preserves an endpoint-local Line, but it does not
/// preserve the parameter authority of an arbitrary curved carrier. This must
/// run BEFORE any replacement topology is allocated: callers fall back to the
/// trim path on this error, so nothing may have landed in the arena or in the
/// face-replacement map first.
///
/// # Errors
///
/// Returns [`BlendError::TrimmingFailure`] naming `wall_face` when a non-Line
/// edge of the wire touches `old_rim_vertex`, and propagates topology lookup
/// failures.
pub fn refuse_non_line_rim_neighbors(
    topo: &Topology,
    wall_oriented: &[OrientedEdge],
    rim_edge: EdgeId,
    old_rim_vertex: VertexId,
    wall_face: FaceId,
) -> Result<(), BlendError> {
    refuse_non_line_rim_run_neighbors(topo, wall_oriented, &[rim_edge], old_rim_vertex, wall_face)
}

/// [`refuse_non_line_rim_neighbors`] for a rim made of several edges (see
/// [`RimRun`]): every edge of the rim is skipped, and only the other edges
/// touching `old_rim_vertex` are checked.
///
/// # Errors
///
/// As [`refuse_non_line_rim_neighbors`].
pub fn refuse_non_line_rim_run_neighbors(
    topo: &Topology,
    wall_oriented: &[OrientedEdge],
    rim_edges: &[EdgeId],
    old_rim_vertex: VertexId,
    wall_face: FaceId,
) -> Result<(), BlendError> {
    for oriented in wall_oriented {
        if rim_edges.contains(&oriented.edge()) {
            continue;
        }
        let edge = topo.edge(oriented.edge())?;
        if (edge.start() == old_rim_vertex || edge.end() == old_rim_vertex)
            && !matches!(edge.curve(), EdgeCurve::Line)
        {
            return Err(BlendError::TrimmingFailure { face: wall_face });
        }
    }
    Ok(())
}

/// A full circular rim: one closed circle edge, or a closed run of arcs of
/// one circle.
///
/// A boolean can leave a rim split into arcs where nothing meets it: fusing a
/// block with a taller boss splits the boss's top circle into three arcs,
/// although the block never reaches it. The arcs bound the same two faces and
/// trace the same circle once round, so a rim rebuild that replaces the whole
/// rim by one contact circle treats them as the one rim they are. Every other
/// layout (arcs of different circles, a chain that does not close once round,
/// an arc used twice) is not a rim run.
#[derive(Debug, Clone)]
pub struct RimRun {
    /// The rim's edges, in the order given.
    pub edges: Vec<EdgeId>,
    /// The first edge's circle: the rim's carrier, whose normal fixes the
    /// sense [`Self::wire_sense`] reports against.
    pub circle: remus_math::curves::Circle3D,
}

impl RimRun {
    /// The rim the edges form, or `None` when they are not one full circle.
    ///
    /// # Errors
    ///
    /// Topology lookups.
    pub fn of(topo: &Topology, edges: &[EdgeId]) -> Result<Option<Self>, BlendError> {
        let Some(&first) = edges.first() else {
            return Ok(None);
        };
        let first_edge = topo.edge(first)?;
        let EdgeCurve::Circle(circle) = first_edge.curve() else {
            return Ok(None);
        };
        let circle = circle.clone();
        if edges.len() == 1 {
            return Ok((first_edge.start() == first_edge.end()).then(|| Self {
                edges: edges.to_vec(),
                circle,
            }));
        }
        let linear = remus_math::tolerance::Tolerance::new().linear * circle.radius().max(1.0);
        // An arc used twice is no rim: found by sorting, so a rim of many
        // arcs costs `n log n`.
        let mut sorted: Vec<usize> = edges.iter().map(|edge| edge.index()).collect();
        sorted.compact_sort_unstable();
        if sorted.windows(2).any(|pair| pair[0] == pair[1]) {
            return Ok(None);
        }
        let mut ends: Vec<VertexId> = Vec::with_capacity(2 * edges.len());
        let mut turn = 0.0;
        for &id in edges {
            let edge = topo.edge(id)?;
            let EdgeCurve::Circle(arc) = edge.curve() else {
                return Ok(None);
            };
            if edge.start() == edge.end()
                || (arc.center() - circle.center()).length() > linear
                || (arc.radius() - circle.radius()).abs() > linear
                || arc.normal().cross(circle.normal()).length() > 1e-9
            {
                return Ok(None);
            }
            let Ok((t0, t1)) = edge.strict_domain() else {
                return Ok(None);
            };
            let span = t1 - t0;
            if !span.is_finite() || span <= 0.0 || span >= std::f64::consts::TAU {
                return Ok(None);
            }
            turn += span;
            ends.push(edge.start());
            ends.push(edge.end());
        }
        // One cycle once round: every vertex ends exactly two arcs, the arcs
        // connect into a single loop, and their spans add up to one turn.
        // `(vertex, arc)` incidences sorted by vertex: each vertex's two arcs
        // side by side.
        let mut incidences: Vec<(usize, usize)> = ends
            .iter()
            .enumerate()
            .map(|(k, vertex)| (vertex.index(), k / 2))
            .collect();
        incidences.compact_sort_unstable();
        let runs_of_two = incidences
            .chunks(2)
            .all(|pair| pair.len() == 2 && pair[0].0 == pair[1].0);
        let distinct = incidences.windows(2).filter(|w| w[0].0 != w[1].0).count() + 1;
        if !runs_of_two || distinct != edges.len() {
            return Ok(None);
        }
        // The arc other than `arc` at `vertex`.
        let other = |vertex: VertexId, arc: usize| -> Option<usize> {
            let at = incidences.partition_point(|&(v, _)| v < vertex.index());
            let pair = incidences.get(at..at + 2)?;
            match (pair[0].1 == arc, pair[1].1 == arc) {
                (true, false) => Some(pair[1].1),
                (false, true) => Some(pair[0].1),
                _ => None,
            }
        };
        let start = ends[0];
        let mut at = ends[1];
        let mut arc = 0;
        let mut used = vec![false; edges.len()];
        used[0] = true;
        for _ in 1..edges.len() {
            let Some(next) = other(at, arc).filter(|&k| !used[k]) else {
                return Ok(None);
            };
            used[next] = true;
            arc = next;
            at = if ends[2 * next] == at {
                ends[2 * next + 1]
            } else {
                ends[2 * next]
            };
        }
        if at != start || (turn - std::f64::consts::TAU).abs() > 1e-6 {
            return Ok(None);
        }
        Ok(Some(Self {
            edges: edges.to_vec(),
            circle,
        }))
    }

    /// Whether `edge` is one of the rim's.
    #[must_use]
    pub fn contains(&self, edge: EdgeId) -> bool {
        self.edges.contains(&edge)
    }

    /// The first edge, which names the rim in diagnostics.
    #[must_use]
    pub fn first(&self) -> EdgeId {
        self.edges[0]
    }

    /// The sense in which `uses` run round the rim (`true` along
    /// [`Self::circle`]), or `None` unless they use every rim edge exactly
    /// once, all in one sense.
    ///
    /// # Errors
    ///
    /// Topology lookups.
    pub fn wire_sense(
        &self,
        topo: &Topology,
        uses: &[OrientedEdge],
    ) -> Result<Option<bool>, BlendError> {
        let mut sense = None;
        let mut count = 0;
        for use_ in uses.iter().filter(|use_| self.contains(use_.edge())) {
            let EdgeCurve::Circle(arc) = topo.edge(use_.edge())?.curve() else {
                return Ok(None);
            };
            let along = (arc.normal().dot(self.circle.normal()) > 0.0) == use_.is_forward();
            if sense.is_some_and(|s| s != along) {
                return Ok(None);
            }
            sense = Some(along);
            count += 1;
        }
        Ok(sense.filter(|_| count == self.edges.len()))
    }

    /// Whether `wire` is the rim and nothing else, each edge once.
    ///
    /// # Errors
    ///
    /// Topology lookups.
    pub fn is_lone_loop(&self, topo: &Topology, wire: WireId) -> Result<bool, BlendError> {
        let uses = topo.wire(wire)?.edges();
        Ok(uses.len() == self.edges.len()
            && uses.iter().all(|use_| self.contains(use_.edge()))
            && self.wire_sense(topo, uses)?.is_some())
    }

    /// The rim vertex a wall's wire enters the rim at and leaves it from (the
    /// vertex the wall's seam meets), or `None` when the wire does not carry
    /// the rim as one contiguous run, in one sense, that leaves and re-enters
    /// the rest of the wire at a single rim vertex.
    ///
    /// The rebuild replaces the run by one closed contact circle seamed at
    /// that vertex and moves only the edges touching it, so an edge of the
    /// wall meeting any other rim vertex would be left behind: refused.
    ///
    /// # Errors
    ///
    /// Topology lookups.
    pub fn wall_block(
        &self,
        topo: &Topology,
        uses: &[OrientedEdge],
    ) -> Result<Option<VertexId>, BlendError> {
        let n = uses.len();
        let on_rim: Vec<bool> = uses.iter().map(|use_| self.contains(use_.edge())).collect();
        if on_rim.iter().filter(|&&on| on).count() != self.edges.len() {
            return Ok(None);
        }
        if self.wire_sense(topo, uses)?.is_none() {
            return Ok(None);
        }
        // The run's first use: a rim use after a non-rim one (any rim use when
        // the wire is nothing but the rim).
        let first = (0..n)
            .find(|&i| on_rim[i] && !on_rim[(i + n - 1) % n])
            .or_else(|| on_rim.iter().position(|&on| on));
        let Some(first) = first else {
            return Ok(None);
        };
        if (0..self.edges.len()).any(|k| !on_rim[(first + k) % n]) {
            return Ok(None);
        }
        let run_start = uses[first];
        let run_end = uses[(first + self.edges.len() - 1) % n];
        let anchor = run_start.oriented_start(topo.edge(run_start.edge())?);
        if run_end.oriented_end(topo.edge(run_end.edge())?) != anchor {
            return Ok(None);
        }
        for use_ in uses.iter().filter(|use_| !self.contains(use_.edge())) {
            let edge = topo.edge(use_.edge())?;
            for vertex in [edge.start(), edge.end()] {
                if vertex == anchor {
                    continue;
                }
                for &rim in &self.edges {
                    let rim = topo.edge(rim)?;
                    if rim.start() == vertex || rim.end() == vertex {
                        return Ok(None);
                    }
                }
            }
        }
        Ok(Some(anchor))
    }

    /// Whether the closed-rim rebuild takes this run on `wall`: always for
    /// one closed circle edge, and for a run of arcs only from an inner wire
    /// of the wall (a unified boss wall carrying its top rim behind a slit),
    /// which the per-face trimmer cannot cut. A run in the wall's outer wire
    /// is left to the trim path and its rolling-ball fallback, which round
    /// it already.
    ///
    /// # Errors
    ///
    /// Topology lookups.
    pub fn rebuilds_on(&self, topo: &Topology, wall: FaceId) -> Result<bool, BlendError> {
        if self.edges.len() == 1 {
            return Ok(true);
        }
        Ok(rim_wire(topo, wall, self)?
            .is_some_and(|wire| topo.face(wall).is_ok_and(|face| face.outer_wire() != wire)))
    }

    /// The rim's vertices in [`Self::circle`]'s sense, starting at `anchor`
    /// (one per edge), or `None` for a single closed edge or an `anchor` off
    /// the rim.
    ///
    /// # Errors
    ///
    /// Topology lookups.
    pub fn vertices_from(
        &self,
        topo: &Topology,
        anchor: VertexId,
    ) -> Result<Option<Vec<VertexId>>, BlendError> {
        if self.edges.len() < 2 {
            return Ok(None);
        }
        // Each arc's end in the circle's sense: an arc whose own circle runs
        // the other way is traversed end to start.
        let mut arcs = Vec::with_capacity(self.edges.len());
        for &id in &self.edges {
            let edge = topo.edge(id)?;
            let EdgeCurve::Circle(arc) = edge.curve() else {
                return Ok(None);
            };
            arcs.push(if arc.normal().dot(self.circle.normal()) > 0.0 {
                (edge.start(), edge.end())
            } else {
                (edge.end(), edge.start())
            });
        }
        let mut order = Vec::with_capacity(arcs.len());
        let mut at = anchor;
        for _ in 0..arcs.len() {
            let Some(&(_, next)) = arcs.iter().find(|(from, _)| *from == at) else {
                return Ok(None);
            };
            order.push(at);
            at = next;
        }
        Ok((at == anchor).then_some(order))
    }
}

/// One closed contact circle on `circle` (coaxial with `run`) whose vertex
/// stands at the angle of `anchor` about the axis, where the band's seam
/// lands. The edge lies on a copy of `circle` turned to run in the rim
/// circle's sense, so a use's flag is the sense it runs round the rim.
/// Returns the edge and its vertex.
///
/// # Errors
///
/// Topology lookups and curve construction.
pub fn add_contact_circle(
    topo: &mut Topology,
    run: &RimRun,
    anchor: VertexId,
    circle: &remus_math::curves::Circle3D,
    tolerance: f64,
) -> Result<(EdgeId, VertexId), BlendError> {
    let normal = run.circle.normal();
    let carrier = if circle.normal().dot(normal) > 0.0 {
        circle.clone()
    } else {
        remus_math::curves::Circle3D::new(circle.center(), normal, circle.radius())?
    };
    let angle = carrier.project(topo.vertex(anchor)?.point());
    let vertex = topo.add_vertex(Vertex::new(carrier.evaluate(angle), tolerance));
    let edge = add_certified_curve_edge(
        topo,
        vertex,
        vertex,
        EdgeCurve::Circle(carrier),
        (angle, angle + std::f64::consts::TAU),
    )?;
    Ok((edge, vertex))
}

/// The wire of `face` that carries the rim: its outer wire, or the inner
/// wire a face unification left the rim in (a boss wall unified from pieces
/// can carry its top rim, with the seam above the block, as an inner wire
/// touching nothing else).
///
/// # Errors
///
/// Topology lookups.
pub fn rim_wire(topo: &Topology, face: FaceId, run: &RimRun) -> Result<Option<WireId>, BlendError> {
    let face = topo.face(face)?;
    for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        if topo
            .wire(wire)?
            .edges()
            .iter()
            .any(|use_| use_.edge() == run.first())
        {
            return Ok(Some(wire));
        }
    }
    Ok(None)
}

/// Rebuild a periodic wall around a rim: the rim's edges give way to the
/// closed `contact` edge, and every edge of the wall touching
/// `anchor` (the rim vertex the seam meets) is moved onto `contact_vertex`,
/// in whichever of the wall's wires it lies. Wires with nothing to change
/// keep their ids.
///
/// For a single closed rim edge every use of it takes the contact edge with
/// its own flag, as the rim rebuilds always have; a run of arcs is replaced
/// by one use of the contact, run in the sense the wall ran round the rim.
///
/// Returns the new wall face and the flag of its contact use. Nothing is
/// allocated before every check has passed.
///
/// # Errors
///
/// [`BlendError::TrimmingFailure`] naming `report_face` when the wall does
/// not carry the rim as [`RimRun::wall_block`] requires at `anchor`, or a
/// non-Line edge touches `anchor`; topology lookups and wire construction.
pub fn rebuild_rim_wall(
    topo: &mut Topology,
    wall: FaceId,
    run: &RimRun,
    anchor: VertexId,
    contact: (EdgeId, VertexId),
    report_face: FaceId,
) -> Result<(FaceId, bool), BlendError> {
    let (contact_edge, contact_vertex) = contact;
    let failure = || BlendError::TrimmingFailure { face: report_face };
    let face = topo.face(wall)?;
    let surface = face.surface().clone();
    let reversed = face.is_reversed();
    let wires: Vec<WireId> = std::iter::once(face.outer_wire())
        .chain(face.inner_wires().iter().copied())
        .collect();
    let target = rim_wire(topo, wall, run)?.ok_or_else(failure)?;
    let sense = if run.edges.len() > 1 {
        let uses = topo.wire(target)?.edges();
        if run.wall_block(topo, uses)? != Some(anchor) {
            return Err(failure());
        }
        run.wire_sense(topo, uses)?
    } else {
        None
    };
    for &wire in &wires {
        let uses = topo.wire(wire)?.edges().to_vec();
        refuse_non_line_rim_run_neighbors(topo, &uses, &run.edges, anchor, report_face)?;
    }

    let mut moved: remus_math::det_hash::DetHashMap<EdgeId, EdgeId> =
        remus_math::det_hash::DetHashMap::default();
    let mut contact_forward = None;
    let mut new_wires = Vec::with_capacity(wires.len());
    for &wire in &wires {
        let uses = topo.wire(wire)?.edges().to_vec();
        let mut changed = false;
        let mut rebuilt = Vec::with_capacity(uses.len());
        for use_ in uses {
            if run.contains(use_.edge()) {
                changed = true;
                let forward = sense.unwrap_or_else(|| use_.is_forward());
                if run.edges.len() == 1 || contact_forward.is_none() {
                    rebuilt.push(OrientedEdge::new(contact_edge, forward));
                }
                contact_forward = Some(forward);
                continue;
            }
            let edge = topo.edge(use_.edge())?;
            let (start, end) = (edge.start(), edge.end());
            if start != anchor && end != anchor {
                rebuilt.push(use_);
                continue;
            }
            changed = true;
            let replacement = if let Some(&id) = moved.get(&use_.edge()) {
                id
            } else {
                let start = if start == anchor {
                    contact_vertex
                } else {
                    start
                };
                let end = if end == anchor { contact_vertex } else { end };
                let id = topo.add_edge(Edge::new(start, end, EdgeCurve::Line));
                moved.insert(use_.edge(), id);
                id
            };
            rebuilt.push(OrientedEdge::new(replacement, use_.is_forward()));
        }
        new_wires.push(if changed {
            topo.add_wire(Wire::new(rebuilt, true)?)
        } else {
            wire
        });
    }
    let contact_forward = contact_forward.ok_or_else(failure)?;
    let mut face = Face::new(new_wires[0], new_wires[1..].to_vec(), surface);
    face.set_reversed(reversed);
    Ok((topo.add_face(face), contact_forward))
}

/// The nearest wall boundary inside the band a rim setback removes.
///
/// Moving a full-circle rim's contact `setback` along the axis removes the
/// whole band of wall between the rim (at `origin`) and the contact circle,
/// all the way round. That is only real when the wall has material there
/// over the whole turn: no boundary of the wall other than the rim itself
/// may reach into the band. The wall's overall axial extent cannot tell:
/// a boss over a block corner is exposed down to its foot on one side and
/// only down to the block top on the other, so a contact below the block top
/// lies within the wall's extent and off its material.
///
/// Every edge of the wall's wires is checked except the rim's own edges and
/// edges the wall uses twice (a periodic seam or a seam slit, which run
/// across the band inside the material). Edge reaches are exact for lines,
/// circles and ellipses; a positive-weight NURBS is read over its trim alone
/// (its carrier may run on past the edge, over spans of any width, which
/// are never read) and bounded by the control hulls of its Bézier pieces,
/// each cut from its knot span at the trim's own ends, however close they
/// lie to a knot, and refined by halving until the bound is within a
/// sixteenth of the band's rounding allowance of the curve's own reach
/// ([`nurbs_axial_bounds`]), so they never understate; an edge whose reach
/// cannot be bounded counts as reaching the rim. Edges are counted by
/// sorting, so the work grows as `n log n` in the wall's edges.
///
/// Returns `None` when the band is clear, and otherwise the depth into the
/// band (measured from the rim, along the setback) of the nearest boundary,
/// which bounds the setback that fits.
///
/// # Errors
///
/// Returns [`BlendError`] if the wall's topology cannot be read.
pub fn wall_band_obstruction(
    topo: &Topology,
    wall: FaceId,
    rim: &[EdgeId],
    origin: Point3,
    axis: Vec3,
    setback: f64,
) -> Result<Option<f64>, BlendError> {
    let face = topo.face(wall)?;
    let mut uses: Vec<EdgeId> = Vec::new();
    for &wire in std::iter::once(&face.outer_wire()).chain(face.inner_wires()) {
        uses.extend(topo.wire(wire)?.edges().iter().map(OrientedEdge::edge));
    }
    // Ties only between equal handles.
    uses.compact_sort_unstable_by_key(|edge| edge.index());
    let mut rim = rim.to_vec();
    rim.compact_sort_unstable_by_key(|edge| edge.index());
    let depth = setback.abs();
    let sign = if setback >= 0.0 { 1.0 } else { -1.0 };
    let noise = remus_math::tolerance::Tolerance::new().linear * (1.0 + depth);
    let mut nearest: Option<f64> = None;
    for (index, &edge) in uses.iter().enumerate() {
        let repeated = index > 0 && uses[index - 1] == edge;
        if repeated
            || uses.get(index + 1) == Some(&edge)
            || rim
                .binary_search_by_key(&edge.index(), |e| e.index())
                .is_ok()
        {
            continue;
        }
        let (near, far) = match edge_axial_bounds(topo, edge, origin, axis, noise / 16.0)? {
            Some((lo, hi)) if sign > 0.0 => (lo, hi),
            Some((lo, hi)) => (-hi, -lo),
            None => (0.0, f64::INFINITY),
        };
        // The far end of the band is the contact itself: an edge at or short
        // of it obstructs, as the extent check refuses a setback that
        // reaches the wall's end. Edges ending at the rim's own level only
        // touch the band's near end.
        if far > noise && near <= depth {
            let reach = near.max(0.0);
            nearest = Some(nearest.map_or(reach, |n: f64| n.min(reach)));
        }
    }
    Ok(nearest)
}

/// The `(min, max)` signed axial reach of one edge from `origin`, never
/// understated: exact for lines, circles and ellipses (endpoints and the
/// arc's interior extremes); for a NURBS with positive weights, its trim's
/// reach within `precision` ([`nurbs_axial_bounds`]), or its whole control
/// hull when it stores no trim or its knots, weights or trim cannot be
/// read; `None` for anything else.
fn edge_axial_bounds(
    topo: &Topology,
    edge: EdgeId,
    origin: Point3,
    axis: Vec3,
    precision: f64,
) -> Result<Option<(f64, f64)>, BlendError> {
    let e = topo.edge(edge)?;
    let s = |p: Point3| axis.dot(p - origin);
    let ends = [
        s(topo.vertex(e.start())?.point()),
        s(topo.vertex(e.end())?.point()),
    ];
    let mut lo = ends[0].min(ends[1]);
    let mut hi = ends[0].max(ends[1]);
    let conic = match e.curve() {
        EdgeCurve::Line => return Ok(Some((lo, hi))),
        EdgeCurve::Circle(c) => {
            Some((c.center(), c.u_axis() * c.radius(), c.v_axis() * c.radius()))
        }
        EdgeCurve::Ellipse(el) => Some((
            el.center(),
            el.u_axis() * el.semi_major(),
            el.v_axis() * el.semi_minor(),
        )),
        EdgeCurve::NurbsCurve(n) => {
            if n.weights().iter().any(|w| !(w.is_finite() && *w > 0.0)) {
                return Ok(None);
            }
            let trimmed = e.strict_domain().ok().and_then(|(t0, t1)| {
                nurbs_axial_bounds(n, (t0.min(t1), t0.max(t1)), origin, axis, precision)
            });
            if let Some((low, high)) = trimmed {
                lo = lo.min(low);
                hi = hi.max(high);
            } else {
                for &p in n.control_points() {
                    lo = lo.min(s(p));
                    hi = hi.max(s(p));
                }
            }
            None
        }
        EdgeCurve::Parabola(_) | EdgeCurve::Hyperbola(_) => return Ok(None),
    };
    if let Some((center, u, v)) = conic {
        // s(t) = s(center) + a cos t + b sin t on the curve's own parameter.
        let (a, b) = (axis.dot(u), axis.dot(v));
        let amplitude = a.hypot(b);
        let mid = s(center);
        let (t0, t1) = e.strict_domain().map_err(crate::edge_domain_input)?;
        let (t0, t1) = (t0.min(t1), t0.max(t1));
        let peak = b.atan2(a);
        // Rounding in the trigonometry: the endpoints are exact vertex levels.
        // A circle whose level varies by no more than that rounding (one
        // square to the axis, up to roundoff in its frame) is read at its
        // endpoints alone.
        let pad = 1e-12 * (1.0 + mid.abs() + amplitude);
        for (angle, value) in [
            (peak, mid + amplitude + pad),
            (peak + std::f64::consts::PI, mid - amplitude - pad),
        ] {
            let inside = t1 - t0 >= std::f64::consts::TAU || {
                let shifted =
                    angle - ((angle - t0) / std::f64::consts::TAU).floor() * std::f64::consts::TAU;
                shifted <= t1
            };
            if inside && amplitude > pad {
                lo = lo.min(value);
                hi = hi.max(value);
            }
        }
    }
    if !(lo.is_finite() && hi.is_finite()) {
        return Ok(None);
    }
    Ok(Some((lo, hi)))
}

/// Halvings [`nurbs_axial_bounds`] may make on one curve.
const NURBS_REACH_SPLITS: usize = 256;

/// Point blends and comparisons [`nurbs_axial_bounds`] may spend on one
/// curve. A curve whose trimmed pieces cannot be cut out within it (a
/// degree-1024 curve of more than three spans) is bounded by its whole
/// control hull instead; halvings stop when what is left cannot pay for
/// one.
const NURBS_REACH_WORK: usize = 1 << 22;

#[cfg(test)]
thread_local! {
    /// Work [`nurbs_axial_bounds`] spent on its last curve on this thread.
    static NURBS_REACH_SPENT: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// A Bézier piece of a rational curve: homogeneous control points
/// `(w·P, w)` over the piece's own chart `[0, 1]`.
type HomogeneousPiece = Vec<[f64; 4]>;

/// `(1 − α)·p + α·q`, coordinate by coordinate.
fn mix(p: [f64; 4], q: [f64; 4], alpha: f64) -> [f64; 4] {
    std::array::from_fn(|k| (1.0 - alpha) * p[k] + alpha * q[k])
}

/// The Bézier control points of `curve` over `[lo, hi]`, a part of its knot
/// span `[knots[j], knots[j + 1]]` with `lo < hi`, in homogeneous form: the
/// `m`-th is the blossom `f(lo, …, lo, hi, …, hi)` with `m` copies of `hi`.
///
/// Two of de Boor's triangles, `p (p + 1)` blends in all: the first, at
/// `lo` on the span's own `p + 1` control points, leaves along its last
/// diagonal `f(lo^(p − l), t_{j+1}, …, t_{j+l})` (`l = 0..=p`), the span's
/// polygon with `lo` inserted `p` times; the second, at `hi` on that
/// polygon, leaves `f(lo^(p − m), hi^m)` along its first diagonal.
///
/// No knot is inserted or compared: the blending factors are quotients of
/// knot differences, each at least the span's width (the second's at least
/// `hi − lo`), so the piece is cut at `lo` and `hi` themselves however close
/// they lie to a knot or to each other, and the only error is rounding in
/// the factors and sums.
fn span_piece(curve: &NurbsCurve, j: usize, lo: f64, hi: f64) -> HomogeneousPiece {
    let p = curve.degree();
    let knots = curve.knots();
    let mut d: Vec<[f64; 4]> = (j - p..=j)
        .map(|i| {
            let (q, w) = (curve.control_points()[i], curve.weights()[i]);
            [w * q.x(), w * q.y(), w * q.z(), w]
        })
        .collect();
    // De Boor at `lo`: level `r` keeps `d[l] = f(lo^r, t_{j-p+l+1}, …,
    // t_{j+l-r})` for `l >= r`, so `d[p]` after level `r` is the polygon's
    // point `p − r` (counted from `lo`'s end).
    let mut polygon = vec![d[p]; p + 1];
    for r in 1..=p {
        for l in (r..=p).rev() {
            let (t0, t1) = (knots[j - p + l], knots[j + 1 + l - r]);
            let alpha = ((lo - t0) / (t1 - t0)).clamp(0.0, 1.0);
            d[l] = mix(d[l - 1], d[l], alpha);
        }
        polygon[p - r] = d[p];
    }
    // De Boor at `hi` on `c_l = f(lo^(p − l), t_{j+1}, …, t_{j+l})`: level
    // `r` makes `c_l = f(lo^(p − l), hi^r, t_{j+1}, …, t_{j+l-r})` for
    // `l >= r`, its point `r` the piece's point `r`.
    let mut piece = vec![polygon[0]; p + 1];
    for r in 1..=p {
        for l in (r..=p).rev() {
            let t1 = knots[j + l - r + 1];
            let alpha = ((hi - lo) / (t1 - lo)).clamp(0.0, 1.0);
            polygon[l] = mix(polygon[l - 1], polygon[l], alpha);
        }
        piece[r] = polygon[r];
    }
    piece
}

/// The two halves of a Bézier piece, each over its own chart `[0, 1]`, by
/// de Casteljau's triangle at the middle.
fn halve(piece: &[[f64; 4]]) -> (HomogeneousPiece, HomogeneousPiece) {
    let mut row = piece.to_vec();
    let mut left = Vec::with_capacity(row.len());
    let mut right = Vec::with_capacity(row.len());
    left.push(row[0]);
    right.push(row[row.len() - 1]);
    while row.len() > 1 {
        row = row
            .windows(2)
            .map(|pair| mix(pair[0], pair[1], 0.5))
            .collect();
        left.push(row[0]);
        right.push(row[row.len() - 1]);
    }
    right.reverse();
    (left, right)
}

/// The `(min, max)` of `axis · (C(t) − origin)` over `trim`, for a NURBS
/// `C` with positive weights, never understated.
///
/// Every knot span of nonzero width that meets the trim is read as one
/// Bézier piece over exactly its part of the trim ([`span_piece`]), each
/// bounded by its control hull (positive weights keep every point of a
/// piece in its hull). Spans the trim does not reach are never read, however
/// narrow, and a trim ending a hair short of a knot keeps that hair. A piece
/// whose hull reaches past the curve's best known value by more than
/// `precision` is halved on its own chart (its two end points, on the curve,
/// update the best values) until none does or [`NURBS_REACH_SPLITS`]
/// halvings are spent: the bound stays a hull bound, only looser. Rounding
/// in the blending factors and cut control points moves them by a few units
/// in the last place of the pieces' magnitude, covered by a pad relative to
/// it. `None` when the curve's knots, weights or trim cannot be read, or
/// its pieces cannot be cut out within [`NURBS_REACH_WORK`]; the caller
/// then bounds the whole carrier.
fn nurbs_axial_bounds(
    curve: &NurbsCurve,
    trim: (f64, f64),
    origin: Point3,
    axis: Vec3,
    precision: f64,
) -> Option<(f64, f64)> {
    let p = curve.degree();
    let knots = curve.knots();
    let points = curve.control_points();
    let n = points.len();
    if p == 0
        || curve.weights().len() != n
        || knots.len() != n + p + 1
        || knots.iter().any(|k| !k.is_finite())
        || knots.windows(2).any(|pair| pair[0] > pair[1])
    {
        return None;
    }
    let (d0, d1) = curve.domain();
    let (a, b) = trim;
    if !(a.is_finite() && b.is_finite() && d0 <= a && a < b && b <= d1) {
        return None;
    }
    // The spans the trim meets, by exact comparison with its ends.
    let spans: Vec<usize> = (p..n)
        .filter(|&j| knots[j] < knots[j + 1] && knots[j + 1] > a && knots[j] < b)
        .collect();
    // Work, counted in point blends and reads: the pieces' magnitude,
    // cutting each out and reading its hull first, refused whole when it
    // does not fit.
    let cut = p.checked_mul(p + 1)?.checked_add(2 * (p + 1))?;
    let mut spent = spans.len().checked_mul(cut)?;
    #[cfg(test)]
    NURBS_REACH_SPENT.with(|work| work.set(spent.min(NURBS_REACH_WORK + 1)));
    if spent > NURBS_REACH_WORK {
        return None;
    }
    let magnitude = spans
        .iter()
        .flat_map(|&j| &points[j - p..=j])
        .map(|&q| {
            q.x()
                .abs()
                .max(q.y().abs())
                .max(q.z().abs())
                .max((q - origin).length())
        })
        .fold(0.0, f64::max);
    let pad = 1e-12 * (1.0 + magnitude);
    if !pad.is_finite() {
        return None;
    }
    // A halving: one de Casteljau triangle and two hulls, after a scan of
    // the pieces for the worst.
    let halving = p * (p + 1) / 2 + 2 * (p + 1);
    let s = |q: [f64; 4]| axis.dot(Point3::new(q[0] / q[3], q[1] / q[3], q[2] / q[3]) - origin);
    // A piece with its hull's reach along the axis.
    let read = |piece: HomogeneousPiece| -> Option<(HomogeneousPiece, f64, f64)> {
        let mut low = f64::INFINITY;
        let mut high = f64::NEG_INFINITY;
        for &q in &piece {
            if !(q[3].is_finite() && q[3] > 0.0) {
                return None;
            }
            low = low.min(s(q));
            high = high.max(s(q));
        }
        (low.is_finite() && high.is_finite()).then_some((piece, low, high))
    };
    // The curve's least and greatest known values: piece ends lie on it.
    let mut best_low = f64::INFINITY;
    let mut best_high = f64::NEG_INFINITY;
    let mut leaves: Vec<(HomogeneousPiece, f64, f64)> = Vec::with_capacity(spans.len());
    for &j in &spans {
        let leaf = read(span_piece(curve, j, a.max(knots[j]), b.min(knots[j + 1])))?;
        for end in [leaf.0[0], leaf.0[p]] {
            best_low = best_low.min(s(end));
            best_high = best_high.max(s(end));
        }
        leaves.push(leaf);
    }
    for _ in 0..NURBS_REACH_SPLITS {
        let cost = halving + leaves.len();
        if spent + cost > NURBS_REACH_WORK {
            break;
        }
        spent += cost;
        // The piece whose hull overshoots the known values the most.
        let excess =
            |leaf: &(HomogeneousPiece, f64, f64)| (best_low - leaf.1).max(leaf.2 - best_high);
        let Some(worst) = (0..leaves.len())
            .filter(|&k| excess(&leaves[k]) > precision)
            .max_by(|&i, &j| excess(&leaves[i]).total_cmp(&excess(&leaves[j])))
        else {
            break;
        };
        let (left, right) = halve(&leaves[worst].0);
        let (left, right) = (read(left)?, read(right)?);
        let middle = s(left.0[p]);
        best_low = best_low.min(middle);
        best_high = best_high.max(middle);
        leaves[worst] = left;
        leaves.push(right);
    }
    #[cfg(test)]
    NURBS_REACH_SPENT.with(|work| work.set(spent));
    let low = leaves
        .iter()
        .map(|leaf| leaf.1)
        .fold(f64::INFINITY, f64::min);
    let high = leaves
        .iter()
        .map(|leaf| leaf.2)
        .fold(f64::NEG_INFINITY, f64::max);
    (low.is_finite() && high.is_finite()).then_some((low - pad, high + pad))
}

/// How far a face's boundary reaches along the axis, either side of
/// `origin`: [`wire_axial_range`] over all of its wires.
///
/// # Errors
///
/// As [`wire_axial_range`].
pub fn face_axial_range(
    topo: &Topology,
    face: FaceId,
    origin: Point3,
    axis: Vec3,
) -> Result<(f64, f64), BlendError> {
    let face = topo.face(face)?;
    let mut range = wire_axial_range(topo, face.outer_wire(), origin, axis)?;
    for &wire in face.inner_wires() {
        let (lo, hi) = wire_axial_range(topo, wire, origin, axis)?;
        range = (range.0.min(lo), range.1.max(hi));
    }
    Ok(range)
}

/// How far a wire reaches along the axis, either side of `origin`, as
/// `(min, max)` signed distances.
///
/// Used to check that a rim setback stays on the wall it is shortening, so an
/// answer that overstated the wall's extent would let the contact circle sit
/// off the end of it. Circles perpendicular to the axis and straight edges are
/// exact at their endpoints; anything else is sampled and then pulled IN by
/// half the largest sample spacing, since the axial coordinate is 1-Lipschitz
/// in 3D position.
pub fn wire_axial_range(
    topo: &Topology,
    wire: WireId,
    origin: Point3,
    axis: Vec3,
) -> Result<(f64, f64), BlendError> {
    const SAMPLES: usize = 64;
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for oe in topo.wire(wire)?.edges() {
        let e = topo.edge(oe.edge())?;
        let (sp, ep) = (
            topo.vertex(e.start())?.point(),
            topo.vertex(e.end())?.point(),
        );
        let s = |p: Point3| axis.dot(p - origin);
        lo = lo.min(s(sp)).min(s(ep));
        hi = hi.max(s(sp)).max(s(ep));
        let perpendicular_circle = matches!(e.curve(), EdgeCurve::Circle(c)
            if c.normal().cross(axis).length() < 1e-9);
        if matches!(e.curve(), EdgeCurve::Line) || perpendicular_circle {
            // Constant (circle) or monotone (line) along the axis: the
            // endpoints already bound it.
            continue;
        }
        let (t0, t1) = e.strict_domain().map_err(crate::edge_domain_input)?;
        let mut prev: Option<Point3> = None;
        let mut spacing: f64 = 0.0;
        let (mut c_lo, mut c_hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for k in 0..=SAMPLES {
            #[allow(clippy::cast_precision_loss)]
            let t = t0 + (t1 - t0) * (k as f64) / (SAMPLES as f64);
            let p = e.curve().evaluate_with_endpoints(t, sp, ep);
            if let Some(q) = prev {
                spacing = spacing.max((p - q).length());
            }
            prev = Some(p);
            c_lo = c_lo.min(s(p));
            c_hi = c_hi.max(s(p));
        }
        // Understate the reach rather than overstate it.
        lo = lo.min(c_lo + spacing * 0.5);
        hi = hi.max(c_hi - spacing * 0.5);
    }
    Ok((lo, hi))
}

/// How close the loops of `cap` other than `rim_loop` come to a rim's axis,
/// when that is nearer than a contact circle of `radius` that has widened the
/// rim's loop (`widening`), or farther out than one that has shrunk it.
///
/// A rim is measured against the cap the caller handed in, and by the time it
/// is assembled an earlier rim of the same call may have moved another loop of
/// that cap towards it: two bores whose chamfers each clear the other bore can
/// still cross each other. Loops that meet to within the vertex tolerance are
/// left to the checks on the result.
///
/// # Errors
///
/// Returns [`BlendError`] if a topology lookup fails or an edge has no
/// parameter range to measure over.
pub fn crossed_cap_loop(
    topo: &Topology,
    cap: FaceId,
    rim_loop: WireId,
    (origin, axis): (Point3, Vec3),
    radius: f64,
    widening: bool,
) -> Result<Option<f64>, BlendError> {
    let linear = remus_math::tolerance::Tolerance::new().linear;
    let face = topo.face(cap)?;
    for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        if wire == rim_loop {
            continue;
        }
        let reach = wire_radial_extremum(topo, wire, origin, axis, widening)?;
        let crossed = if widening {
            reach < radius - linear
        } else {
            reach > radius + linear
        };
        if crossed {
            return Ok(Some(reach));
        }
    }
    Ok(None)
}

/// The extremal radial distance from the axis line to a whole wire: the
/// minimum when `want_min`, otherwise the maximum.
///
/// This decides whether a rim fillet's moved contact circle still clears the
/// cap's other loops, so an answer that is optimistic by even a little would
/// admit a self-intersecting cap. Every value returned is therefore either
/// exact or erring the safe way (a smaller minimum, a larger maximum):
///
///   * straight edges — the radial distance along a segment is the norm of an
///     affine function, so it is convex: the maximum is at an endpoint and the
///     minimum is solved for in closed form.
///   * whole circles lying in a plane perpendicular to the axis — the usual
///     `|d ± ρ|`, where `d` is the centre's own radial distance.
///   * anything else — sampled, then widened by half the largest sample
///     spacing. Radial distance is 1-Lipschitz in 3D position, so the true
///     extremum cannot lie further than that from the sampled one. No
///     assumption about the curve is needed for this to hold.
pub fn wire_radial_extremum(
    topo: &Topology,
    wire: WireId,
    origin: Point3,
    axis: Vec3,
    want_min: bool,
) -> Result<f64, BlendError> {
    const SAMPLES: usize = 64;
    let pick = |acc: f64, v: f64| if want_min { acc.min(v) } else { acc.max(v) };
    let mut best = if want_min { f64::INFINITY } else { 0.0 };

    for oe in topo.wire(wire)?.edges() {
        let e = topo.edge(oe.edge())?;
        let (sp, ep) = (
            topo.vertex(e.start())?.point(),
            topo.vertex(e.end())?.point(),
        );
        best = pick(best, radial_distance(sp, origin, axis));
        best = pick(best, radial_distance(ep, origin, axis));

        match e.curve() {
            EdgeCurve::Line => {
                if !want_min {
                    // Convex along the segment: the endpoints already bound it.
                    continue;
                }
                let perp = |p: Point3| {
                    let d = p - origin;
                    d - axis * axis.dot(d)
                };
                let (pa, pb) = (perp(sp), perp(ep));
                let ab = pb - pa;
                let len_sq = ab.dot(ab);
                if len_sq > 0.0 {
                    let t = (-pa.dot(ab) / len_sq).clamp(0.0, 1.0);
                    best = best.min((pa + ab * t).length());
                }
            }
            EdgeCurve::Circle(c)
                if e.start() == e.end() && c.normal().cross(axis).length() < 1e-9 =>
            {
                let _ = e.strict_domain().map_err(crate::edge_domain_input)?;
                // A whole circle in a plane perpendicular to the axis: the
                // radial distance sweeps the full interval about its centre.
                let d = radial_distance(c.center(), origin, axis);
                best = pick(
                    best,
                    if want_min {
                        (d - c.radius()).abs()
                    } else {
                        d + c.radius()
                    },
                );
            }
            curve => {
                let (t0, t1) = e.strict_domain().map_err(crate::edge_domain_input)?;
                let mut prev: Option<Point3> = None;
                let mut spacing: f64 = 0.0;
                for k in 0..=SAMPLES {
                    #[allow(clippy::cast_precision_loss)]
                    let t = t0 + (t1 - t0) * (k as f64) / (SAMPLES as f64);
                    let p = curve.evaluate_with_endpoints(t, sp, ep);
                    if let Some(q) = prev {
                        spacing = spacing.max((p - q).length());
                    }
                    prev = Some(p);
                    best = pick(best, radial_distance(p, origin, axis));
                }
                // Widen by the Lipschitz bound so the answer never claims more
                // clearance than the curve actually has.
                best = if want_min {
                    best - spacing * 0.5
                } else {
                    best + spacing * 0.5
                };
            }
        }
    }
    Ok(best)
}

#[cfg(test)]
mod trim_reach_tests;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[allow(clippy::unwrap_used)]
    fn rim_neighbor_preflight_refuses_curved_seam_without_mutation() {
        let mut topo = Topology::new();
        let rim_circle = remus_math::curves::Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let seam_arc = remus_math::curves::Circle3D::new_with_ref(
            Point3::new(1.0, 0.0, 0.5),
            Vec3::new(0.0, 1.0, 0.0),
            0.5,
            Vec3::new(0.0, 0.0, -1.0),
        )
        .unwrap();
        let rim_v = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        let top_v = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 1.0), 1e-7));
        let rim_edge = topo.add_edge(Edge::new(rim_v, rim_v, EdgeCurve::Circle(rim_circle)));
        // A curved (non-Line) edge touching the rim vertex must trip the guard.
        let curved_seam = topo.add_edge(Edge::new(rim_v, top_v, EdgeCurve::Circle(seam_arc)));
        let wall_oriented = vec![
            OrientedEdge::new(rim_edge, true),
            OrientedEdge::new(curved_seam, true),
        ];
        let wall_wire = topo.add_wire(Wire::new(wall_oriented.clone(), true).unwrap());
        let wall_face = topo.add_face(Face::new(
            wall_wire,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ));

        let vertices = topo.num_vertices();
        let edges = topo.num_edges();
        let wires = topo.num_wires();
        let faces = topo.num_faces();

        let refusal =
            refuse_non_line_rim_neighbors(&topo, &wall_oriented, rim_edge, rim_v, wall_face);
        assert!(matches!(
            refusal,
            Err(BlendError::TrimmingFailure { face }) if face == wall_face
        ));
        // The guard takes &Topology, so refusal cannot have mutated the arena.
        assert_eq!(topo.num_vertices(), vertices);
        assert_eq!(topo.num_edges(), edges);
        assert_eq!(topo.num_wires(), wires);
        assert_eq!(topo.num_faces(), faces);

        // A Line seam in the same position passes.
        let line_seam = topo.add_edge(Edge::new(rim_v, top_v, EdgeCurve::Line));
        let ok_oriented = vec![
            OrientedEdge::new(rim_edge, true),
            OrientedEdge::new(line_seam, true),
        ];
        assert!(
            refuse_non_line_rim_neighbors(&topo, &ok_oriented, rim_edge, rim_v, wall_face).is_ok()
        );
    }

    #[test]
    #[allow(clippy::unwrap_used)]
    fn certified_circle_edges_preserve_full_turn_and_open_branch_oracles() {
        let mut topo = Topology::new();
        let center = Point3::new(3.0, -2.0, 5.0);
        let circle = remus_math::curves::Circle3D::new_with_ref(
            center,
            Vec3::new(0.0, 0.0, 1.0),
            2.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let seam = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
        let full = add_certified_curve_edge(
            &mut topo,
            seam,
            seam,
            EdgeCurve::Circle(circle.clone()),
            (0.0, std::f64::consts::TAU),
        )
        .unwrap();
        let full_edge = topo.edge(full).unwrap();
        assert_eq!(
            full_edge.strict_domain().unwrap(),
            (0.0, std::f64::consts::TAU)
        );
        assert!(
            (circle.evaluate(std::f64::consts::PI) - Point3::new(1.0, -2.0, 5.0)).length() < 1e-12
        );

        let quarter_end = topo.add_vertex(Vertex::new(
            circle.evaluate(std::f64::consts::FRAC_PI_2),
            1e-7,
        ));
        let quarter = add_certified_curve_edge(
            &mut topo,
            seam,
            quarter_end,
            EdgeCurve::Circle(circle),
            (0.0, std::f64::consts::FRAC_PI_2),
        )
        .unwrap();
        let quarter_edge = topo.edge(quarter).unwrap();
        let range = quarter_edge.strict_domain().unwrap();
        let midpoint = quarter_edge.curve().evaluate_with_endpoints(
            f64::midpoint(range.0, range.1),
            topo.vertex(seam).unwrap().point(),
            topo.vertex(quarter_end).unwrap().point(),
        );
        let root_two = 2.0_f64.sqrt();
        let expected = center + Vec3::new(root_two, root_two, 0.0);
        assert!((midpoint - expected).length() < 1e-12);
    }

    #[test]
    #[allow(clippy::unwrap_used)]
    fn certified_nurbs_edge_preserves_reversed_endpoint_and_midpoint_oracles() {
        let curve = NurbsCurve::new(
            1,
            vec![2.0, 2.0, 5.0, 5.0],
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(3.0, 6.0, 0.0)],
            vec![1.0, 1.0],
        )
        .unwrap();
        let mut topo = Topology::new();
        let start = topo.add_vertex(Vertex::new(curve.evaluate(5.0), 1e-7));
        let end = topo.add_vertex(Vertex::new(curve.evaluate(2.0), 1e-7));
        let edge = add_certified_curve_edge(
            &mut topo,
            start,
            end,
            EdgeCurve::NurbsCurve(curve),
            (5.0, 2.0),
        )
        .unwrap();
        let edge = topo.edge(edge).unwrap();
        assert_eq!(edge.strict_domain().unwrap(), (5.0, 2.0));
        let midpoint = edge.curve().evaluate_with_endpoints(
            3.5,
            topo.vertex(start).unwrap().point(),
            topo.vertex(end).unwrap().point(),
        );
        assert!((midpoint - Point3::new(1.5, 3.0, 0.0)).length() < 1e-12);
    }

    #[test]
    #[allow(clippy::expect_used)]
    fn straight_contact_edge_does_not_match_curved_stripe_contact() {
        let start = Point3::new(0.0, 0.0, 0.0);
        let end = Point3::new(1.0, 0.0, 0.0);
        let curved = NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![start, Point3::new(0.5, 0.5, 0.0), end],
            vec![1.0, 1.0, 1.0],
        )
        .expect("valid quadratic NURBS");

        assert!(!contact_geometry_matches(
            &EdgeCurve::Line,
            start,
            end,
            &curved,
            1e-5,
        ));
    }
}

#[test]
#[allow(clippy::expect_used)]
fn straight_contact_matches_nonuniform_linear_nurbs() {
    let start = Point3::new(0.0, 0.0, 0.0);
    let end = Point3::new(1.0, 0.0, 0.0);
    let nonuniform = NurbsCurve::new(
        1,
        vec![0.0, 0.0, 0.5, 1.0, 1.0],
        vec![start, Point3::new(0.9, 0.0, 0.0), end],
        vec![1.0, 1.0, 1.0],
    )
    .expect("valid linear NURBS");

    assert!(contact_geometry_matches(
        &EdgeCurve::Line,
        start,
        end,
        &nonuniform,
        1e-5,
    ));
}
#[cfg(test)]
mod notch_tests {
    #![allow(clippy::expect_used)]

    use super::*;

    /// Build a planar n-gon face with unit tolerance, returning the face
    /// and its ordered vertex ids. Vertices run counter-clockwise seen from
    /// `+normal`.
    #[allow(clippy::unwrap_used)]
    fn make_ngon_face(
        topo: &mut Topology,
        corners: &[Point3],
        normal: Vec3,
    ) -> (FaceId, Vec<VertexId>) {
        let vertices: Vec<VertexId> = corners
            .iter()
            .map(|&point| topo.add_vertex(Vertex::new(point, 1e-7)))
            .collect();
        let edges: Vec<EdgeId> = vertices
            .iter()
            .enumerate()
            .map(|(i, &start)| {
                let end = vertices[(i + 1) % vertices.len()];
                topo.add_edge(Edge::new(start, end, EdgeCurve::Line))
            })
            .collect();
        let wire = topo.add_wire(
            Wire::new(
                edges
                    .iter()
                    .map(|&edge| OrientedEdge::new(edge, true))
                    .collect(),
                true,
            )
            .unwrap(),
        );
        let d = normal.dot(Vec3::new(corners[0].x(), corners[0].y(), corners[0].z()));
        let face = topo.add_face(Face::new(
            wire,
            Vec::new(),
            FaceSurface::Plane { normal, d },
        ));
        (face, vertices)
    }

    /// Assert a wire is a head-to-tail closed loop.
    #[allow(clippy::unwrap_used)]
    fn assert_wire_closed(topo: &Topology, wire_id: WireId) {
        let wire = topo.wire(wire_id).unwrap();
        let oes = wire.edges();
        for i in 0..oes.len() {
            let current = topo.edge(oes[i].edge()).unwrap();
            let next = topo.edge(oes[(i + 1) % oes.len()].edge()).unwrap();
            assert_eq!(
                oes[i].oriented_end(current),
                oes[(i + 1) % oes.len()].oriented_start(next),
                "wire disconnected at position {i}",
            );
        }
    }

    #[test]
    #[allow(clippy::unwrap_used)]
    fn notch_replaces_a_two_edge_box_corner() {
        let mut topo = Topology::new();
        let corners = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(2.0, 1.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ];
        let (face, vertices) = make_ngon_face(&mut topo, &corners, Vec3::new(0.0, 0.0, 1.0));
        // Oriented corner path in wire order: vertices[1] -> vertices[2] ->
        // vertices[3]. The arc must run from the path start to the path end.
        let arc = topo.add_edge(Edge::new(vertices[1], vertices[3], EdgeCurve::Line));
        let notched = notch_face_corner_with_arc(&mut topo, face, (arc, vertices[1], vertices[3]))
            .unwrap()
            .expect("two-edge corner must notch");
        let wire = topo.wire(topo.face(notched).unwrap().outer_wire()).unwrap();
        assert_eq!(wire.edges().len(), 3);
        assert!(
            wire.edges().iter().any(|oe| oe.edge() == arc),
            "notched wire must carry the arc edge"
        );
        assert_wire_closed(&topo, topo.face(notched).unwrap().outer_wire());
    }

    #[test]
    #[allow(clippy::unwrap_used)]
    fn notch_replaces_a_three_edge_split_corner() {
        // A concave-notch contact splits the corner edge twice, so the cap
        // reaches the arc endpoints over three straight edges
        // `from -> a -> b -> to`. The notch must consume all three so no
        // use-1 stub is left behind. No two-edge wire path shares the arc
        // endpoints, so only the len-3 scan can match.
        let mut topo = Topology::new();
        let corners = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(2.4, 0.2, 0.0),
            Point3::new(2.6, 0.4, 0.0),
            Point3::new(2.0, 1.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ];
        let (face, vertices) = make_ngon_face(&mut topo, &corners, Vec3::new(0.0, 0.0, 1.0));
        let arc = topo.add_edge(Edge::new(vertices[1], vertices[4], EdgeCurve::Line));
        let notched = notch_face_corner_with_arc(&mut topo, face, (arc, vertices[1], vertices[4]))
            .unwrap()
            .expect("three-edge split corner must notch");
        let wire = topo.wire(topo.face(notched).unwrap().outer_wire()).unwrap();
        assert_eq!(
            wire.edges().len(),
            4,
            "6-edge wire minus a 3-edge path plus the arc must leave 4 edges"
        );
        assert!(
            wire.edges().iter().any(|oe| oe.edge() == arc),
            "notched wire must carry the arc edge"
        );
        assert_wire_closed(&topo, topo.face(notched).unwrap().outer_wire());
    }

    #[test]
    #[allow(clippy::unwrap_used)]
    fn notch_refuses_an_arc_duplicating_a_surviving_edge() {
        // The direct edge vertices[0] -> vertices[1] already spans the arc's
        // endpoints: consuming the long way around (three edges) would leave
        // the arc plus that same direct edge as a degenerate lens, so the
        // notch must refuse.
        let mut topo = Topology::new();
        let corners = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(2.0, 1.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ];
        let (face, vertices) = make_ngon_face(&mut topo, &corners, Vec3::new(0.0, 0.0, 1.0));
        let arc = topo.add_edge(Edge::new(vertices[0], vertices[1], EdgeCurve::Line));
        assert!(
            notch_face_corner_with_arc(&mut topo, face, (arc, vertices[0], vertices[1]))
                .unwrap()
                .is_none(),
            "an arc duplicating a surviving edge must not notch"
        );
    }

    #[test]
    #[allow(clippy::unwrap_used)]
    fn notch_leaves_a_curved_path_alone() {
        // Every path between the arc endpoints contains a non-line edge (an
        // already-notched arc or a curved wall): no sharp corner exists to
        // notch, so the face must be left alone. (A single curved path is
        // not enough: the wire's other way around the same endpoints may
        // still be a notchable straight corner, which must keep working.)
        let mut topo = Topology::new();
        let v0 = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
        let v1 = topo.add_vertex(Vertex::new(Point3::new(2.0, 0.0, 0.0), 1e-7));
        let v2 = topo.add_vertex(Vertex::new(Point3::new(2.0, 1.0, 0.0), 1e-7));
        let v3 = topo.add_vertex(Vertex::new(Point3::new(0.0, 1.0, 0.0), 1e-7));
        let e0 = topo.add_edge(Edge::new(v0, v1, EdgeCurve::Line));
        let circle = remus_math::curves::Circle3D::new(
            Point3::new(2.0, 0.5, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            0.5,
        )
        .unwrap();
        let e1 = topo.add_edge(Edge::new(v1, v2, EdgeCurve::Circle(circle.clone())));
        let e2 = topo.add_edge(Edge::new(v2, v3, EdgeCurve::Line));
        let e3 = topo.add_edge(Edge::new(v3, v0, EdgeCurve::Circle(circle)));
        let wire = topo.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(e0, true),
                    OrientedEdge::new(e1, true),
                    OrientedEdge::new(e2, true),
                    OrientedEdge::new(e3, true),
                ],
                true,
            )
            .unwrap(),
        );
        let face = topo.add_face(Face::new(
            wire,
            Vec::new(),
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ));
        let arc = topo.add_edge(Edge::new(v1, v3, EdgeCurve::Line));
        assert!(
            notch_face_corner_with_arc(&mut topo, face, (arc, v1, v3))
                .unwrap()
                .is_none(),
            "a curved corner path must not notch"
        );
    }
}

/// The plane carried by `surface` as `(normal, d)`, or `None` for any other
/// surface. Exhaustive so a new `FaceSurface` variant is a compile error
/// here rather than a silent "not a plane".
#[must_use]
pub fn plane_of(surface: &remus_topology::face::FaceSurface) -> Option<(Vec3, f64)> {
    use remus_topology::face::FaceSurface;
    match surface {
        FaceSurface::Plane { normal, d } => Some((*normal, *d)),
        FaceSurface::Nurbs(_)
        | FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => None,
    }
}

/// The cylinder carried by `surface`, or `None` for any other surface.
/// Exhaustive for the same reason as [`plane_of`].
#[must_use]
pub fn cylinder_of(
    surface: &remus_topology::face::FaceSurface,
) -> Option<&remus_math::surfaces::CylindricalSurface> {
    use remus_topology::face::FaceSurface;
    match surface {
        FaceSurface::Cylinder(cylinder) => Some(cylinder),
        FaceSurface::Plane { .. }
        | FaceSurface::Nurbs(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => None,
    }
}
