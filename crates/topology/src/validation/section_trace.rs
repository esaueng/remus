//! Derived cylinder traces of exact perpendicular section edges.
//!
//! An [`EdgeCurve::PerpendicularCylinderSection`] edge stores no pcurve: no
//! `Curve2D` represents its trace on either supporting cylinder. Each
//! oriented use instead derives its trace from the edge's defining data, the
//! incident cylinder's own chart, the stored trim, the use's direction and
//! its (zero) periodic winding, through
//! `PerpendicularCylinderSectionCurve::cylinder_trace_point` and
//! `cylinder_trace_seams`.
//!
//! A use is validated, never assumed, when:
//!
//! * its face is a cylinder that is one of the carrier's two supports
//!   exactly (radius and axis bit for bit, either axis sign, its axis line
//!   meeting the other support's at the stored centre bit for bit) and whose
//!   chart resolves the trace; anything else is refused, not skipped;
//! * it stores no pcurve and no periodic lift (the derived trace is the only
//!   authority for the use, and its own lift is its branch);
//! * the trim is the edge's strict domain and the derived trace, its ends,
//!   the chart's evaluation there and the oriented vertices are finite;
//! * the chart's evaluation at each lifted end lies within the effective
//!   tolerance of the oriented vertex there (measured, as the legacy
//!   endpoint checks measure: a distance, not a certificate; taken with
//!   `hypot`, so no square under- or overflows at extreme scales);
//! * the lift is continuous over the use (it moves at most at unit rate,
//!   so its ends differ by at most the span) and its seam reading is well
//!   formed: crossings and touches in the use's direction, inside the use,
//!   each touch's window holding it.
//!
//! The trace between the ends is the carrier's closed form in the chart, so
//! no samples stand in for it; its rounding envelope is an estimate and no
//! bound is claimed from it. Over a solid, each section edge must have
//! exactly two derived uses, one on each support, running opposite ways.
//! Legacy edges are never visited here: callers dispatch on the carrier.

use std::collections::BTreeMap;
use std::f64::consts::TAU;

use remus_math::vec::Point3;

use super::{CurveUseValidationError, effective_edge_validation_tolerance, orientation_label};
use crate::Topology;
use crate::TopologyError;
use crate::coedge::{Coedge, PeriodicWinding};
use crate::edge::{EdgeCurve, EdgeId};
use crate::face::{FaceId, FaceSurface};

/// The stable label naming a derived trace where diagnostics name a pcurve.
const TRACE_LABEL: &str = "derived_section_trace";

/// One validated derived use of a section edge.
#[derive(Debug, Clone, Copy)]
struct DerivedUse {
    face: FaceId,
    forward: bool,
    /// Whether the use lies on the smaller support.
    small: bool,
    /// The use's direction counted with its face's orientation.
    outward_forward: bool,
}

/// The derived uses met so far, by section edge.
#[derive(Debug, Default)]
pub(super) struct SectionUses {
    by_edge: BTreeMap<EdgeId, Vec<DerivedUse>>,
}

fn unavailable(
    edge: EdgeId,
    face: FaceId,
    forward: bool,
    surface_type: &'static str,
) -> CurveUseValidationError {
    CurveUseValidationError::SameParameterProofUnavailable {
        edge,
        face,
        orientation: orientation_label(forward),
        pcurve_type: TRACE_LABEL,
        surface_type,
        edge_type: "perpendicular_cylinder_section",
    }
}

fn non_finite(
    edge: EdgeId,
    face: FaceId,
    forward: bool,
    component: &'static str,
) -> CurveUseValidationError {
    CurveUseValidationError::NonFinitePcurveUse {
        edge,
        face,
        orientation: orientation_label(forward),
        component,
    }
}

/// `|a − b|` without forming its square, which underflows to zero below
/// about `1e-154` and overflows above about `1e154`.
fn distance(a: Point3, b: Point3) -> f64 {
    let d = a - b;
    d.x().hypot(d.y()).hypot(d.z())
}

impl SectionUses {
    /// Validate `coedge`, a boundary use on `face_id`, if its edge is a
    /// section edge (`Ok(false)` for any other carrier, untouched), and
    /// record it for [`Self::finish`].
    ///
    /// # Errors
    ///
    /// A refusal or tolerance violation as the module notes list.
    pub(super) fn visit(
        &mut self,
        topo: &Topology,
        face_id: FaceId,
        coedge: &Coedge,
        tolerance: f64,
    ) -> Result<bool, CurveUseValidationError> {
        let edge_id = coedge.edge();
        let edge = topo.edge(edge_id)?;
        let EdgeCurve::PerpendicularCylinderSection(curve) = edge.curve() else {
            return Ok(false);
        };
        let forward = coedge.is_forward();
        let face = topo.face(face_id)?;
        let surface = face.surface();
        let refuse = || unavailable(edge_id, face_id, forward, surface.type_tag());
        let FaceSurface::Cylinder(cylinder) = surface else {
            return Err(refuse());
        };
        if coedge.pcurve().is_some() || coedge.periodic_winding() != PeriodicWinding::ZERO {
            return Err(refuse());
        }
        let (t0, t1) = edge.strict_domain()?;
        let use_ = if forward { (t0, t1) } else { (t1, t0) };
        let effective = effective_edge_validation_tolerance(topo, edge_id, tolerance)?;
        let start = topo.vertex(edge.start())?.point();
        let end = topo.vertex(edge.end())?.point();
        let oriented = if forward { [start, end] } else { [end, start] };

        let mut lifted = [(0.0, 0.0); 2];
        let mut max_deviation = 0.0_f64;
        for (slot, (t, vertex)) in lifted
            .iter_mut()
            .zip([use_.0, use_.1].into_iter().zip(oriented))
        {
            let Some((u, v)) = curve.cylinder_trace_point(cylinder, use_, t) else {
                return Err(refuse());
            };
            let on_chart = cylinder.evaluate(u, v);
            if !on_chart.0.iter().chain(&vertex.0).all(|c| c.is_finite()) {
                return Err(non_finite(
                    edge_id,
                    face_id,
                    forward,
                    "section_trace_evaluation",
                ));
            }
            let deviation = distance(on_chart, vertex);
            if !deviation.is_finite() {
                return Err(non_finite(edge_id, face_id, forward, "range_deviation"));
            }
            max_deviation = max_deviation.max(deviation);
            *slot = (u, v);
        }
        if max_deviation > effective {
            return Err(TopologyError::SameRangeExceeded {
                edge: edge_id,
                face: face_id,
                max_deviation,
                tolerance: effective,
            }
            .into());
        }

        // Both charts move the angle at most at unit rate, so a continuous
        // lift's ends lie within the span of each other (to rounding).
        let span = (use_.1 - use_.0).abs();
        let [(u0, _), (u1, _)] = lifted;
        let rounding = 1e-12 * (1.0 + u0.abs() + u1.abs() + span);
        if (u1 - u0).abs() > span + rounding || !(0.0..TAU).contains(&u0) {
            return Err(refuse());
        }
        let Some(seams) = curve.cylinder_trace_seams(cylinder, use_) else {
            return Err(refuse());
        };
        let (lo, hi) = (use_.0.min(use_.1), use_.0.max(use_.1));
        let rising = use_.1 > use_.0;
        let mut previous: Option<f64> = None;
        for &(t, window) in &seams {
            let inside = (lo..=hi).contains(&t);
            let ordered = previous.is_none_or(|p| if rising { p <= t } else { p >= t });
            let held = window.is_none_or(|(a, b)| lo <= a && a <= t && t <= b && b <= hi);
            if !(inside && ordered && held) {
                return Err(refuse());
            }
            previous = Some(t);
        }

        let small = cylinder.radius().to_bits() == curve.data().small_radius.to_bits();
        self.by_edge.entry(edge_id).or_default().push(DerivedUse {
            face: face_id,
            forward,
            small,
            outward_forward: forward != face.is_reversed(),
        });
        Ok(true)
    }

    /// Check that every section edge met has exactly two derived uses, one
    /// on each support, running opposite ways; return the number of
    /// validated uses.
    ///
    /// # Errors
    ///
    /// [`TopologyError::NonManifold`] for a missing, extra or same-way use,
    /// or a proof refusal when both uses lie on one support.
    pub(super) fn finish(self) -> Result<usize, CurveUseValidationError> {
        let mut validated = 0;
        for (edge, uses) in self.by_edge {
            let [first, second] = uses.as_slice() else {
                return Err(TopologyError::NonManifold {
                    reason: format!(
                        "section edge {edge:?} has {} derived cylinder uses (expected one per support)",
                        uses.len()
                    ),
                }
                .into());
            };
            if first.small == second.small {
                return Err(unavailable(edge, second.face, second.forward, "cylinder"));
            }
            if first.outward_forward == second.outward_forward {
                return Err(TopologyError::NonManifold {
                    reason: format!(
                        "section edge {edge:?} is used the same way by faces {:?} and {:?}",
                        first.face, second.face
                    ),
                }
                .into());
            }
            validated += 2;
        }
        Ok(validated)
    }
}

#[cfg(test)]
mod tests;
