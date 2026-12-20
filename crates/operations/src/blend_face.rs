//! Per-face rolling-ball recognition with a whole-face bound (imported
//! feature editing, layer 3).
//!
//! [`recognize_blend_face`] reads one NURBS face as a candidate
//! constant-radius rolling-ball blend between two analytic supports, or
//! refuses it with a typed reason. Read-only: nothing is written to the
//! topology, and a reading authorizes nothing. It is analysis for a later
//! step to check against its own conditions.
//!
//! # What is bounded, and what is not
//!
//! The candidate form is the canal surface of radius `R` about the ball's
//! centre curve `C = {x : s₁(x) = R, s₂(x) = R}`, where `sᵢ` is the signed
//! distance from support `i`, positive on the ball's side. It is the union
//! of the *full* characteristic circles `K(c)`, `c ∈ C`: radius `R` about
//! `c` in the plane square to `C` there. The reading's `deviation_bound` is
//! a one-way upper bound, over the face's whole surface domain: every point
//! of the face lies within it of some point of some such circle. That is
//! all it proves:
//!
//! - It is not a bound to the blend's own arc between the two contact rails.
//!   A full circle also holds the far arc, which runs round the centre away
//!   from both supports, so a face on that far arc, or straying onto it,
//!   reads within the bound too.
//! - It is not two-way: nothing shows that the face covers the canal
//!   surface between the contacts. The face's sides may stop short of the
//!   contact rails (imported bands do, by up to about 0.014 rad of section
//!   angle at R10) or run past them.
//! - The contact rails themselves are neither found nor certified.
//!
//! The supports are identified from samples alone: the faces next to the
//! band whose carrier lies within a small distance of sampled points along
//! two opposite sides of the domain, with the band's sampled normal near
//! theirs there. Nothing proves the band meets them, or meets them
//! tangentially, between samples; they are candidates, hence the reading's
//! `candidate_supports`.
//!
//! Samples choose the candidate (the supports, the parameter layout and the
//! radius) and never qualify it. The bound is proven patch by patch:
//!
//! 1. The face's NURBS is cut into rational Bézier patches, each row of a
//!    patch a section across the band.
//! 2. A centre segment is certified within `δ_C` of `C` at every point by
//!    the Kantorovich theorem for the Gauss–Newton map of
//!    `(s₁ − R, s₂ − R)`, with closed-form bounds on the supports'
//!    derivatives ([`support`]). The unit tangent of `C` along the segment
//!    is read as the interpolation of its end values, within a closed-form
//!    bound on its second derivative.
//! 3. A polynomial `σ(u, s)` places on that segment the centre each point
//!    of the patch is compared with. The Bernstein coefficients of
//!    `|P − W c(σ)|² − R² W²` and `(P − W c(σ)) · T(σ)` (`P/W` the patch in
//!    homogeneous form) bound how far the patch lies from radius `R` and
//!    from the plane square to `C` at that centre ([`bernstein`]). Together
//!    they bound the distance to the characteristic circle there. Every
//!    choice of segment and `σ` gives a sound bound, so the least is kept.
//!    The candidates are the segment between the centres solved at the
//!    patch's two end rows (`σ` the row parameter); one centre for the whole
//!    patch, at either end (a run-out tip, where the supports turn tangent
//!    and no centre can be certified, is bounded against the other end, so
//!    a bulge at the tip shows in the bound); and, for a band whose sections
//!    lean off `C`'s normal planes (a fitted band), the segment between the
//!    centres whose planes hold the patch's corner and middle points, with
//!    `σ` interpolating their places, quadratic across the band.
//! 4. The patch with the largest bound is split first (de Casteljau), along
//!    the band, or across it when splits along stop helping, until every
//!    bound is within the recognized tier or splitting stops improving the
//!    largest (its bound is then the face's), within a work budget. A
//!    child keeps its parent's bound when its own is larger.
//!
//! Rounding is charged: Bernstein coefficients carry a companion bound of
//! their arithmetic, centres a residual charge, and the patch geometry a
//! charge for every split and the move into a frame at the patch's centre.
//!
//! The bound covers the face's whole surface domain, so a face trimmed well
//! inside its carrier is bounded over the untrimmed carrier: conservative,
//! and possibly a refusal where the trimmed face alone would qualify.
//!
//! # Tiers
//!
//! The exactness policy's tiers: recognized up to `t₁ = max(0.01, 1e-3 R)`,
//! approximate up to `t₂ = max(t₁, 1e-2 R)` (both in the model's length
//! unit). A face whose proven bound stays past `t₂` is refused: either it is
//! no blend, or this bound could not show it is one. Both fail closed. A
//! tier names where the one-way bound falls and nothing else: it certifies
//! no contact, no arc extent and no edit.
//!
//! Tier: core (read-only analysis of live topology; no binding yet).

// `!(x > 0.0)` is meant: a NaN fails the test and the face is refused.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

mod bernstein;
mod support;
#[cfg(test)]
mod tests;

use std::cmp::Ordering;
use std::collections::{BTreeMap, BinaryHeap};
use std::fmt;

use remus_math::compact_sort::CompactSort;
use remus_math::nurbs::decompose::surface_to_bezier_patches;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::adjacency::AdjacencyIndex;
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use self::bernstein::Poly;
use self::support::{Carrier, Support};
use crate::OperationsError;

/// The two tolerance tiers for a blend of radius `R`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BlendFaceLimits {
    /// `t₁ = max(0.01, 1e-3 R)`: within it the face is recognized.
    pub recognized: f64,
    /// `t₂ = max(t₁, 1e-2 R)`: within it the face is approximate.
    pub approximate: f64,
}

impl BlendFaceLimits {
    /// The policy's limits for radius `radius`.
    #[must_use]
    pub fn for_radius(radius: f64) -> Self {
        let recognized = 0.01_f64.max(1e-3 * radius);
        Self {
            recognized,
            approximate: recognized.max(1e-2 * radius),
        }
    }
}

/// The tier a bounded face falls in.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BlendFaceTier {
    /// The one-way bound is within `t₁`.
    Recognized,
    /// The one-way bound is within `t₂` but past `t₁`.
    Approximate,
}

/// A face read as a candidate rolling-ball blend, with its one-way bound.
///
/// See the [module documentation](crate::blend_face) for exactly what is proven: the
/// bound only; the supports, radius and convexity are read from samples.
#[derive(Debug, Clone, PartialEq)]
pub struct BlendFaceReading {
    /// The face.
    pub face: FaceId,
    /// The two supports the ball is taken to roll on, identified from
    /// samples (not certified): the neighbours on the carrier sampled along
    /// the face's first section end, then those on the carrier sampled along
    /// its last (one carrier may be split into several faces). The bound is
    /// proven against these carriers; nothing proves the face meets them.
    pub candidate_supports: [Vec<FaceId>; 2],
    /// The measured radius (a candidate from section samples; the bound is
    /// proven for exactly this radius).
    pub radius: f64,
    /// Whether the ball lies in the material (a round) rather than outside
    /// it (a fillet), read at one sampled point of the face (the middle of
    /// the band, or another station along it where the middle's normal or
    /// centre is not defined) by the side of its tangent plane the centre
    /// lies on. Not certified.
    pub convex: bool,
    /// One-way upper bound, over the whole surface domain: every point of
    /// the face lies within it of a full characteristic circle of the canal
    /// surface of `radius` about these carriers' centre curve. Not a bound
    /// to the blend's arc between its contacts, and not two-way.
    pub deviation_bound: f64,
    /// The tier the bound falls in.
    pub tier: BlendFaceTier,
    /// The tier limits for `radius`.
    pub limits: BlendFaceLimits,
    /// Patches the bound was proven on, after splitting.
    pub patches: usize,
}

/// Why a face is not read as a blend.
#[derive(Debug, Clone, PartialEq)]
pub enum BlendFaceRefusalReason {
    /// The face is analytic: this recognizer reads NURBS faces only.
    NotFreeform,
    /// No two opposite sides of the face's domain lie tangent along two
    /// different analytic neighbours. `freeform` lists the face's NURBS
    /// neighbours, which this recognizer does not read as supports.
    NoSupports {
        /// NURBS neighbours that might be supports.
        freeform: Vec<FaceId>,
    },
    /// The section rows give no radius (they are straight, or centres on the
    /// supports cannot be solved).
    NoRadius,
    /// The proven bound is past the approximate tier: the face lies farther
    /// than `t₂` from the canal surface's characteristic circles somewhere,
    /// or the bound could not be brought within `t₂` by splitting (it is an
    /// upper bound).
    NotWithinBound {
        /// The measured radius.
        radius: f64,
        /// The bound reached (after splitting within the budget).
        bound: f64,
        /// The approximate tier's limit `t₂`.
        limit: f64,
    },
    /// Part of the face could not be bounded (no centre certified at either
    /// end of a patch, or the work budget spent), or, the bound being within
    /// the tiers, which side of the face the ball lies on could not be read
    /// at any station.
    Undecided {
        /// The measured radius.
        radius: f64,
        /// What stopped the bound.
        reason: &'static str,
    },
}

/// A face refused, with the reason.
#[derive(Debug, Clone, PartialEq)]
pub struct BlendFaceRefusal {
    /// The face.
    pub face: FaceId,
    /// Why.
    pub reason: BlendFaceRefusalReason,
}

impl fmt::Display for BlendFaceRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let face = self.face.index();
        match &self.reason {
            BlendFaceRefusalReason::NotFreeform => {
                write!(f, "face {face} is analytic, not a freeform blend candidate")
            }
            BlendFaceRefusalReason::NoSupports { freeform } => {
                write!(
                    f,
                    "face {face} has no two opposite sides tangent along analytic supports"
                )?;
                if !freeform.is_empty() {
                    let names: Vec<String> =
                        freeform.iter().map(|g| g.index().to_string()).collect();
                    write!(
                        f,
                        " (freeform neighbours {} are not read)",
                        names.join(", ")
                    )?;
                }
                Ok(())
            }
            BlendFaceRefusalReason::NoRadius => {
                write!(f, "face {face}: its sections give no rolling-ball radius")
            }
            BlendFaceRefusalReason::NotWithinBound {
                radius,
                bound,
                limit,
            } => write!(
                f,
                "face {face}: bound {bound:.3e} from a rolling ball of radius {radius:.6} \
                 is past the approximate limit {limit:.3e}"
            ),
            BlendFaceRefusalReason::Undecided { radius, reason } => write!(
                f,
                "face {face}: rolling ball of radius {radius:.6} unproven: {reason}"
            ),
        }
    }
}

/// The result for one face.
pub type BlendFaceResult = Result<BlendFaceReading, BlendFaceRefusal>;

/// Read every NURBS face of `solid` (outer and inner shells).
///
/// # Errors
///
/// A topology lookup failing.
pub fn recognize_blend_faces(
    topo: &Topology,
    solid: SolidId,
) -> Result<Vec<BlendFaceResult>, OperationsError> {
    let adjacency = AdjacencyIndex::build(topo, solid)?;
    let mut results = Vec::new();
    for face in solid_faces(topo, solid)? {
        if matches!(topo.face(face)?.surface(), FaceSurface::Nurbs(_)) {
            results.push(read_face(topo, &adjacency, face)?);
        }
    }
    Ok(results)
}

/// Read one face of `solid` as a rolling-ball blend.
///
/// # Errors
///
/// [`OperationsError::InvalidInput`] when `face` is not a face of `solid`
/// (its outer or inner shells); a topology lookup failing.
pub fn recognize_blend_face(
    topo: &Topology,
    solid: SolidId,
    face: FaceId,
) -> Result<BlendFaceResult, OperationsError> {
    if !solid_faces(topo, solid)?.contains(&face) {
        return Err(OperationsError::InvalidInput {
            reason: format!(
                "blend face recognition: face {} is not a face of solid {}",
                face.index(),
                solid.index()
            ),
        });
    }
    let adjacency = AdjacencyIndex::build(topo, solid)?;
    read_face(topo, &adjacency, face)
}

/// Samples per domain side when looking for supports.
const SIDE_SAMPLES: usize = 17;
/// Farthest a side may lie from a support's carrier (in the model's length
/// unit, or `1e-5` of the face's coordinates when larger). Only chooses the
/// candidate: imported rails stray a few tenths of a micron (the R10 tee
/// fixture's by 3.9e-4).
const SIDE_NEAR: f64 = 1e-3;
/// Largest angle between the face's normal and a support's along a side.
const TANGENT_ANGLE: f64 = 0.03;
/// Rows sampled for the radius estimate.
const RADIUS_ROWS: usize = 15;
/// Points per row for the radius estimate.
const ROW_POINTS: usize = 9;
/// Deepest split along the spine (run-out tips need many).
const MAX_SPINE_DEPTH: u32 = 28;
/// Deepest split across the band.
const MAX_SECTION_DEPTH: u32 = 6;
/// Newton moves of a station toward the centre whose plane holds a point.
const MATCH_STEPS: usize = 4;
/// Patches examined per face, at most.
const WORK_BUDGET: usize = 200_000;
/// A split that keeps this fraction of its parent's bound has stalled.
const STALLED: f64 = 0.8;
/// Stalled splits in a row after which a patch's bound is final.
const STALL_LIMIT: u32 = 3;
/// Where along the spine the ball's side is read, in order: the middle,
/// then stations either side of it, all clear of the ends (a run-out tip
/// has no normal and no certain centre).
const CONVEXITY_STATIONS: [f64; 7] = [0.5, 0.375, 0.625, 0.25, 0.75, 0.125, 0.875];

fn refusal(face: FaceId, reason: BlendFaceRefusalReason) -> BlendFaceResult {
    Err(BlendFaceRefusal { face, reason })
}

fn read_face(
    topo: &Topology,
    adjacency: &AdjacencyIndex,
    face: FaceId,
) -> Result<BlendFaceResult, OperationsError> {
    let data = topo.face(face)?;
    let FaceSurface::Nurbs(surface) = data.surface() else {
        return Ok(refusal(face, BlendFaceRefusalReason::NotFreeform));
    };
    let mut analytic = Vec::new();
    let mut freeform = Vec::new();
    for &neighbour in adjacency.neighbors_of_face(face) {
        if neighbour == face {
            continue;
        }
        match Carrier::of(topo.face(neighbour)?.surface()) {
            Some(carrier) => analytic.push((neighbour, carrier)),
            None => freeform.push(neighbour),
        }
    }
    let Some(layout) = find_layout(surface, &analytic) else {
        return Ok(refusal(
            face,
            BlendFaceRefusalReason::NoSupports { freeform },
        ));
    };
    let band = Band {
        surface,
        layout: layout.clone(),
    };
    let Some(radius) = band.radius() else {
        return Ok(refusal(face, BlendFaceRefusalReason::NoRadius));
    };
    let limits = BlendFaceLimits::for_radius(radius);
    let bound = match band.bound(radius, limits) {
        Ok(bound) => bound,
        Err(Unproven::Exceeded(bound)) => {
            return Ok(refusal(
                face,
                BlendFaceRefusalReason::NotWithinBound {
                    radius,
                    bound,
                    limit: limits.approximate,
                },
            ));
        }
        Err(Unproven::Undecided(reason)) => {
            return Ok(refusal(
                face,
                BlendFaceRefusalReason::Undecided { radius, reason },
            ));
        }
    };
    let tier = if bound.value <= limits.recognized {
        BlendFaceTier::Recognized
    } else if bound.value <= limits.approximate {
        BlendFaceTier::Approximate
    } else {
        return Ok(refusal(
            face,
            BlendFaceRefusalReason::NotWithinBound {
                radius,
                bound: bound.value,
                limit: limits.approximate,
            },
        ));
    };
    // Read only once the bound stands, so a refusal on the bound is never
    // hidden behind this one.
    let convex = match band.convex(radius, data.is_reversed()) {
        Ok(convex) => convex,
        Err(reason) => {
            return Ok(refusal(
                face,
                BlendFaceRefusalReason::Undecided { radius, reason },
            ));
        }
    };
    Ok(Ok(BlendFaceReading {
        face,
        candidate_supports: layout.faces,
        radius,
        convex,
        deviation_bound: bound.value,
        tier,
        limits,
        patches: bound.patches,
    }))
}

/// Which parameter runs across the band, and the supports at its ends.
#[derive(Debug, Clone)]
struct Layout {
    /// `true` when `u` runs across the band (rows are `v = const`).
    section_is_u: bool,
    faces: [Vec<FaceId>; 2],
    supports: [Support; 2],
}

/// The face read through its layout: `at(a, t)` is the point at section
/// parameter `a` on the row at spine parameter `t`.
struct Band<'a> {
    surface: &'a NurbsSurface,
    layout: Layout,
}

/// Find two opposite sides of the domain lying tangent along two different
/// analytic neighbours (samples: this only chooses the candidate).
fn find_layout(surface: &NurbsSurface, analytic: &[(FaceId, Carrier)]) -> Option<Layout> {
    let (u0, u1) = surface.domain_u();
    let (v0, v1) = surface.domain_v();
    let scale = net_scale(surface);
    // Neighbours on one carrier are one support.
    let mut groups: Vec<(Vec<FaceId>, Carrier)> = Vec::new();
    for &(face, carrier) in analytic {
        match groups.iter_mut().find(|(_, seen)| seen.same(&carrier)) {
            Some((faces, _)) => faces.push(face),
            None => groups.push((vec![face], carrier)),
        }
    }
    let side_on = |section_is_u: bool, at_start: bool| -> Vec<usize> {
        (0..groups.len())
            .filter(|&k| {
                side_lies_on(
                    surface,
                    section_is_u,
                    at_start,
                    groups[k].1,
                    scale,
                    (u0, u1, v0, v1),
                )
            })
            .collect()
    };
    for section_is_u in [true, false] {
        let first = side_on(section_is_u, true);
        let last = side_on(section_is_u, false);
        for &a in &first {
            for &b in &last {
                if a == b {
                    continue;
                }
                let (a_mid, t_mid) = if section_is_u {
                    (u0.midpoint(u1), v0.midpoint(v1))
                } else {
                    (v0.midpoint(v1), u0.midpoint(u1))
                };
                let mid = if section_is_u {
                    surface.evaluate(a_mid, t_mid)
                } else {
                    surface.evaluate(t_mid, a_mid)
                };
                let orient = |carrier: Carrier| -> Option<Support> {
                    let probe = Support { carrier, sign: 1.0 };
                    let (raw, _) = probe.eval(mid)?;
                    (raw.abs() > 1e-9 * scale).then_some(Support {
                        carrier,
                        sign: raw.signum(),
                    })
                };
                if let (Some(sa), Some(sb)) = (orient(groups[a].1), orient(groups[b].1)) {
                    return Some(Layout {
                        section_is_u,
                        faces: [groups[a].0.clone(), groups[b].0.clone()],
                        supports: [sa, sb],
                    });
                }
            }
        }
    }
    None
}

/// The largest coordinate of a surface's control net.
fn net_scale(surface: &NurbsSurface) -> f64 {
    surface
        .control_points()
        .iter()
        .flatten()
        .map(|p| p.x().abs().max(p.y().abs()).max(p.z().abs()))
        .fold(1.0, f64::max)
}

/// Whether the side `section = start/end` lies on `carrier` with the
/// surface tangent to it (sampled; normals undefined at a collapsed point
/// are skipped).
fn side_lies_on(
    surface: &NurbsSurface,
    section_is_u: bool,
    at_start: bool,
    carrier: Carrier,
    scale: f64,
    (u0, u1, v0, v1): (f64, f64, f64, f64),
) -> bool {
    let probe = Support { carrier, sign: 1.0 };
    let near = SIDE_NEAR.max(1e-5 * scale);
    let (mut normals, mut kinked) = (0, 0);
    for k in 0..SIDE_SAMPLES {
        // Off the grid's middles, clear of the side's ends (a run-out tip);
        // a sample on a knot where a walked band repeats a column has no
        // normal there (a kink), so a few may disagree.
        #[allow(clippy::cast_precision_loss)]
        let f = (k as f64 + 0.437) / SIDE_SAMPLES as f64;
        let (u, v) = if section_is_u {
            (if at_start { u0 } else { u1 }, f.mul_add(v1 - v0, v0))
        } else {
            (f.mul_add(u1 - u0, u0), if at_start { v0 } else { v1 })
        };
        let (point, normal) = surface.point_and_normal(u, v);
        let Some((raw, gradient)) = probe.eval(point) else {
            return false;
        };
        // Where the section collapses to a point (a run-out tip) the
        // surface normal is not defined: only the distance is read there.
        let across = if section_is_u {
            surface.evaluate(if at_start { u1 } else { u0 }, v)
        } else {
            surface.evaluate(u, if at_start { v1 } else { v0 })
        };
        let normal = normal
            .ok()
            .filter(|_| (across - point).length() > 1e-6 * scale);
        if raw.abs() > near {
            return false;
        }
        if let Some(normal) = normal {
            if normal.cross(gradient).length() > TANGENT_ANGLE.sin() {
                kinked += 1;
            }
            normals += 1;
        }
    }
    normals >= 3 && kinked * 8 <= normals
}

/// A solved point of the centre curve.
#[derive(Debug, Clone, Copy)]
struct Station {
    centre: Point3,
    /// Unit tangent of the centre curve, `ĝ₁ × ĝ₂` normalized.
    tangent: Vec3,
}

/// A net with its proven bound (`∞` when unproven), ordered by the bound.
struct Scored {
    value: f64,
    net: Net,
}

impl PartialEq for Scored {
    fn eq(&self, other: &Self) -> bool {
        self.value.total_cmp(&other.value) == Ordering::Equal
    }
}

impl Eq for Scored {}

impl PartialOrd for Scored {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Scored {
    fn cmp(&self, other: &Self) -> Ordering {
        self.value.total_cmp(&other.value)
    }
}

/// The proven bound and the patches it was proven on.
struct Bound {
    value: f64,
    patches: usize,
}

enum Unproven {
    Exceeded(f64),
    Undecided(&'static str),
}

/// A rational Bézier patch: homogeneous `(w x, w y, w z, w)` control
/// points, rows `[section][spine]`, and its spine range.
#[derive(Debug, Clone)]
struct Net {
    points: Vec<Vec<[f64; 4]>>,
    spine: (f64, f64),
    depth_section: u32,
    depth_spine: u32,
    /// The parent's bound, to see a split stop improving.
    parent: f64,
    /// Splits in a row that kept most of their parent's bound.
    stalls: u32,
}

impl Band<'_> {
    fn domains(&self) -> ((f64, f64), (f64, f64)) {
        if self.layout.section_is_u {
            (self.surface.domain_u(), self.surface.domain_v())
        } else {
            (self.surface.domain_v(), self.surface.domain_u())
        }
    }

    fn at(&self, a: f64, t: f64) -> Point3 {
        if self.layout.section_is_u {
            self.surface.evaluate(a, t)
        } else {
            self.surface.evaluate(t, a)
        }
    }

    /// The centre on `C` for the row at spine parameter `t`, solved from the
    /// row's point on the first support.
    fn station(&self, t: f64, radius: f64) -> Option<Station> {
        let ((a0, _), _) = self.domains();
        let foot = self.at(a0, t);
        let (_, gradient) = self.layout.supports[0].eval(foot)?;
        solve_centre(&self.layout.supports, foot + gradient * radius, radius)
    }

    /// The radius from section samples: circumradius first, then each row's
    /// mean distance from its solved centre, twice (median over rows).
    fn radius(&self) -> Option<f64> {
        let ((a0, a1), (t0, t1)) = self.domains();
        // Rows at the spine's interior knots where it has them (a walked
        // band's stations, where its sections are exact), else evenly.
        let knots = if self.layout.section_is_u {
            self.surface.knots_v()
        } else {
            self.surface.knots_u()
        };
        let mut interior: Vec<f64> = knots
            .iter()
            .copied()
            .filter(|&k| k > t0 && k < t1)
            .collect();
        interior.dedup();
        let rows: Vec<f64> = if interior.len() >= RADIUS_ROWS {
            (0..RADIUS_ROWS)
                .map(|k| interior[(2 * k + 1) * interior.len() / (2 * RADIUS_ROWS)])
                .collect()
        } else {
            (1..=RADIUS_ROWS)
                .map(|k| {
                    #[allow(clippy::cast_precision_loss)]
                    let f = k as f64 / (RADIUS_ROWS + 1) as f64;
                    f.mul_add(t1 - t0, t0)
                })
                .collect()
        };
        let row_point = |t: f64, k: usize| {
            #[allow(clippy::cast_precision_loss)]
            let f = k as f64 / (ROW_POINTS - 1) as f64;
            self.at(f.mul_add(a1 - a0, a0), t)
        };
        let mut estimates: Vec<f64> = rows
            .iter()
            .filter_map(|&t| {
                circumradius(
                    row_point(t, 0),
                    row_point(t, ROW_POINTS / 2),
                    row_point(t, ROW_POINTS - 1),
                )
            })
            .collect();
        let mut radius = median(&mut estimates)?;
        for _ in 0..2 {
            let mut measured: Vec<f64> = rows
                .iter()
                .filter_map(|&t| {
                    let station = self.station(t, radius)?;
                    #[allow(clippy::cast_precision_loss)]
                    let mean = (0..ROW_POINTS)
                        .map(|k| (row_point(t, k) - station.centre).length())
                        .sum::<f64>()
                        / ROW_POINTS as f64;
                    Some(mean)
                })
                .collect();
            if measured.len() * 2 < rows.len() {
                return None;
            }
            radius = median(&mut measured)?;
        }
        (radius.is_finite() && radius > 0.0).then_some(radius)
    }

    /// Whether the ball lies in the material: its centre on the face's
    /// inner side, read at the middle of the band's section on the first
    /// station of [`CONVEXITY_STATIONS`] where it is decided. Fails closed
    /// when no station decides it.
    fn convex(&self, radius: f64, reversed: bool) -> Result<bool, &'static str> {
        let ((a0, a1), (t0, t1)) = self.domains();
        let a = a0.midpoint(a1);
        CONVEXITY_STATIONS
            .iter()
            .find_map(|&f| self.convex_at(a, f.mul_add(t1 - t0, t0), radius, reversed))
            .ok_or("which side of the face the ball lies on is not decided at any station")
    }

    /// The ball's side at `(a, t)`, or `None` when the face's normal or the
    /// station's centre is not defined there, or the side is not decided.
    fn convex_at(&self, a: f64, t: f64, radius: f64, reversed: bool) -> Option<bool> {
        let (u, v) = if self.layout.section_is_u {
            (a, t)
        } else {
            (t, a)
        };
        let (point, normal) = self.surface.point_and_normal(u, v);
        let normal = normal.ok()?;
        let station = self.station(t, radius)?;
        let outward = if reversed { -normal } else { normal };
        decided_side((station.centre - point).dot(outward), radius)
    }

    /// The whole-face bound: the largest of the patch bounds, refining the
    /// patch with the largest bound first until it settles (within `t₁`,
    /// or its splits stop improving) or the budget is spent. Every patch
    /// bound is proven, so the largest is the face's bound at any point.
    fn bound(&self, radius: f64, limits: BlendFaceLimits) -> Result<Bound, Unproven> {
        let patches = surface_to_bezier_patches(self.surface)
            .map_err(|_| Unproven::Undecided("the surface does not split into Bézier patches"))?;
        let nets: Vec<Net> = patches
            .iter()
            .map(|patch| self.net(patch))
            .collect::<Option<_>>()
            .ok_or(Unproven::Undecided(
                "a Bézier patch has a weight that is not positive",
            ))?;
        let mut stations: BTreeMap<u64, Option<Station>> = BTreeMap::new();
        let mut station = |t: f64| {
            *stations
                .entry(t.to_bits())
                .or_insert_with(|| self.station(t, radius))
        };
        let mut evaluate = |net: Net| -> Scored {
            let ends = (station(net.spine.0), station(net.spine.1));
            // A parent's bound holds on each half too.
            let value = bound_net(&net, ends, &self.layout.supports, radius)
                .map_or(net.parent, |value| value.min(net.parent));
            Scored { value, net }
        };
        let mut heap: BinaryHeap<Scored> = nets.into_iter().map(&mut evaluate).collect();
        let mut examined = heap.len();
        while let Some(worst) = heap.pop() {
            let value = worst.value;
            let net = &worst.net;
            // Splits in a row that kept most of their parent's bound: after
            // two, try across the band; after three, the bound there is
            // the face's own deviation.
            let stalls = if value.is_finite() && value > STALLED * net.parent {
                net.stalls + 1
            } else {
                0
            };
            let at_floor =
                net.depth_spine >= MAX_SPINE_DEPTH && net.depth_section >= MAX_SECTION_DEPTH;
            let spent = examined >= WORK_BUDGET;
            if value <= limits.recognized
                || (value.is_finite() && (stalls >= STALL_LIMIT || at_floor || spent))
            {
                if value > limits.approximate {
                    return Err(Unproven::Exceeded(value));
                }
                return Ok(Bound {
                    value,
                    patches: heap.len() + 1,
                });
            }
            if spent || at_floor {
                return Err(Unproven::Undecided(if spent {
                    "the work budget was spent before every patch had a certified centre"
                } else {
                    "no centre on the supports could be certified at either end of a patch"
                }));
            }
            let split_section = net.depth_section < MAX_SECTION_DEPTH
                && (net.depth_spine >= MAX_SPINE_DEPTH || stalls + 1 == STALL_LIMIT);
            for child in split(net, split_section, value, stalls) {
                heap.push(evaluate(child));
                examined += 1;
            }
        }
        Ok(Bound {
            value: 0.0,
            patches: 0,
        })
    }

    /// A Bézier patch as a homogeneous net in the band's layout.
    fn net(&self, patch: &remus_math::nurbs::decompose::BezierPatch) -> Option<Net> {
        let points = patch.surface.control_points();
        let weights = patch.surface.weights();
        let (rows, cols) = (points.len(), points[0].len());
        let homogeneous = |i: usize, j: usize| -> Option<[f64; 4]> {
            let (p, w) = (points[i][j], weights[i][j]);
            (w.is_finite() && w > 0.0).then_some([w * p.x(), w * p.y(), w * p.z(), w])
        };
        let net: Option<Vec<Vec<[f64; 4]>>> = if self.layout.section_is_u {
            (0..rows)
                .map(|i| (0..cols).map(|j| homogeneous(i, j)).collect())
                .collect()
        } else {
            (0..cols)
                .map(|j| (0..rows).map(|i| homogeneous(i, j)).collect())
                .collect()
        };
        Some(Net {
            points: net?,
            spine: if self.layout.section_is_u {
                patch.v_range
            } else {
                patch.u_range
            },
            depth_section: 0,
            depth_spine: 0,
            parent: f64::INFINITY,
            stalls: 0,
        })
    }
}

/// The ball's side from the centre's offset `side` along the face's outward
/// normal: inside the material (`true`) when negative. On a rolling ball the
/// centre lies a whole radius off the tangent plane, so an offset under half
/// the radius (or not finite) decides nothing.
fn decided_side(side: f64, radius: f64) -> Option<bool> {
    (side.is_finite() && side.abs() > 0.5 * radius).then_some(side < 0.0)
}

/// The circumradius of three points, or `None` when they are collinear.
fn circumradius(a: Point3, b: Point3, c: Point3) -> Option<f64> {
    let (ab, ac, bc) = (b - a, c - a, c - b);
    let area2 = ab.cross(ac).length();
    if !(area2 > 1e-12 * ab.length() * ac.length()) {
        return None;
    }
    Some(ab.length() * ac.length() * bc.length() / (2.0 * area2))
}

fn median(values: &mut [f64]) -> Option<f64> {
    if values.is_empty() {
        return None;
    }
    values.compact_sort_by(f64::total_cmp);
    Some(values[values.len() / 2])
}

/// Solve `s₁ = s₂ = R` from `guess`, staying in the plane through `guess`
/// square to the curve there (Newton on three equations).
fn solve_centre(supports: &[Support; 2], guess: Point3, radius: f64) -> Option<Station> {
    let (_, g1) = supports[0].eval(guess)?;
    let (_, g2) = supports[1].eval(guess)?;
    let plane = g1.cross(g2).normalize().ok()?;
    let mut x = guess;
    let scale = radius + magnitude(guess);
    // Near a run-out tip the system is ill-conditioned and the steps stop
    // shrinking at rounding level: keep the iterate with the least
    // residual. The certificate reads the residual of what is returned.
    let mut best: Option<(f64, Point3)> = None;
    for _ in 0..40 {
        let (s1, g1) = supports[0].eval(x)?;
        let (s2, g2) = supports[1].eval(x)?;
        let f = [s1 - radius, s2 - radius, (x - guess).dot(plane)];
        let residual = f[0].abs().max(f[1].abs());
        if best.is_none_or(|(least, _)| residual < least) {
            best = Some((residual, x));
        }
        let Some(step) = solve3([g1, g2, plane], f) else {
            break;
        };
        x = x - step;
        if step.length() <= 4.0 * f64::EPSILON * scale {
            break;
        }
    }
    let (residual, x) = best?;
    if residual > 1e-9 * scale {
        return None;
    }
    let (_, g1) = supports[0].eval(x)?;
    let (_, g2) = supports[1].eval(x)?;
    let tangent = g1.cross(g2).normalize().ok()?;
    Some(Station { centre: x, tangent })
}

/// Solve `M d = f` for the rows of `M` (Cramer's rule).
fn solve3(rows: [Vec3; 3], f: [f64; 3]) -> Option<Vec3> {
    let [a, b, c] = rows;
    let det = a.dot(b.cross(c));
    if !(det.abs() > 1e-14) {
        return None;
    }
    // Columns of the inverse are the cross products of the rows.
    let inverse = [b.cross(c), c.cross(a), a.cross(b)];
    let d = inverse[0] * f[0] + inverse[1] * f[1] + inverse[2] * f[2];
    Some(d * (1.0 / det))
}

fn magnitude(p: Point3) -> f64 {
    p.x().abs().max(p.y().abs()).max(p.z().abs())
}

/// The certified link between a patch's rows and the centre curve: affine
/// (or constant) centre and tangent with their errors.
struct Certified {
    c0: Point3,
    c1: Point3,
    t0: Vec3,
    t1: Vec3,
    /// Every point of the segment lies within this of a centre on `C`.
    delta_c: f64,
    /// The tangent read there lies within this of that centre's.
    delta_t: f64,
}

/// Certify the segment `[c0, c1]` against `C` (Kantorovich), with the
/// tangent interpolation's error. `None` when the theorem's conditions are
/// not met.
fn certify(
    supports: &[Support; 2],
    c0: Point3,
    c1: Point3,
    t0: Vec3,
    t1: Vec3,
    radius: f64,
) -> Option<Certified> {
    let length = (c1 - c0).length();
    let mag = magnitude(c0).max(magnitude(c1));
    let mut ball = 0.0_f64;
    for _ in 0..3 {
        let mut residual = [0.0_f64; 2];
        let mut first = [0.0_f64; 2];
        let mut second = [0.0_f64; 2];
        let mut cosines = [0.0_f64; 2];
        for (end, x) in [c0, c1].into_iter().enumerate() {
            let (s1, g1) = supports[0].eval(x)?;
            let (s2, g2) = supports[1].eval(x)?;
            cosines[end] = g1.dot(g2).abs();
            for (i, s) in [s1, s2].into_iter().enumerate() {
                let charge = 16.0 * f64::EPSILON * (mag + radius + supports[i].magnitude());
                residual[i] = residual[i].max((s - radius).abs() + charge);
            }
        }
        for i in 0..2 {
            let reach = supports[i].reach(c0)?.min(supports[i].reach(c1)?) - 0.5 * length - ball;
            if !(reach > 0.0) {
                return None;
            }
            let d = supports[i].derivatives(reach);
            first[i] = d.first;
            second[i] = d.second;
            residual[i] += d.first * length * length / 8.0;
        }
        let lipschitz = first[0].hypot(first[1]);
        let sigma = (1.0 - cosines[0])
            .max(0.0)
            .sqrt()
            .min((1.0 - cosines[1]).max(0.0).sqrt())
            - lipschitz * (0.5 * length + ball);
        if !(sigma > 0.0) {
            return None;
        }
        let beta = 1.0 / sigma;
        let eta = beta * residual[0].hypot(residual[1]);
        if beta * lipschitz * eta > 0.25 {
            return None;
        }
        let delta_c = 2.0 * eta;
        if delta_c > ball {
            ball = 1.25 * delta_c + f64::MIN_POSITIVE;
            continue;
        }
        let dn = first[0] + first[1];
        let d2n = second[0] + second[1] + 2.0 * first[0] * first[1];
        let m1 = 2.0 * dn / sigma;
        let m2 = 2.0 * d2n / sigma + 6.0 * dn * dn / (sigma * sigma);
        let rounding = 16.0 * f64::EPSILON;
        return Some(Certified {
            c0,
            c1,
            t0,
            t1,
            delta_c,
            delta_t: length * length * m2 / 8.0 + m1 * delta_c + rounding,
        });
    }
    None
}

/// The bound for one net, or `None` when no centre is certified for it:
/// the least of the bounds against
///
/// - the centre moving along the segment between the two end stations with
///   the row (`σ = s`);
/// - the same with each point matched to the centre whose plane it lies in
///   (`σ` fitted across the band, quadratic in the section parameter: a
///   section tilted off the plane square to the centre curve lies on the
///   characteristic circles of neighbouring centres, not its own row's), the
///   segment extended to hold every centre the fit reaches;
/// - either end's centre held constant (near a run-out tip, where the centre
///   curve's tangent turns fast, the tightest).
///
/// Each is a valid bound; the fit only chooses which centre each point is
/// compared with.
fn bound_net(
    net: &Net,
    ends: (Option<Station>, Option<Station>),
    supports: &[Support; 2],
    radius: f64,
) -> Option<f64> {
    let mut candidates: Vec<(Certified, Poly)> = Vec::with_capacity(4);
    if let (Some(a), Some(b)) = ends {
        if let Some(certified) = certify(supports, a.centre, b.centre, a.tangent, b.tangent, radius)
        {
            candidates.push((certified, Poly::linear_v(0.0, 1.0)));
        }
        if let Some(matched) = matched_centres(net, a, b, supports, radius) {
            candidates.push(matched);
        }
    }
    for station in [ends.0, ends.1].into_iter().flatten() {
        if let Some(certified) = constant(supports, station, radius) {
            candidates.push((certified, Poly::constant(0.0)));
        }
    }
    candidates
        .iter()
        .filter_map(|(certified, sigma)| patch_bound(net, certified, sigma, radius))
        .reduce(f64::min)
}

/// The point of the net at `(u, s)` (de Casteljau on the homogeneous net).
fn net_point(net: &Net, u: f64, s: f64) -> Option<Point3> {
    let along = |line: &[[f64; 4]], t: f64| -> [f64; 4] {
        let mut work = line.to_vec();
        for level in 1..work.len() {
            for k in 0..work.len() - level {
                for c in 0..4 {
                    work[k][c] = (1.0 - t).mul_add(work[k][c], t * work[k + 1][c]);
                }
            }
        }
        work[0]
    };
    let column: Vec<[f64; 4]> = net.points.iter().map(|row| along(row, s)).collect();
    let h = along(&column, u);
    (h[3] > 0.0).then(|| Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]))
}

/// The centre matched to each point by the plane it lies in, as a segment
/// certificate and the polynomial `σ(u, s)` placing each point's centre on
/// that segment.
///
/// A band whose sections lean off the centre curve's normal planes (a fitted
/// band) holds each point in the plane of a centre some way along the curve
/// from its own row's station. That centre is solved on the curve for the
/// ends and middle of both end rows (the plane turns along the curve, so it
/// is found by moving the station, not read from the station's plane), the
/// segment runs between the extreme solved centres, and `σ` interpolates
/// their places on it, quadratic across the band and linear along it. Only
/// the choice of segment and `σ` comes from these samples: the bound
/// `patch_bound` proves for them holds at every point of the patch.
fn matched_centres(
    net: &Net,
    a: Station,
    b: Station,
    supports: &[Support; 2],
    radius: f64,
) -> Option<(Certified, Poly)> {
    // The centre on the curve whose normal plane holds `q`, from `station`.
    let matched = |q: Point3, station: Station| -> Option<Station> {
        let mut current = station;
        for _ in 0..MATCH_STEPS {
            let along = (q - current.centre).dot(current.tangent);
            if along.abs() <= f64::EPSILON * (radius + magnitude(q)) {
                break;
            }
            current = solve_centre(supports, current.centre + current.tangent * along, radius)?;
        }
        Some(current)
    };
    let mut centres = [[a; 2]; 3];
    for (row, u) in [0.0, 0.5, 1.0].into_iter().enumerate() {
        centres[row][0] = matched(net_point(net, u, 0.0)?, a)?;
        centres[row][1] = matched(net_point(net, u, 1.0)?, b)?;
    }
    // The extreme centres along the curve, read along its chord `[a, b]`.
    let direction = (b.centre - a.centre).normalize().ok()?;
    let place = |c: Point3| (c - a.centre).dot(direction);
    let all = centres.iter().flatten();
    let first = all
        .clone()
        .min_by(|p, q| place(p.centre).total_cmp(&place(q.centre)))?;
    let last = all.max_by(|p, q| place(p.centre).total_cmp(&place(q.centre)))?;
    let chord = last.centre - first.centre;
    let length2 = chord.dot(chord);
    if !(length2 > 0.0) || length2.sqrt() > 0.25 * radius {
        return None;
    }
    let tau = |c: Point3| (c - first.centre).dot(chord) / length2;
    // Quadratic interpolation through u = 0, ½, 1 in Bernstein form.
    let value = |row: usize, j: usize| tau(centres[row][j].centre);
    let middle = |j: usize| 2.0f64.mul_add(value(1, j), -0.5 * (value(0, j) + value(2, j)));
    let coef = [
        vec![value(0, 0), value(0, 1)],
        vec![middle(0), middle(1)],
        vec![value(2, 0), value(2, 1)],
    ];
    // The segment covers every coefficient, so `σ` stays on it.
    let low = coef.iter().flatten().copied().fold(0.0, f64::min);
    let high = coef.iter().flatten().copied().fold(1.0, f64::max);
    let span = high - low;
    if !(span > 0.0 && span <= 2.0) {
        return None;
    }
    let tangent = |x: Point3| -> Option<Vec3> {
        let (_, g1) = supports[0].eval(x)?;
        let (_, g2) = supports[1].eval(x)?;
        let t = g1.cross(g2).normalize().ok()?;
        Some(if t.dot(a.tangent) < 0.0 { -t } else { t })
    };
    let (x0, x1) = (first.centre + chord * low, first.centre + chord * high);
    let certified = certify(supports, x0, x1, tangent(x0)?, tangent(x1)?, radius)?;
    let sigma = Poly::from_rows(
        &coef
            .iter()
            .map(|row| row.iter().map(|t| (t - low) / span).collect())
            .collect::<Vec<Vec<f64>>>(),
    );
    Some((certified, sigma))
}

fn constant(supports: &[Support; 2], station: Station, radius: f64) -> Option<Certified> {
    certify(
        supports,
        station.centre,
        station.centre,
        station.tangent,
        station.tangent,
        radius,
    )
}

/// The distance bound from the net to the characteristic circles at the
/// certified centres.
fn patch_bound(net: &Net, certified: &Certified, sigma: &Poly, radius: f64) -> Option<f64> {
    let origin = certified.c0;
    let o = [origin.x(), origin.y(), origin.z()];
    let rows: usize = net.points.len();
    let mut mag = magnitude(origin);
    let mut w_min = f64::INFINITY;
    let mut coords: [Vec<Vec<f64>>; 4] = Default::default();
    for (k, coord) in coords.iter_mut().enumerate() {
        *coord = (0..rows)
            .map(|i| {
                net.points[i]
                    .iter()
                    .map(|h| {
                        if k == 3 {
                            h[3]
                        } else {
                            h[3].mul_add(-o[k], h[k])
                        }
                    })
                    .collect()
            })
            .collect();
    }
    for row in &net.points {
        for h in row {
            w_min = w_min.min(h[3]);
            for k in 0..3 {
                mag = mag.max((h[k] / h[3]).abs());
            }
        }
    }
    if !(w_min > 0.0) {
        return None;
    }
    let w = Poly::from_rows(&coords[3]);
    let dc = certified.c1 - certified.c0;
    let dc = [dc.x(), dc.y(), dc.z()];
    let t0 = [certified.t0.x(), certified.t0.y(), certified.t0.z()];
    let t1 = [certified.t1.x(), certified.t1.y(), certified.t1.z()];
    let mut g = Poly::constant(0.0).add_scaled(&w.mul(&w), -(radius * radius));
    let mut h = Poly::constant(0.0);
    for k in 0..3 {
        let d = Poly::from_rows(&coords[k]).add_scaled(&w.mul(sigma), -dc[k]);
        g = g.add_scaled(&d.mul(&d), 1.0);
        let tangent = Poly::constant(t0[k]).add_scaled(sigma, t1[k] - t0[k]);
        h = h.add_scaled(&d.mul(&tangent), 1.0);
    }
    let g_max = g.max_abs();
    let mut e = g_max / (w_min * w_min * radius);
    if e < radius {
        e = g_max / (w_min * w_min * (2.0 * radius - e));
    }
    let h_aff = h.max_abs() / w_min;
    // The geometry moved into the frame at `origin` and split `depth`
    // times: each coordinate within a few roundings per step of the net.
    let depth = f64::from(net.depth_section + net.depth_spine);
    let placement = 8.0 * (depth + 4.0) * f64::EPSILON * mag;
    let e_star = e + certified.delta_c + placement;
    if !(e_star < 0.5 * radius) {
        return None;
    }
    let h_star = h_aff + certified.delta_c + placement + (radius + e_star) * certified.delta_t;
    let value = h_star + e_star + h_star * h_star / (radius - e_star);
    value.is_finite().then_some(value)
}

/// Split a net in half along the section (`true`) or the spine.
fn split(net: &Net, section: bool, parent: f64, stalls: u32) -> [Net; 2] {
    let rows = net.points.len();
    let cols = net.points[0].len();
    let half = |a: [f64; 4], b: [f64; 4]| -> [f64; 4] {
        [
            0.5 * (a[0] + b[0]),
            0.5 * (a[1] + b[1]),
            0.5 * (a[2] + b[2]),
            0.5 * (a[3] + b[3]),
        ]
    };
    // de Casteljau at one half on a line of control points.
    let casteljau = |line: Vec<[f64; 4]>| -> (Vec<[f64; 4]>, Vec<[f64; 4]>) {
        let n = line.len();
        let mut left = Vec::with_capacity(n);
        let mut right = vec![[0.0; 4]; n];
        let mut work = line;
        for level in 0..n {
            left.push(work[0]);
            right[n - 1 - level] = work[n - 1 - level];
            for k in 0..n - 1 - level {
                work[k] = half(work[k], work[k + 1]);
            }
        }
        (left, right)
    };
    let mut first = net.clone();
    let mut second = net.clone();
    first.parent = parent;
    second.parent = parent;
    first.stalls = stalls;
    second.stalls = stalls;
    if section {
        first.depth_section += 1;
        second.depth_section += 1;
        for j in 0..cols {
            let line: Vec<[f64; 4]> = (0..rows).map(|i| net.points[i][j]).collect();
            let (left, right) = casteljau(line);
            for i in 0..rows {
                first.points[i][j] = left[i];
                second.points[i][j] = right[i];
            }
        }
    } else {
        first.depth_spine += 1;
        second.depth_spine += 1;
        let mid = net.spine.0.midpoint(net.spine.1);
        first.spine = (net.spine.0, mid);
        second.spine = (mid, net.spine.1);
        for i in 0..rows {
            let (left, right) = casteljau(net.points[i].clone());
            first.points[i] = left;
            second.points[i] = right;
        }
    }
    [first, second]
}
