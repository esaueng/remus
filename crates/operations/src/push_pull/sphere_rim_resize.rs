//! Coaxial radius change of a full-turn cylindrical wall whose rims meet
//! spherical supports along non-circular (off-axis) intersection curves.
//!
//! The cell is a cylinder boss rising from a sphere, or a blind bore sunk
//! into one, after the boolean that made it: one cylindrical wall with an
//! axis-parallel line seam, one rim chain on a sphere face and the other on a
//! sphere face or on a perpendicular planar disk. The edit preserves the
//! adjacency graph exactly. The wall receives the new coaxial carrier, every
//! sphere rim edge is re-intersected with the new cylinder from the closed
//! form `t(θ) = c_t ± sqrt(R² − |ρ·e(θ) − c⊥|²)`, every disk rim circle takes
//! the new radius, and each rim vertex slides along its own azimuth onto the
//! new rim. The re-intersected rim is a cubic interpolant of closed-form
//! samples (an approximation, certified against the closed form at every
//! half step to the model linear tolerance); everything else is exact.
//!
//! The configuration is accepted only when it can be proved: the swept
//! annulus stays strictly inside each sphere's silhouette on the original
//! branch, the wall does not collapse axially, and every other edge of the
//! body clears the swept region (a sampled bound with a Lipschitz margin).
//! The result is self-checked by validation, a closed-shell check, carrier
//! residuals of every rebuilt rim, and the tessellated volume change against
//! a quadrature of the exact swept-sleeve integral.

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::TAU;

use remus_math::curves::Circle3D;
use remus_math::det_hash::{DetHashMap, DetHashSet};
use remus_math::surfaces::{CylindricalSurface, SphericalSurface};
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{edge_to_face_map, solid_edges, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::journal::EntityKey;
use remus_topology::solid::SolidId;
use remus_topology::vertex::VertexId;

use super::DirectEditEvolution;
use crate::OperationsError;

/// Rim support: what bounds the wall along one rim chain.
#[derive(Clone, Copy)]
pub enum Support {
    /// A perpendicular planar disk at axial station `t`.
    Disk { t: f64 },
    /// A sphere carrier: axial center station, perpendicular center offset
    /// (in the wall frame), radius, and the root branch (`±1`).
    Sphere {
        c_t: f64,
        c_x: f64,
        c_y: f64,
        radius: f64,
        branch: f64,
    },
}

impl Support {
    /// Axial station of the rim at radius `rho` and azimuth `theta`, or
    /// `None` outside the sphere's silhouette.
    pub fn station(self, rho: f64, theta: f64) -> Option<f64> {
        match self {
            Self::Disk { t } => Some(t),
            Self::Sphere {
                c_t,
                c_x,
                c_y,
                radius,
                branch,
            } => {
                let (sin, cos) = theta.sin_cos();
                let dx = rho * cos - c_x;
                let dy = rho * sin - c_y;
                let disc = (radius - dx.hypot(dy)) * (radius + dx.hypot(dy));
                (disc >= 0.0).then(|| branch.mul_add(disc.sqrt(), c_t))
            }
        }
    }
}

/// Wall frame: origin, axis and the cylinder's own reference directions.
#[derive(Clone, Copy)]
pub struct Frame {
    pub origin: Point3,
    pub axis: Vec3,
    pub x: Vec3,
    pub y: Vec3,
}

impl Frame {
    pub fn point(self, rho: f64, theta: f64, t: f64) -> Point3 {
        let (sin, cos) = theta.sin_cos();
        self.origin + self.x * (rho * cos) + self.y * (rho * sin) + self.axis * t
    }

    /// `(rho, theta, t)` of a world point.
    pub fn local(self, point: Point3) -> (f64, f64, f64) {
        let delta = point - self.origin;
        let x = delta.dot(self.x);
        let y = delta.dot(self.y);
        (x.hypot(y), y.atan2(x), delta.dot(self.axis))
    }
}

/// One rim chain: the neighbour face across it, its support, and its edges.
struct Chain {
    neighbor: FaceId,
    support: Support,
    edges: Vec<EdgeId>,
}

struct Plan {
    frame: Frame,
    reversed: bool,
    old_radius: f64,
    wall_edges: BTreeSet<usize>,
    wall_vertices: BTreeSet<usize>,
    /// Vertex index to the index of its rim chain.
    vertex_chain: BTreeMap<usize, usize>,
    chains: Vec<Chain>,
    linear: f64,
}

fn refusal(
    kind: remus_offset::RefusalKind,
    face: FaceId,
    edge: Option<EdgeId>,
    reason: impl Into<String>,
) -> OperationsError {
    remus_offset::OffsetError::TopologyChange {
        kind,
        face: Some(face),
        edge,
        reason: reason.into(),
    }
    .into()
}

/// Resize `face` to `new_radius` when it is a full-turn wall whose rims meet
/// a sphere along a non-circular intersection curve.
///
/// Returns `Ok(None)` when the wall is outside this cell, so the caller's
/// other constructions (and their typed refusals) apply unchanged.
pub(super) fn resize_sphere_rimmed_wall(
    topo: &mut Topology,
    solid: SolidId,
    face: FaceId,
    cylinder: &CylindricalSurface,
    new_radius: f64,
) -> Result<Option<DirectEditEvolution>, OperationsError> {
    let Some(plan) = plan(topo, solid, face, cylinder)? else {
        return Ok(None);
    };
    prove_clearance(topo, solid, face, &plan, new_radius)?;
    let delta_volume = swept_volume(&plan, new_radius)?;
    let before = super::oracle_volume(topo, solid)?;
    let source_faces = solid_faces(topo, solid)?;
    remus_topology::transaction::run_transacted(topo, |topo| {
        let copied = crate::copy::copy_solid_with_entity_map(topo, solid)?;
        rebuild(topo, face, cylinder, &plan, new_radius, &copied)?;
        let result = copied.solid;
        let report = crate::validate::validate_solid(topo, result)?;
        if !report.is_valid() {
            return Err(refusal(
                remus_offset::RefusalKind::Unproven,
                face,
                None,
                format!(
                    "sphere-rimmed resize validation failed with {} error(s)",
                    report.error_count()
                ),
            ));
        }
        super::ensure_closed_shell(topo, result, "sphere-rimmed cylindrical resize")?;
        super::ensure_volume(
            topo,
            result,
            before.map(|before| before + delta_volume),
            "sphere-rimmed cylindrical resize",
        )?;
        let evolution = super::exact_face_evolution(
            topo,
            &source_faces,
            result,
            copied
                .face_map
                .iter()
                .map(|(&source, &target)| (source, target)),
        )?;
        let pairs = copied
            .edge_map
            .iter()
            .map(|(&source, target)| (EntityKey::edge(source), EntityKey::edge(target.index())))
            .chain(copied.vertex_map.iter().map(|(&source, target)| {
                (EntityKey::vertex(source), EntityKey::vertex(target.index()))
            }))
            .collect();
        Ok(Some((
            super::MoveFacesResult {
                solid: result,
                evolution,
            },
            pairs,
        )))
    })
}

/// Classify the wall. `None` means "not this cell".
#[allow(clippy::too_many_lines)]
fn plan(
    topo: &Topology,
    solid: SolidId,
    face: FaceId,
    cylinder: &CylindricalSurface,
) -> Result<Option<Plan>, OperationsError> {
    let tol = Tolerance::new();
    let Ok(axis) = cylinder.axis().normalize() else {
        return Ok(None);
    };
    let frame = Frame {
        origin: cylinder.origin(),
        axis,
        x: cylinder.x_axis(),
        y: cylinder.y_axis(),
    };
    let face_data = topo.face(face)?;
    let edge_faces = edge_to_face_map(topo, solid)?;
    let mut wall_edges = BTreeSet::new();
    let mut seam = false;
    let mut by_neighbor: BTreeMap<usize, (FaceId, Vec<EdgeId>)> = BTreeMap::new();
    for wire in
        std::iter::once(face_data.outer_wire()).chain(face_data.inner_wires().iter().copied())
    {
        for oriented in topo.wire(wire)?.edges() {
            let edge = oriented.edge();
            if !wall_edges.insert(edge.index()) {
                continue;
            }
            let Some(uses) = edge_faces.get(&edge.index()) else {
                return Ok(None);
            };
            if uses.len() != 2 {
                return Ok(None);
            }
            if uses[0] == face && uses[1] == face {
                let data = topo.edge(edge)?;
                let start = topo.vertex(data.start())?.point();
                let end = topo.vertex(data.end())?.point();
                if !matches!(data.curve(), EdgeCurve::Line)
                    || (end - start).cross(axis).length() > tol.linear
                {
                    return Ok(None);
                }
                seam = true;
                continue;
            }
            let Some(&neighbor) = uses.iter().find(|candidate| **candidate != face) else {
                return Ok(None);
            };
            by_neighbor
                .entry(neighbor.index())
                .or_insert_with(|| (neighbor, Vec::new()))
                .1
                .push(edge);
        }
    }
    // The cell claims every wall with a sphere rim. An off-axis rim is a
    // non-circular intersection curve; a coaxial one is a latitude circle,
    // rebuilt as the exact circle at its new station (the generic sleeve
    // path read a coaxial sphere rim as a planar cap and left a ledge at the
    // old station).
    let mut claims = false;
    for (neighbor, _) in by_neighbor.values() {
        claims |= matches!(topo.face(*neighbor)?.surface(), FaceSurface::Sphere(_));
    }
    if !seam || !claims || by_neighbor.len() != 2 {
        return Ok(None);
    }

    let mut scale = cylinder.radius().max(1.0);
    for value in frame.origin.0 {
        scale = scale.max(value.abs());
    }
    let linear = tol.linear.max(scale * tol.relative);
    let mut chains = Vec::new();
    let mut vertex_chain = BTreeMap::new();
    let mut wall_vertices = BTreeSet::new();
    for (neighbor, edges) in by_neighbor.into_values() {
        let index = chains.len();
        for &edge in &edges {
            let data = topo.edge(edge)?;
            for vertex in [data.start(), data.end()] {
                wall_vertices.insert(vertex.index());
                if vertex_chain
                    .insert(vertex.index(), index)
                    .is_some_and(|c| c != index)
                {
                    return Ok(None);
                }
            }
        }
        let support = match topo.face(neighbor)?.surface() {
            FaceSurface::Sphere(sphere) => {
                match sphere_support(topo, frame, sphere, &edges, linear)? {
                    Some(support) => support,
                    None => return Ok(None),
                }
            }
            FaceSurface::Plane { .. } => {
                match disk_support(topo, neighbor, frame, cylinder.radius(), &edges, linear)? {
                    Some(support) => support,
                    None => return Ok(None),
                }
            }
            FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Nurbs(_) => return Ok(None),
        };
        chains.push(Chain {
            neighbor,
            support,
            edges,
        });
    }
    // Every rim vertex is private to the wall's boundary: no edge outside the
    // wall meets it, so sliding it along its rim cannot drag another edge.
    for edge in solid_edges(topo, solid)? {
        if wall_edges.contains(&edge.index()) {
            continue;
        }
        let data = topo.edge(edge)?;
        if wall_vertices.contains(&data.start().index())
            || wall_vertices.contains(&data.end().index())
        {
            return Ok(None);
        }
    }
    Ok(Some(Plan {
        frame,
        reversed: face_data.is_reversed(),
        old_radius: cylinder.radius(),
        wall_edges,
        wall_vertices,
        vertex_chain,
        chains,
        linear,
    }))
}

/// Sample points of an edge over its authoritative domain, endpoints included.
#[allow(clippy::cast_precision_loss)]
fn edge_samples(
    topo: &Topology,
    edge: EdgeId,
    count: usize,
) -> Result<Vec<Point3>, OperationsError> {
    let data = topo.edge(edge)?;
    let start = topo.vertex(data.start())?.point();
    let end = topo.vertex(data.end())?.point();
    let (lo, hi) = crate::authoritative_edge_domain(data, "sphere-rim edge samples")?;
    Ok((0..=count)
        .map(|index| {
            let parameter = lo + (hi - lo) * index as f64 / count as f64;
            data.curve().evaluate_with_endpoints(parameter, start, end)
        })
        .collect())
}

fn sphere_support(
    topo: &Topology,
    frame: Frame,
    sphere: &SphericalSurface,
    edges: &[EdgeId],
    linear: f64,
) -> Result<Option<Support>, OperationsError> {
    let center = frame.local(sphere.center());
    let (sin, cos) = center.1.sin_cos();
    let (c_x, c_y, c_t) = (center.0 * cos, center.0 * sin, center.2);
    let mut branch: Option<bool> = None;
    for &edge in edges {
        for point in edge_samples(topo, edge, 16)? {
            let (_, _, t) = frame.local(point);
            let offset = t - c_t;
            // A rim at the sphere's silhouette has an ill-conditioned branch.
            if offset.abs() <= 1e3 * linear {
                return Ok(None);
            }
            let upper = offset > 0.0;
            if branch.is_some_and(|known| known != upper) {
                return Ok(None);
            }
            branch = Some(upper);
        }
    }
    Ok(Some(Support::Sphere {
        c_t,
        c_x,
        c_y,
        radius: sphere.radius(),
        branch: if branch == Some(false) { -1.0 } else { 1.0 },
    }))
}

fn disk_support(
    topo: &Topology,
    neighbor: FaceId,
    frame: Frame,
    radius: f64,
    edges: &[EdgeId],
    linear: f64,
) -> Result<Option<Support>, OperationsError> {
    let neighbor_data = topo.face(neighbor)?;
    let [edge] = edges else {
        return Ok(None);
    };
    if !neighbor_data.inner_wires().is_empty() {
        return Ok(None);
    }
    let wire = topo.wire(neighbor_data.outer_wire())?;
    let [oriented] = wire.edges() else {
        return Ok(None);
    };
    let data = topo.edge(*edge)?;
    let EdgeCurve::Circle(circle) = data.curve() else {
        return Ok(None);
    };
    let (rho, _, t) = frame.local(circle.center());
    if oriented.edge() != *edge
        || data.start() != data.end()
        || rho > linear
        || (circle.radius() - radius).abs() > linear
        || circle.normal().cross(frame.axis).length() > Tolerance::new().angular
    {
        return Ok(None);
    }
    Ok(Some(Support::Disk { t }))
}

/// Swept-region clearance: the new rim stays inside every sphere silhouette,
/// the wall keeps positive axial extent, and no edge off the wall's boundary
/// enters the annular region swept between the two radii.
fn prove_clearance(
    topo: &Topology,
    solid: SolidId,
    face: FaceId,
    plan: &Plan,
    new_radius: f64,
) -> Result<(), OperationsError> {
    let lo = plan.old_radius.min(new_radius);
    let hi = plan.old_radius.max(new_radius);
    for chain in &plan.chains {
        if let Support::Sphere {
            c_x, c_y, radius, ..
        } = chain.support
            && c_x.hypot(c_y) + hi >= radius - 1e3 * plan.linear
        {
            return Err(refusal(
                if c_x.hypot(c_y) + hi >= radius {
                    crate::RefusalKind::Limit
                } else {
                    crate::RefusalKind::Unproven
                },
                face,
                chain.edges.first().copied(),
                "resized wall would reach the sphere support's silhouette",
            ));
        }
    }
    // Axial bounds of the swept region over a dense azimuth/radius grid.
    let (mut t_min, mut t_max) = (f64::INFINITY, f64::NEG_INFINITY);
    let rim_margin = 1e3 * plan.linear;
    let mut rim_refusal = None;
    // Built on the first refused station only: the accepted path never reads it.
    let mut labeller: Option<Option<ReversalLabeller>> = None;
    'sweep: for step in 0..=8 {
        let rho = lo + (hi - lo) * f64::from(step) / 8.0;
        'azimuth: for index in 0..256 {
            let theta = TAU * f64::from(index) / 256.0;
            let mut stations = [0.0; 2];
            for (slot, chain) in stations.iter_mut().zip(&plan.chains) {
                let Some(t) = chain.support.station(rho, theta) else {
                    if rim_refusal.is_some() {
                        // A later missing station cannot replace the first refusal.
                        continue 'azimuth;
                    }
                    return Err(refusal(
                        remus_offset::RefusalKind::Limit,
                        face,
                        None,
                        "swept region leaves a sphere support",
                    ));
                };
                *slot = t;
            }
            let [first, second] = stations;
            let gap = first - second;
            let original = plan.chains[0]
                .support
                .station(plan.old_radius, theta)
                .zip(plan.chains[1].support.station(plan.old_radius, theta));
            if gap.abs() <= rim_margin || original.map(|(a, b)| a > b) != Some(first > second) {
                // The refusal is decided. Its label needs a reversal proven
                // against a rigorous rounding bound of the station
                // arithmetic, evaluated in the wall's own frame.
                let crosses = labeller
                    .get_or_insert_with(|| ReversalLabeller::new(topo, plan, hi))
                    .as_ref()
                    .is_some_and(|labeller| labeller.proves_reversal(rho.clamp(lo, hi), theta));
                if crosses {
                    rim_refusal = Some(crate::RefusalKind::Limit);
                    break 'sweep;
                }
                // The result is already refused. Scan the remaining stations
                // for a proven reversal to label this same refusal.
                rim_refusal = Some(crate::RefusalKind::Unproven);
            }
            t_min = t_min.min(first.min(second));
            t_max = t_max.max(first.max(second));
        }
    }
    if let Some(kind) = rim_refusal {
        return Err(refusal(
            kind,
            face,
            None,
            "resized wall collapses between its rims",
        ));
    }
    for edge in solid_edges(topo, solid)? {
        if plan.wall_edges.contains(&edge.index()) {
            continue;
        }
        let samples = edge_samples(topo, edge, 128)?;
        let spacing = samples
            .windows(2)
            .map(|pair| (pair[1] - pair[0]).length())
            .fold(0.0_f64, f64::max);
        // Distance to the swept region is 1-Lipschitz along the curve; the
        // margin covers the gap between samples (arc ≈ chord here).
        let margin = 0.55 * spacing + 1e3 * plan.linear;
        for point in samples {
            let (rho, _, t) = plan.frame.local(point);
            if rho > lo - margin && rho < hi + margin && t > t_min - margin && t < t_max + margin {
                return Err(refusal(
                    remus_offset::RefusalKind::Unproven,
                    face,
                    Some(edge),
                    "resized wall sweeps across a source edge outside its boundary",
                ));
            }
        }
    }
    Ok(())
}

/// Unit roundoff of `f64`.
const UNIT_ROUNDOFF: f64 = f64::EPSILON / 2.0;

/// Higham's `γ_n = n·u / (1 − n·u)`: the relative error of `n` chained
/// roundings.
fn gamma(n: f64) -> f64 {
    n * UNIT_ROUNDOFF / n.mul_add(-UNIT_ROUNDOFF, 1.0)
}

/// A rim support re-read for labelling a collapse refusal: the stored world
/// carrier, translated to the wall origin before anything is computed, with
/// rigorous bounds on what that translation and projection round away.
#[derive(Clone, Copy)]
enum SoundSupport {
    /// The floor plane `n·P = d`: `k = d − n·O` and the normal's frame
    /// components, each with its forward error bound.
    Plane {
        k: f64,
        k_err: f64,
        n_x: f64,
        n_y: f64,
        n_xy_err: f64,
        n_a: f64,
        n_a_err: f64,
    },
    /// A sphere: centre coefficients in the wall frame (`c_x`, `c_y`
    /// within `perp_err` together, `c_t` within `axial_err`), radius, root
    /// branch and the frame's orthonormality defect.
    Sphere {
        c_x: f64,
        c_y: f64,
        c_t: f64,
        perp_err: f64,
        axial_err: f64,
        radius: f64,
        branch: f64,
        defect: f64,
    },
}

/// Labels a refused inter-rim station `limit` only when the gap provably
/// changes sign between the old radius and the sampled one at one azimuth.
///
/// The gap is recomputed in the wall frame from the stored carriers (never
/// from world-magnitude coordinates) in the cancellation-free form
/// `t = c_t ± sqrt((R − s)(R + s))`, `s = |ρ·e − c⊥|`, and carries a forward
/// bound `E` (see [`Self::station`]). A reversal counts only when both gaps
/// clear `2E + linear`: the factor 2 covers the rounding of `E`'s own
/// evaluation. Every sphere is certified to contain the whole swept annulus
/// of the ray (so each station is continuous in the radius), which makes a
/// proven sign change a zero of the gap inside the sweep.
struct ReversalLabeller {
    supports: [SoundSupport; 2],
    old_radius: f64,
    linear: f64,
}

impl ReversalLabeller {
    /// `None` when a support cannot be re-read or a sphere does not provably
    /// contain the swept annulus: every collapse is then unproven.
    fn new(topo: &Topology, plan: &Plan, hi: f64) -> Option<Self> {
        let frame = plan.frame;
        let axes = [frame.x.0, frame.y.0, frame.axis.0];
        let mut defect = 0.0_f64;
        for (i, u) in axes.iter().enumerate() {
            for (j, v) in axes.iter().enumerate().skip(i) {
                let dot = dot3(*u, *v);
                let target = if i == j { 1.0 } else { 0.0 };
                defect = defect.max((dot - target).abs());
            }
        }
        // Rounding of the Gram entries: γ_3·Σ|u_k||v_k| ≤ γ_3·|u||v| ≤ 1.1·γ_3.
        let defect = 1.1f64.mul_add(gamma(3.0), defect);
        if defect.is_nan() || defect > 1e-6 || plan.chains.len() != 2 {
            return None;
        }
        let origin = frame.origin.0;
        let mut supports = [SoundSupport::Plane {
            k: 0.0,
            k_err: 0.0,
            n_x: 0.0,
            n_y: 0.0,
            n_xy_err: 0.0,
            n_a: 1.0,
            n_a_err: 0.0,
        }; 2];
        for (slot, chain) in supports.iter_mut().zip(&plan.chains) {
            *slot = match (chain.support, topo.face(chain.neighbor).ok()?.surface()) {
                (Support::Disk { .. }, FaceSurface::Plane { normal, d }) => {
                    let n = normal.0;
                    // The bounds below take the stored normal at unit length;
                    // any other scaling (a carrier written with a huge or tiny
                    // normal) is left unproven rather than reasoned about.
                    let length = dot3(n, n).sqrt();
                    if !(length.is_finite() && (length - 1.0).abs() <= 1e-12) {
                        return None;
                    }
                    let n_o = dot3(n, origin);
                    let k = *d - n_o;
                    // γ_3 for the dot product, one more rounding for `d − n·O`.
                    let k_err = gamma(4.0) * (d.abs() + abs_dot3(n, origin));
                    let n_x = dot3(n, axes[0]);
                    let n_y = dot3(n, axes[1]);
                    let n_a = dot3(n, axes[2]);
                    let n_xy_err = gamma(3.0) * (abs_dot3(n, axes[0]) + abs_dot3(n, axes[1]));
                    let n_a_err = gamma(3.0) * abs_dot3(n, axes[2]);
                    // A disk's floor plane crosses the axis (|n·a| near 1). One
                    // nearly along it, down to a subnormal `n·a` whose error
                    // term underflows to zero, is left unproven.
                    if !(n_a.is_finite() && n_a_err.is_finite() && k.is_finite())
                        || n_a.abs() < 1e-3
                        || n_a.abs() <= 2.0 * n_a_err
                    {
                        return None;
                    }
                    SoundSupport::Plane {
                        k,
                        k_err,
                        n_x,
                        n_y,
                        n_xy_err,
                        n_a,
                        n_a_err,
                    }
                }
                (Support::Sphere { branch, .. }, FaceSurface::Sphere(sphere)) => {
                    let world = sphere.center().0;
                    // Translate first: Δ = W − O rounds by u·|Δ_k|, so no
                    // world-magnitude term enters the frame coordinates.
                    let delta = [
                        world[0] - origin[0],
                        world[1] - origin[1],
                        world[2] - origin[2],
                    ];
                    let coordinate_err = |axis: [f64; 3]| {
                        // γ_3 for the dot product plus u for each Δ_k.
                        gamma(4.0) * abs_dot3(delta, axis)
                    };
                    // The exact frame coefficients solve G·c = b for the Gram
                    // matrix G = I + E (|E|_∞ ≤ 3η), so |c − b|_∞ ≤ 4η·|Δ|.
                    let gram = 4.0 * defect * (delta[0].abs() + delta[1].abs() + delta[2].abs());
                    let radius = sphere.radius();
                    let c_x = dot3(delta, axes[0]);
                    let c_y = dot3(delta, axes[1]);
                    let c_t = dot3(delta, axes[2]);
                    let perp_err = coordinate_err(axes[0]) + coordinate_err(axes[1]) + 2.0 * gram;
                    let axial_err = coordinate_err(axes[2]) + gram;
                    // The whole swept annulus stays strictly inside the
                    // sphere, so every station along the ray is continuous.
                    let centre = c_x.mul_add(c_x, c_y * c_y).sqrt() * (1.0 + gamma(3.0));
                    let reach =
                        (hi.mul_add(1.0 + gamma(3.0), centre) + perp_err) * (1.0 + gamma(3.0));
                    let room = (radius - reach) * (radius + reach) * (1.0 - gamma(3.0));
                    if !(radius > reach && room > 4.0 * defect * radius * radius) {
                        return None;
                    }
                    SoundSupport::Sphere {
                        c_x,
                        c_y,
                        c_t,
                        perp_err,
                        axial_err,
                        radius,
                        branch,
                        defect,
                    }
                }
                // A support whose stored carrier is not the kind it was
                // planned from is not re-read: the collapse stays unproven.
                (
                    Support::Disk { .. },
                    FaceSurface::Nurbs(_)
                    | FaceSurface::Cylinder(_)
                    | FaceSurface::Cone(_)
                    | FaceSurface::Sphere(_)
                    | FaceSurface::Torus(_),
                )
                | (
                    Support::Sphere { .. },
                    FaceSurface::Plane { .. }
                    | FaceSurface::Nurbs(_)
                    | FaceSurface::Cylinder(_)
                    | FaceSurface::Cone(_)
                    | FaceSurface::Torus(_),
                ) => return None,
            };
        }
        Some(Self {
            supports,
            old_radius: plan.old_radius,
            linear: plan.linear,
        })
    }

    /// Whether the gap at azimuth `theta` provably has opposite signs at
    /// the old radius and at `rho`, each beyond its bound and the linear
    /// tolerance.
    fn proves_reversal(&self, rho: f64, theta: f64) -> bool {
        let (sin, cos) = theta.sin_cos();
        // The direction is (cos, sin)/|(cos, sin)|; `unit_err` bounds
        // |1 − |(cos, sin)||, which is at most |1 − cos² − sin²|.
        let norm = cos.mul_add(cos, sin * sin);
        let unit_err = gamma(3.0).mul_add(norm, (norm - 1.0).abs());
        let clear = |radius: f64| -> Option<f64> {
            let (first, first_err) = Self::station(self.supports[0], radius, cos, sin, unit_err)?;
            let (second, second_err) = Self::station(self.supports[1], radius, cos, sin, unit_err)?;
            let gap = first - second;
            let err = gamma(1.0).mul_add(gap.abs(), first_err + second_err);
            let bound = 2.0f64.mul_add(err, self.linear);
            (gap.is_finite() && bound.is_finite() && gap.abs() > bound).then_some(gap)
        };
        let Some(old) = clear(self.old_radius) else {
            return false;
        };
        clear(rho).is_some_and(|new| (old > 0.0) != (new > 0.0))
    }

    /// Computed axial station at `rho` along `(cos, sin)` and a forward bound
    /// on its distance from the exact station of the stored carrier on the
    /// wall ray `rho·(cos, sin)/|(cos, sin)|`.
    ///
    /// Sphere, with `γ_n = n·u/(1 − n·u)`: `ŝ = fl(√(d̂_x² + d̂_y²))`,
    /// `d̂ = fl(ρ·e − ĉ⊥)` by one fused rounding each, is within
    /// `E_s = ρ·|1 − |e|| + E_c⊥ + γ_6·ŝ` of `s`; `m = fl(R − ŝ)` and
    /// `q = fl(R + ŝ)` within `E_m = E_s + γ_1|m|`, `E_q = E_s + γ_1|q|`; the
    /// discriminant `D̂ = fl(m·q)` within
    /// `E_D = E_m(|q| + E_q) + |m|E_q + γ_1|D̂| + 3.2η·R²` (η the frame's
    /// orthonormality defect); `√` moves it by at most
    /// `min(E_D/√D̂, √E_D)`; and the root and the fused `c_t ± ĥ` round once
    /// each: `E_t = E_ct + E_h + γ_1(ĥ + |t̂|)`. The plane station
    /// `(k − ρ(e·n⊥))/(n·a)` divides by `n·a` bounded away from zero.
    fn station(
        support: SoundSupport,
        rho: f64,
        cos: f64,
        sin: f64,
        unit_err: f64,
    ) -> Option<(f64, f64)> {
        let g1 = gamma(1.0);
        match support {
            SoundSupport::Sphere {
                c_x,
                c_y,
                c_t,
                perp_err,
                axial_err,
                radius,
                branch,
                defect,
            } => {
                let dx = rho.mul_add(cos, -c_x);
                let dy = rho.mul_add(sin, -c_y);
                let s = dx.mul_add(dx, dy * dy).sqrt();
                let s_err = gamma(6.0).mul_add(s, rho.mul_add(unit_err, perp_err));
                let m = radius - s;
                let q = radius + s;
                let m_err = g1.mul_add(m.abs(), s_err);
                let q_err = g1.mul_add(q.abs(), s_err);
                let disc = m * q;
                let disc_err = m_err
                    .mul_add(q.abs() + q_err, m.abs().mul_add(q_err, g1 * disc.abs()))
                    + 3.2 * defect * radius * radius;
                if !disc.is_finite() || disc <= 0.0 {
                    return None;
                }
                let root = disc.sqrt();
                let root_err = (disc_err / root).min(disc_err.sqrt());
                let t = branch.mul_add(root, c_t);
                let err = g1.mul_add(root + t.abs(), axial_err + root_err);
                Some((t, err))
            }
            SoundSupport::Plane {
                k,
                k_err,
                n_x,
                n_y,
                n_xy_err,
                n_a,
                n_a_err,
            } => {
                let inner = cos.mul_add(n_x, sin * n_y);
                let lateral = rho * inner;
                // Inner products round twice, the scaling once; the normal's
                // frame components carry `n_xy_err`, and the direction's
                // normalisation `unit_err`.
                let lateral_err = rho
                    * (gamma(3.0).mul_add(
                        cos.abs().mul_add(n_x.abs(), sin.abs() * n_y.abs()),
                        (cos.abs() + sin.abs()) * n_xy_err,
                    ) + unit_err * 1.1 * (n_x.abs() + n_y.abs() + n_xy_err));
                let numerator = k - lateral;
                let numerator_err = g1.mul_add(numerator.abs(), k_err + lateral_err);
                let floor = n_a.abs() - n_a_err;
                let t = numerator / n_a;
                // `|num|/|n·a|` first, so a large `|n·a|·floor` cannot
                // overflow and drop the term to zero.
                let err = g1.mul_add(
                    t.abs(),
                    (numerator.abs() / n_a.abs()).mul_add(n_a_err / floor, numerator_err / floor),
                );
                Some((t, err))
            }
        }
    }
}

/// `a·b` evaluated left to right (the error model above assumes it).
fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[2].mul_add(b[2], a[0].mul_add(b[0], a[1] * b[1]))
}

/// `Σ|a_k||b_k|`, the magnitude a dot product's rounding scales with.
fn abs_dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0].abs() * b[0].abs() + a[1].abs() * b[1].abs() + a[2].abs() * b[2].abs()
}

/// Gauss–Legendre nodes and weights on `[-1, 1]` (16 points).
const GAUSS_16: [(f64, f64); 8] = [
    (0.095_012_509_837_637_44, 0.189_450_610_455_068_5),
    (0.281_603_550_779_258_9, 0.182_603_415_044_923_6),
    (0.458_016_777_657_227_4, 0.169_156_519_395_002_5),
    (0.617_876_244_402_643_8, 0.149_595_988_816_576_7),
    (0.755_404_408_355_003, 0.124_628_971_255_533_9),
    (0.865_631_202_387_831_7, 0.095_158_511_682_492_78),
    (0.944_575_023_073_232_6, 0.062_253_523_938_647_89),
    (0.989_400_934_991_649_9, 0.027_152_459_411_754_09),
];

/// Signed volume change: `±∫θ∫ρ (t_top − t_bottom) ρ dρ dθ` over the swept
/// annulus, by 16-point Gauss–Legendre in ρ and the periodic trapezoid rule
/// in θ (spectrally accurate for this smooth periodic integrand). Positive
/// adds material (a growing boss), negative removes it (a growing bore).
fn swept_volume(plan: &Plan, new_radius: f64) -> Result<f64, OperationsError> {
    let half = 0.5 * (new_radius - plan.old_radius);
    let middle = 0.5 * (new_radius + plan.old_radius);
    let steps = 512_u32;
    let mut total = 0.0;
    for index in 0..steps {
        let theta = TAU * f64::from(index) / f64::from(steps);
        let mut radial = 0.0;
        for (node, weight) in GAUSS_16 {
            for rho in [middle + half * node, middle - half * node] {
                let a = plan.chains[0].support.station(rho, theta);
                let b = plan.chains[1].support.station(rho, theta);
                let (Some(a), Some(b)) = (a, b) else {
                    return Err(OperationsError::EditRefused {
                        kind: crate::RefusalKind::Limit,
                        reason: "swept sleeve leaves a sphere support".into(),
                    });
                };
                radial += weight * (a - b).abs() * rho;
            }
        }
        total += radial * half;
    }
    let sleeve = total * TAU / f64::from(steps);
    Ok(if plan.reversed { -sleeve } else { sleeve })
}

#[allow(clippy::too_many_lines)]
fn rebuild(
    topo: &mut Topology,
    face: FaceId,
    cylinder: &CylindricalSurface,
    plan: &Plan,
    new_radius: f64,
    copied: &crate::copy::CopiedSolidEntities,
) -> Result<(), OperationsError> {
    let edge = |index: usize| {
        copied.edge_map.get(&index).copied().ok_or_else(|| {
            refusal(
                remus_offset::RefusalKind::Unproven,
                face,
                None,
                "copied solid lost a wall boundary edge",
            )
        })
    };
    let vertex = |index: usize| -> Result<VertexId, OperationsError> {
        copied.vertex_map.get(&index).copied().ok_or_else(|| {
            refusal(
                remus_offset::RefusalKind::Unproven,
                face,
                None,
                "copied solid lost a wall boundary vertex",
            )
        })
    };
    let wall = copied.face_map.get(&face.index()).copied().ok_or_else(|| {
        refusal(
            remus_offset::RefusalKind::Unproven,
            face,
            None,
            "copied solid lost the selected wall",
        )
    })?;

    // Source rim directions are read before any vertex moves.
    let mut sweeps = DetHashMap::default();
    for chain in &plan.chains {
        if !matches!(chain.support, Support::Sphere { .. }) {
            continue;
        }
        for &source in &chain.edges {
            let data = topo.edge(source)?;
            let start = topo.vertex(data.start())?.point();
            let end = topo.vertex(data.end())?.point();
            let (lo, hi) = crate::authoritative_edge_domain(data, "sphere-rim edge samples")?;
            let probe = data
                .curve()
                .evaluate_with_endpoints(lo + 0.25 * (hi - lo), start, end);
            let theta_a = plan.frame.local(start).1;
            let theta_b = plan.frame.local(end).1;
            let theta_p = plan.frame.local(probe).1;
            let forward = (theta_b - theta_a).rem_euclid(TAU);
            let forward = if data.start() == data.end() || forward <= 1e-12 {
                TAU
            } else {
                forward
            };
            let sweep = if (theta_p - theta_a).rem_euclid(TAU) < forward {
                forward
            } else {
                forward - TAU
            };
            sweeps.insert(source.index(), (theta_a, sweep));
        }
    }

    // Slide every rim vertex along its azimuth onto the new rim.
    for &source in &plan.wall_vertices {
        let point = topo
            .vertex(topo.vertex_id_from_index(source).ok_or_else(|| {
                refusal(
                    remus_offset::RefusalKind::Unproven,
                    face,
                    None,
                    "wall vertex is unavailable",
                )
            })?)?
            .point();
        let theta = plan.frame.local(point).1;
        let chain = plan.vertex_chain[&source];
        let t = plan.chains[chain]
            .support
            .station(new_radius, theta)
            .ok_or_else(|| {
                refusal(
                    remus_offset::RefusalKind::Limit,
                    face,
                    None,
                    "rim vertex leaves its sphere support",
                )
            })?;
        let target = vertex(source)?;
        topo.vertex_mut(target)?
            .set_point(plan.frame.point(new_radius, theta, t));
    }

    for chain in &plan.chains {
        for &source in &chain.edges {
            let target = edge(source.index())?;
            match chain.support {
                Support::Disk { .. } => {
                    let data = topo.edge(target)?;
                    let EdgeCurve::Circle(circle) = data.curve() else {
                        return Err(refusal(
                            remus_offset::RefusalKind::Unsupported,
                            face,
                            Some(source),
                            "disk rim is not a circle",
                        ));
                    };
                    let trim = data.trim();
                    let circle = Circle3D::with_axes(
                        circle.center(),
                        circle.normal(),
                        new_radius,
                        circle.u_axis(),
                        circle.v_axis(),
                    )?;
                    let data = topo.edge_mut(target)?;
                    data.set_curve(EdgeCurve::Circle(circle));
                    data.set_trim(trim);
                }
                Support::Sphere { c_x, c_y, .. }
                    if c_x.hypot(c_y) <= plan.linear
                        && matches!(topo.edge(target)?.curve(), EdgeCurve::Circle(_)) =>
                {
                    // A coaxial rim is the latitude circle at the new station.
                    let data = topo.edge(target)?;
                    let EdgeCurve::Circle(circle) = data.curve() else {
                        return Err(refusal(
                            remus_offset::RefusalKind::Unsupported,
                            face,
                            Some(source),
                            "coaxial rim is not a circle",
                        ));
                    };
                    let trim = data.trim();
                    let (_, theta, _) = plan.frame.local(circle.center() + circle.u_axis());
                    let t = chain.support.station(new_radius, theta).ok_or_else(|| {
                        refusal(
                            remus_offset::RefusalKind::Limit,
                            face,
                            Some(source),
                            "rim leaves its sphere support",
                        )
                    })?;
                    let circle = Circle3D::with_axes(
                        plan.frame.point(0.0, 0.0, t),
                        circle.normal(),
                        new_radius,
                        circle.u_axis(),
                        circle.v_axis(),
                    )?;
                    let data = topo.edge_mut(target)?;
                    data.set_curve(EdgeCurve::Circle(circle));
                    data.set_trim(trim);
                }
                Support::Sphere { .. } => {
                    let (theta_a, sweep) = sweeps[&source.index()];
                    let curve = fit_rim(
                        face,
                        source,
                        chain.support,
                        plan.frame,
                        plan.linear,
                        new_radius,
                        theta_a + sweep,
                        -sweep,
                    )?;
                    // Fitted from the end vertex back to the start, with a
                    // descending trim: the parameter convention the boolean
                    // section edges this replaces already carry.
                    let data = topo.edge_mut(target)?;
                    data.set_curve(EdgeCurve::NurbsCurve(curve));
                    data.set_trim(Some((1.0, 0.0)));
                }
            }
        }
    }

    let replacement = CylindricalSurface::with_ref_dir(
        cylinder.origin(),
        cylinder.axis(),
        new_radius,
        cylinder.x_axis(),
    )?;
    topo.face_mut(wall)?
        .set_surface(FaceSurface::Cylinder(replacement));

    let mut affected = vec![wall];
    for chain in &plan.chains {
        affected.push(
            copied
                .face_map
                .get(&chain.neighbor.index())
                .copied()
                .ok_or_else(|| {
                    refusal(
                        remus_offset::RefusalKind::Unproven,
                        face,
                        None,
                        "copied solid lost a rim support",
                    )
                })?,
        );
    }
    // Only the rebuilt boundary changes, and only coedges that carried a
    // stored p-curve get a fresh one: a support's other coedges (a sphere's
    // equator, say) and coedges whose p-curve the source left to be derived
    // keep exactly the source's state.
    let mut stored = DetHashSet::default();
    for &index in &plan.wall_edges {
        let copy = edge(index)?;
        for &face_id in &affected {
            for forward in [true, false] {
                if topo.pcurve_oriented(copy, face_id, forward).is_some() {
                    stored.insert((copy, face_id, forward));
                }
            }
        }
    }
    crate::replace_surface::register_fresh_pcurves_where(
        topo,
        &affected,
        &|edge, face, forward| stored.contains(&(edge, face, forward)),
    )?;

    // Every rebuilt rim edge lies on both carriers.
    for chain in &plan.chains {
        let support = chain.support;
        for &source in &chain.edges {
            for point in edge_samples(topo, edge(source.index())?, 64)? {
                let (rho, theta, t) = plan.frame.local(point);
                let on_support = support
                    .station(new_radius, theta)
                    .map_or(f64::INFINITY, |s| (s - t).abs());
                if (rho - new_radius).abs() > 10.0 * plan.linear || on_support > 10.0 * plan.linear
                {
                    return Err(refusal(
                        remus_offset::RefusalKind::Unproven,
                        face,
                        Some(source),
                        format!(
                            "rebuilt rim is off its carriers by {:.3e}",
                            (rho - new_radius).abs().max(on_support)
                        ),
                    ));
                }
            }
        }
    }
    Ok(())
}

/// Cubic interpolant of the closed-form rim from azimuth `theta_a` through
/// `sweep`, refined until every half-step deviation is within the model
/// linear tolerance.
#[allow(clippy::cast_precision_loss, clippy::too_many_arguments)]
pub fn fit_rim(
    face: FaceId,
    source: EdgeId,
    support: Support,
    frame: Frame,
    linear: f64,
    radius: f64,
    theta_a: f64,
    sweep: f64,
) -> Result<remus_math::nurbs::curve::NurbsCurve, OperationsError> {
    let rim = |fraction: f64| -> Result<Point3, OperationsError> {
        let theta = sweep.mul_add(fraction, theta_a);
        let t = support.station(radius, theta).ok_or_else(|| {
            refusal(
                remus_offset::RefusalKind::Limit,
                face,
                Some(source),
                "rim leaves its sphere support",
            )
        })?;
        Ok(frame.point(radius, theta, t))
    };
    // At least 64 spans: a coarser rim is sampled so sparsely by the
    // tessellator's span-driven NURBS sampler that a small-scale (1e-3)
    // body's sphere face mesh no longer shares the wall's rim polyline.
    let mut segments = 64_usize;
    let mut worst = f64::INFINITY;
    while segments <= 4096 {
        let params: Vec<f64> = (0..=segments).map(|i| i as f64 / segments as f64).collect();
        let points = params
            .iter()
            .map(|&u| rim(u))
            .collect::<Result<Vec<_>, _>>()?;
        let curve = remus_math::nurbs::fitting::interpolate_with_params(&points, 3, &params)?;
        worst = 0.0;
        for index in 0..segments {
            let u = (index as f64 + 0.5) / segments as f64;
            let fitted = remus_math::traits::ParametricCurve::evaluate(&curve, u);
            worst = worst.max((fitted - rim(u)?).length());
        }
        if worst <= linear {
            return Ok(curve);
        }
        segments *= 2;
    }
    Err(refusal(
        remus_offset::RefusalKind::Unproven,
        face,
        Some(source),
        format!("re-intersected rim fit deviates by {worst:.3e}"),
    ))
}

#[cfg(test)]
mod labeller_tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]
    use super::*;

    fn plane(scale: f64) -> SoundSupport {
        // A floor plane read in the wall frame, scaled as a whole: the same
        // geometric plane whatever `scale` is.
        let half = std::f64::consts::FRAC_1_SQRT_2;
        let (n_x, n_y, n_a) = (0.0, -half, half);
        let k = 20.0;
        SoundSupport::Plane {
            k: k * scale,
            k_err: gamma(4.0) * (k * scale).abs(),
            n_x: n_x * scale,
            n_y: n_y * scale,
            n_xy_err: gamma(3.0) * (n_x.abs() + n_y.abs()) * scale,
            n_a: n_a * scale,
            // A frame defect makes `n·a` uncertain well past rounding, so
            // the division's relative term dominates the bound.
            n_a_err: 1e-6 * n_a * scale,
        }
    }

    /// The plane station's bound is a relative quantity: scaling the plane
    /// by 9e159 gives the same station and must keep its bound. The old
    /// `|num|·err/(|n·a|·floor)` overflowed both products here (a `NaN` the
    /// label predicate rejects); with a finite numerator product the same
    /// infinite denominator dropped the term to zero, the re-check's
    /// reproducer. `station` is called directly, so this pins the
    /// rearranged term, not the unit-normal gate in `ReversalLabeller::new`.
    #[test]
    fn a_scaled_plane_keeps_its_station_bound() {
        let unit = ReversalLabeller::station(plane(1.0), 10.0, 0.0, -1.0, 0.0).unwrap();
        let huge = ReversalLabeller::station(plane(9e159), 10.0, 0.0, -1.0, 0.0).unwrap();
        assert!((unit.0 - huge.0).abs() <= 1e-12 * unit.0.abs().max(1.0));
        assert!(huge.1.is_finite());
        assert!(
            huge.1 >= 0.5 * unit.1,
            "bound {} at scale 9e159 against {} at unit scale",
            huge.1,
            unit.1
        );
    }
}
