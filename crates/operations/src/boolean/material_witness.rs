//! One-sided material contradiction check for a GFA result whose section
//! set was incomplete.
//!
//! The face splitter drops an open section chain whose loose ends lie inside
//! a face and keeps the face whole (see
//! [`remus_algo::gfa::SectionDropScope`]). Usually the face classifies the
//! same on either side of the stray arc and the result is right — the hammer
//! holder's replays drop dozens and match their references. It also returned
//! a swept tube untouched under an annular cutter (OpenZCAD issue 1242) and
//! kept a holed block's hole in a torus intersection (issue 1244), each a
//! closed, valid solid that every structural gate passed. Those families are
//! now partitioned without a drop (the torus chart splitter); this check is
//! what remains for the established paths.
//!
//! It is a contradiction DETECTOR, not a certificate. On a fixed grid over
//! the region the result can occupy, a point clearly inside or outside each
//! operand must be inside the result exactly when the operation says, and a
//! clear disagreement refuses. Agreement proves nothing: a wrong result whose
//! error lies between grid points passes. A 200 mm blank cut by a thin
//! annular tool (inner radius 6.75, outer 7.25, height 20) returned
//! unchanged passes every grid here although the point (7, 0, 0) is 0.25
//! inside the tool's material; no finite sample set certifies a result built
//! on an incomplete section set. Results built without a drop never pay for
//! the grid. A coaxial drill through a sphere can lose a complete loop
//! without dropping a chain, so it has its own meridian probes below.
//!
//! # Certified crossings
//!
//! Phase FF also proves some crossings in closed form and then leaves their
//! section out (a closed circle entering a planar face for an arc too short
//! for its sampled test, see
//! [`remus_algo::gfa::SectionDropScope::thin_cap_lenses`]). No chain is
//! dropped, so the grid above never runs, and it would not see a lens
//! narrower than its spacing if it did: two parallel cylinders whose walls
//! overlap by 0.2, the tool raised 3, came back from an exact cut as the
//! blank untouched (B288). For those the engine records where the crossing
//! is ([`remus_algo::gfa::CrossingProbes`]), and
//! [`certified_crossings_agree`] classifies the points beside it, with the
//! analytic ray cast, in each operand and in the result. The check is the
//! same one-sided detector, aimed where the section set is known to be
//! incomplete: a decided disagreement refuses, and nothing is assumed of the
//! points themselves.
//!
//! The points are read on a ladder, their steps from the crossing halved
//! until the four lie in four different combinations of the operands. The
//! engine proves the first step clear of the planar face's own loops only,
//! and another face of either operand may bound the material sooner: with
//! the same tool raised 9.999, both hold 0.001 of height, the first step of
//! 0.005 leaves it, and the blank passed at all four points (review of
//! #2288). Each point is classified with an on-boundary band of a quarter of
//! its step and never under one linear tolerance, and the last step is a
//! tolerance and a quarter: material over two and a quarter tolerances
//! thick beside a crossing holds a decided point, and under two it holds no
//! point a tolerance clear of both its faces. The ladder's earlier floors,
//! 4e-6 and then four tolerances, passed the blank as the cut by a tool
//! sunk 3e-6, then 3e-7, into it (the re-checks of #2288). A point within a
//! tolerance of a face decides nothing, so a result whose faces lie within
//! a tolerance of its operands' (a contact built as one plane) is not
//! contradicted for it. A crossing whose points never separate (a tool
//! standing on the blank's top, its rim over the cap: nothing lies in both)
//! contradicts nothing and passes.
//!
//! A cluster's union is read down the whole ladder. Its crossings do not say
//! which two members cross, and four combinations of every member's material
//! can be made up by members that have no part in the crossing (a small
//! sphere round one point of a level), which ended the reading above the
//! level a wrong union differed at.
use remus_algo::gfa::{CrossingProbes, MaterialProbe, SectionDropScope};
use remus_check::classify::{ClassifyOptions, PreparedSolid};
use remus_math::aabb::Aabb3;
use remus_math::tolerance::Tolerance;
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::solid::SolidId;

use super::BooleanOp;
use crate::classify::{PointClassification, RobustClassifier};

/// Points per axis of the verification grid.
const GRID: usize = 7;
/// The classifiers' deflection is this fraction of the region's diagonal,
/// capped at [`MAX_DEFLECTION`], so the check scales with the model.
const DEFLECTION_FRACTION: f64 = 2e-3;
/// Largest deflection used, in model units.
const MAX_DEFLECTION: f64 = 0.1;

/// The material checks one operation's section handling calls for on its
/// result, read from its [`SectionDropScope`] once its GFA call returned.
pub(super) struct MaterialChecks {
    /// An open section chain was dropped: the grid check applies.
    dropped_chains: bool,
    /// The points beside the crossings phase FF certified.
    crossings: Vec<CrossingProbes>,
    /// A certified crossing left no points to check (see
    /// [`SectionDropScope::certified_crossing_unprobed`]): no result can be
    /// held to it, so none agrees.
    unprobed: bool,
}

impl MaterialChecks {
    /// The checks `drops` calls for.
    pub(super) fn of(drops: &SectionDropScope) -> Self {
        Self {
            dropped_chains: drops.dropped() > 0,
            crossings: drops.crossing_probes(),
            unprobed: drops.certified_crossing_unprobed(),
        }
    }

    /// Whether nothing was recorded that a result must be checked for.
    pub(super) const fn is_empty(&self) -> bool {
        !self.dropped_chains && self.crossings.is_empty() && !self.unprobed
    }

    /// Whether `results` (their union) show no contradiction with being `op`
    /// of `a` and `b`: at the certified crossings always, and on the grid
    /// when a chain was dropped. Never when a certified crossing went
    /// unprobed.
    pub(super) fn agree(
        &self,
        topo: &Topology,
        op: BooleanOp,
        a: SolidId,
        b: SolidId,
        results: &[SolidId],
        tol: Tolerance,
    ) -> bool {
        !self.unprobed
            && certified_crossings_agree(topo, op, a, b, results, &self.crossings)
            && drill_agrees(topo, op, a, b, results, tol) != Some(false)
            && (!self.dropped_chains || material_witnesses_agree(topo, op, a, b, results, tol))
    }

    /// Whether `results` (their union) show no contradiction with being the
    /// union of `members` at the certified crossings, none of which went
    /// unprobed. The grid check is the caller's: it is stated for a pair of
    /// operands.
    pub(super) fn union_agrees(
        &self,
        topo: &Topology,
        members: &[SolidId],
        results: &[SolidId],
    ) -> bool {
        !self.unprobed && crossings_agree(topo, results, &self.crossings, &Reading::Union(members))
    }
}

/// Whether no point beside a certified crossing contradicts `results`
/// (their union) being `op` of `a` and `b`.
///
/// Each point is classified with the analytic ray cast in `a`, in `b` and in
/// every result. A point any of them leaves undecided (on a boundary, or
/// unreadable) is no witness; a point decided in all of them must lie in the
/// results exactly when the operation says. An empty `results` is the empty
/// set.
///
/// Each crossing is read down its ladder ([`CrossingProbes::level`]) until
/// the four points of a level lie in four different combinations of the
/// operands (in both, in either alone, in neither), which is where a result
/// built without the crossing's section must differ from one built with it,
/// and the result decides all four. A level short of that is still held to
/// the result, and the next is read, down to the ladder's last step.
pub(super) fn certified_crossings_agree(
    topo: &Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    results: &[SolidId],
    crossings: &[CrossingProbes],
) -> bool {
    crossings_agree(topo, results, crossings, &Reading::Pair { op, a, b })
}

/// What a result is read as.
enum Reading<'a> {
    /// `op` of `a` and `b`.
    Pair {
        op: BooleanOp,
        a: SolidId,
        b: SolidId,
    },
    /// The union of the members.
    Union(&'a [SolidId]),
}

/// What the operands call for at a probe.
struct Expected {
    /// Whether the result must hold the point.
    inside: bool,
    /// Which of the two operands hold the point, one bit each: the
    /// combination a ladder level is counted by. `None` for a cluster, whose
    /// levels are never counted (any member may tell two points apart, not
    /// only the two that cross), so its ladder is read to the end.
    held_by: Option<u64>,
}

impl Reading<'_> {
    const fn name(&self) -> &'static str {
        match self {
            Self::Pair {
                op: BooleanOp::Fuse,
                ..
            } => "Fuse",
            Self::Pair {
                op: BooleanOp::Cut, ..
            } => "Cut",
            Self::Pair {
                op: BooleanOp::Intersect,
                ..
            } => "Intersect",
            Self::Union(_) => "Fuse (cluster)",
        }
    }

    /// What the operands call for at `probe`; `None` when they do not
    /// decide it.
    fn expected(&self, probe: &MaterialProbe, solids: &mut ProbedSolids<'_>) -> Option<Expected> {
        match *self {
            Self::Pair { op, a, b } => {
                let in_a = solids.inside(a, probe)?;
                let in_b = solids.inside(b, probe)?;
                Some(Expected {
                    inside: match op {
                        BooleanOp::Fuse => in_a || in_b,
                        BooleanOp::Cut => in_a && !in_b,
                        BooleanOp::Intersect => in_a && in_b,
                    },
                    held_by: Some(u64::from(in_a) | u64::from(in_b) << 1),
                })
            }
            Self::Union(members) => {
                // Inside the union when inside any member, outside it when
                // decided outside every one.
                solids.in_union(members, probe).map(|inside| Expected {
                    inside,
                    held_by: None,
                })
            }
        }
    }
}

/// A closed wire of parallels on a hemisphere encloses its pole.
/// Two such holes in one face are nested or coincident. Even when a
/// ray sees the right side of the boundary, the face counts a cap
/// twice. Read every arc so splitting a rim cannot hide the conflict.
fn nested_parallels(topo: &Topology, result: SolidId, tol: Tolerance) -> Option<bool> {
    use remus_topology::{edge::EdgeCurve, face::FaceSurface};
    for id in remus_topology::explorer::solid_faces(topo, result).ok()? {
        let face = topo.face(id).ok()?;
        let FaceSurface::Sphere(sphere) = face.surface() else {
            continue;
        };
        if face.inner_wires().len() < 2
            || !super::circular_sphere_equator_partition(
                topo,
                sphere,
                topo.wire(face.outer_wire()).ok()?.edges(),
                tol.linear,
            )
        {
            continue;
        }
        let mut found = false;
        for &hole in face.inner_wires() {
            let wire = topo.wire(hole).ok()?;
            if wire.is_closed()
                && !wire.edges().is_empty()
                && wire.edges().iter().all(|usage| {
                    topo.edge(usage.edge()).is_ok_and(|edge| {
                        matches!(edge.curve(), EdgeCurve::Circle(c)
                        if c.normal().cross(sphere.z_axis()).length() <= 128.0 * f64::EPSILON)
                    })
                })
            {
                if found {
                    return Some(true);
                }
                found = true;
            }
        }
    }
    Some(false)
}

/// A coaxial drill can lose a whole parallel without dropping an open
/// chain. In a meridian the two rims and the two wall/sphere roots split
/// the axis into bands. Sample each band on either side of the wall and
/// between it and the spherical section. Read the actual operands, so a
/// point outside the stock or in a pocket opening is never assumed solid.
fn drill_agrees(
    topo: &Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    results: &[SolidId],
    tol: Tolerance,
) -> Option<bool> {
    use remus_algo::classifier::{
        AnalyticClassifier, try_build_analytic_classifier_with_tolerance,
    };
    use remus_math::compact_sort::CompactSort;
    use remus_topology::face::FaceSurface;

    let faces = |id| {
        topo.shell(topo.solid(id).ok()?.outer_shell())
            .ok()
            .map(remus_topology::shell::Shell::faces)
    };
    let (tool, stock) = if faces(a)?.len() == 3 {
        (a, b)
    } else if faces(b)?.len() == 3 {
        (b, a)
    } else {
        return None;
    };
    let wall = faces(tool)?.iter().find_map(|&id| {
        if let FaceSurface::Cylinder(c) = topo.face(id).ok()?.surface() {
            Some(c)
        } else {
            None
        }
    })?;
    let sphere = faces(stock)?.iter().find_map(|&id| {
        if let FaceSurface::Sphere(s) = topo.face(id).ok()?.surface() {
            Some(s)
        } else {
            None
        }
    })?;
    let axis = wall.axis();
    let center = sphere.center();
    let delta = center - wall.origin();
    let r = wall.radius();
    let ball = sphere.radius();
    if delta.cross(axis).length() > tol.linear || r >= ball {
        return None;
    }
    let AnalyticClassifier::Cylinder { z_min, z_max, .. } =
        try_build_analytic_classifier_with_tolerance(topo, tool, tol)?
    else {
        return None;
    };
    if results
        .iter()
        .any(|&id| nested_parallels(topo, id, tol) == Some(true))
    {
        return Some(false);
    }
    let lo = z_min - delta.dot(axis);
    let hi = z_max - delta.dot(axis);
    let h = ((ball - r) * (ball + r)).sqrt();
    let mut levels = [lo - r, lo, -ball, -h, 0., h, ball, hi, hi + r];
    levels.compact_sort_unstable_by(f64::total_cmp);

    let reading = Reading::Pair { op, a, b };
    let mut solids = ProbedSolids {
        topo,
        prepared: Vec::new(),
    };
    let radial = (wall.x_axis() + wall.y_axis()).normalize().ok()?;
    for pair in levels.windows(2) {
        let z = (pair[0] + pair[1]) * 0.5;
        if (z - lo).abs().min((z - hi).abs()) <= tol.linear {
            continue;
        }
        let section = ((ball - z.abs()) * (ball + z.abs())).max(0.).sqrt();
        let mid = center + axis * z;
        for rho in [0.5 * r, (r + section) * 0.5, 1.5 * r] {
            let reach = (rho - r).abs().min((rho.hypot(z) - ball).abs());
            if reach > tol.linear {
                let probe = MaterialProbe {
                    point: mid + radial * rho,
                    band: tol.linear,
                    reach,
                };
                if level_combinations(&mut solids, results, &[probe], &reading).is_none() {
                    return Some(false);
                }
            }
        }
    }
    Some(true)
}

/// Whether no crossing's ladder holds a point that contradicts the union of
/// `results` under `reading`.
fn crossings_agree(
    topo: &Topology,
    results: &[SolidId],
    crossings: &[CrossingProbes],
    reading: &Reading<'_>,
) -> bool {
    if crossings.is_empty() {
        return true;
    }
    let mut solids = ProbedSolids {
        topo,
        prepared: Vec::new(),
    };
    crossings.iter().all(|crossing| {
        let mut level = 0;
        while let Some(probes) = crossing.level(level) {
            match level_combinations(&mut solids, results, &probes, reading) {
                None => return false,
                // The four points separate the operands: the crossing is
                // held, and a shorter step adds nothing.
                Some(combinations) if combinations >= probes.len() => return true,
                Some(_) => level += 1,
            }
        }
        true
    })
}

/// How many different combinations of the operands the points of one ladder
/// level were held to the result in: decided in every operand and in the
/// union of `results`, and agreeing. A point the result leaves undecided
/// holds nothing, so its combination does not count and the next level is
/// read. `None` when a point, decided in the operands and in the union of
/// `results`, contradicts `reading`.
fn level_combinations(
    solids: &mut ProbedSolids<'_>,
    results: &[SolidId],
    probes: &[MaterialProbe],
    reading: &Reading<'_>,
) -> Option<usize> {
    let mut combinations: Vec<u64> = Vec::with_capacity(probes.len());
    for probe in probes {
        let Some(expected) = reading.expected(probe, solids) else {
            continue;
        };
        let Some(inside) = solids.in_union(results, probe) else {
            continue;
        };
        if inside == expected.inside {
            if let Some(held_by) = expected.held_by
                && !combinations.contains(&held_by)
            {
                combinations.push(held_by);
            }
        } else {
            log::debug!(
                "material witness {} at {:?} (reach {:e}): result holds material = {inside}, \
                 operands call for {}",
                reading.name(),
                probe.point,
                probe.reach,
                expected.inside
            );
            return None;
        }
    }
    Some(combinations.len())
}

/// The solids probes are classified in, each prepared for the analytic ray
/// cast on first use.
struct ProbedSolids<'a> {
    topo: &'a Topology,
    /// `None` for a solid that could not be prepared: it decides nothing.
    prepared: Vec<(SolidId, Option<PreparedSolid<'a>>)>,
}

impl ProbedSolids<'_> {
    /// Whether `probe` lies inside `solid`; `None` when the ray cast does
    /// not decide it (on the boundary, or the solid cannot be read).
    fn inside(&mut self, solid: SolidId, probe: &MaterialProbe) -> Option<bool> {
        let index = if let Some(index) = self.prepared.iter().position(|(id, _)| *id == solid) {
            index
        } else {
            self.prepared
                .push((solid, PreparedSolid::prepare(self.topo, solid).ok()));
            self.prepared.len() - 1
        };
        let prepared = self.prepared.get(index)?.1.as_ref()?;
        // The probe stands `reach` off the surfaces it was taken beside; the
        // on-boundary band must not swallow it.
        let defaults = ClassifyOptions::default();
        let options = ClassifyOptions {
            tolerance: defaults.tolerance.min(probe.band),
            ..defaults
        };
        match prepared.classify_point(probe.point, &options) {
            Ok(remus_check::classify::PointClassification::Inside) => Some(true),
            Ok(remus_check::classify::PointClassification::Outside) => Some(false),
            Ok(remus_check::classify::PointClassification::OnBoundary) | Err(_) => None,
        }
    }

    /// Whether `probe` lies inside the union of `solids`: inside any one, or
    /// decided outside every one. The empty union holds nothing.
    fn in_union(&mut self, solids: &[SolidId], probe: &MaterialProbe) -> Option<bool> {
        let mut all_decided = true;
        for &solid in solids {
            match self.inside(solid, probe) {
                Some(true) => return Some(true),
                Some(false) => {}
                None => all_decided = false,
            }
        }
        all_decided.then_some(false)
    }
}

/// Whether no unambiguous grid point contradicts `results` (their union)
/// being `op` of `a` and `b`. Unmeasurable boxes and unclassifiable points
/// are not witnesses; only a clear contradiction rejects. An empty `results`
/// is the empty set.
pub(super) fn material_witnesses_agree(
    topo: &Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    results: &[SolidId],
    tol: Tolerance,
) -> bool {
    let (Ok(a_box), Ok(b_box)) = (
        crate::measure::solid_bounding_box(topo, a),
        crate::measure::solid_bounding_box(topo, b),
    ) else {
        return true;
    };
    // Where the result may hold material: a union within both operands'
    // boxes, a difference within its blank's, an intersection within their
    // overlap. Points outside those are outside every operand that matters,
    // and the result's vertices are already held there by
    // `result_within_operand_bounds`. The overlap is always sampled on its
    // own grid as well: it is where the operation decides anything, and it
    // can be far smaller than the union of the boxes (a tube under an
    // annular cutter).
    let common = overlap(a_box, b_box);
    let regions: Vec<Aabb3> = match op {
        BooleanOp::Fuse => [Some(a_box), Some(b_box), common]
            .into_iter()
            .flatten()
            .collect(),
        BooleanOp::Cut => [Some(a_box), common].into_iter().flatten().collect(),
        BooleanOp::Intersect => common.into_iter().collect(),
    };
    let Some(scale) = regions
        .iter()
        .map(|r| (r.max - r.min).length())
        .reduce(f64::max)
    else {
        return true;
    };
    let deflection = (scale * DEFLECTION_FRACTION)
        .min(MAX_DEFLECTION)
        .max(tol.linear);
    let margin = 2.0 * deflection;
    let mut in_a = RobustClassifier::new(topo, a, deflection, margin);
    let mut in_b = RobustClassifier::new(topo, b, deflection, margin);
    let mut in_results: Vec<RobustClassifier<'_>> = results
        .iter()
        .map(|&result| RobustClassifier::new(topo, result, deflection, margin))
        .collect();
    let decided = |classifier: &mut RobustClassifier<'_>, p: Point3| match classifier.classify(p) {
        Ok(PointClassification::Inside) => Some(true),
        Ok(PointClassification::Outside) => Some(false),
        Ok(PointClassification::OnBoundary) | Err(_) => None,
    };
    #[allow(clippy::cast_precision_loss)]
    let at = |i: usize| (i as f64 + 0.5) / GRID as f64;
    for region in regions {
        let extent = region.max - region.min;
        if extent.x() <= tol.linear || extent.y() <= tol.linear || extent.z() <= tol.linear {
            continue;
        }
        for i in 0..GRID {
            for j in 0..GRID {
                for k in 0..GRID {
                    let p = Point3::new(
                        extent.x().mul_add(at(i), region.min.x()),
                        extent.y().mul_add(at(j), region.min.y()),
                        extent.z().mul_add(at(k), region.min.z()),
                    );
                    let (Some(pa), Some(pb)) = (decided(&mut in_a, p), decided(&mut in_b, p))
                    else {
                        continue;
                    };
                    // Inside the union of the results when inside any one.
                    // The winding classifier counts a point inside two
                    // overlapping shells as inside (winding 2), which is how
                    // a union that kept both operands' whole shells looks
                    // right to it, so each result must also agree under the
                    // analytic ray cast.
                    let mut pr = Some(false);
                    let mut parity = Some(false);
                    for in_result in &mut in_results {
                        match decided(in_result, p) {
                            Some(true) => pr = Some(true),
                            Some(false) => {}
                            None => pr = pr.filter(|&inside| inside),
                        }
                        match in_result.fallback_ray_cast(p) {
                            Ok(PointClassification::Inside) => parity = Some(true),
                            Ok(PointClassification::Outside) => {}
                            Ok(PointClassification::OnBoundary) | Err(_) => {
                                parity = parity.filter(|&inside| inside);
                            }
                        }
                    }
                    let Some(pr) = pr else {
                        continue;
                    };
                    let expected = match op {
                        BooleanOp::Fuse => pa || pb,
                        BooleanOp::Cut => pa && !pb,
                        BooleanOp::Intersect => pa && pb,
                    };
                    if pr != expected || parity.is_some_and(|inside| inside != expected) {
                        log::debug!(
                            "material witness {op:?} at {p:?}: a={pa} b={pb} result={pr} \
                             (ray parity {parity:?}), expected {expected}"
                        );
                        return false;
                    }
                }
            }
        }
    }
    true
}

/// The overlap of two boxes, `None` when they do not overlap.
fn overlap(a: Aabb3, b: Aabb3) -> Option<Aabb3> {
    let min = Point3::new(
        a.min.x().max(b.min.x()),
        a.min.y().max(b.min.y()),
        a.min.z().max(b.min.z()),
    );
    let max = Point3::new(
        a.max.x().min(b.max.x()),
        a.max.y().min(b.max.y()),
        a.max.z().min(b.max.z()),
    );
    (min.x() <= max.x() && min.y() <= max.y() && min.z() <= max.z()).then_some(Aabb3 { min, max })
}

#[cfg(test)]
mod certified_crossing_tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use remus_math::mat::Mat4;
    use remus_math::vec::Vec3;

    use super::*;
    use crate::boolean::boolean;
    use crate::primitives::make_cylinder;
    use crate::transform::transform_solid;

    /// Two cylinders of radius 5 and height 10 on parallel axes 9 apart, the
    /// second raised 3: `a` fills `x² + y² ≤ 25`, `0 ≤ z ≤ 10` and `b` fills
    /// `(x − 9)² + y² ≤ 25`, `3 ≤ z ≤ 13`.
    fn pair() -> (Topology, SolidId, SolidId) {
        pair_at(9.0, 3.0)
    }

    /// The same cylinders with `b`'s axis at `x = d`, raised `dz`.
    fn pair_at(d: f64, dz: f64) -> (Topology, SolidId, SolidId) {
        let mut topo = Topology::new();
        let a = make_cylinder(&mut topo, 5.0, 10.0).unwrap();
        let b = make_cylinder(&mut topo, 5.0, 10.0).unwrap();
        transform_solid(&mut topo, b, &Mat4::translation(d, 0.0, dz)).unwrap();
        (topo, a, b)
    }

    fn probe(x: f64, y: f64, z: f64) -> MaterialProbe {
        MaterialProbe {
            point: Point3::new(x, y, z),
            reach: 0.25,
            band: 0.0625,
        }
    }

    /// In both operands, in `a` alone, in `b` alone and in neither, each at
    /// least 0.5 from every face of either.
    fn in_both() -> MaterialProbe {
        probe(4.5, 0.0, 5.0)
    }
    fn in_a_only() -> MaterialProbe {
        probe(0.0, 0.0, 5.0)
    }
    fn in_b_only() -> MaterialProbe {
        probe(9.0, 0.0, 8.0)
    }
    fn in_neither() -> MaterialProbe {
        probe(0.0, 0.0, 20.0)
    }

    /// Whether no point of `probes`, read as one ladder level, contradicts
    /// `results` under `reading`.
    fn level_agrees(
        topo: &Topology,
        reading: &Reading<'_>,
        results: &[SolidId],
        probes: &[MaterialProbe],
    ) -> bool {
        let mut solids = ProbedSolids {
            topo,
            prepared: Vec::new(),
        };
        level_combinations(&mut solids, results, probes, reading).is_some()
    }

    /// [`level_agrees`] for `op` of `a` and `b`.
    fn points_agree(
        topo: &Topology,
        op: BooleanOp,
        a: SolidId,
        b: SolidId,
        results: &[SolidId],
        probes: &[MaterialProbe],
    ) -> bool {
        level_agrees(topo, &Reading::Pair { op, a, b }, results, probes)
    }

    /// A crossing with one level, whose four points stand 0.25 either way
    /// along x and z from `probe`'s point: in the same material as it, for a
    /// point 0.5 from every face.
    fn around(probe: MaterialProbe) -> CrossingProbes {
        CrossingProbes {
            crossing: probe.point,
            across: Vec3::new(0.25, 0.0, 0.0),
            off: Vec3::new(0.0, 0.0, 0.25),
            least_reach: 0.25,
            band: LINEAR,
        }
    }

    /// The crossing phase FF records where `b`'s wall (axis at `x = d`)
    /// meets `a`'s top: the point of the wall nearest `a`'s axis, its first
    /// steps `reach` long, read down to the default tolerance's least reach.
    fn top_crossing(d: f64, reach: f64) -> CrossingProbes {
        CrossingProbes {
            crossing: Point3::new(d - 5.0, 0.0, 10.0),
            across: Vec3::new(-reach, 0.0, 0.0),
            off: Vec3::new(0.0, 0.0, reach),
            least_reach: LEAST_REACH,
            band: LINEAR,
        }
    }

    /// The linear tolerance, and a tolerance and a quarter: the band and
    /// the least reach phase FF records.
    const LINEAR: f64 = 1e-7;
    const LEAST_REACH: f64 = 1.25e-7;

    const OPS: [BooleanOp; 3] = [BooleanOp::Cut, BooleanOp::Fuse, BooleanOp::Intersect];

    #[test]
    fn the_blank_returned_whole_contradicts_a_cut_only_where_the_tool_holds_it() {
        let (topo, a, b) = pair();
        // B288: the cut handed back `a`. It is wrong exactly in `a ∩ b`.
        assert!(!points_agree(
            &topo,
            BooleanOp::Cut,
            a,
            b,
            &[a],
            &[in_both()]
        ));
        for elsewhere in [in_a_only(), in_b_only(), in_neither()] {
            assert!(
                points_agree(&topo, BooleanOp::Cut, a, b, &[a], &[elsewhere]),
                "the blank is the cut at {:?}",
                elsewhere.point
            );
        }
        // One contradiction among agreeing probes is enough.
        assert!(!points_agree(
            &topo,
            BooleanOp::Cut,
            a,
            b,
            &[a],
            &[in_a_only(), in_neither(), in_both(), in_b_only()]
        ));
    }

    #[test]
    fn each_operation_is_contradicted_where_an_operand_returned_whole_differs_from_it() {
        let (topo, a, b) = pair();
        // (operation, result, the probes it is wrong at); it is right at the
        // other probes.
        let cases: [(BooleanOp, &[SolidId], &[MaterialProbe]); 6] = [
            (BooleanOp::Fuse, &[a], &[in_b_only()]),
            (BooleanOp::Fuse, &[b], &[in_a_only()]),
            (BooleanOp::Fuse, &[], &[in_both(), in_a_only(), in_b_only()]),
            (BooleanOp::Intersect, &[a], &[in_a_only()]),
            (BooleanOp::Intersect, &[], &[in_both()]),
            (BooleanOp::Cut, &[], &[in_a_only()]),
        ];
        for (op, results, wrong) in cases {
            for candidate in [in_both(), in_a_only(), in_b_only(), in_neither()] {
                let expected = !wrong.contains(&candidate);
                assert_eq!(
                    points_agree(&topo, op, a, b, results, &[candidate]),
                    expected,
                    "{op:?} with {} result solid(s) at {:?}",
                    results.len(),
                    candidate.point
                );
            }
        }
        // Operands that both hold the union are the union.
        for candidate in [in_both(), in_a_only(), in_b_only(), in_neither()] {
            assert!(points_agree(
                &topo,
                BooleanOp::Fuse,
                a,
                b,
                &[a, b],
                &[candidate]
            ));
        }
    }

    #[test]
    fn the_booleans_own_results_agree_at_every_probe() {
        for op in OPS {
            let (mut topo, a, b) = pair();
            let result = boolean(&mut topo, op, a, b).unwrap();
            assert!(
                points_agree(
                    &topo,
                    op,
                    a,
                    b,
                    &[result],
                    &[in_both(), in_a_only(), in_b_only(), in_neither()]
                ),
                "{op:?}"
            );
            // And each is contradicted as one of the other two operations
            // somewhere among the four.
            for other in OPS {
                if other != op {
                    assert!(
                        !points_agree(
                            &topo,
                            other,
                            a,
                            b,
                            &[result],
                            &[in_both(), in_a_only(), in_b_only(), in_neither()]
                        ),
                        "the {op:?} result read as {other:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn a_probe_on_a_boundary_is_no_witness() {
        let (mut topo, a, b) = pair();
        let stub = make_cylinder(&mut topo, 2.0, 4.0).unwrap();
        // On `b`'s wall inside `a`, on `a`'s wall inside `b`, and on `a`'s
        // top inside `b`: each undecided in one operand, so the blank, the
        // tool and nothing at all pass as any operation there.
        for point in [(4.0, 0.0, 5.0), (5.0, 0.0, 5.0), (4.5, 0.0, 10.0)] {
            let on_boundary = probe(point.0, point.1, point.2);
            for op in OPS {
                for results in [&[a][..], &[b][..], &[][..]] {
                    assert!(
                        points_agree(&topo, op, a, b, results, &[on_boundary]),
                        "{op:?} at {point:?}"
                    );
                }
            }
        }
        // Undecided in the result alone: a stub of radius 2 and height 4 on
        // `a`'s axis, offered as the cut. Its top centre is inside `a` and
        // outside `b`, so the operands call for material there and the stub
        // gives no verdict; a point above the stub is decided against it.
        assert!(points_agree(
            &topo,
            BooleanOp::Cut,
            a,
            b,
            &[stub],
            &[probe(0.0, 0.0, 4.0)]
        ));
        assert!(!points_agree(
            &topo,
            BooleanOp::Cut,
            a,
            b,
            &[stub],
            &[in_a_only()]
        ));
    }

    #[test]
    fn a_probes_reach_narrows_the_on_boundary_band_to_decide_it() {
        let (topo, a, b) = pair();
        // 5e-7 inside `b`'s wall (and well inside `a`): within the default
        // on-boundary band of 1e-6, so a probe that claims a wide reach is
        // undecided, and one that states its true reach is decided.
        let point = Point3::new(4.0 + 5e-7, 0.0, 5.0);
        let wide = MaterialProbe {
            point,
            reach: 1.0,
            band: 0.25,
        };
        let stated = MaterialProbe {
            point,
            reach: 1e-6,
            band: 2.5e-7,
        };
        assert!(points_agree(&topo, BooleanOp::Cut, a, b, &[a], &[wide]));
        assert!(!points_agree(&topo, BooleanOp::Cut, a, b, &[a], &[stated]));
    }

    #[test]
    fn a_cluster_union_is_checked_against_every_member() {
        let (topo, a, b) = pair();
        let checks = |probes: &[MaterialProbe]| MaterialChecks {
            dropped_chains: false,
            crossings: probes.iter().copied().map(around).collect(),
            unprobed: false,
        };
        let everywhere = [in_both(), in_a_only(), in_b_only(), in_neither()];
        assert!(checks(&everywhere).union_agrees(&topo, &[a, b], &[a, b]));
        assert!(!checks(&everywhere).union_agrees(&topo, &[a, b], &[a]));
        assert!(!checks(&[in_b_only()]).union_agrees(&topo, &[a, b], &[a]));
        assert!(!checks(&[in_a_only()]).union_agrees(&topo, &[a, b], &[]));
        assert!(checks(&[in_both(), in_a_only(), in_neither()]).union_agrees(&topo, &[a, b], &[a]));
        // A member the probe is undecided in decides nothing, unless another
        // member holds it.
        let union = Reading::Union(&[a, b]);
        let on_b = probe(4.0, 0.0, 12.0);
        assert!(level_agrees(&topo, &union, &[], &[on_b]));
        let on_b_in_a = probe(4.0, 0.0, 5.0);
        assert!(!level_agrees(&topo, &union, &[], &[on_b_in_a]));
    }

    /// The re-check of #2288: a cluster's ladder is read to its end. The
    /// pair shares 0.001 of height and has two crossings, `b`'s wall in
    /// `a`'s top at (4.98, 0, 10) and `a`'s wall in `b`'s bottom at
    /// (5, 0, 9.999). Two spheres of radius 0.0005, one round a first-level
    /// point of each, give that level a fourth combination of the members'
    /// material though none of its points lies in both cylinders. Counted as
    /// separating the members, the first levels ended the reading, and `a`
    /// with `b` shortened from below to z = 10.001 passed as the union: it
    /// lacks `b`'s material at (5.00064, 0, 9.99964), a point of the second
    /// crossing's fourth level.
    #[test]
    fn a_clusters_ladder_is_read_past_members_that_are_not_the_crossing() {
        use crate::primitives::make_sphere;

        let (mut topo, a, b) = pair_at(9.98, 9.999);
        let crossings = [
            top_crossing(9.98, 0.005),
            CrossingProbes {
                crossing: Point3::new(5.0, 0.0, 9.999),
                across: Vec3::new(0.005_12, 0.0, 0.0),
                off: Vec3::new(0.0, 0.0, 0.005_12),
                least_reach: LEAST_REACH,
                band: LINEAR,
            },
        ];
        let mut sphere = |x: f64, z: f64| {
            let sphere = make_sphere(&mut topo, 0.0005, 16).unwrap();
            transform_solid(&mut topo, sphere, &Mat4::translation(x, 0.0, z)).unwrap();
            sphere
        };
        let spheres = [sphere(4.985, 9.995), sphere(5.005, 10.004)];
        let shortened = make_cylinder(&mut topo, 5.0, 9.998).unwrap();
        transform_solid(&mut topo, shortened, &Mat4::translation(9.98, 0.0, 10.001)).unwrap();
        let members = [a, b, spheres[0], spheres[1]];
        let candidate = [a, shortened, spheres[0], spheres[1]];

        // The fixture: each first level lies in four different combinations
        // of the members, none of them both cylinders, and the candidate
        // agrees with the union at all four.
        let mut solids = ProbedSolids {
            topo: &topo,
            prepared: Vec::new(),
        };
        for crossing in &crossings {
            let first = crossing.level(0).unwrap();
            let mut masks: Vec<u8> = Vec::new();
            for probe in &first {
                let mut mask = 0_u8;
                for (bit, &member) in members.iter().enumerate() {
                    if solids.inside(member, probe).unwrap() {
                        mask |= 1 << bit;
                    }
                }
                assert_ne!(mask & 0b11, 0b11, "{:?} lies in both", probe.point);
                assert_eq!(
                    solids.in_union(&candidate, probe),
                    Some(mask != 0),
                    "{:?}",
                    probe.point
                );
                if !masks.contains(&mask) {
                    masks.push(mask);
                }
            }
            assert_eq!(masks.len(), 4, "{:?}", crossing.crossing);
        }
        let fourth = crossings[1].level(3).unwrap();
        let missing = fourth
            .iter()
            .find(|probe| probe.point.x() > 5.0 && probe.point.z() > 9.999)
            .unwrap();
        assert_eq!(solids.inside(b, missing), Some(true));
        assert_eq!(solids.in_union(&candidate, missing), Some(false));

        let checks = MaterialChecks {
            dropped_chains: false,
            crossings: crossings.to_vec(),
            unprobed: false,
        };
        assert!(checks.union_agrees(&topo, &members, &members));
        assert!(!checks.union_agrees(&topo, &members, &candidate));
        // Without the spheres the first levels hold three combinations and
        // the ladder was read on: the same candidate, refused as before.
        assert!(checks.union_agrees(&topo, &[a, b], &[a, b]));
        assert!(!checks.union_agrees(&topo, &[a, b], &[a, shortened]));
    }

    #[test]
    fn checks_without_a_drop_or_a_crossing_pass_any_result_and_probes_alone_skip_the_grid() {
        let (topo, a, b) = pair();
        let none = MaterialChecks::of(&SectionDropScope::enter());
        assert!(none.is_empty());
        let tol = Tolerance::default();
        for op in OPS {
            for results in [&[a][..], &[b][..], &[][..]] {
                assert!(none.agree(&topo, op, a, b, results, tol));
            }
        }
        // With probes and no dropped chain the grid is not consulted: the
        // blank passes as the cut at points outside the tool, although the
        // grid would find `a ∩ b` (a region 1 wide) at once.
        let crossing = MaterialChecks {
            dropped_chains: false,
            crossings: vec![around(in_a_only())],
            unprobed: false,
        };
        assert!(!crossing.is_empty());
        assert!(crossing.agree(&topo, BooleanOp::Cut, a, b, &[a], tol));
        assert!(!material_witnesses_agree(
            &topo,
            BooleanOp::Cut,
            a,
            b,
            &[a],
            tol
        ));
        let both = MaterialChecks {
            dropped_chains: true,
            crossings: vec![around(in_a_only())],
            unprobed: false,
        };
        assert!(!both.agree(&topo, BooleanOp::Cut, a, b, &[a], tol));
        let at_the_lens = MaterialChecks {
            dropped_chains: false,
            crossings: vec![around(in_both())],
            unprobed: false,
        };
        assert!(!at_the_lens.agree(&topo, BooleanOp::Cut, a, b, &[a], tol));
    }

    #[test]
    fn a_certified_crossing_without_probes_agrees_with_no_result() {
        for op in OPS {
            let (mut topo, a, b) = pair();
            let result = boolean(&mut topo, op, a, b).unwrap();
            let crossings: Vec<CrossingProbes> =
                [in_both(), in_a_only(), in_b_only(), in_neither()]
                    .into_iter()
                    .map(around)
                    .chain([top_crossing(9.0, 0.5)])
                    .collect();
            let probed = MaterialChecks {
                dropped_chains: false,
                crossings: crossings.clone(),
                unprobed: false,
            };
            let tol = Tolerance::default();
            assert!(probed.agree(&topo, op, a, b, &[result], tol));
            // The same right result, with a crossing no point was kept for
            // (alone, or among crossings that all agree): not vouched for.
            for crossings in [crossings, Vec::new()] {
                let unprobed = MaterialChecks {
                    dropped_chains: false,
                    crossings,
                    unprobed: true,
                };
                assert!(!unprobed.is_empty());
                assert!(!unprobed.agree(&topo, op, a, b, &[result], tol), "{op:?}");
                assert!(!unprobed.union_agrees(&topo, &[a, b], &[a, b]));
            }
        }
    }

    /// The four points of a crossing's first level, by closed form one in
    /// each combination of the pair's material, hold each operation's own
    /// result and refuse each operand handed back as it.
    #[test]
    fn a_crossings_first_level_separates_the_operands() {
        let crossing = top_crossing(9.0, 0.5);
        for op in OPS {
            let (mut topo, a, b) = pair();
            let result = boolean(&mut topo, op, a, b).unwrap();
            assert!(
                certified_crossings_agree(&topo, op, a, b, &[result], &[crossing]),
                "{op:?}"
            );
            for other in OPS {
                if other != op {
                    assert!(
                        !certified_crossings_agree(&topo, other, a, b, &[result], &[crossing]),
                        "the {op:?} result read as {other:?}"
                    );
                }
            }
        }
        let (topo, a, b) = pair();
        // B288: the blank as the cut. Also the blank as the union, and
        // nothing as the intersection.
        assert!(!certified_crossings_agree(
            &topo,
            BooleanOp::Cut,
            a,
            b,
            &[a],
            &[crossing]
        ));
        assert!(!certified_crossings_agree(
            &topo,
            BooleanOp::Fuse,
            a,
            b,
            &[a],
            &[crossing]
        ));
        assert!(!certified_crossings_agree(
            &topo,
            BooleanOp::Intersect,
            a,
            b,
            &[],
            &[crossing]
        ));
    }

    /// Review of #2288: the tool raised 9.999, so both cylinders hold only
    /// `9.999 ≤ z ≤ 10`. The crossing's first steps of 0.005 leave that
    /// slab: no point of the first level lies in both, and the blank agrees
    /// with the cut at all four. Down the ladder the step of 0.000625 puts a
    /// point in both, and the blank is refused. With 1e-5 shared (the strict
    /// crossing depth) the last levels still reach it; with 3e-6, 6e-7 and
    /// 3e-7 (the re-checks of #2288: under the ladder's earlier floors of
    /// 4e-6 and 4e-7, where the blank passed as the cut and nothing as the
    /// intersection) and with 2.5e-7 the last step, a tolerance and a
    /// quarter, does: the point there is over a tolerance from both caps.
    #[test]
    fn material_thinner_than_the_first_step_is_found_down_the_ladder() {
        for shared in [1e-3, 1e-4, 1e-5, 3e-6, 6e-7, 3e-7, 2.5e-7] {
            let what = format!("{shared:e} of height shared");
            let (mut topo, a, b) = pair_at(9.98, 10.0 - shared);
            let crossing = top_crossing(9.98, 0.005);
            let first = crossing.level(0).unwrap();
            // The point inside both walls, below `a`'s top: under `b`'s
            // bottom at the first step.
            assert!(
                points_agree(&topo, BooleanOp::Cut, a, b, &[a], &first),
                "{what}: the first level alone"
            );
            assert!(
                !certified_crossings_agree(&topo, BooleanOp::Cut, a, b, &[a], &[crossing]),
                "{what}: the blank as the cut"
            );
            assert!(
                !certified_crossings_agree(&topo, BooleanOp::Intersect, a, b, &[], &[crossing]),
                "{what}: nothing as the intersection"
            );
            // Both operands together are the union at every level, and an
            // operand alone is not.
            assert!(
                certified_crossings_agree(&topo, BooleanOp::Fuse, a, b, &[a, b], &[crossing]),
                "{what}: both as the union"
            );
            assert!(
                !certified_crossings_agree(&topo, BooleanOp::Fuse, a, b, &[a], &[crossing]),
                "{what}: the blank as the union"
            );
            // The intersection the engine builds is held at every level
            // (it may refuse one a few tolerances thick).
            let common = boolean(&mut topo, BooleanOp::Intersect, a, b);
            assert!(common.is_ok() || shared < 2e-6, "{what}: {common:?}");
            if let Ok(common) = common {
                assert!(
                    certified_crossings_agree(
                        &topo,
                        BooleanOp::Intersect,
                        a,
                        b,
                        &[common],
                        &[crossing]
                    ),
                    "{what}: the intersection"
                );
            }
        }
    }

    /// A certified crossing does not mean the solids overlap. A tool
    /// standing on the blank's top, its rim over the cap, shares no material
    /// with it: no level holds a point in both, the ladder runs out, and the
    /// blank is the cut, both are the union and nothing is the intersection.
    /// The same for a tool sunk one or two tolerances into the top: no
    /// point of that slab is a tolerance clear of both its faces, so none is
    /// decided in both cylinders.
    #[test]
    fn a_crossing_whose_points_never_separate_contradicts_nothing() {
        for sunk in [0.0, 1e-7, 2e-7] {
            let what = format!("sunk {sunk:e}");
            let (topo, a, b) = pair_at(9.98, 10.0 - sunk);
            let crossing = top_crossing(9.98, 0.005);
            let mut levels = 0;
            while crossing.level(levels).is_some() {
                levels += 1;
            }
            assert!(levels > 12, "{what}: the ladder has {levels} levels");
            let last = crossing.level(levels - 1).unwrap()[0].reach;
            assert!(
                (last - LEAST_REACH).abs() < 1e-20,
                "{what}: last step {last:e}"
            );
            assert!(
                certified_crossings_agree(&topo, BooleanOp::Cut, a, b, &[a], &[crossing]),
                "{what}: the blank as the cut"
            );
            assert!(
                certified_crossings_agree(&topo, BooleanOp::Fuse, a, b, &[a, b], &[crossing]),
                "{what}: both as the union"
            );
            assert!(
                certified_crossings_agree(&topo, BooleanOp::Intersect, a, b, &[], &[crossing]),
                "{what}: nothing as the intersection"
            );
            // The points still decide what they can: the tool alone is not
            // the union.
            assert!(
                !certified_crossings_agree(&topo, BooleanOp::Fuse, a, b, &[b], &[crossing]),
                "{what}: the tool as the union"
            );
        }
    }

    /// A crossing is read to the first level whose points separate the
    /// operands, and no further: a stub that holds only a second-level point
    /// outside both cylinders passes beside them as the union. With the
    /// first level short of four combinations (the stub's point taken there
    /// instead) the same stub is refused.
    #[test]
    fn a_crossing_held_at_one_level_is_not_read_further() {
        let (mut topo, a, b) = pair();
        let crossing = top_crossing(9.0, 0.5);
        // The second level's point outside both: 0.25 outside `b`'s wall and
        // above `a`'s top, at (3.75, 0, 10.25).
        let stub = make_cylinder(&mut topo, 0.1, 0.2).unwrap();
        transform_solid(&mut topo, stub, &Mat4::translation(3.75, 0.0, 10.15)).unwrap();
        let second = crossing.level(1).unwrap();
        assert!(
            !points_agree(&topo, BooleanOp::Fuse, a, b, &[a, b, stub], &second),
            "the stub holds a second-level point"
        );
        assert!(certified_crossings_agree(
            &topo,
            BooleanOp::Fuse,
            a,
            b,
            &[a, b, stub],
            &[crossing]
        ));
        // Started at that step, the crossing's first level is the one the
        // stub contradicts.
        assert!(!certified_crossings_agree(
            &topo,
            BooleanOp::Fuse,
            a,
            b,
            &[a, b, stub],
            &[top_crossing(9.0, 0.25)]
        ));
    }

    /// A level holds a crossing only where the result decides its points.
    /// `a` turned down to radius 4.5 has its wall through (4.5, 0, 9.5), the
    /// first level's point in both cylinders, and leaves it undecided: three
    /// combinations are held there, not four, so the crossing is read on.
    /// The second level's point in both, (4.25, 0, 9.75), lies inside the
    /// turned cylinder, where a cut holds nothing, and refuses it.
    #[test]
    fn a_level_the_result_leaves_undecided_does_not_hold_the_crossing() {
        let (mut topo, a, b) = pair();
        let crossing = top_crossing(9.0, 0.5);
        let turned = make_cylinder(&mut topo, 4.5, 10.0).unwrap();
        let reading = Reading::Pair {
            op: BooleanOp::Cut,
            a,
            b,
        };
        let held = |probes: &[MaterialProbe], results: &[SolidId]| {
            let mut solids = ProbedSolids {
                topo: &topo,
                prepared: Vec::new(),
            };
            level_combinations(&mut solids, results, probes, &reading)
        };
        let first = crossing.level(0).unwrap();
        let second = crossing.level(1).unwrap();
        assert_eq!(held(&first, &[turned]), Some(3), "the first level");
        assert_eq!(held(&second, &[turned]), None, "the second level");
        assert!(!certified_crossings_agree(
            &topo,
            BooleanOp::Cut,
            a,
            b,
            &[turned],
            &[crossing]
        ));

        // The blank decides all four of the first level and is refused
        // there; the cut itself holds all four.
        assert_eq!(held(&first, &[a]), None, "the blank");
        let cut = boolean(&mut topo, BooleanOp::Cut, a, b).unwrap();
        let mut solids = ProbedSolids {
            topo: &topo,
            prepared: Vec::new(),
        };
        assert_eq!(
            level_combinations(&mut solids, &[cut], &first, &reading),
            Some(4),
            "the cut"
        );
    }
}
