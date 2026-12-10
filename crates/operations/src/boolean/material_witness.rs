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
//! the check.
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
//! is ([`remus_algo::gfa::MaterialProbe`]), and
//! [`certified_crossings_agree`] classifies exactly those points, with the
//! analytic ray cast, in each operand and in the result. The check is the
//! same one-sided detector, aimed where the section set is known to be
//! incomplete: a decided disagreement refuses, and nothing is assumed of the
//! points themselves.
use remus_algo::gfa::{MaterialProbe, SectionDropScope};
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
    probes: Vec<MaterialProbe>,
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
            probes: drops.material_probes(),
            unprobed: drops.certified_crossing_unprobed(),
        }
    }

    /// Whether nothing was recorded that a result must be checked for.
    pub(super) const fn is_empty(&self) -> bool {
        !self.dropped_chains && self.probes.is_empty() && !self.unprobed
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
            && certified_crossings_agree(topo, op, a, b, results, &self.probes)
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
        !self.unprobed
            && probes_agree(
                topo,
                results,
                &self.probes,
                "Fuse (cluster)",
                |probe, solids| solids.in_union(members, probe),
            )
    }
}

/// Whether no certified-crossing probe contradicts `results` (their union)
/// being `op` of `a` and `b`.
///
/// Each probe is classified with the analytic ray cast in `a`, in `b` and in
/// every result. A probe any of them leaves undecided (on a boundary, or
/// unreadable) is no witness; a probe decided in all of them must lie in the
/// results exactly when the operation says. An empty `results` is the empty
/// set.
pub(super) fn certified_crossings_agree(
    topo: &Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    results: &[SolidId],
    probes: &[MaterialProbe],
) -> bool {
    let name = match op {
        BooleanOp::Fuse => "Fuse",
        BooleanOp::Cut => "Cut",
        BooleanOp::Intersect => "Intersect",
    };
    probes_agree(topo, results, probes, name, |probe, solids| {
        let in_a = solids.inside(a, probe)?;
        let in_b = solids.inside(b, probe)?;
        Some(match op {
            BooleanOp::Fuse => in_a || in_b,
            BooleanOp::Cut => in_a && !in_b,
            BooleanOp::Intersect => in_a && in_b,
        })
    })
}

/// Whether, at every probe where `expected` decides what the operands call
/// for, the union of `results` is decided and agrees.
fn probes_agree(
    topo: &Topology,
    results: &[SolidId],
    probes: &[MaterialProbe],
    operation: &str,
    expected: impl Fn(&MaterialProbe, &mut ProbedSolids<'_>) -> Option<bool>,
) -> bool {
    if probes.is_empty() {
        return true;
    }
    let mut solids = ProbedSolids {
        topo,
        prepared: Vec::new(),
    };
    for probe in probes {
        let Some(expected) = expected(probe, &mut solids) else {
            continue;
        };
        let Some(inside) = solids.in_union(results, probe) else {
            continue;
        };
        if inside != expected {
            log::debug!(
                "certified crossing {operation} at {:?} (reach {:e}): result holds material = {inside}, \
                 operands call for {expected}",
                probe.point,
                probe.reach
            );
            return false;
        }
    }
    true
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
            tolerance: defaults.tolerance.min(0.25 * probe.reach),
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

    use super::*;
    use crate::boolean::boolean;
    use crate::primitives::make_cylinder;
    use crate::transform::transform_solid;

    /// Two cylinders of radius 5 and height 10 on parallel axes 9 apart, the
    /// second raised 3: `a` fills `x² + y² ≤ 25`, `0 ≤ z ≤ 10` and `b` fills
    /// `(x − 9)² + y² ≤ 25`, `3 ≤ z ≤ 13`.
    fn pair() -> (Topology, SolidId, SolidId) {
        let mut topo = Topology::new();
        let a = make_cylinder(&mut topo, 5.0, 10.0).unwrap();
        let b = make_cylinder(&mut topo, 5.0, 10.0).unwrap();
        transform_solid(&mut topo, b, &Mat4::translation(9.0, 0.0, 3.0)).unwrap();
        (topo, a, b)
    }

    fn probe(x: f64, y: f64, z: f64) -> MaterialProbe {
        MaterialProbe {
            point: Point3::new(x, y, z),
            reach: 0.25,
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

    const OPS: [BooleanOp; 3] = [BooleanOp::Cut, BooleanOp::Fuse, BooleanOp::Intersect];

    #[test]
    fn the_blank_returned_whole_contradicts_a_cut_only_where_the_tool_holds_it() {
        let (topo, a, b) = pair();
        // B288: the cut handed back `a`. It is wrong exactly in `a ∩ b`.
        assert!(!certified_crossings_agree(
            &topo,
            BooleanOp::Cut,
            a,
            b,
            &[a],
            &[in_both()]
        ));
        for elsewhere in [in_a_only(), in_b_only(), in_neither()] {
            assert!(
                certified_crossings_agree(&topo, BooleanOp::Cut, a, b, &[a], &[elsewhere]),
                "the blank is the cut at {:?}",
                elsewhere.point
            );
        }
        // One contradiction among agreeing probes is enough.
        assert!(!certified_crossings_agree(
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
                    certified_crossings_agree(&topo, op, a, b, results, &[candidate]),
                    expected,
                    "{op:?} with {} result solid(s) at {:?}",
                    results.len(),
                    candidate.point
                );
            }
        }
        // Operands that both hold the union are the union.
        for candidate in [in_both(), in_a_only(), in_b_only(), in_neither()] {
            assert!(certified_crossings_agree(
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
                certified_crossings_agree(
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
                        !certified_crossings_agree(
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
                        certified_crossings_agree(&topo, op, a, b, results, &[on_boundary]),
                        "{op:?} at {point:?}"
                    );
                }
            }
        }
        // Undecided in the result alone: a stub of radius 2 and height 4 on
        // `a`'s axis, offered as the cut. Its top centre is inside `a` and
        // outside `b`, so the operands call for material there and the stub
        // gives no verdict; a point above the stub is decided against it.
        assert!(certified_crossings_agree(
            &topo,
            BooleanOp::Cut,
            a,
            b,
            &[stub],
            &[probe(0.0, 0.0, 4.0)]
        ));
        assert!(!certified_crossings_agree(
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
        let wide = MaterialProbe { point, reach: 1.0 };
        let stated = MaterialProbe { point, reach: 1e-6 };
        assert!(certified_crossings_agree(
            &topo,
            BooleanOp::Cut,
            a,
            b,
            &[a],
            &[wide]
        ));
        assert!(!certified_crossings_agree(
            &topo,
            BooleanOp::Cut,
            a,
            b,
            &[a],
            &[stated]
        ));
    }

    #[test]
    fn a_cluster_union_is_checked_against_every_member() {
        let (topo, a, b) = pair();
        let checks = |probes: Vec<MaterialProbe>| MaterialChecks {
            dropped_chains: false,
            probes,
            unprobed: false,
        };
        let everywhere = vec![in_both(), in_a_only(), in_b_only(), in_neither()];
        assert!(checks(everywhere.clone()).union_agrees(&topo, &[a, b], &[a, b]));
        assert!(!checks(everywhere).union_agrees(&topo, &[a, b], &[a]));
        assert!(!checks(vec![in_b_only()]).union_agrees(&topo, &[a, b], &[a]));
        assert!(!checks(vec![in_a_only()]).union_agrees(&topo, &[a, b], &[]));
        assert!(
            checks(vec![in_both(), in_a_only(), in_neither()]).union_agrees(&topo, &[a, b], &[a])
        );
        // A member the probe is undecided in decides nothing, unless another
        // member holds it.
        let on_b = probe(4.0, 0.0, 12.0);
        assert!(checks(vec![on_b]).union_agrees(&topo, &[a, b], &[]));
        let on_b_in_a = probe(4.0, 0.0, 5.0);
        assert!(!checks(vec![on_b_in_a]).union_agrees(&topo, &[a, b], &[]));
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
        // blank passes as the cut at a probe outside the tool, although the
        // grid would find `a ∩ b` (a region 1 wide) at once.
        let crossing = MaterialChecks {
            dropped_chains: false,
            probes: vec![in_a_only()],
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
            probes: vec![in_a_only()],
            unprobed: false,
        };
        assert!(!both.agree(&topo, BooleanOp::Cut, a, b, &[a], tol));
        let at_the_lens = MaterialChecks {
            dropped_chains: false,
            probes: vec![in_both()],
            unprobed: false,
        };
        assert!(!at_the_lens.agree(&topo, BooleanOp::Cut, a, b, &[a], tol));
    }

    #[test]
    fn a_certified_crossing_without_probes_agrees_with_no_result() {
        for op in OPS {
            let (mut topo, a, b) = pair();
            let result = boolean(&mut topo, op, a, b).unwrap();
            let probes = vec![in_both(), in_a_only(), in_b_only(), in_neither()];
            let probed = MaterialChecks {
                dropped_chains: false,
                probes: probes.clone(),
                unprobed: false,
            };
            let tol = Tolerance::default();
            assert!(probed.agree(&topo, op, a, b, &[result], tol));
            // The same right result, with a crossing no point was kept for
            // (alone, or among probes that all agree): not vouched for.
            for probes in [probes, Vec::new()] {
                let unprobed = MaterialChecks {
                    dropped_chains: false,
                    probes,
                    unprobed: true,
                };
                assert!(!unprobed.is_empty());
                assert!(!unprobed.agree(&topo, op, a, b, &[result], tol), "{op:?}");
                assert!(!unprobed.union_agrees(&topo, &[a, b], &[a, b]));
            }
        }
    }
}
