// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Structured fuzzing of the blend and modifier operations.
//!
//! Builds a bored or bossed body — a primitive with a boolean feature already
//! cut into it — then applies one modifier: fillet, chamfer, shell or draft.
//!
//! The bore is load-bearing. Five of the fourteen defects this harness exists
//! for were the same failure in five different operations: the modifier
//! silently dropped the body's inner wires, and the solid with a bore came
//! back with the bore filled. An unbored test body cannot express that
//! failure, so the generator produces one *with* a hole in seven cases out of
//! eight, and the hole-preservation oracle is the first thing checked after
//! every modifier.

#![cfg_attr(not(test), no_main)]

#[cfg(not(test))]
use libfuzzer_sys::fuzz_target;

mod invariants;
mod shapegen;

use arbitrary::Arbitrary;
use invariants as inv;
use remus_operations::blend_ops::{chamfer_v2, fillet_v2};
use remus_operations::draft::draft;
use remus_operations::shell_op::shell;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use shapegen::{BaseBody, Refusal};

/// Bodies past this size make a fuzz iteration a timeout report rather than a
/// correctness report.
const FACE_LIMIT: usize = 80;

/// Triangles on the base body's trimmed sphere and torus faces, at the
/// battery's watertightness deflection, past which an iteration is a timeout
/// report rather than a correctness report.
///
/// [`FACE_LIMIT`] does not bound the work on its own. `solid_volume` measures
/// a body whose torus face carries a hole by meshing the whole body at a
/// deflection relative to its size, and a trimmed doubly-curved face costs
/// several times more per triangle than an untrimmed one. Every volume oracle
/// below and the volume guard inside `fillet_v2` and `chamfer_v2` take such a
/// reading, about a dozen per blend case, so one iteration costs in proportion
/// to that trimmed area, not to the face count. The six-face seed
/// `fillet-after-box-fused-with-tilted-torus-meridian-bite` carries 74,482
/// triangles here on its bitten torus; it ran 62 to 92 s per iteration in the
/// weekly runs against `-timeout=10` until Fuzz Smoke 2026-11-15 reported it
/// (run 43708174365), and the first local fuzz session after a whole-mesh
/// limit found `fillet-after-torus-fused-with-box-through-the-tube`, at 52,338,
/// in under two minutes (5.4 to 6.1 s natively). The frustum seed below the
/// limit carries 22,154 and runs in 0.64 s. Untrimmed spheres and tori, and
/// cylinders and cones, measure on exact routes and are not counted.
const TRIMMED_CURVED_LIMIT: usize = 30_000;

/// Which modifier to apply, and with what.
#[derive(Debug, Arbitrary)]
enum Modifier {
    /// Constant-radius fillet on a chosen edge subset.
    Fillet { pick: u8, stride: u8, radius: u8 },
    /// Two-distance chamfer on a chosen edge subset.
    Chamfer {
        pick: u8,
        stride: u8,
        d1: u8,
        d2: u8,
    },
    /// Hollow the body, optionally opening some faces.
    Shell {
        thickness: u8,
        open: u8,
        stride: u8,
        open_count: u8,
    },
    /// Taper a chosen face subset about a neutral plane.
    Draft {
        pick: u8,
        stride: u8,
        pull: u8,
        angle: u8,
    },
}

#[derive(Debug, Arbitrary)]
struct Case {
    body: BaseBody,
    modifier: Modifier,
}

/// Blend magnitudes stay small relative to the half-unit feature lattice, so
/// the interesting refusals (radius too large, blend runs into a hole) are
/// reachable but do not dominate.
fn small(b: u8) -> f64 {
    0.05 + f64::from(b % 12) * 0.05
}

#[cfg(not(test))]
fuzz_target!(|case: Case| {
    run_case(&case);
});

/// How far a case got before it stopped.
#[derive(Debug, PartialEq, Eq)]
enum Outcome {
    /// The generator or a base-body measurement declined, or the base body
    /// was not a solid or had too many faces: nothing to judge.
    Declined,
    /// The base body is past [`TRIMMED_CURVED_LIMIT`].
    OverTrimmedCurvedLimit,
    /// The modifier was called and refused, or returned nothing to judge.
    Modified,
    /// The modifier returned a solid and it went through the oracle battery,
    /// past the hole check at least.
    Judged,
}

fn run_case(case: &Case) -> Outcome {
    let mut topo = Topology::new();
    let body = match case.body.build(&mut topo) {
        Ok(s) => s,
        Err(Refusal::Engine(_) | Refusal::Degenerate) => return Outcome::Declined,
    };

    let Ok(before) = inv::census(&topo, body.solid) else {
        return Outcome::Declined;
    };
    if before.faces > FACE_LIMIT {
        return Outcome::Declined;
    }
    // The generator's own output must be a solid before a modifier is blamed
    // for anything. A malformed base body is a boolean finding, and the
    // boolean_tree target is where it gets reported.
    if before.free_edges > 0 || before.non_manifold_edges > 0 || before.orphan_edges > 0 {
        return Outcome::Declined;
    }
    if trimmed_curved_triangles(&topo, body.solid).is_some_and(|n| n > TRIMMED_CURVED_LIMIT) {
        return Outcome::OverTrimmedCurvedLimit;
    }
    let Some(v_before) = inv::measure(&topo, body.solid) else {
        return Outcome::Declined;
    };

    // When the stock and the bore were interior-disjoint the base body's volume
    // is known by construction, so the body is checked against a closed form
    // before any modifier gets the blame for what comes out of it.
    if let Some(expected) = body.exact {
        inv::assert_exact_volume("base body", expected, v_before.volume);
    }

    if apply(
        &mut topo,
        body.solid,
        &case.modifier,
        &before,
        v_before.volume,
    ) {
        Outcome::Judged
    } else {
        Outcome::Modified
    }
}

/// Whether `face` is a sphere or torus face cut by a boolean: it carries a
/// hole, or one of its edges is a NURBS section curve.
fn is_trimmed_curved(topo: &Topology, face: FaceId) -> Option<bool> {
    let face = topo.face(face).ok()?;
    if !matches!(
        face.surface(),
        FaceSurface::Sphere(_) | FaceSurface::Torus(_)
    ) {
        return Some(false);
    }
    if !face.inner_wires().is_empty() {
        return Some(true);
    }
    let wire = topo.wire(face.outer_wire()).ok()?;
    for used in wire.edges() {
        if matches!(
            topo.edge(used.edge()).ok()?.curve(),
            EdgeCurve::NurbsCurve(_)
        ) {
            return Some(true);
        }
    }
    Some(false)
}

/// Triangles on `solid`'s trimmed sphere and torus faces at the deflection
/// the watertightness oracle uses. `None` when a lookup or the mesher
/// declines; the gate then stays open, as if it did not exist. A body with
/// no such face is not meshed at all.
fn trimmed_curved_triangles(topo: &Topology, solid: SolidId) -> Option<usize> {
    let faces = explorer::solid_faces(topo, solid).ok()?;
    let trimmed = faces
        .iter()
        .map(|&face| is_trimmed_curved(topo, face))
        .collect::<Option<Vec<bool>>>()?;
    if !trimmed.contains(&true) {
        return Some(0);
    }
    let aabb = remus_operations::measure::solid_bounding_box(topo, solid).ok()?;
    let diag = (aabb.max - aabb.min).length();
    let deflection = inv::volume_deflection(diag) * 4.0;
    // One group per face of `solid_faces`, in that order, plus a sentinel.
    let (_, offsets) = remus_operations::tessellate::tessellate_solid_grouped_with_tolerance(
        topo,
        solid,
        deflection,
        remus_math::chord::DEFAULT_ANGULAR_TOL,
    )
    .ok()?;
    let mut count = 0;
    for (i, &is_trimmed) in trimmed.iter().enumerate() {
        if is_trimmed {
            let (start, end) = (*offsets.get(i)?, *offsets.get(i + 1)?);
            count += (end - start) as usize / 3;
        }
    }
    Some(count)
}

fn apply(
    topo: &mut Topology,
    body: SolidId,
    modifier: &Modifier,
    before: &inv::Census,
    v_before: f64,
) -> bool {
    match modifier {
        Modifier::Fillet {
            pick,
            stride,
            radius,
        } => {
            let Ok(edges) = explorer::solid_edges(topo, body) else {
                return false;
            };
            let sel = shapegen::pick_subset(&edges, *pick, *stride, 4);
            if sel.is_empty() {
                return false;
            }
            let r1 = small(*radius);
            let Ok(result) = fillet_v2(topo, body, &sel, r1) else {
                return false; // RadiusTooLarge, UnsupportedVertexBlend, ... — all passes
            };
            // I8 — a blend that did only some of the edges must be an error,
            // not an Ok carrying a silent subset (#44).
            inv::assert_complete(
                "fillet",
                sel.len(),
                result.succeeded.len() + result.skipped.len(),
                result.is_partial,
            );
            // I8b — the radius is an option, and an option must be honoured.
            // A second fillet at half the radius must not land on the same
            // solid (#52's corner mode accepted the request and ignored it).
            // Run on a clone so the comparison cannot disturb the result.
            let mut alt = topo.clone();
            if let Ok(other) = fillet_v2(&mut alt, body, &sel, r1 * 0.5)
                && !other.is_partial
                && let (Some(a), Some(b)) = (
                    inv::measure(topo, result.solid),
                    inv::measure(&alt, other.solid),
                )
            {
                inv::assert_option_honoured(
                    "fillet",
                    "radius r",
                    "radius r/2",
                    v_before,
                    a.volume,
                    b.volume,
                );
            }
            finish(topo, "fillet", result.solid, before, v_before, Growth::Any)
        }

        Modifier::Chamfer {
            pick,
            stride,
            d1,
            d2,
        } => {
            let Ok(edges) = explorer::solid_edges(topo, body) else {
                return false;
            };
            let sel = shapegen::pick_subset(&edges, *pick, *stride, 4);
            if sel.is_empty() {
                return false;
            }
            let Ok(result) = chamfer_v2(topo, body, &sel, small(*d1), small(*d2)) else {
                return false;
            };
            inv::assert_complete(
                "chamfer",
                sel.len(),
                result.succeeded.len() + result.skipped.len(),
                result.is_partial,
            );
            finish(topo, "chamfer", result.solid, before, v_before, Growth::Any)
        }

        Modifier::Shell {
            thickness,
            open,
            stride,
            open_count,
        } => {
            let Ok(faces) = explorer::solid_faces(topo, body) else {
                return false;
            };
            // Half the cases hollow a closed body; half open one or two faces.
            let open_faces = if open_count % 2 == 0 {
                Vec::new()
            } else {
                shapegen::pick_subset(&faces, *open, *stride, 2)
            };
            let Ok(result) = shell(topo, body, small(*thickness), &open_faces) else {
                return false; // Unsupported is the documented refusal here
            };
            // Hollowing must carry every inner wire onto BOTH skins, so the
            // count can only rise. #48 returned a body with the bores gone and
            // the shell open, and passed every check it was given.
            finish(topo, "shell", result, before, v_before, Growth::Shrinks)
        }

        Modifier::Draft {
            pick,
            stride,
            pull,
            angle,
        } => {
            let Ok(faces) = explorer::solid_faces(topo, body) else {
                return false;
            };
            let sel = shapegen::pick_subset(&faces, *pick, *stride, 3);
            if sel.is_empty() {
                return false;
            }
            let Ok(center) = shapegen::body_center(topo, body) else {
                return false;
            };
            let dir = shapegen::axis_dir(*pull);
            // 1..=12 degrees: a real taper, well short of collapsing a wall.
            let radians = f64::from(1 + u32::from(angle % 12)).to_radians();
            let Ok(result) = draft(topo, body, &sel, dir, center, radians) else {
                return false;
            };
            finish(topo, "draft", result, before, v_before, Growth::Any)
        }
    }
}

/// How the modifier is allowed to move the volume.
enum Growth {
    /// Any volume, as long as the two integrators agree about it.
    Any,
    /// The result must not be larger than the input — hollowing removes
    /// material, it never adds any.
    Shrinks,
}

/// The oracle battery every modifier result goes through. Returns whether the
/// result was judged, past the hole check at least.
fn finish(
    topo: &Topology,
    what: &str,
    result: SolidId,
    before: &inv::Census,
    v_before: f64,
    growth: Growth,
) -> bool {
    let Ok(after) = inv::census(topo, result) else {
        return false;
    };

    // I1/I2 — draft (#41), chamfer (#43) and shell (#48) each returned an open
    // or Euler-inconsistent shell that every existing check accepted.
    inv::assert_closed_manifold(what, &after);

    // I3 — the defect class that hit five separate operations.
    inv::assert_holes_preserved(what, before, &after);

    if after.faces > FACE_LIMIT * 4 {
        return true;
    }

    if let Ok(aabb) = remus_operations::measure::solid_bounding_box(topo, result) {
        let diag = (aabb.max - aabb.min).length();
        inv::assert_watertight_mesh(what, topo, result, inv::volume_deflection(diag) * 4.0);
    }

    // I5b — a modifier's own tolerances are the likeliest place for an absolute
    // distance to hide, because a blend radius and a shell thickness are both
    // lengths. #51's provenance budget reported surviving faces as deleted at
    // 1000x, which is this check's exact signature: the census moved with size.
    inv::assert_scale_invariant(what, topo, result, 1000.0);

    let Some(m) = inv::measure(topo, result) else {
        return true;
    };

    // I4 — a modifier may not invent material out of nothing.
    if let Growth::Shrinks = growth {
        let slack = v_before.abs().mul_add(inv::VOL_SLACK, inv::VOL_FLOOR);
        assert!(
            m.volume <= v_before + slack,
            "{what}: hollowing produced {:.6} from a solid of {:.6} — \
             removing material cannot increase the volume",
            m.volume,
            v_before,
        );
    }

    // I5 — the two volume integrators must agree about whatever it built.
    inv::assert_measurements_agree(what, topo, result, m.volume);
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    fn decode(data: &[u8]) -> Case {
        Case::arbitrary_take_rest(arbitrary::Unstructured::new(data)).unwrap()
    }

    fn base_trimmed_curved_triangles(case: &Case) -> usize {
        let mut topo = Topology::new();
        let body = case.body.build(&mut topo).ok().unwrap();
        trimmed_curved_triangles(&topo, body.solid).unwrap()
    }

    /// Fuzz Smoke 2026-11-15 (run 43708174365): the first seed ran 62 to 92 s
    /// per iteration in the weekly runs before one reported it as a timeout;
    /// the second is the 5 s sibling a local fuzz session found within two
    /// minutes of a whole-mesh limit. Both base bodies are past the limit, so
    /// each case must stop before any measurement or modifier runs: a work
    /// bound, not a wall-clock one.
    #[test]
    fn bitten_torus_fillet_seeds_stop_at_the_trimmed_curved_limit() {
        let seeds: [(&str, &[u8]); 2] = [
            (
                "fillet-after-box-fused-with-tilted-torus-meridian-bite",
                include_bytes!(
                    "../corpus/modifier_ops/fillet-after-box-fused-with-tilted-torus-meridian-bite"
                ),
            ),
            (
                "fillet-after-torus-fused-with-box-through-the-tube",
                include_bytes!(
                    "../corpus/modifier_ops/fillet-after-torus-fused-with-box-through-the-tube"
                ),
            ),
        ];
        for (name, data) in seeds {
            let case = decode(data);
            assert!(matches!(case.modifier, Modifier::Fillet { .. }), "{name}");
            let triangles = base_trimmed_curved_triangles(&case);
            assert!(
                triangles > TRIMMED_CURVED_LIMIT,
                "{name}: {triangles} triangles on trimmed curved faces, inside the limit"
            );
            assert_eq!(run_case(&case), Outcome::OverTrimmedCurvedLimit, "{name}");
        }
    }

    /// Fuzz Smoke 2026-11-29: the box's end face sits flush on the frustum's
    /// base disk, so the fuse leaves the disk an annulus whose one inner wire
    /// bounds the box's coplanar end face. The rolling-ball fillet unifies the
    /// two into one disk, and the hole oracle read that as a filled bore. The
    /// kernel side (closed-form removed volume, full disk area, probes) is
    /// pinned in `crates/operations/tests/regress_fillet_frustum_boss_inner_wire.rs`.
    /// `Judged` proves the fillet returned a solid and it reached the hole
    /// check: a refusal would also leave `run_case` quiet.
    #[test]
    fn fillet_unifying_a_flush_fuse_imprint_is_not_a_dropped_hole() {
        let case = decode(include_bytes!(
            "../corpus/modifier_ops/fillet-after-box-fused-flush-on-frustum-base"
        ));
        assert!(matches!(case.modifier, Modifier::Fillet { .. }));
        let mut topo = Topology::new();
        let body = case.body.build(&mut topo).ok().unwrap();
        let census = inv::census(&topo, body.solid).unwrap();
        assert_eq!((census.inner_wires, census.holes), (1, 0), "{census:?}");
        assert_eq!(run_case(&case), Outcome::Judged);
    }

    /// A local run at the CI budget, 2026-12-06 (B366): an r6 sphere (8
    /// segments) cut by the box `[0, 3] x [-4, 1.5] x [2.5, 7.5]`, then an
    /// r0.05 fillet on one box edge. The box's `x = 0` wall runs through the
    /// north pole, and the latitude-band mesher took the holed hemisphere for
    /// a polar collar: the base body meshed open at every deflection, so the
    /// watertightness oracle failed after the fillet, which was not at fault.
    /// The kernel side (closed-form volume, probes, closed outward meshes at
    /// three scales and placements) is pinned in
    /// `crates/operations/tests/regress_sphere_box_pole_collar.rs`. `Judged`
    /// proves the fillet returned a solid and it went through the battery.
    #[test]
    fn fillet_after_a_sphere_cut_through_its_pole_is_judged() {
        let case = decode(include_bytes!(
            "../corpus/modifier_ops/fillet-after-sphere-cut-by-box-wall-through-the-pole"
        ));
        assert!(matches!(case.modifier, Modifier::Fillet { .. }));
        let mut topo = Topology::new();
        let body = case.body.build(&mut topo).ok().unwrap();
        let aabb = remus_operations::measure::solid_bounding_box(&topo, body.solid).unwrap();
        let deflection = inv::volume_deflection((aabb.max - aabb.min).length()) * 4.0;
        inv::assert_watertight_mesh("base body", &topo, body.solid, deflection);
        assert_eq!(run_case(&case), Outcome::Judged);
    }

    /// Fuzz Smoke 2026-12-06 (run 47648369998): a box fused with a cylinder
    /// turned 45° about Y, one vertical box edge and the cylinder's free base
    /// rim chamfered at 0.05. The walking chamfer builder gave the box edge's
    /// planar band half-circle end edges (an arc read from three collinear
    /// points) and an inward normal, and the mesh came out open (B364). The
    /// kernel side (closed-form volume, straight outward band, closed meshes
    /// at three placements) is pinned in
    /// `crates/operations/tests/regress_chamfer_tilted_boss_rim.rs`. `Judged`
    /// proves the chamfer returned a solid and it went through the battery.
    #[test]
    fn chamfer_of_a_box_edge_with_a_tilted_boss_rim_is_judged() {
        let case = decode(include_bytes!(
            "../corpus/modifier_ops/chamfer-box-edge-with-tilted-boss-rim"
        ));
        assert!(matches!(case.modifier, Modifier::Chamfer { .. }));
        assert_eq!(run_case(&case), Outcome::Judged);
    }

    /// B365, found 2026-12-06 by a local run at the CI budget: closed shells
    /// whose cavity skin crosses itself where a wall is thinner than twice the
    /// thickness (an r6 cylinder with a blind pocket 0.228 from its side at
    /// 0.25; a 1-wide box arm fused with a turned box at 0.6). `shell` returned
    /// both, and both meshed open; it now refuses them, typed. The kernel side
    /// (refusals with the source unchanged, closed-form hollows short of the
    /// crossing) is pinned in
    /// `crates/operations/tests/regress_b365_shell_hollow_validation.rs`.
    /// `Modified` proves the modifier ran and returned nothing to judge.
    #[test]
    fn shells_whose_cavity_skin_crosses_are_refused() {
        let seeds: [(&str, &[u8]); 2] = [
            (
                "shell-cylinder-with-blind-pocket-beside-the-wall-cavity-skin-crossing",
                include_bytes!(
                    "../corpus/modifier_ops/shell-cylinder-with-blind-pocket-beside-the-wall-cavity-skin-crossing"
                ),
            ),
            (
                "shell-box-fused-with-turned-box-thin-arm-cavity-skin-crossing",
                include_bytes!(
                    "../corpus/modifier_ops/shell-box-fused-with-turned-box-thin-arm-cavity-skin-crossing"
                ),
            ),
        ];
        for (name, data) in seeds {
            let case = decode(data);
            assert!(
                matches!(case.modifier, Modifier::Shell { open_count, .. } if open_count % 2 == 0),
                "{name}: a closed shell"
            );
            assert_eq!(run_case(&case), Outcome::Modified, "{name}");
        }
    }

    /// `boolean_tree`'s `fuse(a, a)` idempotence check compares the per-patch
    /// count. A self-fuse that unifies the seed's annulus and flush end face
    /// into one disk, modelled here by `unify_faces` on a copy, is the same
    /// body, so it must pass both the hole and the idempotence checks.
    #[test]
    fn unifying_a_flush_fuse_imprint_is_idempotent() {
        let case = decode(include_bytes!(
            "../corpus/modifier_ops/fillet-after-box-fused-flush-on-frustum-base"
        ));
        let mut topo = Topology::new();
        let body = case.body.build(&mut topo).ok().unwrap();
        let once = inv::census(&topo, body.solid).unwrap();
        let v_once = inv::measure(&topo, body.solid).unwrap().volume;

        let mut merged = topo.clone();
        remus_operations::heal::unify_faces(&mut merged, body.solid).unwrap();
        let twice = inv::census(&merged, body.solid).unwrap();
        assert_eq!((twice.inner_wires, twice.holes), (0, 0), "{twice:?}");
        let v_twice = inv::measure(&merged, body.solid).unwrap().volume;

        inv::assert_holes_preserved("fuse(a, a)", &once, &twice);
        inv::assert_idempotent("fuse(a, a)", &once, &twice, v_once, v_twice);
    }

    fn placed_box(topo: &mut Topology, at: [f64; 3], size: [f64; 3]) -> SolidId {
        use remus_math::mat::Mat4;
        use remus_operations::primitives::make_box;
        use remus_operations::transform::transform_solid;
        let solid = make_box(topo, size[0], size[1], size[2]).unwrap();
        transform_solid(topo, solid, &Mat4::translation(at[0], at[1], at[2])).unwrap();
        solid
    }

    fn cut(topo: &mut Topology, a: SolidId, b: SolidId) -> SolidId {
        use remus_operations::boolean::{BooleanOp, boolean};
        boolean(topo, BooleanOp::Cut, a, b).unwrap()
    }

    fn fuse(topo: &mut Topology, a: SolidId, b: SolidId) -> SolidId {
        use remus_operations::boolean::{BooleanOp, boolean};
        boolean(topo, BooleanOp::Fuse, a, b).unwrap()
    }

    /// The census of a body built in a fresh arena.
    fn census_of(build: impl FnOnce(&mut Topology) -> SolidId) -> inv::Census {
        let mut topo = Topology::new();
        let solid = build(&mut topo);
        inv::census(&topo, solid).unwrap()
    }

    /// The census of a body, and of what `modify` turns it into in the same
    /// arena.
    fn census_pair(
        build: impl FnOnce(&mut Topology) -> SolidId,
        modify: impl FnOnce(&mut Topology, SolidId) -> SolidId,
    ) -> (inv::Census, inv::Census) {
        let mut topo = Topology::new();
        let solid = build(&mut topo);
        let before = inv::census(&topo, solid).unwrap();
        let result = modify(&mut topo, solid);
        (before, inv::census(&topo, result).unwrap())
    }

    /// Whether the hole oracle rejects `after` as the result of `before`.
    fn rejects(before: &inv::Census, after: &inv::Census) -> bool {
        std::panic::catch_unwind(|| inv::assert_holes_preserved("test", before, after)).is_err()
    }

    /// A box drilled through counts both mouths, and a result without them
    /// still fails.
    #[test]
    fn a_drilled_bore_still_counts_both_mouths() {
        use remus_math::mat::Mat4;
        use remus_operations::primitives::make_cylinder;
        use remus_operations::transform::transform_solid;

        let bored = census_of(|topo| {
            let stock = placed_box(topo, [0.0; 3], [4.0, 4.0, 2.0]);
            let tool = make_cylinder(topo, 1.0, 4.0).unwrap();
            transform_solid(topo, tool, &Mat4::translation(2.0, 2.0, -1.0)).unwrap();
            cut(topo, stock, tool)
        });
        assert_eq!((bored.inner_wires, bored.holes), (2, 2), "{bored:?}");

        let plain = census_of(|topo| placed_box(topo, [0.0; 3], [4.0, 4.0, 2.0]));
        assert_eq!((plain.inner_wires, plain.holes), (0, 0));
        assert!(
            rejects(&bored, &plain),
            "a filled bore must fail the oracle"
        );
        assert!(!rejects(&bored, &bored), "an unchanged bore must pass");
    }

    /// DOCUMENTED LIMIT, not detection. A blind bore whose mouth lies inside a
    /// coplanar collar split into four tiles: no face carries the mouth as an
    /// inner wire, so the raw count (the plate's window, 2) cannot see a fill,
    /// and the oracle accepts it, as it already did on `main`. The per-patch
    /// count does see the mouth (1 -> 0); this pins that the combined rule
    /// stays at `main`'s strength here and does not claim more.
    #[test]
    fn a_fill_inside_a_split_coplanar_collar_is_a_known_blind_spot() {
        use remus_math::mat::Mat4;
        use remus_operations::primitives::make_cylinder;
        use remus_operations::transform::transform_solid;

        let tiled = |topo: &mut Topology| {
            let plate = placed_box(topo, [0.0; 3], [6.0, 6.0, 1.0]);
            let window = placed_box(topo, [2.0, 2.0, -1.0], [2.0, 2.0, 3.0]);
            let mut body = cut(topo, plate, window);
            for (x, y) in [(2.0, 2.0), (3.0, 2.0), (2.0, 3.0), (3.0, 3.0)] {
                let tile = placed_box(topo, [x, y, 0.0], [1.0, 1.0, 1.0]);
                body = fuse(topo, body, tile);
            }
            body
        };
        let bored = census_of(|topo| {
            let solid = tiled(topo);
            let bore = make_cylinder(topo, 0.75, 2.0).unwrap();
            transform_solid(topo, bore, &Mat4::translation(3.0, 3.0, 0.5)).unwrap();
            cut(topo, solid, bore)
        });
        assert_eq!((bored.inner_wires, bored.holes), (2, 1), "{bored:?}");
        let plain = census_of(tiled);
        assert_eq!((plain.inner_wires, plain.holes), (2, 0), "{plain:?}");
        assert!(
            !rejects(&bored, &plain),
            "the raw count cannot see this fill; if it now fails, update the documented limit"
        );
    }

    /// A pyramidal pocket from `apex_z` up through the top at `top_z`, its
    /// square base `half` either side of `centre` at `top_z + depth`.
    fn pyramid_tool(
        topo: &mut Topology,
        centre: f64,
        half: f64,
        top_z: f64,
        depth: f64,
    ) -> SolidId {
        use remus_math::vec::Point3;
        use remus_operations::primitives::make_convex_hull;
        let (lo, hi, up) = (centre - half, centre + half, top_z + depth);
        make_convex_hull(
            topo,
            &[
                Point3::new(centre, centre, top_z - depth),
                Point3::new(lo, lo, up),
                Point3::new(hi, lo, up),
                Point3::new(hi, hi, up),
                Point3::new(lo, hi, up),
            ],
        )
        .unwrap()
    }

    /// A square pyramidal pocket 4e-5 deep under a 2-unit mouth: its walls'
    /// outward normals are within 1e-9 of the top's, but they are not on its
    /// plane, so the mouth is a hole, and filling it fails.
    #[test]
    fn a_shallow_pyramid_pocket_is_a_hole() {
        let plate = |topo: &mut Topology| placed_box(topo, [-1.0, -1.0, 0.0], [6.0, 6.0, 1.0]);
        let pocketed = census_of(|topo| {
            let stock = plate(topo);
            let tool = pyramid_tool(topo, 2.0, 2.0, 1.0, 4e-5);
            cut(topo, stock, tool)
        });
        assert_eq!(pocketed.surfaces.get("plane"), Some(&10), "{pocketed:?}");
        assert_eq!(
            (pocketed.inner_wires, pocketed.holes),
            (1, 1),
            "{pocketed:?}"
        );
        assert!(
            rejects(&pocketed, &census_of(plate)),
            "a filled pocket must fail"
        );
    }

    /// The coplanarity tolerance follows the two faces' own size, not the
    /// body's. A 200 x 200 pyramidal pocket 1e-4 deep in the top of a
    /// 400 x 400 x 1e6 block: its walls stand 3e-4 off the top's plane, inside
    /// 1e-9 of the block's diagonal (1e-3) but far outside 1e-9 of the walls'
    /// own size.
    #[test]
    fn a_shallow_pocket_in_a_tall_block_is_a_hole() {
        let height = 1.0e6;
        let block = |topo: &mut Topology| placed_box(topo, [0.0; 3], [400.0, 400.0, height]);
        let pocketed = census_of(|topo| {
            let stock = block(topo);
            let tool = pyramid_tool(topo, 200.0, 200.0, height, 1.0e-4);
            cut(topo, stock, tool)
        });
        assert_eq!(pocketed.surfaces.get("plane"), Some(&10), "{pocketed:?}");
        assert_eq!(
            (pocketed.inner_wires, pocketed.holes),
            (1, 1),
            "{pocketed:?}"
        );
        assert!(
            rejects(&pocketed, &census_of(block)),
            "a filled pocket must fail"
        );
    }

    /// The left top half of a split top cap, at z = `top`, on the x <= `split`
    /// side.
    fn top_face_left_of(topo: &Topology, solid: SolidId, split: f64, top: f64) -> FaceId {
        explorer::solid_faces(topo, solid)
            .unwrap()
            .into_iter()
            .find(|&f| {
                let face = topo.face(f).unwrap();
                let FaceSurface::Plane { normal, .. } = face.surface() else {
                    return false;
                };
                let up = if face.is_reversed() {
                    -normal.z()
                } else {
                    normal.z()
                };
                up > 0.5
                    && explorer::face_vertices(topo, f).unwrap().iter().all(|&v| {
                        let p = topo.vertex(v).unwrap().point();
                        p.x() <= split + 1e-9 && (p.z() - top).abs() < 1e-9
                    })
            })
            .expect("the left top half")
    }

    /// A correct draft that creases a patch across a mouth is not a fill. A
    /// 4 x 4 x 2 block whose top is split at x = 2, with a 2 x 2 through-hole
    /// across the split: the two top halves form one annulus patch. Drafting
    /// the left top half 5 degrees about the split line leaves the hole open
    /// but makes each half its own patch, so the per-patch count drops
    /// 2 -> 1 while the raw count (the bottom mouth) stays 1 -> 1.
    #[test]
    fn a_draft_creasing_a_mouth_is_not_a_fill() {
        use remus_math::vec::{Point3, Vec3};

        // Only the top is split: the halves sit on a whole lower slab.
        let holed = |topo: &mut Topology| {
            let slab = placed_box(topo, [0.0; 3], [4.0, 4.0, 1.0]);
            let left = placed_box(topo, [0.0, 0.0, 1.0], [2.0, 4.0, 1.0]);
            let right = placed_box(topo, [2.0, 0.0, 1.0], [2.0, 4.0, 1.0]);
            let block = fuse(topo, slab, left);
            let block = fuse(topo, block, right);
            let window = placed_box(topo, [1.0, 1.0, -1.0], [2.0, 2.0, 4.0]);
            cut(topo, block, window)
        };
        let (before, after) = census_pair(holed, |topo, solid| {
            let left_top = top_face_left_of(topo, solid, 2.0, 2.0);
            draft(
                topo,
                solid,
                &[left_top],
                Vec3::new(1.0, 0.0, 0.0),
                Point3::new(2.0, 2.0, 2.0),
                5f64.to_radians(),
            )
            .unwrap()
        });
        assert_eq!((before.inner_wires, before.holes), (1, 2), "{before:?}");
        assert_eq!((after.inner_wires, after.holes), (1, 1), "{after:?}");
        assert!(
            !rejects(&before, &after),
            "a draft that keeps the hole open must pass"
        );
    }

    /// Re-check counterexample: a blend on the concave vertical corner of a
    /// square through-hole moves material into the hole's corner but keeps
    /// the hole open. 7.5 x 7.5 x 8 block, hole x, y in [3.5, 4.5].
    #[test]
    fn a_blend_in_a_bore_corner_is_not_a_fill() {
        let holed = |topo: &mut Topology| {
            let block = placed_box(topo, [0.0; 3], [7.5, 7.5, 8.0]);
            let window = placed_box(topo, [3.5, 3.5, -1.0], [1.0, 1.0, 10.0]);
            cut(topo, block, window)
        };
        let corner = |topo: &Topology, solid: SolidId| {
            explorer::solid_edges(topo, solid)
                .unwrap()
                .into_iter()
                .find(|&e| {
                    let e = topo.edge(e).unwrap();
                    let p = topo.vertex(e.start()).unwrap().point();
                    let q = topo.vertex(e.end()).unwrap().point();
                    [p, q]
                        .iter()
                        .all(|v| (v.x() - 3.5).abs() < 1e-9 && (v.y() - 3.5).abs() < 1e-9)
                        && (p.z() - q.z()).abs() > 1.0
                })
                .expect("the bore's vertical corner edge at (3.5, 3.5)")
        };
        for blend in ["fillet", "chamfer"] {
            let (before, after) = census_pair(holed, |topo, solid| {
                let edge = corner(topo, solid);
                let result = if blend == "fillet" {
                    fillet_v2(topo, solid, &[edge], 0.6)
                } else {
                    chamfer_v2(topo, solid, &[edge], 0.6, 0.6)
                };
                let result = result.unwrap_or_else(|e| panic!("{blend}: {e:?}"));
                assert!(!result.is_partial, "{blend} skipped the edge");
                result.solid
            });
            assert_eq!(before.inner_wires, 2, "{before:?}");
            assert_eq!(after.inner_wires, 2, "{blend}: {after:?}");
            assert!(
                !rejects(&before, &after),
                "a {blend} that keeps the hole open must pass"
            );
        }
    }

    /// Re-check counterexample: a draft of one wall of a through-hole whose
    /// mouths both straddle a cap split. 8-cube, hole x, y in [2, 3], both
    /// caps split at x = 2.5; the x = 2 wall is drafted about z = 4 with a
    /// +Z pull. The review's 12 degrees is refused by the kernel (pinned
    /// below), so the oracle is judged at 3 degrees, where the hole stays
    /// open.
    #[test]
    fn a_draft_of_a_split_cap_hole_wall_is_not_a_fill() {
        use remus_math::vec::{Point3, Vec3};

        // Two side-by-side halves fuse into one block with whole caps, so
        // each cap is split by its own pair of 1-unit plates on a whole core.
        let holed = |topo: &mut Topology| {
            let mut block = placed_box(topo, [0.0, 0.0, 1.0], [8.0, 8.0, 6.0]);
            for z in [0.0, 7.0] {
                let left = placed_box(topo, [0.0, 0.0, z], [2.5, 8.0, 1.0]);
                let right = placed_box(topo, [2.5, 0.0, z], [5.5, 8.0, 1.0]);
                block = fuse(topo, block, left);
                block = fuse(topo, block, right);
            }
            let window = placed_box(topo, [2.0, 2.0, -1.0], [1.0, 1.0, 10.0]);
            cut(topo, block, window)
        };
        // The x = 2 wall, in as many bands as the plates split it into.
        let wall = |topo: &Topology, solid: SolidId| -> Vec<FaceId> {
            explorer::solid_faces(topo, solid)
                .unwrap()
                .into_iter()
                .filter(|&f| {
                    matches!(topo.face(f).unwrap().surface(), FaceSurface::Plane { .. })
                        && explorer::face_vertices(topo, f).unwrap().iter().all(|&v| {
                            let p = topo.vertex(v).unwrap().point();
                            (p.x() - 2.0).abs() < 1e-9 && (2.0..=3.0).contains(&p.y())
                        })
                })
                .collect()
        };
        let draft_wall = |topo: &mut Topology, solid: SolidId, degrees: f64| {
            let faces = wall(topo, solid);
            assert_eq!(faces.len(), 1, "the hole's x = 2 wall");
            draft(
                topo,
                solid,
                &faces,
                Vec3::new(0.0, 0.0, 1.0),
                Point3::new(2.0, 2.5, 4.0),
                degrees.to_radians(),
            )
        };

        // At the review's 12 degrees the wall moves 4 tan 12 = 0.85 at each
        // cap, past the 0.5-wide strip between the wall and the split, so the
        // kernel refuses the draft either way rather than fold a cap strip.
        for degrees in [12.0, -12.0] {
            let mut topo = Topology::new();
            let solid = holed(&mut topo);
            let refused = draft_wall(&mut topo, solid, degrees);
            assert!(
                matches!(
                    refused,
                    Err(remus_operations::OperationsError::Unsupported { .. })
                ),
                "{degrees} degrees: {refused:?}"
            );
        }

        let (before, after) =
            census_pair(holed, |topo, solid| draft_wall(topo, solid, 3.0).unwrap());
        assert_eq!(
            before.inner_wires, 0,
            "both mouths straddle the split: {before:?}"
        );
        assert!(
            !rejects(&before, &after),
            "a draft that keeps the hole open must pass: {after:?}"
        );
    }

    /// The limit must not quietly retire the rest of the corpus: every other
    /// committed seed whose base body builds stays under it.
    #[test]
    fn other_committed_seeds_stay_under_the_trimmed_curved_limit() {
        let seeds: [(&str, &[u8]); 9] = [
            (
                "chamfer-box-edge-with-tilted-boss-rim",
                include_bytes!("../corpus/modifier_ops/chamfer-box-edge-with-tilted-boss-rim"),
            ),
            (
                "fillet-after-box-fused-flush-on-frustum-base",
                include_bytes!(
                    "../corpus/modifier_ops/fillet-after-box-fused-flush-on-frustum-base"
                ),
            ),
            (
                "box-fused-with-rotated-disjoint-sphere",
                include_bytes!("../corpus/modifier_ops/box-fused-with-rotated-disjoint-sphere"),
            ),
            (
                "draft-folded-facet",
                include_bytes!("../corpus/modifier_ops/draft-folded-facet"),
            ),
            (
                "fillet-after-torus-pierced-through-frustum-cap-and-wall",
                include_bytes!(
                    "../corpus/modifier_ops/fillet-after-torus-pierced-through-frustum-cap-and-wall"
                ),
            ),
            (
                "shell-box-cut-by-overlapping-sphere-thin-wall-collapse",
                include_bytes!(
                    "../corpus/modifier_ops/shell-box-cut-by-overlapping-sphere-thin-wall-collapse"
                ),
            ),
            (
                "shell-box-fused-with-oblique-cylinder-boss-thin-wall-collapse",
                include_bytes!(
                    "../corpus/modifier_ops/shell-box-fused-with-oblique-cylinder-boss-thin-wall-collapse"
                ),
            ),
            (
                "shell-box-fused-with-rotated-disjoint-sphere",
                include_bytes!(
                    "../corpus/modifier_ops/shell-box-fused-with-rotated-disjoint-sphere"
                ),
            ),
            (
                "fillet-after-sphere-cut-by-box-wall-through-the-pole",
                include_bytes!(
                    "../corpus/modifier_ops/fillet-after-sphere-cut-by-box-wall-through-the-pole"
                ),
            ),
        ];
        for (name, data) in seeds {
            let triangles = base_trimmed_curved_triangles(&decode(data));
            assert!(
                triangles <= TRIMMED_CURVED_LIMIT,
                "{name}: {triangles} triangles on trimmed curved faces, past the limit"
            );
        }
    }
}
