//! Shrinking failing recipes and writing their repro bundles.
//!
//! A candidate replaces the current recipe when it keeps the verdict and,
//! for refusals, the exact gap class. Candidates drop prior features, fold
//! history, round parameters, move the part to the origin and halve the
//! edit's change, in that order; the loop restarts after every accepted
//! candidate and stops at a fixed point or its evaluation budget.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::Path;
use std::time::{Duration, Instant};

use remus_io::arena_io::{deserialize_solid, serialize_solid};
use remus_math::tolerance::Tolerance;
use remus_operations::measure::solid_volume;
use remus_topology::Topology;
use remus_topology::explorer::{face_vertices, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use serde_json::{Value, json};

use crate::build::{
    Body, apply_step, build_twin, construct, select_blend_faces, select_block_faces,
    step_round_trip,
};
use crate::oracle::{CaseRow, Verdict};
use crate::recipe::{BlockFace, Edit, Feature, Recipe, Step, Target, same};
use crate::runner::{CaseSpec, run_isolated};

fn quantize(value: f64, step: f64) -> f64 {
    (value / step).round() * step
}

fn round_feature(feature: Feature) -> Feature {
    match feature {
        Feature::Offset { face, distance } => Feature::Offset {
            face,
            distance: distance.round(),
        },
        Feature::Fillet { target, radius } => Feature::Fillet {
            target,
            radius: radius.round().max(1.0),
        },
        Feature::Chamfer { target, distance } => Feature::Chamfer {
            target,
            distance: distance.round().max(1.0),
        },
    }
}

/// Simpler variants of `recipe`, most aggressive first.
#[must_use]
pub fn candidates(recipe: &Recipe) -> Vec<Recipe> {
    let mut out = Vec::new();
    let edited_feature = match recipe.edit {
        Edit::BlendRadius { feature, .. } => Some(feature),
        _ => None,
    };
    for index in (0..recipe.features.len()).rev() {
        if Some(index) == edited_feature {
            continue;
        }
        let mut next = recipe.clone();
        next.features.remove(index);
        if let Edit::BlendRadius { feature, value } = next.edit
            && feature > index
        {
            next.edit = Edit::BlendRadius {
                feature: feature - 1,
                value,
            };
        }
        out.push(next);
    }
    if recipe.history {
        let mut next = recipe.clone();
        next.history = false;
        out.push(next);
    }
    // Move the block's corner to the origin.
    if recipe.block.min != [0.0, 0.0] {
        let mut next = recipe.clone();
        let [dx, dy] = recipe.block.min;
        next.block.min = [0.0, 0.0];
        next.boss.center = [recipe.boss.center[0] - dx, recipe.boss.center[1] - dy];
        out.push(next);
    }
    let mut rounded = recipe.clone();
    rounded.block.min = rounded.block.min.map(f64::round);
    rounded.block.size = rounded.block.size.map(f64::round);
    out.push(rounded);
    let mut rounded = recipe.clone();
    rounded.boss.center = rounded.boss.center.map(f64::round);
    rounded.boss.radius = rounded.boss.radius.round().max(1.0);
    rounded.boss.height = rounded.boss.height.round().max(1.0);
    out.push(rounded);
    for index in 0..recipe.features.len() {
        let mut next = recipe.clone();
        next.features[index] = round_feature(next.features[index]);
        out.push(next);
    }
    let mut rounded = recipe.clone();
    rounded.edit = match recipe.edit {
        Edit::BossRadius { value } => Edit::BossRadius {
            value: value.round().max(1.0),
        },
        Edit::MoveFace { face, distance } => Edit::MoveFace {
            face,
            distance: if distance.round() == 0.0 {
                distance.signum()
            } else {
                distance.round()
            },
        },
        Edit::BlendRadius { feature, value } => Edit::BlendRadius {
            feature,
            value: quantize(value, 0.5).max(0.5),
        },
    };
    out.push(rounded);
    // Halve the edit's change.
    let mut halved = recipe.clone();
    halved.edit = match recipe.edit {
        Edit::BossRadius { value } => Edit::BossRadius {
            value: quantize(0.5 * (recipe.boss.radius + value), 0.25),
        },
        Edit::MoveFace { face, distance } => Edit::MoveFace {
            face,
            distance: quantize(0.5 * distance, 0.25),
        },
        Edit::BlendRadius { feature, value } => {
            let from = match recipe.features.get(feature) {
                Some(Feature::Fillet { radius, .. }) => *radius,
                _ => value,
            };
            Edit::BlendRadius {
                feature,
                value: quantize(0.5 * (from + value), 0.125),
            }
        }
    };
    out.push(halved);
    out.retain(|candidate| {
        candidate != recipe
            && candidate.structural_error().is_none()
            && match candidate.edit {
                Edit::BossRadius { value } => value > 0.0 && !same(value, candidate.boss.radius),
                Edit::MoveFace { distance, .. } => distance != 0.0,
                Edit::BlendRadius { feature, value } => {
                    value > 0.0
                        && !matches!(candidate.features.get(feature),
                            Some(Feature::Fillet { radius, .. }) if same(*radius, value))
                }
            }
    });
    out
}

/// Whether `row` reproduces `target`'s failure.
#[must_use]
pub fn same_failure(target: &CaseRow, row: &CaseRow) -> bool {
    row.verdict == target.verdict
        && row.rim_resolution == target.rim_resolution
        && match target.verdict {
            Verdict::Wrong => true,
            _ => row.class() == target.class(),
        }
}

/// The result of shrinking one case.
pub struct Shrunk {
    /// The minimal row found.
    pub row: CaseRow,
    /// Candidate evaluations spent.
    pub evaluations: usize,
}

/// Greedily shrink `row`'s recipe while its failure holds.
///
/// # Errors
///
/// Writing the scratch recipe file.
pub fn shrink(
    executable: &Path,
    scratch: &Path,
    row: &CaseRow,
    timeout: Duration,
    max_evaluations: usize,
    deadline: Instant,
) -> std::io::Result<Shrunk> {
    let mut best = row.clone();
    let mut evaluations = 0;
    let path = scratch.join("candidate.json");
    // Rounding and halving can undo each other; never revisit a recipe.
    let mut seen = std::collections::BTreeSet::new();
    seen.insert(serde_json::to_string(&row.recipe)?);
    'outer: loop {
        for candidate in candidates(&best.recipe) {
            if evaluations >= max_evaluations || Instant::now() >= deadline {
                break 'outer;
            }
            if !seen.insert(serde_json::to_string(&candidate)?) {
                continue;
            }
            std::fs::write(&path, serde_json::to_vec_pretty(&candidate)?)?;
            evaluations += 1;
            let Some(result) = run_isolated(executable, &CaseSpec::Recipe(path.clone()), timeout)
            else {
                continue;
            };
            if same_failure(row, &result) {
                best = CaseRow {
                    seed: row.seed,
                    case: row.case,
                    ..result
                };
                continue 'outer;
            }
        }
        break;
    }
    Ok(Shrunk {
        row: best,
        evaluations,
    })
}

fn plane_selector(face: BlockFace, offset: f64) -> Value {
    json!({"type": "plane", "normal": face.normal(), "d": offset})
}

/// Write a repro bundle for `row` into `dir`.
///
/// The bundle holds `recipe.json`, `row.json`, the body the decisive step
/// acted on as `body.arena`, `edit.json` for
/// `cargo run -p remus-io --example replay_edit`, and a test skeleton.
///
/// # Errors
///
/// A build or serialisation failure, as a message.
#[allow(clippy::too_many_lines)]
pub fn emit(row: &CaseRow, dir: &Path) -> Result<(), String> {
    let recipe = &row.recipe;
    std::fs::create_dir_all(dir).map_err(|error| error.to_string())?;
    let write = |name: &str, bytes: &[u8]| {
        std::fs::write(dir.join(name), bytes).map_err(|error| error.to_string())
    };
    write(
        "recipe.json",
        &serde_json::to_vec_pretty(recipe).map_err(|error| error.to_string())?,
    )?;
    write(
        "row.json",
        &serde_json::to_vec_pretty(row).map_err(|error| error.to_string())?,
    )?;
    let (params, steps) = recipe.plan();
    let decisive = row.step.unwrap_or(steps.len() - 1).min(steps.len() - 1);
    let mut topo = Topology::new();
    let solid = construct(&mut topo, &params).map_err(|failure| format!("{failure:?}"))?;
    let mut body = Body { solid, params };
    let mut radii = BTreeMap::new();
    for step in &steps[..decisive] {
        apply_step(&mut topo, &mut body, step, &radii).map_err(|failure| format!("{failure:?}"))?;
        if let Step::Blend {
            feature,
            target,
            value,
            fillet: true,
        } = *step
        {
            radii.insert(feature, (target, value));
        }
    }
    // The decisive step meets the part as read back from STEP. A part that
    // does not come back stops the bundle at `recipe.json` and `row.json`,
    // which reproduce the round trip: a body and edit written for the part
    // before STEP would replay an edit the qualifier never reached.
    if recipe.through_step() && decisive == steps.len() - 1 {
        step_round_trip(&mut topo, &mut body)
            .map_err(|failure| format!("step round trip: {failure:?}"))?;
    }
    let bytes = serialize_solid(&topo, body.solid).map_err(|error| error.to_string())?;
    write("body.arena", &bytes)?;
    // Select on the body as `replay_edit` and the skeleton load it, so the
    // bundle names the faces the qualifier acted on.
    let mut replay_topo = Topology::new();
    let replay_solid =
        deserialize_solid(&bytes, &mut replay_topo).map_err(|error| error.to_string())?;

    // The edit in replay_edit's spec, and the same selection as Rust.
    let step = steps[decisive];
    let mut pick = Some(0);
    let (edit, call, selector, uses) = match step {
        Step::Offset { face, distance, .. } | Step::Edit(Edit::MoveFace { face, distance }) => {
            let offset = body.params.face_offset(face);
            let faces = select_block_faces(&replay_topo, replay_solid, &body.params, face)
                .map_err(|failure| format!("{failure:?}"))?;
            let mut edit = json!({"op": "move-faces", "face": plane_selector(face, offset), "value": distance});
            if faces.len() > 1 {
                // The qualifier moves every coplanar piece of the face.
                edit["all"] = json!(true);
            }
            let call = format!("move_faces(&mut topo, solid, &faces, {distance:?})");
            let (call, uses) = if let Some(resolution) = &row.rim_resolution {
                let variant = match resolution.as_str() {
                    "chamfer" => "TreatAsChamfer",
                    "draft" => "TreatAsDraft",
                    _ => return Err(format!("unknown rim resolution {resolution:?}")),
                };
                edit["ambiguous_rim"] = json!(resolution);
                (
                    format!(
                        "with_move_options(\n        MoveFacesOptions::new().with_ambiguous_rim(AmbiguousRimResolution::{variant}),\n        || {call},\n    )"
                    ),
                    "use remus_math::vec::Vec3;\nuse remus_operations::push_pull::{AmbiguousRimResolution, MoveFacesOptions, move_faces, with_move_options};\n",
                )
            } else {
                (
                    call,
                    "use remus_math::vec::Vec3;\nuse remus_operations::push_pull::move_faces;\n",
                )
            };
            pick = None;
            (
                Some(edit),
                call,
                format!(
                    "matches!(surface, FaceSurface::Plane {{ normal, d }} if {{\n            let sign = if reversed {{ -1.0 }} else {{ 1.0 }};\n            let n = *normal * (sign / normal.length());\n            n.dot(Vec3::new({:?}, {:?}, {:?})) > 1.0 - 1e-9 && (sign * d / normal.length() - {offset:?}).abs() < 1e-6\n        }})",
                    face.normal()[0],
                    face.normal()[1],
                    face.normal()[2]
                ),
                uses,
            )
        }
        Step::Edit(Edit::BossRadius { value }) => {
            let r = body.params.r;
            (
                Some(
                    json!({"op": "resize-cylinder", "face": {"type": "cylinder", "radius": r}, "value": value}),
                ),
                format!("resize_cylindrical_face(&mut topo, solid, face, {value:?})"),
                format!(
                    "matches!(surface, FaceSurface::Cylinder(c) if (c.radius() - {r:?}).abs() < 1e-6)"
                ),
                "use remus_operations::push_pull::resize_cylindrical_face;\n",
            )
        }
        Step::Edit(Edit::BlendRadius { feature, value }) => {
            let (target, radius) = radii
                .get(&feature)
                .copied()
                .ok_or_else(|| "edited feature was not applied".to_owned())?;
            // The band the qualifier resized first, found again on the loaded
            // body among every face `replay_edit`'s selector matches.
            let seed = select_blend_faces(&topo, body.solid, &body.params, target, radius)
                .map_err(|failure| format!("{failure:?}"))?
                .first()
                .map(|&face| face_signature(&topo, face))
                .ok_or_else(|| "no blend face to resize".to_owned())?;
            let kind = match target {
                Target::BossTopRim | Target::BossFootRing => "torus",
                _ => "cylinder",
            };
            let matches = replay_matches(&replay_topo, replay_solid, kind, radius)?;
            let index = matches
                .iter()
                .position(|&face| face_signature(&replay_topo, face) == seed)
                .ok_or_else(|| "resized band not found on the loaded body".to_owned())?;
            pick = Some(index);
            let mut edit = json!({"op": "resize-blend", "face": {"type": kind, "radius": radius}, "value": value});
            if matches.len() > 1 {
                // A vertex of this band and of no other matching face, so the
                // nearest-vertex choice is unambiguous.
                let others: std::collections::BTreeSet<[u64; 3]> = matches
                    .iter()
                    .filter(|&&face| face != matches[index])
                    .flat_map(|&face| face_signature(&replay_topo, face))
                    .collect();
                let near = seed
                    .iter()
                    .find(|key| !others.contains(*key))
                    .ok_or_else(|| {
                        "resized band shares every vertex with another band".to_owned()
                    })?;
                edit["near"] = json!(near.map(f64::from_bits));
            }
            let predicate = if kind == "torus" {
                format!(
                    "matches!(surface, FaceSurface::Torus(t) if (t.minor_radius() - {radius:?}).abs() < 1e-6)"
                )
            } else {
                format!(
                    "matches!(surface, FaceSurface::Cylinder(c) if (c.radius() - {radius:?}).abs() < 1e-6)"
                )
            };
            (
                Some(edit),
                format!(
                    "resize_blend(&mut topo, solid, face, {radius:?}, {value:?}).map(|r| r.solid)"
                ),
                predicate,
                "use remus_operations::resize_blend::resize_blend;\n",
            )
        }
        Step::Blend { .. } => (
            None,
            "unimplemented!(\"blend step: select the target's edges\")".to_owned(),
            "false".to_owned(),
            "",
        ),
    };
    if let Some(edit) = &edit {
        write(
            "edit.json",
            &serde_json::to_vec_pretty(edit).map_err(|error| error.to_string())?,
        )?;
    }

    // The twin's volume for the skeleton's acceptance target.
    let (twin_params, blends) = recipe.twin_state(decisive + 1);
    let mut twin_topo = Topology::new();
    let twin_volume = build_twin(&mut twin_topo, &twin_params, &blends)
        .ok()
        .and_then(|solid| solid_volume(&twin_topo, solid, 0.01).ok());
    let name = match (row.seed, row.case) {
        (Some(seed), Some(case)) => format!(
            "edit_qualify_{}_{seed}_{case}",
            recipe.family.replace('-', "_")
        ),
        _ => format!("edit_qualify_{}", recipe.family.replace('-', "_")),
    };
    let class = row.class().unwrap_or_else(|| {
        format!(
            "{}: {}",
            row.verdict.name(),
            row.reason.as_deref().unwrap_or("-")
        )
    });
    let pick_line = pick.map_or_else(String::new, |index| {
        format!("    let face = faces[{index}];\n")
    });
    let bind = if selector.contains("reversed") {
        "let (surface, reversed) = (data.surface(), data.is_reversed());"
    } else {
        "let surface = data.surface();"
    };
    let skeleton = Skeleton {
        name: &name,
        class: &class,
        recipe: &serde_json::to_string_pretty(recipe).map_err(|error| error.to_string())?,
        uses,
        bind,
        selector: &selector,
        pick_line: &pick_line,
        call: &call,
        twin_volume,
        row,
    };
    let test = skeleton.render();
    write("repro_test.rs", test.as_bytes())?;
    Ok(())
}

/// The pieces of a repro test skeleton.
struct Skeleton<'a> {
    name: &'a str,
    class: &'a str,
    recipe: &'a str,
    uses: &'a str,
    bind: &'a str,
    selector: &'a str,
    pick_line: &'a str,
    call: &'a str,
    twin_volume: Option<f64>,
    row: &'a CaseRow,
}

/// Nudge directions the skeleton's distance helper tries (none first).
const SKELETON_NUDGES: &str = "[[0.0, 0.0, 0.0], [0.577_350_269_189_625_8, 0.577_350_269_189_625_8, 0.577_350_269_189_625_8], [-0.267_261_241_912_424_4, 0.534_522_483_824_848_8, 0.801_783_725_737_273_2], [0.872_871_560_943_969_6, -0.218_217_890_235_992_4, 0.436_435_780_471_984_8]]";

impl Skeleton<'_> {
    /// The ignored acceptance test asserts what made the case fail: the
    /// twin's surface points the edited body missed and the edited body's
    /// points off the twin (surface witnesses), the twin's volume, and for an
    /// edit that built impossible geometry, a typed limit. A refused case
    /// also gets a live test pinning the refusal's kind and code, which fails
    /// once the edit builds and goes with the ignore.
    #[allow(clippy::too_many_lines)]
    fn render(&self) -> String {
        let row = self.row;
        let comparison = row.comparison.as_ref();
        let witnesses = comparison.is_some_and(|c| {
            !c.surface_witnesses_edit.is_empty() || !c.surface_witnesses_twin.is_empty()
        });
        let impossible = row
            .reason
            .as_deref()
            .is_some_and(|reason| reason.starts_with("edit_built_impossible_geometry"));
        // An import failure is no refusal of the edit, which never ran.
        let refused = row
            .refusal
            .as_ref()
            .filter(|refusal| row.verdict != Verdict::Wrong && refusal.kind != "import");
        let mut out = String::new();
        let _ = writeln!(
            out,
            "//! Direct-edit qualification repro: {}.\n//!\n//! Shrunk recipe (`remus-edit-qualify case --recipe recipe.json`):\n//!\n//! ```json",
            self.class
        );
        for line in self.recipe.lines() {
            let _ = writeln!(out, "//! {line}");
        }
        let _ = writeln!(
            out,
            "//! ```\n//!\n//! Copy `body.arena` to `crates/io/tests/data/{name}.arena` and this file to\n//! `crates/io/tests/{name}.rs`.\n\n#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::unreadable_literal)]\n",
            name = self.name
        );
        let mut uses = String::from("use remus_io::arena_io::deserialize_solid;\n");
        uses.push_str(self.uses);
        if witnesses {
            uses.push_str("use remus_math::vec::Point3;\n");
        }
        match refused.map(|refusal| refusal.code.as_str()) {
            Some("unsupported_move_face" | "topology_change") => {
                uses.push_str("use remus_operations::{OffsetError, OperationsError};\n");
            }
            Some(_) => uses.push_str("use remus_operations::OperationsError;\n"),
            None => {}
        }
        if !impossible {
            uses.push_str("use remus_operations::measure::solid_volume;\nuse remus_operations::validate::validate_solid;\n");
        }
        uses.push_str("use remus_topology::Topology;\nuse remus_topology::explorer::solid_faces;\nuse remus_topology::face::{FaceId, FaceSurface};\nuse remus_topology::solid::SolidId;\n");
        let _ = writeln!(out, "{uses}");
        let _ = writeln!(
            out,
            "/// The body the decisive step acted on, and the faces it edits.\nfn load() -> (Topology, SolidId, Vec<FaceId>) {{\n    let mut topo = Topology::new();\n    let solid =\n        deserialize_solid(include_bytes!(\"data/{name}.arena\"), &mut topo).unwrap();\n    let faces: Vec<_> = solid_faces(&topo, solid)\n        .unwrap()\n        .into_iter()\n        .filter(|&face| {{\n            let data = topo.face(face).unwrap();\n            {bind}\n            {selector}\n        }})\n        .collect();\n    assert!(!faces.is_empty(), \"edited face\");\n    (topo, solid, faces)\n}}\n",
            name = self.name,
            bind = self.bind,
            selector = self.selector
        );
        if witnesses {
            let _ = writeln!(
                out,
                "/// Exact distance from `p` to the body's boundary, re-read from points\n/// nudged by `nudge` when a trim test cannot decide (the nudge is added\n/// back, so the reading stays an upper bound).\nfn gap(topo: &Topology, solid: SolidId, p: [f64; 3], nudge: f64) -> f64 {{\n    let nudges: [[f64; 3]; 4] = {SKELETON_NUDGES};\n    for (index, d) in nudges.iter().enumerate() {{\n        let q = Point3::new(\n            d[0].mul_add(nudge, p[0]),\n            d[1].mul_add(nudge, p[1]),\n            d[2].mul_add(nudge, p[2]),\n        );\n        if let Ok(result) = remus_check::distance::point_to_solid(topo, q, solid) {{\n            return result.distance + if index == 0 {{ 0.0 }} else {{ nudge }};\n        }}\n    }}\n    f64::NAN\n}}\n"
            );
        }
        let _ = writeln!(
            out,
            "#[test]\n#[ignore = \"open: {}\"]\nfn {}() {{\n    let (mut topo, solid, faces) = load();\n    let _ = &faces;\n{}",
            self.class.replace('"', "'"),
            self.name,
            self.pick_line
        );
        if impossible {
            let _ = writeln!(
                out,
                "    // No single solid has these parameters ({}): the edit must refuse,\n    // typed as a limit.\n    let error = {}.expect_err(\"the edit built impossible geometry\");\n    assert_eq!(error.refusal_kind().code(), \"limit\", \"{{error}}\");\n}}",
                row.twin_reason.as_deref().unwrap_or("-"),
                self.call
            );
            return out;
        }
        if row.verdict == Verdict::Wrong && row.topology_change == Some(true) {
            // The twin's topology changes across this step, so refusing it
            // as a limit is as correct as building the twin.
            let _ = writeln!(
                out,
                "    // The twin's topology changes across this step, so a typed limit\n    // refusal is a correct answer too.\n    let edited = match {} {{\n        Ok(edited) => edited,\n        Err(error) if error.refusal_kind().code() == \"limit\" => return,\n        Err(error) => panic!(\"refused: {{error}}\"),\n    }};",
                self.call
            );
        } else {
            let _ = writeln!(
                out,
                "    let edited = {}\n        .unwrap_or_else(|error| panic!(\"refused: {{error}}\"));",
                self.call
            );
        }
        let _ = writeln!(
            out,
            "    assert_eq!(validate_solid(&topo, edited).unwrap().error_count(), 0);\n    let volume = solid_volume(&topo, edited, 0.01).unwrap();"
        );
        match self.twin_volume {
            Some(expected) => {
                let _ = writeln!(
                    out,
                    "    // The twin rebuilt from scratch at the edited parameters.\n    let expected = {expected:?};\n    assert!(\n        (volume - expected).abs() <= 1e-6 * expected,\n        \"volume {{volume}}, twin {{expected}}\"\n    );"
                );
            }
            None => {
                let _ = writeln!(out, "    let _ = volume; // the twin did not build");
            }
        }
        if let Some(c) = comparison.filter(|_| witnesses) {
            let [agree, differ] = c.surface_bands.unwrap_or([1e-5, 1e-4]);
            let nudge = 0.1 * agree;
            for w in &c.surface_witnesses_twin {
                let _ = writeln!(
                    out,
                    "    // The twin's surface passes here; the edited body missed it by {gap:e}.\n    let d = gap(&topo, edited, [{x:?}, {y:?}, {z:?}], {nudge:e});\n    assert!(d <= {differ:e}, \"twin surface point is {{d}} off the edited body\");",
                    gap = w[3],
                    x = w[0],
                    y = w[1],
                    z = w[2]
                );
            }
            for w in &c.surface_witnesses_edit {
                let _ = writeln!(
                    out,
                    "    // The edited body's surface passed here, {gap:e} off the twin's.\n    let d = gap(&topo, edited, [{x:?}, {y:?}, {z:?}], {nudge:e});\n    assert!(d >= {half:e}, \"the edited surface still passes {{d}} from this point\");",
                    gap = w[3],
                    x = w[0],
                    y = w[1],
                    z = w[2],
                    half = 0.5 * w[3]
                );
            }
        }
        let _ = writeln!(out, "}}");
        if let Some(refusal) = refused {
            let check = match refusal.code.as_str() {
                "unsupported_move_face" => format!(
                    "    assert!(\n        matches!(&error, OperationsError::Offset(OffsetError::UnsupportedMoveFace {{ cause, .. }}) if cause.code() == {:?}),\n        \"{{error}}\"\n    );",
                    refusal.cause.as_deref().unwrap_or("")
                ),
                "topology_change" => format!(
                    "    assert!(\n        matches!(&error, OperationsError::Offset(OffsetError::TopologyChange {{ reason, .. }}) if reason.contains({:?})),\n        \"{{error}}\"\n    );",
                    fragment(refusal.cause.as_deref())
                ),
                "invalid_argument" => format!(
                    "    assert!(\n        matches!(&error, OperationsError::InvalidInput {{ reason }} | OperationsError::EditRefused {{ reason, .. }} if reason.contains({:?})),\n        \"{{error}}\"\n    );",
                    fragment(refusal.cause.as_deref())
                ),
                "ambiguous_rim_chamfer" => "    assert!(matches!(&error, OperationsError::AmbiguousRimChamfer(_)), \"{error}\");".to_owned(),
                "exact_only_unattainable" => "    assert!(matches!(&error, OperationsError::ExactOnlyUnattainable { .. }), \"{error}\");".to_owned(),
                code => {
                    let fallback = if row.step_op.as_deref() == Some("blend_radius") {
                        "remus_operations::resize_blend::resize_blend_failure_code(other)"
                    } else {
                        "remus_operations::blend_ops::blend_failure_code(other)"
                    };
                    format!(
                        "    let code = match &error {{\n        OperationsError::BlendCluster(inner) => inner.code(),\n        OperationsError::ResizeBlend(inner) => inner.code(),\n        other => {fallback},\n    }};\n    assert_eq!(code, {code:?}, \"{{error}}\");"
                    )
                }
            };
            let _ = writeln!(
                out,
                "\n/// The refusal the qualifier recorded ({kind}, {code}). This fails once the\n/// edit builds: then delete it with the `ignore` above.\n#[test]\nfn {name}_still_refuses() {{\n    let (mut topo, solid, faces) = load();\n    let _ = &faces;\n{pick}    let error = {call}\n        .expect_err(\"the edit builds now: delete this test and the ignore above\");\n    assert_eq!(error.refusal_kind().code(), {kind:?}, \"{{error}}\");\n{check}\n}}",
                kind = refusal.kind,
                code = refusal.code,
                name = self.name,
                pick = self.pick_line,
                call = self.call
            );
        }
        out
    }
}

/// The fixed text of a normalized reason before its first number.
fn fragment(cause: Option<&str>) -> String {
    let cause = cause.unwrap_or("");
    cause
        .split('#')
        .next()
        .unwrap_or("")
        .trim_end_matches('~')
        .trim()
        .to_owned()
}

/// A face's vertex positions, bit for bit and sorted: the same face on an
/// arena and on its serialized copy.
fn face_signature(topo: &Topology, face: FaceId) -> Vec<[u64; 3]> {
    let mut keys: Vec<[u64; 3]> = face_vertices(topo, face)
        .unwrap_or_default()
        .into_iter()
        .filter_map(|vertex| topo.vertex(vertex).ok())
        .map(|vertex| vertex.point().0.map(f64::to_bits))
        .collect();
    keys.sort_unstable();
    keys.dedup();
    keys
}

/// The faces `replay_edit`'s cylinder or torus selector matches.
fn replay_matches(
    topo: &Topology,
    solid: SolidId,
    kind: &str,
    radius: f64,
) -> Result<Vec<FaceId>, String> {
    let tolerance = Tolerance::new();
    let mut matches = Vec::new();
    for face in solid_faces(topo, solid).map_err(|error| error.to_string())? {
        let surface = topo
            .face(face)
            .map_err(|error| error.to_string())?
            .surface();
        let hit = match (kind, surface) {
            ("torus", FaceSurface::Torus(torus)) => {
                tolerance.approx_eq(radius, torus.minor_radius())
            }
            ("cylinder", FaceSurface::Cylinder(cylinder)) => {
                tolerance.approx_eq(radius, cylinder.radius())
            }
            _ => false,
        };
        if hit {
            matches.push(face);
        }
    }
    Ok(matches)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
    use super::*;
    use crate::recipe::generate;

    #[test]
    fn candidates_are_simpler_and_well_formed() {
        for seed in 0..50 {
            let recipe = generate(seed, 1);
            for candidate in candidates(&recipe) {
                assert!(candidate.structural_error().is_none());
                assert!(candidate.features.len() <= recipe.features.len());
                assert_ne!(candidate, recipe);
            }
        }
    }
}
