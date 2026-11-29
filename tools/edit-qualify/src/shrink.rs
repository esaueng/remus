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
            pick = None;
            (
                Some(edit),
                format!("move_faces(&mut topo, solid, &faces, {distance:?})"),
                format!(
                    "matches!(surface, FaceSurface::Plane {{ normal, d }} if {{\n            let sign = if reversed {{ -1.0 }} else {{ 1.0 }};\n            let n = *normal * (sign / normal.length());\n            n.dot(Vec3::new({:?}, {:?}, {:?})) > 1.0 - 1e-9 && (sign * d / normal.length() - {offset:?}).abs() < 1e-6\n        }})",
                    face.normal()[0],
                    face.normal()[1],
                    face.normal()[2]
                ),
                "use remus_math::vec::Vec3;\nuse remus_operations::push_pull::move_faces;\n",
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
    let mut test = String::new();
    let _ = writeln!(
        test,
        "//! Direct-edit qualification repro: {class}.\n//!\n//! Shrunk recipe (`remus-edit-qualify case --recipe recipe.json`):\n//!\n//! ```json"
    );
    for line in serde_json::to_string_pretty(recipe)
        .map_err(|error| error.to_string())?
        .lines()
    {
        let _ = writeln!(test, "//! {line}");
    }
    let _ = writeln!(
        test,
        "//! ```\n//!\n//! Copy `body.arena` to `crates/io/tests/data/{name}.arena` and this file to\n//! `crates/io/tests/{name}.rs`.\n\n#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]\n\nuse remus_io::arena_io::deserialize_solid;\n{uses}use remus_operations::measure::solid_volume;\nuse remus_operations::validate::validate_solid;\nuse remus_topology::Topology;\nuse remus_topology::explorer::solid_faces;\nuse remus_topology::face::FaceSurface;\n\n#[test]\n#[ignore = \"open: {}\"]\nfn {name}() {{\n    let mut topo = Topology::new();\n    let solid =\n        deserialize_solid(include_bytes!(\"data/{name}.arena\"), &mut topo).unwrap();\n    let faces: Vec<_> = solid_faces(&topo, solid)\n        .unwrap()\n        .into_iter()\n        .filter(|&face| {{\n            let data = topo.face(face).unwrap();\n            {bind}\n            {selector}\n        }})\n        .collect();\n    assert!(!faces.is_empty(), \"edited face\");\n{pick_line}    let edited = {call}\n        .unwrap_or_else(|error| panic!(\"refused: {{error}}\"));\n    assert_eq!(validate_solid(&topo, edited).unwrap().error_count(), 0);\n    let volume = solid_volume(&topo, edited, 0.01).unwrap();",
        class.replace('"', "'")
    );
    match twin_volume {
        Some(expected) => {
            let _ = writeln!(
                test,
                "    // The twin rebuilt from scratch at the edited parameters.\n    let expected = {expected:?};\n    assert!(\n        (volume - expected).abs() <= 1e-6 * expected,\n        \"volume {{volume}}, twin {{expected}}\"\n    );\n}}"
            );
        }
        None => {
            let _ = writeln!(test, "    let _ = volume; // the twin did not build\n}}");
        }
    }
    write("repro_test.rs", test.as_bytes())?;
    Ok(())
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
