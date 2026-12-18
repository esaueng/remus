//! Recipes: a part, an edge selection and one fillet or chamfer.
//!
//! A recipe serialises to JSON and is the unit of reproduction: the
//! generator turns `(family, seed, case index)` into a recipe, and every
//! later stage (construction, selection, the blend, the oracle) reads only
//! the recipe.

use serde::{Deserialize, Serialize};

use crate::rng::SplitMix64;

/// A block with a vertical boss at or near one corner.
pub const BLOCK_BOSS: &str = "block-boss";
/// A run pipe with a branch pipe standing on it, optionally bored through.
pub const PIPE_TEE: &str = "pipe-tee";
/// The `block-boss` recipes, read back from STEP before the blend.
pub const BLOCK_BOSS_STEP: &str = "block-boss-step";
/// The `pipe-tee` recipes, read back from STEP before the blend.
pub const PIPE_TEE_STEP: &str = "pipe-tee-step";
/// Every family, in ledger order.
///
/// A `-step` family draws its base family's recipes for a seed, and writes the built part to STEP and reads it back
/// before the blend, so the blend meets an imported body with no
/// construction history, as a part from another CAD system arrives.
pub const FAMILIES: [&str; 4] = [BLOCK_BOSS, PIPE_TEE, BLOCK_BOSS_STEP, PIPE_TEE_STEP];

/// Suffix of the families whose part goes through STEP.
const STEP_SUFFIX: &str = "-step";

/// Rungs on every size ladder; the case index selects one.
pub const LADDER_LEN: usize = 6;

/// Size ladder as fractions of the recipe's scale (see [`Recipe::scale`]).
pub const LADDER: [f64; LADDER_LEN] = [0.04, 0.08, 0.15, 0.3, 0.5, 0.8];

/// One part, one selection, one blend.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Recipe {
    /// Part family (`block-boss`, `pipe-tee`, or either with `-step`).
    pub family: String,
    /// The part.
    pub part: Part,
    /// Fillet or chamfer.
    pub op: Op,
    /// Fillet radius or chamfer setback.
    pub value: f64,
    /// Which edges.
    pub selection: Selection,
}

/// The part a recipe builds.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(tag = "shape", rename_all = "snake_case", deny_unknown_fields)]
pub enum Part {
    /// An axis-aligned block on `z = 0` fused with a vertical boss.
    BlockBoss {
        /// The block.
        block: Block,
        /// The boss.
        boss: Boss,
    },
    /// A run pipe along `x` and a branch pipe along `z` standing on its axis.
    PipeTee(Tee),
}

/// An axis-aligned block standing on `z = 0`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Block {
    /// Lower `(x, y)` corner.
    pub min: [f64; 2],
    /// Extent along `x`, `y`, `z`.
    pub size: [f64; 3],
}

/// A vertical cylindrical boss standing on `z = 0`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Boss {
    /// Axis position `(x, y)`.
    pub center: [f64; 2],
    /// Wall radius.
    pub radius: f64,
    /// Top height.
    pub height: f64,
}

/// A pipe tee: the run's axis is the `x` axis through `origin`, from
/// `−half_length` to `+half_length`; the branch's axis is the `z` axis
/// through `origin`, from the run's axis up to `branch_height`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Tee {
    /// Where the axes cross.
    pub origin: [f64; 3],
    /// Run outer radius.
    pub run_radius: f64,
    /// Branch outer radius (at most the run's).
    pub branch_radius: f64,
    /// Half the run's length.
    pub half_length: f64,
    /// Branch top, above the run's axis.
    pub branch_height: f64,
    /// Wall thickness of both pipes when they are bored through, or `None`
    /// for solid bars.
    pub wall: Option<f64>,
}

impl Tee {
    /// Run bore radius, if bored.
    #[must_use]
    pub fn run_bore(&self) -> Option<f64> {
        self.wall.map(|t| self.run_radius - t)
    }

    /// Branch bore radius, if bored.
    #[must_use]
    pub fn branch_bore(&self) -> Option<f64> {
        self.wall.map(|t| self.branch_radius - t)
    }
}

/// The blend operation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Op {
    /// Constant-radius rolling-ball fillet (the `fillet` binding's route).
    Fillet,
    /// Equal-setback chamfer (the `chamfer` binding's route).
    Chamfer,
}

impl Op {
    /// Stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Fillet => "fillet",
            Self::Chamfer => "chamfer",
        }
    }
}

/// How the selection grows from the region's edges.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SelectionKind {
    /// One edge of the region, the `pick`-th in a geometric order.
    OneEdge,
    /// The tangent (G1) chain through the `pick`-th edge of the region that
    /// has a tangent continuation.
    TangentChain,
    /// Every seam edge of the region: where the boss meets the block, or
    /// where the branch meets the run.
    AllSeams,
    /// Every edge of the region's feature face(s): the boss wall or the
    /// block top; the branch's outer wall or its bore.
    Feature,
}

impl SelectionKind {
    /// Stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::OneEdge => "one_edge",
            Self::TangentChain => "tangent_chain",
            Self::AllSeams => "all_seams",
            Self::Feature => "feature",
        }
    }
}

/// Where on the part a selection draws from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Region {
    /// Every sharp edge of the part.
    Any,
    /// The boss.
    Boss,
    /// The block's top.
    BlockTop,
    /// The tee's outer walls.
    Outer,
    /// The tee's bores.
    Bore,
}

impl Region {
    /// Stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Any => "any",
            Self::Boss => "boss",
            Self::BlockTop => "block_top",
            Self::Outer => "outer",
            Self::Bore => "bore",
        }
    }
}

/// An edge selection, resolved by geometry on the built part.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Selection {
    /// How the selection grows.
    pub kind: SelectionKind,
    /// Which part of the part it draws from.
    pub region: Region,
    /// Index into the candidates' geometric order, taken modulo their count
    /// (`one_edge`, `tangent_chain`).
    pub pick: u32,
}

impl Selection {
    /// `kind/region`, the selection's label in the ledger's breakdown.
    #[must_use]
    pub fn label(self) -> String {
        format!("{}/{}", self.kind.name(), self.region.name())
    }
}

impl Recipe {
    /// Structural problems that make the recipe unusable as written (not a
    /// geometric verdict).
    #[must_use]
    pub fn structural_error(&self) -> Option<String> {
        let positive = |x: f64| x.is_finite() && x > 0.0;
        if !positive(self.value) {
            return Some(format!("blend size {} is not positive", self.value));
        }
        match (&self.part, self.base_family()) {
            (Part::BlockBoss { block, boss }, BLOCK_BOSS) => {
                if !block.size.iter().all(|&s| positive(s))
                    || !positive(boss.radius)
                    || !positive(boss.height)
                {
                    return Some("block or boss has no extent".into());
                }
                if !matches!(
                    (self.selection.kind, self.selection.region),
                    (
                        SelectionKind::OneEdge | SelectionKind::TangentChain,
                        Region::Any
                    ) | (SelectionKind::AllSeams, Region::Boss)
                        | (SelectionKind::Feature, Region::Boss | Region::BlockTop)
                ) {
                    return Some(format!(
                        "selection {} does not apply to {BLOCK_BOSS}",
                        self.selection.label()
                    ));
                }
            }
            (Part::PipeTee(tee), PIPE_TEE) => {
                if !positive(tee.run_radius)
                    || !positive(tee.branch_radius)
                    || !positive(tee.half_length)
                    || tee.branch_height <= tee.run_radius
                    || tee.branch_radius > tee.run_radius
                    || tee.half_length <= tee.branch_radius
                {
                    return Some("tee proportions out of range".into());
                }
                if let Some(t) = tee.wall
                    && (!positive(t) || t >= tee.branch_radius)
                {
                    return Some(format!("wall {t} does not fit the branch"));
                }
                match self.selection.region {
                    Region::Outer => {}
                    Region::Bore if tee.wall.is_some() => {}
                    region => {
                        return Some(format!(
                            "region {} does not apply to this tee",
                            region.name()
                        ));
                    }
                }
            }
            _ => return Some(format!("unknown family {}", self.family)),
        }
        None
    }

    /// Whether the built part goes through STEP before the blend.
    #[must_use]
    pub fn through_step(&self) -> bool {
        self.family.ends_with(STEP_SUFFIX)
    }

    /// The family whose part and selection rules this recipe follows: its
    /// own, less any `-step`.
    #[must_use]
    pub fn base_family(&self) -> &str {
        self.family
            .strip_suffix(STEP_SUFFIX)
            .unwrap_or(&self.family)
    }

    /// The length the size ladder scales: the boss radius or the block's or
    /// boss's height, whichever is least, on a block and boss; on a tee the
    /// branch radius for its outer walls, and for its bores two and a half
    /// wall thicknesses, at most the branch bore's radius.
    #[must_use]
    pub fn scale(&self) -> f64 {
        scale(&self.part, self.selection.region)
    }
}

fn scale(part: &Part, region: Region) -> f64 {
    match part {
        Part::BlockBoss { block, boss } => boss.radius.min(block.size[2]).min(boss.height),
        Part::PipeTee(tee) => match (region, tee.wall) {
            (Region::Bore, Some(t)) => (2.5 * t).min(tee.branch_radius - t),
            _ => tee.branch_radius,
        },
    }
}

fn quantize(value: f64, step: f64) -> f64 {
    (value / step).round() * step + 0.0
}

/// The rung's blend size: the ladder fraction of the scale, on a 1/32 grid.
#[must_use]
pub fn rung_value(scale: f64, case: usize) -> f64 {
    quantize(scale * LADDER[case % LADDER_LEN], 1.0 / 32.0).max(1.0 / 32.0)
}

/// Generate the recipe for `(family, seed, case)`.
///
/// The seed fixes the part, the operation and the selection; the case index
/// picks a rung of the size ladder.
///
/// # Errors
///
/// An unknown family.
pub fn generate(family: &str, seed: u64, case: usize) -> Result<Recipe, String> {
    let mut recipe = match family.strip_suffix(STEP_SUFFIX).unwrap_or(family) {
        BLOCK_BOSS => block_boss(seed, case),
        PIPE_TEE => pipe_tee(seed, case),
        _ => return Err(format!("unknown family {family}")),
    };
    if family.ends_with(STEP_SUFFIX) {
        family.clone_into(&mut recipe.family);
    }
    Ok(recipe)
}

/// The block-and-corner-boss part: the same construction space as
/// `tools/edit-qualify` (block 30–80 × 30–80 × 10–35 anywhere in
/// `[−40, 40]²`, boss radius 4 to 0.35 of the shorter side, axis on a side
/// plane, overhanging, inset or flush with a side, top below, level with or
/// above the block's).
fn block_boss(seed: u64, case: usize) -> Recipe {
    let mut rng = SplitMix64::keyed(seed, BLOCK_BOSS);
    let sx = quantize(rng.range(30.0, 80.0), 0.5);
    let sy = quantize(rng.range(30.0, 80.0), 0.5);
    let sz = quantize(rng.range(10.0, 35.0), 0.5);
    let x0 = quantize(rng.range(-40.0, 40.0), 0.5);
    let y0 = quantize(rng.range(-40.0, 40.0), 0.5);
    let corner_x_max = rng.chance(0.5);
    let corner_y_max = rng.chance(0.5);
    let r = quantize(rng.range(4.0, sx.min(sy) * 0.35), 0.25);
    let layout = |rng: &mut SplitMix64| {
        let roll = rng.next_f64();
        if roll < 0.25 {
            0.0
        } else if roll < 0.55 {
            -quantize(rng.range(0.1, 0.6) * r, 0.25)
        } else if roll < 0.85 {
            quantize(rng.range(0.1, 0.6) * r, 0.25)
        } else {
            r
        }
    };
    let ox = layout(&mut rng);
    let mut oy = layout(&mut rng);
    let roll = rng.next_f64();
    let h = if roll < 0.3 {
        quantize(rng.range(0.35, 0.85) * sz, 0.5)
    } else if roll < 0.5 {
        sz
    } else {
        quantize(sz + rng.range(0.25, 1.0) * sz, 0.5)
    };
    // A boss inside the footprint and no taller than the block disappears
    // into it: put its axis on the side plane instead.
    if ox >= r && oy >= r && h <= sz {
        oy = 0.0;
    }
    let cx = if corner_x_max { x0 + sx - ox } else { x0 + ox };
    let cy = if corner_y_max { y0 + sy - oy } else { y0 + oy };
    let part = Part::BlockBoss {
        block: Block {
            min: [x0, y0],
            size: [sx, sy, sz],
        },
        boss: Boss {
            center: [cx, cy],
            radius: r,
            height: h,
        },
    };
    let op = if rng.chance(0.6) {
        Op::Fillet
    } else {
        Op::Chamfer
    };
    let roll = rng.next_f64();
    let (kind, region) = if roll < 0.4 {
        (SelectionKind::OneEdge, Region::Any)
    } else if roll < 0.5 {
        (SelectionKind::TangentChain, Region::Any)
    } else if roll < 0.75 {
        (SelectionKind::AllSeams, Region::Boss)
    } else if rng.chance(0.5) {
        (SelectionKind::Feature, Region::Boss)
    } else {
        (SelectionKind::Feature, Region::BlockTop)
    };
    #[allow(clippy::cast_possible_truncation)]
    let pick = (rng.next_u64() >> 32) as u32;
    let selection = Selection { kind, region, pick };
    Recipe {
        family: BLOCK_BOSS.to_owned(),
        value: rung_value(scale(&part, region), case),
        part,
        op,
        selection,
    }
}

/// The pipe tee: run radius 8–25, the branch equal to it (45 %) or 0.35–0.85
/// of it, run length 5–8 run radii, branch top 1.6–3 run radii above the
/// axis, through bores (60 %) leaving a wall 0.12–0.35 of the branch radius,
/// the tee at the origin or anywhere in `[−40, 40]³`.
fn pipe_tee(seed: u64, case: usize) -> Recipe {
    let mut rng = SplitMix64::keyed(seed, PIPE_TEE);
    let run = quantize(rng.range(8.0, 25.0), 0.5);
    let branch = if rng.chance(0.45) {
        run
    } else {
        quantize(run * rng.range(0.35, 0.85), 0.5).max(2.0)
    };
    let half_length = quantize(run * rng.range(2.5, 4.0), 0.5);
    let branch_height = quantize(run * rng.range(1.6, 3.0), 0.5);
    let wall = rng
        .chance(0.6)
        .then(|| quantize(branch * rng.range(0.12, 0.35), 0.25).max(0.5));
    let origin = if rng.chance(0.5) {
        [0.0; 3]
    } else {
        [
            quantize(rng.range(-40.0, 40.0), 0.5),
            quantize(rng.range(-40.0, 40.0), 0.5),
            quantize(rng.range(-40.0, 40.0), 0.5),
        ]
    };
    let tee = Tee {
        origin,
        run_radius: run,
        branch_radius: branch,
        half_length,
        branch_height,
        wall,
    };
    let op = if rng.chance(0.65) {
        Op::Fillet
    } else {
        Op::Chamfer
    };
    let region = if wall.is_some() && rng.chance(0.5) {
        Region::Bore
    } else {
        Region::Outer
    };
    let roll = rng.next_f64();
    let kind = if roll < 0.25 {
        SelectionKind::OneEdge
    } else if roll < 0.45 {
        SelectionKind::TangentChain
    } else if roll < 0.8 {
        SelectionKind::AllSeams
    } else {
        SelectionKind::Feature
    };
    #[allow(clippy::cast_possible_truncation)]
    let pick = (rng.next_u64() >> 32) as u32;
    let part = Part::PipeTee(tee);
    Recipe {
        family: PIPE_TEE.to_owned(),
        value: rung_value(scale(&part, region), case),
        part,
        op,
        selection: Selection { kind, region, pick },
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
    use super::*;

    #[test]
    fn generation_is_deterministic_and_round_trips() {
        for family in FAMILIES {
            for seed in 0..200 {
                for case in 0..LADDER_LEN {
                    let recipe = generate(family, seed, case).unwrap();
                    assert_eq!(recipe, generate(family, seed, case).unwrap());
                    assert!(
                        recipe.structural_error().is_none(),
                        "{family} {seed}/{case}: {:?}",
                        recipe.structural_error()
                    );
                    let json = serde_json::to_string(&recipe).unwrap();
                    let back: Recipe = serde_json::from_str(&json).unwrap();
                    assert_eq!(back, recipe);
                }
            }
        }
    }

    #[test]
    fn a_step_family_draws_its_base_family_s_recipes() {
        for (step, base) in [(BLOCK_BOSS_STEP, BLOCK_BOSS), (PIPE_TEE_STEP, PIPE_TEE)] {
            for seed in 0..50 {
                for case in 0..LADDER_LEN {
                    let plain = generate(base, seed, case).unwrap();
                    assert!(!plain.through_step());
                    let recipe = generate(step, seed, case).unwrap();
                    assert!(recipe.through_step());
                    assert_eq!(recipe.base_family(), base);
                    assert_eq!(
                        Recipe {
                            family: base.to_owned(),
                            ..recipe
                        },
                        plain
                    );
                }
            }
        }
        assert!(generate("pipe-tee-iges", 0, 0).is_err());
        assert!(generate("step", 0, 0).is_err());
    }

    #[test]
    fn the_ladder_grows_and_only_the_rung_changes() {
        for family in FAMILIES {
            for seed in 0..50 {
                let first = generate(family, seed, 0).unwrap();
                let mut last = 0.0;
                for case in 0..LADDER_LEN {
                    let recipe = generate(family, seed, case).unwrap();
                    assert!(recipe.value >= last, "{family} {seed}/{case}");
                    last = recipe.value;
                    assert_eq!(recipe.part, first.part);
                    assert_eq!(recipe.selection, first.selection);
                    assert_eq!(recipe.op, first.op);
                }
            }
        }
    }

    #[test]
    fn every_kind_region_and_layout_appears() {
        let mut seen = std::collections::BTreeSet::new();
        let (mut equal, mut unequal, mut bored, mut solid, mut chamfers) = (0, 0, 0, 0, 0);
        // The `-step` families draw these families' recipes.
        for family in [BLOCK_BOSS, PIPE_TEE] {
            for seed in 0..300 {
                let recipe = generate(family, seed, 0).unwrap();
                seen.insert((family, recipe.selection.label()));
                chamfers += usize::from(recipe.op == Op::Chamfer);
                if let Part::PipeTee(tee) = recipe.part {
                    if tee.branch_radius.to_bits() == tee.run_radius.to_bits() {
                        equal += 1;
                    } else {
                        unequal += 1;
                    }
                    if tee.wall.is_some() {
                        bored += 1;
                    } else {
                        solid += 1;
                    }
                }
            }
        }
        // Block and boss: one edge, chain, seams, two features; tee: four
        // kinds over two regions.
        assert_eq!(seen.len(), 5 + 8, "{seen:?}");
        for count in [equal, unequal, bored, solid, chamfers] {
            assert!(count > 30, "{equal} {unequal} {bored} {solid} {chamfers}");
        }
    }

    #[test]
    fn a_hand_written_recipe_parses() {
        let json = r#"{
            "family": "pipe-tee",
            "part": {"shape": "pipe_tee", "origin": [0, 0, 0], "run_radius": 15,
                     "branch_radius": 15, "half_length": 50, "branch_height": 40,
                     "wall": 3},
            "op": "fillet", "value": 2,
            "selection": {"kind": "all_seams", "region": "outer", "pick": 0}
        }"#;
        let recipe: Recipe = serde_json::from_str(json).unwrap();
        assert!(recipe.structural_error().is_none());
        assert!((recipe.scale() - 15.0).abs() < 1e-12);
    }
}
